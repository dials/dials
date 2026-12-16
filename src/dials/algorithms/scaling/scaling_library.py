"""
Module of library functions, to perform core scaling operations on reflection
tables and experiment lists. Some functions, such as create_scaling_model and
merging statistics calculations are called from the main dials.scale script,
whereas others are provided as library functions for calling from custom
scripts. The functions defined here should ideally only require reflection
tables and ExperimentList objects (and sometimes phil_scope objects if
necessary), and return common dials objects such as reflection tables and
ExperimentLists.
"""

from __future__ import annotations

import importlib.metadata
import logging
import math
from copy import deepcopy
from dataclasses import dataclass
from typing import Optional, Tuple
from unittest.mock import Mock

import numpy as np

import iotbx.merging_statistics
from cctbx import crystal, miller, uctbx
from dxtbx.model import Experiment, ExperimentList, ExperimentType
from dxtbx.util import ersatz_uuid4
from libtbx import Auto, phil

from dials.algorithms.scaling.Ih_table import IhTable
from dials.algorithms.scaling.model.model import KBScalingModel, PhysicalScalingModel
from dials.algorithms.scaling.scaling_utilities import (
    DialsMergingStatisticsError,
    calculate_prescaling_correction,
)
from dials.array_family import flex
from dials.util import Sorry
from dials.util.options import ArgumentParser
from dials.util.reference import (
    extract_free_set_indices,
    intensities_from_reference_file,
)
from dials_scaling_ext import (
    average_intensity_variance,
    average_intensity_variance_unweighted,
    mean_sample_variance,
    mean_sample_variance_unweighted,
    split_into_hemispheres,
    split_unmerged,
)

logger = logging.getLogger("dials")


def set_image_ranges_in_scaling_models(experiments):
    """Set the batch range in scaling models if not already set."""
    for exp in experiments:
        if not exp.is_still():
            valid_image_ranges = exp.scan.get_valid_image_ranges(exp.identifier)
            if "valid_image_range" not in exp.scaling_model.configdict:
                # only set if not currently set i.e. set initial
                exp.scaling_model.set_valid_image_range(exp.scan.get_image_range())
            if exp.scaling_model.configdict["valid_image_range"] != [
                valid_image_ranges[0][0],
                valid_image_ranges[-1][1],
            ]:
                # first and last values in whole list of tuples
                exp.scaling_model.limit_image_range(
                    (valid_image_ranges[0][0], valid_image_ranges[-1][1])
                )
    return experiments


def choose_initial_scaling_intensities(reflection_table, intensity_choice="profile"):
    """Choose which intensities to initially use for scaling. The LP, QE and
    partiality corrections are also applied. Two new columns are
    added to the reflection table 'intensity' and 'variance', which have
    all corrections applied except an inverse scale factor."""
    if intensity_choice == "profile":
        intensity_choice = "prf"  # rename to allow string matching with refl table
    if "intensity.prf.value" not in reflection_table:
        intensity_choice = "sum"
    elif intensity_choice == "prf":
        if (
            reflection_table.get_flags(reflection_table.flags.integrated_prf).count(
                True
            )
            == 0
        ):
            logger.warning(
                "No profile fitted reflections in this dataset, using summation intensities"
            )
            intensity_choice = "sum"
    reflection_table = calculate_prescaling_correction(reflection_table)
    conv = reflection_table["prescaling_correction"]
    # if prf/sum, use those. If combine, use prf else sum for each refl.
    if intensity_choice == "prf":
        reflection_table["intensity"] = reflection_table["intensity.prf.value"] * conv
        reflection_table["variance"] = (
            reflection_table["intensity.prf.variance"] * conv * conv
        )
    else:
        # first fill in summation intensities.
        if "partiality" in reflection_table:
            inverse_partiality = flex.double(reflection_table.size(), 1.0)
            nonzero_partiality_sel = reflection_table["partiality"] > 0.0
            good_refl = reflection_table.select(reflection_table["partiality"] > 0.0)
            inverse_partiality.set_selected(
                nonzero_partiality_sel.iselection(), 1.0 / good_refl["partiality"]
            )
            reflection_table["intensity"] = (
                reflection_table["intensity.sum.value"] * conv * inverse_partiality
            )
            reflection_table["variance"] = reflection_table[
                "intensity.sum.variance"
            ] * flex.pow2(conv * inverse_partiality)
            if "partiality.inv.variance" in reflection_table:
                # see e.g. https://en.wikipedia.org/wiki/Propagation_of_uncertainty
                # section "Example formulae", f=AB.
                reflection_table["variance"] += (
                    flex.pow2(reflection_table["intensity.sum.value"] * conv)
                ) * reflection_table["partiality.inv.variance"]
        else:
            reflection_table["intensity"] = (
                reflection_table["intensity.sum.value"] * conv
            )
            reflection_table["variance"] = (
                reflection_table["intensity.sum.variance"] * conv * conv
            )
        if intensity_choice == "combine":
            # now overwrite prf if we have it.
            sel = reflection_table.get_flags(reflection_table.flags.integrated_prf)
            isel = sel.iselection()
            Iprf = (reflection_table["intensity.prf.value"] * conv).select(sel)
            Vprf = (reflection_table["intensity.prf.variance"] * conv * conv).select(
                sel
            )
            reflection_table["intensity"].set_selected(isel, Iprf)
            reflection_table["variance"].set_selected(isel, Vprf)
    variance_mask = reflection_table["variance"] <= 0.0
    reflection_table.set_flags(
        variance_mask, reflection_table.flags.excluded_for_scaling
    )
    return reflection_table


def scale_against_target(
    reflection_table,
    experiment,
    target_reflection_table,
    target_experiment,
    params=None,
    model="KB",
):
    """Determine scale factors for a single dataset, by scaling against a target
    reflection table. Requires a single reflection table for the reflections to
    scale and the target dataset, and an ExperimentList for both datasets. The
    params option can also be specified, if None then the default scaling
    configuration is used. The scaling model can be specified individually.

    Returns the reflection table, with added columns 'inverse_scale_factor' and
    'inverse_scale_factor_variance'."""

    if not params:
        phil_scope = phil.parse(
            """
      include scope dials.algorithms.scaling.scaling_options.phil_scope
      include scope dials.algorithms.scaling.model.model.model_phil_scope
      include scope dials.algorithms.scaling.scaling_refiner.scaling_refinery_phil_scope
    """,
            process_includes=True,
        )
        parser = ArgumentParser(phil=phil_scope, check_format=False)
        params, _ = parser.parse_args(args=[], quick_parse=True)
        params.model = model

    from dials.algorithms.scaling.scaler_factory import TargetScalerFactory

    reflections = [reflection_table, target_reflection_table]
    experiment.append(target_experiment[0])
    experiments = create_scaling_model(params, experiment, reflections)
    experiments[-1].scaling_model.set_scaling_model_as_scaled()
    scaler = TargetScalerFactory.create(params, experiments, reflections)
    scaler.perform_scaling()
    scaler.expand_scales_to_all_reflections(calc_cov=True)
    return scaler.unscaled_scalers[0].reflection_table


def scale_single_dataset(reflection_table, experiment, params=None, model="physical"):
    """Determine scale factors for a single dataset. Requires a reflection table
    and an ExperimentList with a single experiment. A custom params option can be
    specified, if not the default scaling params option will be used, with default
    configuration options. The model can be individually specified.

    Returns the reflection table, with added columns 'inverse_scale_factor' and
    'inverse_scale_factor_variance'."""

    if not params:
        phil_scope = phil.parse(
            """
      include scope dials.algorithms.scaling.model.model.model_phil_scope
      include scope dials.algorithms.scaling.scaling_options.phil_scope
      include scope dials.algorithms.scaling.scaling_refiner.scaling_refinery_phil_scope
    """,
            process_includes=True,
        )
        parser = ArgumentParser(phil=phil_scope, check_format=False)
        params, _ = parser.parse_args(args=[], quick_parse=True)

    params.model = model

    from dials.algorithms.scaling.scaler_factory import SingleScalerFactory

    experiments = create_scaling_model(params, experiment, [reflection_table])
    scaler = SingleScalerFactory.create(params, experiments[0], reflection_table)
    from dials.algorithms.scaling.algorithm import scaling_algorithm

    scaler = scaling_algorithm(scaler)
    return scaler.reflection_table


def create_scaling_model(params, experiments, reflections):
    """Loop through the experiments, creating the scaling models."""
    autos = [None, Auto, "auto", "Auto"]
    use_auto_model = params.model in autos
    # Determine non-auto model to use outside the loop over datasets.
    if not use_auto_model:
        model_class = None
        for entry_point in importlib.metadata.entry_points(
            group="dxtbx.scaling_model_ext"
        ):
            if entry_point.name == params.model:
                model_class = entry_point.load()
                break
        if not model_class:
            raise ValueError(f"Unable to create scaling model of type {params.model}")

    for expt, refl in zip(experiments, reflections):
        if not expt.scaling_model or params.overwrite_existing_models:
            # need to make a new model
            if use_auto_model:
                if not expt.scan or (expt.scan.get_oscillation()[1] == 0.0):
                    model = KBScalingModel
                else:  # set model as physical unless scan < 1.0 degree
                    osc_range = expt.scan.get_oscillation_range()
                    abs_osc_range = abs(osc_range[1] - osc_range[0])
                    if abs_osc_range < 1.0:
                        model = KBScalingModel
                    else:
                        model = PhysicalScalingModel
            else:
                model = model_class
            expt.scaling_model = model.from_data(params, expt, refl)
        else:
            # allow for updating of an existing model.
            expt.scaling_model.update(params)
    return experiments


def create_Ih_table(
    experiments, reflections, selections=None, n_blocks=1, anomalous=False
):
    """Create an Ih table from a list of experiments and reflections. Optionally,
    a selection list can also be given, to select data from each reflection table.
    Allow an unequal number of experiments and reflections, as only need to
    extract one space group value (can optionally check all same if many)."""
    if selections:
        assert len(selections) == len(reflections), """Must have an equal number of
    reflection tables and selections in the input lists."""
    space_group_0 = experiments[0].crystal.get_space_group()
    for experiment in experiments:
        assert experiment.crystal.get_space_group() == space_group_0, """The space
    groups of all experiments must be equal."""
    input_tables = []
    indices_lists = []
    for i, reflection in enumerate(reflections):
        if "inverse_scale_factor" not in reflection:
            reflection["inverse_scale_factor"] = flex.double(reflection.size(), 1.0)
        if selections:
            input_tables.append(reflection.select(selections[i]))
            indices_lists.append(selections[i].iselection())
        else:
            input_tables.append(reflection)
            indices_lists = None
    Ih_table = IhTable(
        input_tables,
        space_group_0,
        indices_lists,
        nblocks=n_blocks,
        anomalous=anomalous,
    )
    return Ih_table


def scaled_data_as_miller_array(
    reflection_table_list,
    experiments,
    best_unit_cell=None,
    anomalous_flag=False,
    wavelength=None,
):
    """Get a scaled miller array from an experiment and reflection table."""
    if len(reflection_table_list) > 1:
        joint_table = flex.reflection_table()
        for reflection_table in reflection_table_list:
            # better to just create many miller arrays and join them?
            refl_for_joint_table = flex.reflection_table()
            for col in [
                "miller_index",
                "intensity.scale.value",
                "inverse_scale_factor",
                "intensity.scale.variance",
            ]:
                refl_for_joint_table[col] = reflection_table[col]
            good_refl_sel = ~reflection_table.get_flags(
                reflection_table.flags.bad_for_scaling, all=False
            )
            refl_for_joint_table = refl_for_joint_table.select(good_refl_sel)
            joint_table.extend(refl_for_joint_table)
    else:
        reflection_table = reflection_table_list[0]
        good_refl_sel = ~reflection_table.get_flags(
            reflection_table.flags.bad_for_scaling, all=False
        )
        joint_table = reflection_table.select(good_refl_sel)
    # Filter out negative scale factors to avoid merging statistics errors.
    # These are not removed from the output data, as it is likely one would
    # want to do further analysis e.g. delta cc1/2 and rescaling, to exclude
    # certain data and get better scale factors for all reflections.
    pos_scales = joint_table["inverse_scale_factor"] > 0
    if pos_scales.count(False) > 0:
        logger.info(
            """There are %s reflections with non-positive scale factors which
will not be used for calculating merging statistics""",
            pos_scales.count(False),
        )
        joint_table = joint_table.select(pos_scales)

    if best_unit_cell is None:
        best_unit_cell = determine_best_unit_cell(experiments)
    miller_set = miller.set(
        crystal_symmetry=crystal.symmetry(
            unit_cell=best_unit_cell,
            space_group=experiments[0].crystal.get_space_group(),
            assert_is_compatible_unit_cell=False,
        ),
        indices=joint_table["miller_index"],
        anomalous_flag=anomalous_flag,
    )
    i_obs = miller.array(
        miller_set,
        data=joint_table["intensity.scale.value"] / joint_table["inverse_scale_factor"],
    )
    i_obs.set_observation_type_xray_intensity()
    i_obs.set_sigmas(
        flex.sqrt(joint_table["intensity.scale.variance"])
        / joint_table["inverse_scale_factor"]
    )
    if not wavelength:
        wavelength = _mean_wavelength(experiments, reflection_table_list)
    i_obs.set_info(
        miller.array_info(
            source="DIALS",
            source_type="reflection_tables",
            wavelength=wavelength,
        )
    )
    return i_obs


def _mean_wavelength(
    experiments: ExperimentList, reflection_tables: list[flex.reflection_table]
) -> float:
    """The mean beam wavelength, or for polychromatic (Laue and time-of-flight)
    beams, which have no fixed wavelength, the mean reflection wavelength."""
    polychromatic = (ExperimentType.LAUE, ExperimentType.TOF)
    if any(expt.get_type() in polychromatic for expt in experiments):
        wavelengths = flex.double()
        for table in reflection_tables:
            wavelengths.extend(table["wavelength_cal"])
        return flex.mean(wavelengths)
    return np.mean([expt.beam.get_wavelength() for expt in experiments])


def determine_best_unit_cell(experiments):
    """Set the median unit cell as the best cell, for consistent d-values across
    experiments."""
    uc_params = [flex.double() for i in range(6)]
    for exp in experiments:
        unit_cell = (
            exp.crystal.get_recalculated_unit_cell() or exp.crystal.get_unit_cell()
        )
        for i, p in enumerate(unit_cell.parameters()):
            uc_params[i].append(p)
    best_unit_cell = uctbx.unit_cell(parameters=[flex.median(p) for p in uc_params])
    if len(experiments) > 1:
        logger.info("Using median unit cell across experiments : %s", best_unit_cell)
    return best_unit_cell


def compute_cc_significance(r, n, p):
    # https://en.wikipedia.org/wiki/Pearson_product-moment_correlation_coefficient#Testing_using_Student.27s_t-distribution
    if r == -1 or n <= 2:
        significance = False
        critical_value = 0
    else:
        from scitbx.math import distributions

        dist = distributions.students_t_distribution(n - 2)
        t = dist.quantile(1 - p)
        critical_value = t / math.sqrt(n - 2 + t**2)
        significance = r > critical_value
    return significance, critical_value


def compute_cc_significance_levels(cchalfs, neffs, cc_one_half_significance_level=0.01):
    significances = []
    critical_vals = []
    for cc, n in zip(cchalfs, neffs):
        if cc is not None and n is not None:
            s, c = compute_cc_significance(
                cc, int(math.ceil(n)), cc_one_half_significance_level
            )
        else:
            s, c = None, None
        significances.append(s)
        critical_vals.append(c)
    return significances, critical_vals


@dataclass
class MergedHalfDatasets:
    data1: miller.array
    data2: miller.array
    multiplicity1: miller.array
    multiplicity2: miller.array


@dataclass
class MergingStatistic:
    value: float
    value_binned: list[float]
    neff: Optional[float] = None
    neff_binned: Optional[list[float]] = None
    significance_critical_values: Optional[list[float | None]] = None

    def __post_init__(self):
        if self.neff_binned:
            _, self.significance_critical_values = compute_cc_significance_levels(
                self.value_binned, self.neff_binned
            )
        else:
            self.significance_critical_values = [None] * len(self.value_binned)


# CC1/2 sigma-tau overall is calculated as a weighted
# mean of the bin values.
def binned_to_merging_statistic(sigma_tau_binned):
    sigma_tau_values = []
    # do weighted sum
    n_tot = 0
    sumval = 0
    n_per_res = []
    for val in sigma_tau_binned:
        cc = val[0]
        n = val[1]
        sumval += cc * n
        n_tot += n
        n_per_res.append(n)
        sigma_tau_values.append(cc)
    if n_tot:
        overall = sumval / n_tot
    else:
        overall = 0
    return MergingStatistic(
        overall, sigma_tau_values[1:-1], neff=n_tot, neff_binned=n_per_res[1:-1]
    )


def merge_half_datasets(i_obs, seed=0):
    ## Create merged half datasets for R-split and CC1/2 calculations.
    split = split_unmerged(
        unmerged_indices=i_obs.indices(),
        unmerged_data=i_obs.data(),
        unmerged_sigmas=i_obs.sigmas(),
        seed=seed,
    )
    indices = split.indices()
    m1 = miller.array(
        miller_set=miller.set(i_obs.crystal_symmetry(), indices),
        data=split.data1(),
        sigmas=split.sigma1(),
    )
    m2 = miller.array(
        miller_set=miller.set(i_obs.crystal_symmetry(), indices),
        data=split.data2(),
        sigmas=split.sigma2(),
    )
    n1 = miller.array(
        miller_set=miller.set(i_obs.crystal_symmetry(), indices),
        data=split.n1(),
    )
    n2 = miller.array(
        miller_set=miller.set(i_obs.crystal_symmetry(), indices),
        data=split.n2(),
    )
    return MergedHalfDatasets(m1, m2, n1, n2)


class ExtendedDatasetStatistics(iotbx.merging_statistics.dataset_statistics):
    """A class to extend iotbx merging statistics."""

    def __init__(
        self,
        *args,
        additional_stats=False,
        sigma_tau_stats=False,
        seed=0,
        variance_floor_fraction=0.01,
        **kwargs,
    ):
        super().__init__(*args, **kwargs)

        self.binner = None
        self.merged_half_datasets = None
        self.variance_floor_fraction = variance_floor_fraction

        # Weighted CC1/2 and CCanom.
        self.weighted_cc_data: MergingStatistic | None = None
        self.weighted_cc_anom_data: MergingStatistic | None = None
        # R-split and weighted R-split.
        self.r_split: MergingStatistic | None = None
        self.weighted_r_split: MergingStatistic | None = None

        # CC1/2 and CCanom, weighted and unweighted, sigma-tau calculation.
        self.weighted_cchalf_anom_sigma_tau: MergingStatistic | None = None
        self.weighted_cchalf_sigma_tau: MergingStatistic | None = None
        self.cchalf_sigma_tau: MergingStatistic | None = None
        self.cchalf_anom_sigma_tau: MergingStatistic | None = None

        if not additional_stats:
            return
        i_obs = kwargs.get("i_obs")
        n_bins = kwargs.get("n_bins", 20)
        if not i_obs:
            return

        i_obs_copy = i_obs.customized_copy()
        i_obs_copy.setup_binner(n_bins=n_bins)
        logger.debug("Resolution bin ranges:")
        for ibin in i_obs_copy.binner().range_used():
            r = i_obs_copy.binner().bin_d_range(ibin)
            logger.debug(f"{r[0]:.2f}-{r[1]:.2f}")

        i_obs_copy2 = i_obs.customized_copy()
        i_obs_copy3 = i_obs.customized_copy()

        i_obs = i_obs.map_to_asu()
        i_obs = i_obs.sort("packed_indices")

        self.merged_half_datasets = merge_half_datasets(i_obs, seed=seed)
        assert i_obs_copy.binner() is not None
        self.binner = i_obs_copy.binner()
        self.merged_half_datasets.data1.use_binning(self.binner)
        self.merged_half_datasets.data2.use_binning(self.binner)

        r_split = self.calc_rsplit(
            self.merged_half_datasets.data1,
            self.merged_half_datasets.data2,
            assume_index_matching=True,
            use_binning=False,
        )
        r_split_binned = self.calc_rsplit(
            self.merged_half_datasets.data1,
            self.merged_half_datasets.data2,
            assume_index_matching=True,
            use_binning=True,
        )
        self.r_split = MergingStatistic(r_split, r_split_binned)
        # now do weighted rsplit
        weighted_r_split = self.calc_rsplit(
            self.merged_half_datasets.data1,
            self.merged_half_datasets.data2,
            assume_index_matching=True,
            use_binning=False,
            weighted=True,
        )
        weighted_r_split_binned = self.calc_rsplit(
            self.merged_half_datasets.data1,
            self.merged_half_datasets.data2,
            assume_index_matching=True,
            use_binning=True,
            weighted=True,
        )
        self.weighted_r_split = MergingStatistic(
            weighted_r_split, weighted_r_split_binned
        )

        weighted_cc_half, neff_overall = ExtendedDatasetStatistics.weighted_cchalf(
            self.merged_half_datasets.data1,
            self.merged_half_datasets.data2,
            assume_index_matching=True,
            use_binning=False,
            variance_floor_fraction=self.variance_floor_fraction,
        )[0]
        results = ExtendedDatasetStatistics.weighted_cchalf(
            self.merged_half_datasets.data1,
            self.merged_half_datasets.data2,
            assume_index_matching=True,
            use_binning=True,
            variance_floor_fraction=self.variance_floor_fraction,
        )
        weighted_cc_half_binned = [i[0] for i in results]
        neff_binned = [i[1] for i in results]
        if weighted_cc_half_binned is not None:
            weighted_cc_half_binned = weighted_cc_half_binned[1:-1]
            neff_binned = neff_binned[1:-1]
        self.weighted_cc_data = MergingStatistic(
            weighted_cc_half, weighted_cc_half_binned, neff_overall, neff_binned
        )

        # now do weighted cc anom
        i_obs_copy2.setup_binner(n_bins=n_bins)
        weighted_cc_anom, neff_overall_anom = weighted_anom_correlation(
            i_obs_copy2, variance_floor_fraction=self.variance_floor_fraction
        )
        weighted_cc_half_anom_binned, neff_anom_binned = weighted_anom_correlation(
            i_obs_copy2,
            use_binning=True,
            n_bins=n_bins,
            variance_floor_fraction=self.variance_floor_fraction,
        )
        self.weighted_cc_anom_data = MergingStatistic(
            weighted_cc_anom,
            weighted_cc_half_anom_binned,
            neff_overall_anom,
            neff_anom_binned,
        )

        if sigma_tau_stats:
            ## Optionally calculate sigma-tau values
            ## CC1/2 sigma-tau - unweighted, weighted, anom-unweighted, anom-weighted
            i_obs_copy3.setup_binner(n_bins=n_bins)
            i_obs_copy3 = i_obs_copy3.map_to_asu()
            i_obs_copy3 = i_obs_copy3.sort("packed_indices")
            i_obs_copy3.setup_binner(n_bins=n_bins)
            self.cchalf_sigma_tau = binned_to_merging_statistic(
                self.calculate_cchalf_sigma_tau(i_obs_copy3, use_binning=True)
            )
            self.weighted_cchalf_sigma_tau = binned_to_merging_statistic(
                self.calculate_weighted_cchalf_sigma_tau(i_obs_copy3, use_binning=True)
            )
            self.cchalf_anom_sigma_tau = binned_to_merging_statistic(
                self.calculate_cchalf_anom_sigma_tau(
                    i_obs_copy3, use_binning=True, weighted=False
                )
            )
            self.weighted_cchalf_anom_sigma_tau = binned_to_merging_statistic(
                self.calculate_cchalf_anom_sigma_tau(
                    i_obs_copy3, use_binning=True, weighted=True
                )
            )

    def as_dict(self):
        d = super().as_dict()
        if not self.r_split:
            return d
        d["overall"]["r_split"] = self.r_split.value
        d["r_split"] = self.r_split.value_binned
        return d

    @classmethod
    def calc_rsplit(
        cls, this, other, assume_index_matching=False, use_binning=False, weighted=False
    ):
        # based on White, T. A. et al. J. Appl. Cryst. 45, 335-341 (2012).
        # adapted from cctbx_project/xfel/cxi_cc.py
        # Note that compared to the original published definition, we have used random
        # half-set assignment of observations (like in cc1/2), rather than random half-set
        # assignment of whole images.
        if not use_binning:
            assert other.indices().size() == this.indices().size()
            if this.data().size() == 0:
                return 0.0

            if assume_index_matching:
                (o, c) = (this, other)
            else:
                (o, c) = this.common_sets(other=other, assert_no_singles=True)
            if weighted:
                assert len(o.sigmas())
                assert len(c.sigmas())
                joint_var = (o.sigmas() ** 2) + (c.sigmas() ** 2)
                assert joint_var > 0
                den = flex.sum((o.data() + c.data()) / joint_var)
                if den == 0:
                    return -1
                return (
                    math.sqrt(2.0)
                    * flex.sum(flex.abs(o.data() - c.data()) / joint_var)
                    / den
                )
            else:
                den = 0.5 * flex.sum(o.data() + c.data())
                if den == 0:  # avoid zero division error
                    return -1
                return (
                    (1.0 / math.sqrt(2)) * flex.sum(flex.abs(o.data() - c.data())) / den
                )

        assert this.binner is not None
        results = []
        for i_bin in this.binner().range_used():
            sel = this.binner().selection(i_bin)
            r = cls.calc_rsplit(
                this.select(sel),
                other.select(sel),
                assume_index_matching=assume_index_matching,
                use_binning=False,
                weighted=weighted,
            )
            results.append(r)
        return results

    @classmethod
    def calculate_cchalf_anom_sigma_tau(
        cls, i_obs, use_binning=False, weighted=False
    ) -> list[tuple]:
        if not use_binning:
            sg_type = i_obs.space_group().type()
            # asu = i_obs.customized_copy(anomalous_flag=True).map_to_asu()
            # FIXME should we only include data that has a pair?
            plus_sel, minus_sel = split_into_hemispheres(sg_type, i_obs.indices())
            data_plus = i_obs.select(plus_sel)
            data_plus = data_plus.sort("packed_indices")
            data_minus = i_obs.select(minus_sel)
            data_minus = data_minus.sort("packed_indices")
            if weighted:
                sigma_sq_e_plus, n1 = mean_sample_variance(
                    data_plus.indices(), data_plus.data(), data_plus.sigmas()
                )
                sigma_sq_e_minus, n2 = mean_sample_variance(
                    data_minus.indices(), data_minus.data(), data_minus.sigmas()
                )
            else:
                sigma_sq_e_plus, n1 = mean_sample_variance_unweighted(
                    data_plus.indices(), data_plus.data()
                )
                sigma_sq_e_minus, n2 = mean_sample_variance_unweighted(
                    data_minus.indices(), data_minus.data()
                )
            sigma_sq_e = sigma_sq_e_minus + sigma_sq_e_plus
            tmp = i_obs.customized_copy(anomalous_flag=True)
            dano = tmp.merge_equivalents().array().anomalous_differences()
            if weighted:
                sigma_sq_y = average_intensity_variance(
                    dano.indices(), dano.data(), dano.sigmas()
                )
            else:
                sigma_sq_y = average_intensity_variance_unweighted(
                    dano.indices(), dano.data()
                )
            if not sigma_sq_e:
                return [(0.0, 0)]
            if not sigma_sq_y:
                return [(0.0, 0)]
            cc_half = (sigma_sq_y - (0.5 * sigma_sq_e)) / (
                sigma_sq_y + (0.5 * sigma_sq_e)
            )
            return [(cc_half, n1 + n2)]
        results = []
        for i_bin in i_obs.binner().range_all():
            sel = i_obs.binner().selection(i_bin)
            results.append(
                cls.calculate_cchalf_anom_sigma_tau(
                    i_obs.select(sel), use_binning=False, weighted=weighted
                )[0]
            )
        return results

    @classmethod
    def calculate_weighted_cchalf_anom_sigma_tau(cls, i_obs, use_binning=False) -> list:
        if not use_binning:
            # calculated sigmas
            sg_type = i_obs.space_group().type()
            # asu = i_obs.customized_copy(anomalous_flag=True).map_to_asu()
            # FIXME should we only include data that has a pair?
            plus_sel, minus_sel = split_into_hemispheres(sg_type, i_obs.indices())
            data_plus = i_obs.select(plus_sel)
            data_plus = data_plus.sort("packed_indices")
            sigma_sq_e_plus, _ = mean_sample_variance(
                data_plus.indices(), data_plus.data(), data_plus.sigmas()
            )
            data_minus = i_obs.select(minus_sel)
            data_minus = data_minus.sort("packed_indices")
            sigma_sq_e_minus, _ = mean_sample_variance(
                data_minus.indices(), data_minus.data(), data_minus.sigmas()
            )

            sigma_sq_e = sigma_sq_e_minus + sigma_sq_e_plus
            tmp = i_obs.customized_copy(anomalous_flag=True)
            dano = tmp.merge_equivalents().array().anomalous_differences()
            sigma_sq_y = average_intensity_variance(
                dano.indices(), dano.data(), dano.sigmas()
            )
            if not sigma_sq_e:
                return [0.0]
            if not sigma_sq_y:
                return [0.0]
            cc_half = (sigma_sq_y - (0.5 * sigma_sq_e)) / (
                sigma_sq_y + (0.5 * sigma_sq_e)
            )
            return [cc_half]
        results = []
        for i_bin in i_obs.binner().range_all():
            sel = i_obs.binner().selection(i_bin)
            results.append(
                cls.calculate_weighted_cchalf_anom_sigma_tau(
                    i_obs.select(sel),
                    use_binning=False,
                )[0]
            )
        return results

    @classmethod
    def calculate_cchalf_sigma_tau(cls, i_obs, use_binning=False) -> list[tuple]:
        """To validate the calculations
        # CCTBX calculation:
        intensities_copy = self.customized_copy(
        sigmas=flex.double(self.size(), 1))
        merging_internal = intensities_copy.merge_equivalents(
            use_internal_variance=True)
        merged = merging_internal.array().select(
            merging_internal.redundancies().data() > 1
        )
        if merged.size() <= 1:
            cc_one_half = 0
        else:
            internal_variances = flex.pow2(merged.sigmas())
            mav = flex.mean_and_variance(merged.data())
            var_y = mav.unweighted_sample_variance()
            var_e = 2 * flex.mean(internal_variances)
            cc_one_half = (var_y - 0.5 * var_e)/(var_y + 0.5 * var_e)"""
        if not use_binning:
            # calculated sigmas
            i_obs = i_obs.sort("packed_indices")
            sigma_sq_e, n = mean_sample_variance_unweighted(
                i_obs.indices(), i_obs.data()
            )
            sigma_sq_y = average_intensity_variance_unweighted(
                i_obs.indices(), i_obs.data()
            )
            if not sigma_sq_e:
                return [(0.0, 0)]
            if not sigma_sq_y:
                return [(0.0, 0)]
            cc_half = (sigma_sq_y - (0.5 * sigma_sq_e)) / (
                sigma_sq_y + (0.5 * sigma_sq_e)
            )
            return [(cc_half, n)]
        results = []
        for i, i_bin in enumerate(i_obs.binner().range_all()):
            sel = i_obs.binner().selection(i_bin)
            results.append(
                cls.calculate_cchalf_sigma_tau(
                    i_obs.select(sel),
                    use_binning=False,
                )[0]
            )
        return results

    @classmethod
    def calculate_weighted_cchalf_sigma_tau(
        cls, i_obs, use_binning=False
    ) -> list[tuple]:
        if not use_binning:
            # calculated sigmas
            i_obs = i_obs.sort("packed_indices")
            sigma_sq_e, n = mean_sample_variance(
                i_obs.indices(), i_obs.data(), i_obs.sigmas()
            )
            sigma_sq_y = average_intensity_variance(
                i_obs.indices(), i_obs.data(), i_obs.sigmas()
            )
            if not sigma_sq_e:
                return [(0.0, 0)]
            if not sigma_sq_y:
                return [(0.0, 0)]
            cc_half = (sigma_sq_y - (0.5 * sigma_sq_e)) / (
                sigma_sq_y + (0.5 * sigma_sq_e)
            )
            return [(cc_half, n)]
        results = []
        for i_bin in i_obs.binner().range_all():
            sel = i_obs.binner().selection(i_bin)
            results.append(
                cls.calculate_weighted_cchalf_sigma_tau(
                    i_obs.select(sel),
                    use_binning=False,
                )[0]
            )
        return results

    @classmethod
    def weighted_cchalf(
        cls,
        this,
        other,
        assume_index_matching=False,
        use_binning=False,
        variance_floor_fraction=0,
    ) -> list[Tuple]:
        if not use_binning:
            assert other.data().size() == this.data().size()
            if this.data().size() == 0:
                return [(None, 0)]

            if assume_index_matching:
                (o, c) = (this, other)
            else:
                (o, c) = this.common_sets(other=other, assert_no_singles=True)

            # The case where the denominator is less or equal to zero is
            # pathological and should never arise in practice.
            assert len(o.sigmas())
            assert len(c.sigmas())
            n = len(o.data())
            if n == 1:
                return [(None, 1)]
            v_o = flex.pow2(o.sigmas())
            v_c = flex.pow2(c.sigmas())
            # Add a light regularization term to avoid overdependence on a few
            # observations with a very small variance.
            tausq = variance_floor_fraction * np.median(np.array(v_o + v_c))
            joint_w = 1.0 / (v_o + v_c + tausq)
            sumjw = flex.sum(joint_w)
            norm_jw = joint_w / sumjw
            xbar = flex.sum(o.data() * norm_jw)
            ybar = flex.sum(c.data() * norm_jw)
            dx = o.data() - xbar
            dy = c.data() - ybar

            sxy = flex.sum(dx * dy * norm_jw)
            sx = flex.sum(flex.pow2(dx) * norm_jw)
            sy = flex.sum(flex.pow2(dy) * norm_jw)
            if sx == 0.0 or sy == 0.0:
                return [(None, 1)]
            # effective sample size of weighted sample
            # Kish, Leslie. 1965. Survey Sampling New York: Wiley. (R documentation)
            # neff = sum(w)^2 / sum(w^2). But sum(w) == 1 as normalised already
            neff = 1 / flex.sum(flex.pow2(norm_jw))
            return [(sxy / ((sx * sy) ** 0.5), neff)]

        assert this.binner is not None
        results = []
        for i_bin in this.binner().range_all():
            sel = this.binner().selection(i_bin)
            results.append(
                cls.weighted_cchalf(
                    this.select(sel),
                    other.select(sel),
                    assume_index_matching=assume_index_matching,
                    use_binning=False,
                    variance_floor_fraction=variance_floor_fraction,
                )[0]
            )
        return results


def weighted_anom_correlation(
    iobs, use_binning=False, n_bins=20, variance_floor_fraction=0.01
):
    tmp_array = iobs.customized_copy(anomalous_flag=True).map_to_asu()
    tmp_array = tmp_array.sort("packed_indices")
    if not use_binning:
        seed = 0
        split = split_unmerged(
            unmerged_indices=tmp_array.indices(),
            unmerged_data=tmp_array.data(),
            unmerged_sigmas=tmp_array.sigmas(),
            seed=seed,
        )
        indices = split.indices()
        m1 = miller.array(
            miller_set=miller.set(tmp_array.crystal_symmetry(), indices),
            data=split.data1(),
            sigmas=split.sigma1(),
        ).customized_copy(anomalous_flag=True)
        m2 = miller.array(
            miller_set=miller.set(tmp_array.crystal_symmetry(), indices),
            data=split.data2(),
            sigmas=split.sigma2(),
        ).customized_copy(anomalous_flag=True)
        # m1 = m1.merge_equivalents().array()
        # m2 = m2.merge_equivalents().array()
        dano1 = m1.anomalous_differences()
        dano2 = m2.anomalous_differences()
        assert dano1.indices().all_eq(dano2.indices())
        cc, neff = ExtendedDatasetStatistics.weighted_cchalf(
            dano1,
            dano2,
            assume_index_matching=True,
            variance_floor_fraction=variance_floor_fraction,
        )[0]
        return cc, neff
    tmp_array.setup_binner(n_bins=n_bins)
    ccs = []
    neffs = []
    for i_bin in tmp_array.binner().range_used():
        sel = tmp_array.binner().selection(i_bin)
        bin_array = tmp_array.select(sel)
        if bin_array.size() == 0:
            ccs.append(None)
            neffs.append(None)
        else:
            cc, neff = weighted_anom_correlation(
                bin_array, variance_floor_fraction=variance_floor_fraction
            )
            ccs.append(cc)
            neffs.append(neff)
    return ccs, neffs


def merging_stats_from_scaled_array(
    scaled_miller_array,
    n_bins=20,
    use_internal_variance=False,
    anomalous=True,
    additional_stats=False,
    cc_one_half_significance_level=0.01,
    sigma_tau_stats=False,
    variance_floor_fraction=0.01,
):
    """Calculate the normal and anomalous merging statistics."""

    if scaled_miller_array.is_unique_set_under_symmetry():
        raise DialsMergingStatisticsError(
            "Dataset contains no equivalent reflections, merging statistics "
            "cannot be calculated."
        )
    try:
        result = ExtendedDatasetStatistics(
            i_obs=scaled_miller_array,
            n_bins=n_bins,
            anomalous=False,
            sigma_filtering=None,
            eliminate_sys_absent=False,
            use_internal_variance=use_internal_variance,
            cc_one_half_significance_level=cc_one_half_significance_level,
            additional_stats=additional_stats,
            sigma_tau_stats=sigma_tau_stats,
            variance_floor_fraction=variance_floor_fraction,
        )
    except (RuntimeError, Sorry) as e:
        raise DialsMergingStatisticsError(
            f"Error encountered during merging statistics calculation:\n{e}"
        )

    anom_result = None

    if anomalous:
        intensities_anom = scaled_miller_array.as_anomalous_array()
        intensities_anom = intensities_anom.map_to_asu().customized_copy(
            info=scaled_miller_array.info()
        )
        if intensities_anom.is_unique_set_under_symmetry():
            logger.warning(
                "Anomalous dataset contains no equivalent reflections, anomalous "
                "merging statistics cannot be calculated."
            )
        else:
            try:
                anom_result = ExtendedDatasetStatistics(
                    i_obs=intensities_anom,
                    n_bins=n_bins,
                    anomalous=True,
                    sigma_filtering=None,
                    cc_one_half_significance_level=cc_one_half_significance_level,
                    eliminate_sys_absent=False,
                    use_internal_variance=use_internal_variance,
                    additional_stats=additional_stats,
                    sigma_tau_stats=sigma_tau_stats,
                    variance_floor_fraction=variance_floor_fraction,
                )
            except (RuntimeError, Sorry) as e:
                logger.warning(
                    "Error encountered during anomalous merging statistics "
                    "calculation:\n%s",
                    e,
                    exc_info=True,
                )
    return result, anom_result


def create_datastructures_for_reference_file(
    experiments,
    reference_file,
    anomalous=True,
    d_min=1.0,
    k_sol=0.35,
    b_sol=46,
    mtz_labels=None,
    exclude_free_set="auto",
    free_set_file=None,
    free_set_value=0,
    sigma_a_weighting=True,
    min_fractional_error=0.05,
):
    # If the file is a model file, then d_min is used to determine the highest
    # resolution calculated intensities.
    wavelength = np.mean([expt.beam.get_wavelength() for expt in experiments])
    intensities = intensities_from_reference_file(
        reference_file,
        d_min,
        wavelength,
        k_sol,
        b_sol,
        mtz_labels=mtz_labels,
    )
    is_model_reference = intensities.sigmas() is None
    if not anomalous:
        intensities = intensities.as_non_anomalous_array().merge_equivalents().array()

    should_exclude_free = (exclude_free_set is True or exclude_free_set == "True") or (
        exclude_free_set in (Auto, "auto")
        and (free_set_file is not None or is_model_reference)
    )
    if should_exclude_free:
        free_source = free_set_file if free_set_file is not None else reference_file
        free_indices = extract_free_set_indices(
            free_source, free_set_value=free_set_value
        )
        if free_indices is not None and free_indices.size() > 0:
            sg = experiments[0].crystal.get_space_group()
            cs = crystal.symmetry(
                unit_cell=intensities.unit_cell(),
                space_group=sg,
                assert_is_compatible_unit_cell=False,
            )
            ref_asu = intensities.customized_copy(crystal_symmetry=cs).map_to_asu()
            free_ms = miller.set(
                crystal_symmetry=cs,
                indices=free_indices,
                anomalous_flag=anomalous,
            ).map_to_asu()
            n_before = ref_asu.size()
            filtered_asu = ref_asu.delete_indices(other=free_ms)
            n_removed = n_before - filtered_asu.size()
            if n_removed > 0 and filtered_asu.size() > 0:
                intensities = filtered_asu
                logger.info(
                    f"Excluded {n_removed} FreeR test-set reflections from target reference "
                    f"({intensities.size()} working reflections retained)"
                )

    table = flex.reflection_table()
    table["intensity"] = intensities.data()
    table["miller_index"] = intensities.indices()
    table["id"] = flex.int(table.size(), len(experiments))
    table["d"] = intensities.d_spacings().data()

    if intensities.sigmas():  # only the case for a data file
        table["variance"] = intensities.sigmas() ** 2
        logger.info(f"Extracted {table.size()} intensities from reference file")
        table = table.select(table["variance"] > 0.0)
        if table.size() == 0:
            raise ValueError(
                "No reflections with positive sigma remain after filtering"
            )
    elif sigma_a_weighting:
        # Calculated model intensities lack experimental sigmas; initialize realistic
        # fractional variances rather than unit variance (1.0) prior to empirical
        # resolution-shell sigma_A calibration during scaling.
        min_frac = max(float(min_fractional_error), 1e-3)
        pos_i = table["intensity"].deep_copy()
        pos_i.set_selected(pos_i < 1e-3, 1e-3)
        table["variance"] = flex.pow2(min_frac * pos_i)

    table.set_flags(flex.bool(table.size(), False), table.flags.bad_for_scaling)
    table.set_flags(flex.bool(table.size(), True), table.flags.integrated)

    expt = Experiment()
    expt.crystal = deepcopy(experiments[0].crystal)
    params = Mock()
    params.KB.decay_correction.return_value = False
    params.KB.analytical_correction = False
    expt.scaling_model = KBScalingModel.from_data(params, [], [])
    expt.scaling_model.set_scaling_model_as_scaled()  # Set as scaled to fix scale.
    if is_model_reference:
        expt.scaling_model.configdict["is_model_reference"] = True
    expt.identifier = ersatz_uuid4()

    table.experiment_identifiers()[len(experiments)] = expt.identifier

    return expt, table


def create_datastructures_for_target_mtz(experiments, mtz_file, anomalous=True):
    """
    Read a merged mtz file and extract miller indices, intensities and variances.
    Deprecated, retained for backwards compatibility.
    """
    return create_datastructures_for_reference_file(experiments, mtz_file, anomalous)


def create_datastructures_for_structural_model(
    experiments, model_file, anomalous=True, d_min=2.0, k_sol=0.35, b_sol=46
):
    """Read a cif/pdb file, calculate intensities. Return an experiment and
    reflection table to be used for the structural model in scaling."""
    return create_datastructures_for_reference_file(
        experiments, model_file, anomalous, d_min, k_sol, b_sol
    )
