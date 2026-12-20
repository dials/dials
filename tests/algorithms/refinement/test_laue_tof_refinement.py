from __future__ import annotations

import copy
from os.path import join

from dxtbx.format.FormatISISSXD import FormatISISSXD
from dxtbx.model import CrystalFactory
from dxtbx.model.experiment_list import Experiment, ExperimentList

from dials.algorithms.refinement.prediction.managed_predictors import (
    LaueExperimentsPredictor,
    TOFExperimentsPredictor,
)
from dials.algorithms.refinement.refiner import RefinerFactory
from dials.algorithms.spot_prediction import LaueReflectionPredictor
from dials.array_family import flex
from dials.command_line.refine import working_phil


def _make_laue_or_tof_inputs(dials_data, tof=False):
    fmt = FormatISISSXD(join(dials_data("isis_sxd_example_data"), "sxd_nacl_run.nxs"))
    beam = fmt.get_beam()
    detector = fmt.get_detector()
    goniometer = fmt.get_goniometer()
    scan = fmt.get_scan() if tof else None
    crystal = CrystalFactory.from_dict(
        {
            "__id__": "crystal",
            "real_space_a": (
                0.5681647125795644,
                -2.9735716012061135,
                -2.707784412005687,
            ),
            "real_space_b": (
                -2.4994848902125884,
                -2.3900344014694066,
                2.091613643314567,
            ),
            "real_space_c": (
                -1.2771711635863638,
                3.676428861690809,
                -1.226011051463438,
            ),
            "space_group_hall_symbol": " P 1",
        }
    )
    experiments = ExperimentList(
        [
            Experiment(
                beam=beam,
                detector=detector,
                goniometer=goniometer,
                scan=scan,
                crystal=crystal,
                imageset=None,
            )
        ]
    )
    predictor = LaueReflectionPredictor(experiments[0], 1.0)
    obs_refs = predictor.all_reflections_for_asu(0.0)
    obs_refs["id"] = flex.int(len(obs_refs), 0)
    obs_refs["wavelength"] = obs_refs["wavelength_cal"]
    if tof:
        TOFExperimentsPredictor(experiments)(obs_refs)
        tof_range = experiments[0].scan.get_property("time_of_flight")
        tof_cal = obs_refs["xyzcal.mm"].parts()[2]
        obs_refs = obs_refs.select(
            (tof_cal > min(tof_range)) & (tof_cal < max(tof_range))
        )
    obs_refs["xyzobs.mm.value"] = obs_refs["xyzcal.mm"]
    obs_refs["xyzobs.px.value"] = obs_refs["xyzcal.px"]
    px_size = detector[0].get_pixel_size()
    var_x = flex.double(len(obs_refs), (px_size[0] / 2.0) ** 2)
    var_y = flex.double(len(obs_refs), (px_size[1] / 2.0) ** 2)
    var_z = flex.double(len(obs_refs), 100.0 if tof else 0.0)
    obs_refs["xyzobs.mm.variance"] = flex.vec3_double(var_x, var_y, var_z)
    obs_refs.set_flags(flex.bool(len(obs_refs), True), obs_refs.flags.indexed)
    return experiments, obs_refs


def test_polychromatic_without_s0_unindexed_spots_and_empty_subset_prediction(
    dials_data,
):
    experiments, obs_refs = _make_laue_or_tof_inputs(dials_data, tof=False)

    # Remove optional "s0" column and zero out "s1", and append an unindexed (id == -1) spot
    assert "s0" not in obs_refs
    del obs_refs["s0_cal"]
    obs_refs["s1"] = flex.vec3_double(len(obs_refs), (0.0, 0.0, 0.0))
    unindexed = obs_refs[0:1].copy()
    unindexed["id"] = flex.int([-1])
    unindexed["miller_index"] = flex.miller_index([(0, 0, 0)])
    unindexed["wavelength"] = flex.double([0.0])
    obs_refs.extend(unindexed)

    params = working_phil.extract()
    params.refinement.parameterisation.scan_varying = False
    params.refinement.reflections.outlier.algorithm = "null"
    params.refinement.refinery.max_iterations = 1

    refiner = RefinerFactory.from_parameters_data_experiments(
        params, obs_refs, copy.deepcopy(experiments)
    )
    refiner.run()
    predicted = refiner.predict_for_indexed()
    assert len(predicted) == len(obs_refs)

    # Multi-experiment Laue & ToF predictors handle 0 reflections for one experiment
    two_laue = ExperimentList(
        [copy.deepcopy(experiments[0]), copy.deepcopy(experiments[0])]
    )
    only_exp0 = obs_refs.select(obs_refs["id"] == 0)[0:10]
    LaueExperimentsPredictor(two_laue)(only_exp0)

    tof_expts, tof_refs = _make_laue_or_tof_inputs(dials_data, tof=True)
    two_tof = ExperimentList([copy.deepcopy(tof_expts[0]), copy.deepcopy(tof_expts[0])])
    TOFExperimentsPredictor(two_tof)(tof_refs[0:10])


def test_laue_beam_derivatives_achieved_cutoff_and_rmsd_tables(dials_data, caplog):
    import logging

    from dials.algorithms.refinement.engine import TARGET_ACHIEVED
    from dials.algorithms.refinement.parameterisation.beam_parameters import (
        LaueBeamParameterisation,
    )

    experiments, obs_refs = _make_laue_or_tof_inputs(dials_data, tof=False)

    # 1. LaueBeamParameterisation has 2 parameters (Mu1, Mu2) and 2 derivatives
    bp = LaueBeamParameterisation(
        copy.deepcopy(experiments[0].beam), experiments[0].goniometer
    )
    assert len(bp.get_param_names(only_free=False)) == 2
    assert len(bp.get_ds_dp(only_free=False)) == 2

    # 2. Default fraction_of_bin_size cutoff can achieve target on exact synthetic data,
    # and out-of-sample + per-experiment RMSD tables include RMSD_wavelength (A)
    params = working_phil.extract()
    params.refinement.parameterisation.scan_varying = False
    params.refinement.reflections.outlier.algorithm = "null"
    params.refinement.reflections.minimum_sample_size = 10
    params.refinement.reflections.maximum_sample_size = 12
    params.refinement.target.bin_size_fraction = 0.01
    params.refinement.refinery.journal.track_out_of_sample_rmsd = True

    refiner = RefinerFactory.from_parameters_data_experiments(
        params, obs_refs.copy(), copy.deepcopy(experiments)
    )
    with caplog.at_level(logging.INFO, logger="dials.algorithms.refinement.refiner"):
        history = refiner.run()

    assert history.reason_for_termination == TARGET_ACHIEVED
    header, rows = refiner.calc_exp_rmsd_table()
    assert "RMSD_wavelength\n(A)" in header
    assert len(rows[0]) == len(header)
    assert "RMSDs for out-of-sample (free) reflections:" in caplog.text
    assert "RMSD_wavelength" in caplog.text

    # 3. Explicit absolute_cutoffs still enforces the 3rd (wavelength) cutoff
    abs_params = working_phil.extract()
    abs_params.refinement.parameterisation.scan_varying = False
    abs_params.refinement.reflections.outlier.algorithm = "null"
    abs_params.refinement.target.rmsd_cutoff = "absolute"
    abs_params.refinement.target.absolute_cutoffs = [1.0, 1.0, 1e-6]
    perturbed_refs = obs_refs.copy()
    perturbed_refs["wavelength"] = perturbed_refs["wavelength"] + 0.05
    abs_refiner = RefinerFactory.from_parameters_data_experiments(
        abs_params, perturbed_refs, copy.deepcopy(experiments)
    )
    abs_refiner._target.predict()
    assert abs_refiner._target.achieved() is False


def test_mixed_tof_laue_rejection_and_shared_tof_crystal_preserved(dials_data):
    import pytest

    from dxtbx.model import Beam

    from dials.algorithms.refinement import DialsRefineConfigError
    from dials.algorithms.refinement.reflection_manager import (
        ReflectionManagerFactory,
    )
    from dials.algorithms.refinement.reflection_manager import (
        phil_scope as refman_phil_scope,
    )
    from dials.command_line.refine import run_dials_refine

    laue_expts, laue_refs = _make_laue_or_tof_inputs(dials_data, tof=False)
    tof_expts, tof_refs = _make_laue_or_tof_inputs(dials_data, tof=True)

    # 1. Both [ToF, non-ToF] and [non-ToF, ToF] orderings are rejected consistently
    for mixed in (
        ExperimentList([copy.deepcopy(tof_expts[0]), copy.deepcopy(laue_expts[0])]),
        ExperimentList([copy.deepcopy(laue_expts[0]), copy.deepcopy(tof_expts[0])]),
    ):
        with pytest.raises(DialsRefineConfigError, match="ToF and non-ToF"):
            ReflectionManagerFactory.from_parameters_reflections_experiments(
                refman_phil_scope.extract(), tof_refs.copy(), mixed
            )
        with pytest.raises(DialsRefineConfigError, match="ToF and non-ToF"):
            RefinerFactory.from_parameters_data_experiments(
                working_phil.extract(), tof_refs.copy(), mixed
            )

    # 2. Mixed polychromatic and monochromatic experiments are rejected in any order
    mono_expt = copy.deepcopy(laue_expts[0])
    mono_expt.beam = Beam((0, 0, 1), 1.0)
    for mixed_beam in (
        ExperimentList([copy.deepcopy(laue_expts[0]), mono_expt]),
        ExperimentList([mono_expt, copy.deepcopy(laue_expts[0])]),
    ):
        with pytest.raises(
            DialsRefineConfigError, match="polychromatic and monochromatic"
        ):
            RefinerFactory.from_parameters_data_experiments(
                working_phil.extract(), laue_refs.copy(), mixed_beam
            )

    # 3. Multi-run ToF dataset sharing a single Crystal keeps its shared Crystal under default scan_varying=Auto
    run0 = copy.deepcopy(tof_expts[0])
    run1 = Experiment(
        beam=copy.deepcopy(run0.beam),
        detector=copy.deepcopy(run0.detector),
        goniometer=copy.deepcopy(run0.goniometer),
        scan=copy.deepcopy(run0.scan),
        crystal=run0.crystal,
        imageset=None,
    )
    assert run0.crystal is run1.crystal
    assert run0.scan is not run1.scan

    refs0 = tof_refs.copy()
    refs1 = tof_refs.copy()
    refs1["id"] = flex.int(len(refs1), 1)
    combined_refs = flex.reflection_table()
    combined_refs.extend(refs0)
    combined_refs.extend(refs1)

    params = working_phil.extract()
    params.refinement.reflections.outlier.algorithm = "null"
    params.refinement.parameterisation.sparse = False
    params.refinement.refinery.engine = "LevMar"
    params.refinement.refinery.max_iterations = 1

    refined_expts, _, _, _ = run_dials_refine(
        ExperimentList([run0, run1]), combined_refs, params
    )
    assert len(refined_expts.crystals()) == 1
    assert refined_expts[0].crystal is refined_expts[1].crystal
