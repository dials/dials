from __future__ import annotations

import copy
import logging
from os.path import join

import pytest

from dxtbx.format.FormatISISSXD import FormatISISSXD
from dxtbx.model import Beam, CrystalFactory
from dxtbx.model.experiment_list import Experiment, ExperimentList

from dials.algorithms.refinement import DialsRefineConfigError
from dials.algorithms.refinement.engine import TARGET_ACHIEVED
from dials.algorithms.refinement.parameterisation.beam_parameters import (
    LaueBeamParameterisation,
)
from dials.algorithms.refinement.prediction.managed_predictors import (
    LaueExperimentsPredictor,
    TOFExperimentsPredictor,
)
from dials.algorithms.refinement.refinement_helpers import (
    compute_radial_and_transverse_residuals,
    set_obs_s1,
)
from dials.algorithms.refinement.refiner import RefinerFactory
from dials.algorithms.refinement.reflection_manager import (
    ReflectionManagerFactory,
)
from dials.algorithms.refinement.reflection_manager import (
    phil_scope as refman_phil_scope,
)
from dials.algorithms.spot_prediction import LaueReflectionPredictor
from dials.array_family import flex
from dials.command_line.refine import run_dials_refine, working_phil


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


@pytest.fixture(scope="module")
def laue_inputs(dials_data):
    return _make_laue_or_tof_inputs(dials_data, tof=False)


@pytest.fixture(scope="module")
def tof_inputs(dials_data):
    return _make_laue_or_tof_inputs(dials_data, tof=True)


def test_polychromatic_without_s0_and_with_unindexed_spots(laue_inputs):
    base_expts, base_refs = laue_inputs
    experiments = copy.deepcopy(base_expts)
    obs_refs = base_refs.copy()

    # Remove optional "s0" and "s0_cal" columns, zero out "s1", clear predicted
    # flags, and append an unindexed (id == -1) spot
    assert "s0" not in obs_refs
    del obs_refs["s0_cal"]
    obs_refs["s1"] = flex.vec3_double(len(obs_refs), (0.0, 0.0, 0.0))
    obs_refs.unset_flags(flex.bool(len(obs_refs), True), obs_refs.flags.predicted)
    n_indexed = len(obs_refs)
    unindexed = obs_refs[0:1].copy()
    unindexed["id"] = flex.int([-1])
    unindexed["miller_index"] = flex.miller_index([(0, 0, 0)])
    unindexed["wavelength"] = flex.double([0.0])
    unindexed.unset_flags(flex.bool([True]), unindexed.flags.indexed)
    obs_refs.extend(unindexed)

    params = working_phil.extract()
    params.refinement.parameterisation.scan_varying = False
    params.refinement.reflections.outlier.algorithm = "null"
    params.refinement.refinery.max_iterations = 1

    refiner = RefinerFactory.from_parameters_data_experiments(
        params, obs_refs, experiments
    )
    refiner.run()
    predicted = refiner.predict_for_indexed()
    indexed_sel = predicted["id"] == 0
    assert indexed_sel.count(True) == n_indexed
    pred_flags = predicted.get_flags(predicted.flags.predicted)
    assert pred_flags.select(indexed_sel).all_eq(True)
    assert not pred_flags[-1]
    diff = (
        predicted["xyzcal.mm"].select(indexed_sel)
        - predicted["xyzobs.mm.value"].select(indexed_sel)
    ).norms()
    assert flex.max(diff) < 1e-5

    # Missing "wavelength" column raises a clear DialsRefineConfigError in set_obs_s1
    no_wl = obs_refs[0:5].copy()
    no_wl["s1"] = flex.vec3_double(len(no_wl), (0.0, 0.0, 0.0))
    del no_wl["wavelength"]
    with pytest.raises(DialsRefineConfigError, match="wavelength"):
        set_obs_s1(no_wl, experiments)

    # Radial/transverse coordinates reject PolychromaticBeam clearly
    with pytest.raises(DialsRefineConfigError, match="polychromatic"):
        compute_radial_and_transverse_residuals(experiments, base_refs[0:5].copy())


def test_laue_and_tof_predictors_handle_empty_first_experiment(laue_inputs, tof_inputs):
    laue_expts, laue_refs = laue_inputs
    two_laue = ExperimentList(
        [copy.deepcopy(laue_expts[0]), copy.deepcopy(laue_expts[0])]
    )
    # Put all reflections in experiment 1 (so experiment 0 has an empty subset)
    # and strip pre-existing prediction columns so empty-first-experiment setup is tested.
    only_exp1_laue = laue_refs[0:10].copy()
    only_exp1_laue["id"] = flex.int(len(only_exp1_laue), 1)
    del only_exp1_laue["wavelength_cal"]
    del only_exp1_laue["xyzcal.mm"]
    del only_exp1_laue["xyzcal.px"]
    only_exp1_laue.unset_flags(
        flex.bool(len(only_exp1_laue), True), only_exp1_laue.flags.predicted
    )
    LaueExperimentsPredictor(two_laue)(only_exp1_laue)
    assert only_exp1_laue.get_flags(only_exp1_laue.flags.predicted).all_eq(True)

    tof_expts, tof_refs = tof_inputs
    two_tof = ExperimentList([copy.deepcopy(tof_expts[0]), copy.deepcopy(tof_expts[0])])
    only_exp1_tof = tof_refs[0:10].copy()
    only_exp1_tof["id"] = flex.int(len(only_exp1_tof), 1)
    del only_exp1_tof["wavelength_cal"]
    del only_exp1_tof["xyzcal.mm"]
    del only_exp1_tof["xyzcal.px"]
    only_exp1_tof.unset_flags(
        flex.bool(len(only_exp1_tof), True), only_exp1_tof.flags.predicted
    )
    TOFExperimentsPredictor(two_tof)(only_exp1_tof)
    assert only_exp1_tof.get_flags(only_exp1_tof.flags.predicted).all_eq(True)


def test_laue_beam_parameterisation_returns_two_derivatives(laue_inputs):
    laue_expts, _ = laue_inputs
    bp = LaueBeamParameterisation(
        copy.deepcopy(laue_expts[0].beam), laue_expts[0].goniometer
    )
    assert len(bp.get_param_names(only_free=False)) == 2
    assert len(bp.get_ds_dp(only_free=False)) == 2


def test_laue_rmsd_cutoff_fraction_and_absolute(laue_inputs):
    experiments, obs_refs = laue_inputs

    # Default fraction_of_bin_size cutoff can achieve target on exact synthetic data
    params = working_phil.extract()
    params.refinement.parameterisation.scan_varying = False
    params.refinement.reflections.outlier.algorithm = "null"
    params.refinement.target.bin_size_fraction = 0.01

    refiner = RefinerFactory.from_parameters_data_experiments(
        params, obs_refs.copy(), copy.deepcopy(experiments)
    )
    history = refiner.run()
    assert history.reason_for_termination == TARGET_ACHIEVED

    # Explicit absolute_cutoffs still enforces the 3rd (wavelength) cutoff.
    # Evaluate Target.predict()/achieved() directly to verify the cutoff check before any step.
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


def test_laue_out_of_sample_and_exp_rmsd_tables_include_wavelength(laue_inputs, caplog):
    experiments, obs_refs = laue_inputs

    params = working_phil.extract()
    params.refinement.parameterisation.scan_varying = True
    params.refinement.reflections.outlier.algorithm = "null"
    params.refinement.reflections.minimum_sample_size = 10
    params.refinement.reflections.maximum_sample_size = 12
    params.refinement.target.bin_size_fraction = 0.01
    params.refinement.refinery.journal.track_out_of_sample_rmsd = True

    with caplog.at_level(logging.INFO, logger="dials.algorithms.refinement.refiner"):
        refiner = RefinerFactory.from_parameters_data_experiments(
            params, obs_refs.copy(), copy.deepcopy(experiments)
        )
        refiner.run()

    assert "Scan-varying refinement is not supported for Laue or ToF" in caplog.text

    exp_header, exp_rows = refiner.calc_exp_rmsd_table()
    assert "RMSD_wavelength\n(A)" in exp_header
    assert len(exp_header) == 5
    assert all(len(row) == len(exp_header) for row in exp_rows)

    oos_table = refiner.calc_out_of_sample_rmsd_table()
    assert oos_table is not None
    oos_header, oos_rows = oos_table
    assert "RMSD_wavelength\n(A)" in oos_header
    assert len(oos_header) == 5
    assert all(len(row) == len(oos_header) for row in oos_rows)


def test_mixed_tof_laue_and_monochromatic_rejection(laue_inputs, tof_inputs):
    laue_expts, laue_refs = laue_inputs
    tof_expts, tof_refs = tof_inputs

    # Both [ToF, non-ToF] and [non-ToF, ToF] orderings are rejected consistently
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

    # Mixed polychromatic and monochromatic experiments are rejected in any order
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


def test_shared_tof_crystal_preserved_under_scan_varying_auto(tof_inputs):
    tof_expts, tof_refs = tof_inputs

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
    # Multi-experiment ToF requires dense Jacobian (until #3410 disables Auto sparse for ToF)
    params.refinement.parameterisation.sparse = False
    params.refinement.refinery.engine = "LevMar"
    params.refinement.refinery.max_iterations = 1

    refined_expts, _, _, _ = run_dials_refine(
        ExperimentList([run0, run1]), combined_refs, params
    )
    assert len(refined_expts.crystals()) == 1
    assert refined_expts[0].crystal is refined_expts[1].crystal
