from __future__ import annotations

import logging
from copy import deepcopy

import pytest

from dxtbx.model import Detector, ExperimentList

from dials.algorithms.refinement import DialsRefineConfigError
from dials.algorithms.refinement.parameterisation.autoreduce import AutoReduce
from dials.algorithms.refinement.parameterisation.autoreduce import (
    phil_scope as ar_phil_scope,
)
from dials.algorithms.refinement.parameterisation.detector_parameters import (
    DetectorParameterisationMultiPanel,
    DetectorParameterisationSinglePanel,
)
from dials.algorithms.refinement.parameterisation.prediction_parameters_stills import (
    StillsPredictionParameterisation,
)
from dials.algorithms.refinement.parameterisation.scan_varying_crystal_parameters import (
    ScanVaryingCrystalOrientationParameterisation,
    ScanVaryingCrystalUnitCellParameterisation,
)
from dials.algorithms.refinement.parameterisation.scan_varying_prediction_parameters import (
    ScanVaryingPredictionParameterisation,
)
from dials.algorithms.refinement.prediction.managed_predictors import (
    ScansExperimentsPredictor,
    StillsExperimentsPredictor,
)
from dials.algorithms.refinement.reflection_manager import (
    BlockCalculator,
    ReflectionManagerFactory,
)
from dials.algorithms.refinement.reflection_manager import (
    phil_scope as refman_phil_scope,
)

from .test_multi_panel_detector_parameterisation import make_panel_in_array
from .test_scan_varying_prediction_parameters import _Test as _SVTest
from .test_stills_prediction_parameters import _Test


@pytest.fixture(scope="session")
def tc():
    test = _Test()

    # Predict the reflections in place and put in a reflection manager
    ref_predictor = StillsExperimentsPredictor(test.stills_experiments)
    ref_predictor(test.reflections)
    test.refman = ReflectionManagerFactory.from_parameters_reflections_experiments(
        refman_phil_scope.extract(),
        test.reflections,
        test.stills_experiments,
        do_stills=True,
    )
    test.refman.finalise()

    # Build a prediction parameterisation for the stills experiment
    test.pred_param = StillsPredictionParameterisation(
        test.stills_experiments,
        detector_parameterisations=[test.det_param],
        beam_parameterisations=[test.s0_param],
        xl_orientation_parameterisations=[test.xlo_param],
        xl_unit_cell_parameterisations=[test.xluc_param],
    )
    return test


def test_check_and_fail(tc):
    # There are 823 reflections
    assert len(tc.refman.get_matches()) == 823

    # The parameters affecting the smallest number of reflections are
    # g_param_0, g_param_3 and g_param_4, all of which have gradients for
    # 792 reflections. Setting 792 reflections as the minimum should pass.
    options = ar_phil_scope.extract()
    options.min_nref_per_parameter = 792
    ar = AutoReduce(options, pred_param=tc.pred_param, reflection_manager=tc.refman)

    ar.check_and_fail()

    # Setting 793 reflections as the minimum should fail
    options.min_nref_per_parameter = 793
    ar = AutoReduce(options, pred_param=tc.pred_param, reflection_manager=tc.refman)

    with pytest.raises(DialsRefineConfigError):
        ar.check_and_fail()


def test_check_and_fix(tc):
    n_det = tc.det_param.num_free()
    n_beam = tc.s0_param.num_free()
    n_xlo = tc.xlo_param.num_free()
    n_xluc = tc.xluc_param.num_free()

    # Similar to test_check_and_fail, setting 792 reflections as the minimum
    # should leave all parameters free
    options = ar_phil_scope.extract()
    options.min_nref_per_parameter = 792
    ar = AutoReduce(options, pred_param=tc.pred_param, reflection_manager=tc.refman)
    ar.check_and_fix()

    det_params = tc.pred_param.get_detector_parameterisations()
    beam_params = tc.pred_param.get_beam_parameterisations()
    xl_ori_params = tc.pred_param.get_crystal_orientation_parameterisations()
    xl_uc_params = tc.pred_param.get_crystal_unit_cell_parameterisations()
    assert det_params[0].num_free() == n_det == 6
    assert beam_params[0].num_free() == n_beam == 3
    assert xl_ori_params[0].num_free() == n_xlo == 3
    assert xl_uc_params[0].num_free() == n_xluc == 6

    # Setting 793 reflections as the minimum should fix crystal unit cell
    # parameters g_param_0, g_param_3 and g_param_4
    options = ar_phil_scope.extract()
    options.min_nref_per_parameter = 793
    ar = AutoReduce(options, pred_param=tc.pred_param, reflection_manager=tc.refman)
    ar.check_and_fix()

    det_params = tc.pred_param.get_detector_parameterisations()
    beam_params = tc.pred_param.get_beam_parameterisations()
    xl_ori_params = tc.pred_param.get_crystal_orientation_parameterisations()
    xl_uc_params = tc.pred_param.get_crystal_unit_cell_parameterisations()
    assert det_params[0].num_free() == n_det
    assert xl_uc_params[0].num_free() == 3
    assert xl_uc_params[0].get_param_names() == ["g_param_1", "g_param_2", "g_param_5"]
    assert beam_params[0].num_free() == n_beam
    assert xl_ori_params[0].num_free() == n_xlo


def test_check_and_remove():
    test = _Test()

    # Override the single panel model and parameterisation. This test function
    # exercises the code for non-hierarchical multi-panel detectors. The
    # hierarchical detector version is tested via test_cspad_refinement.py
    multi_panel_detector = Detector()
    for x in range(3):
        for y in range(3):
            new_panel = make_panel_in_array((x, y), test.detector[0])
            multi_panel_detector.add_panel(new_panel)
    test.detector = multi_panel_detector
    test.stills_experiments[0].detector = multi_panel_detector
    test.det_param = DetectorParameterisationMultiPanel(multi_panel_detector, test.beam)

    # update the generated reflections
    test.generate_reflections()

    # Predict the reflections in place and put in a reflection manager
    ref_predictor = StillsExperimentsPredictor(test.stills_experiments)
    ref_predictor(test.reflections)
    test.refman = ReflectionManagerFactory.from_parameters_reflections_experiments(
        refman_phil_scope.extract(),
        test.reflections,
        test.stills_experiments,
        do_stills=True,
    )
    test.refman.finalise()

    # Build a prediction parameterisation for the stills experiment
    test.pred_param = StillsPredictionParameterisation(
        test.stills_experiments,
        detector_parameterisations=[test.det_param],
        beam_parameterisations=[test.s0_param],
        xl_orientation_parameterisations=[test.xlo_param],
        xl_unit_cell_parameterisations=[test.xluc_param],
    )

    # A non-hierarchical detector does not have panel groups, thus panels are
    # not treated independently wrt which reflections affect their parameters.
    # As before, setting 792 reflections as the minimum should leave all
    # parameters free, and should not remove any reflections
    options = ar_phil_scope.extract()
    options.min_nref_per_parameter = 792
    ar = AutoReduce(options, pred_param=test.pred_param, reflection_manager=test.refman)
    ar.check_and_remove()

    det_params = test.pred_param.get_detector_parameterisations()
    beam_params = test.pred_param.get_beam_parameterisations()
    xl_ori_params = test.pred_param.get_crystal_orientation_parameterisations()
    xl_uc_params = test.pred_param.get_crystal_unit_cell_parameterisations()
    assert det_params[0].num_free() == 6
    assert beam_params[0].num_free() == 3
    assert xl_ori_params[0].num_free() == 3
    assert xl_uc_params[0].num_free() == 6
    assert len(test.refman.get_obs()) == 823

    # Setting 793 reflections as the minimum fixes 3 unit cell parameters,
    # and removes all those reflections. There are then too few reflections
    # for any parameterisation and all will be fixed, leaving no free
    # parameters for refinement. This fails within PredictionParameterisation,
    # during update so the final 31 reflections are not removed.
    options = ar_phil_scope.extract()
    options.min_nref_per_parameter = 793
    ar = AutoReduce(options, pred_param=test.pred_param, reflection_manager=test.refman)
    with pytest.raises(
        DialsRefineConfigError, match="There are no free parameters for refinement"
    ):
        ar.check_and_remove()

    det_params = test.pred_param.get_detector_parameterisations()
    beam_params = test.pred_param.get_beam_parameterisations()
    xl_ori_params = test.pred_param.get_crystal_orientation_parameterisations()
    xl_uc_params = test.pred_param.get_crystal_unit_cell_parameterisations()
    assert det_params[0].num_free() == 0
    assert beam_params[0].num_free() == 0
    assert xl_ori_params[0].num_free() == 0
    assert xl_uc_params[0].num_free() == 0
    assert len(test.refman.get_obs()) == 823 - 792


def test_ignore(tc):
    n_det = tc.det_param.num_free()
    n_beam = tc.s0_param.num_free()
    n_xlo = tc.xlo_param.num_free()
    n_xluc = tc.xluc_param.num_free()

    options = ar_phil_scope.extract()
    options.ignore = True
    ar = AutoReduce(options, pred_param=tc.pred_param, reflection_manager=tc.refman)

    ar()

    # All parameters should remain free, and all reflections still present
    det_params = tc.pred_param.get_detector_parameterisations()
    beam_params = tc.pred_param.get_beam_parameterisations()
    xl_ori_params = tc.pred_param.get_crystal_orientation_parameterisations()
    xl_uc_params = tc.pred_param.get_crystal_unit_cell_parameterisations()
    assert det_params[0].num_free() == n_det
    assert beam_params[0].num_free() == n_beam
    assert xl_ori_params[0].num_free() == n_xlo
    assert xl_uc_params[0].num_free() == n_xluc
    assert len(tc.refman.get_matches()) == 823


def _make_two_crystal_sv_case(xlo1_intervals: int = 1):
    sv = _SVTest()
    sv.create_models()
    refs0 = sv.generate_reflections()
    # Experiment 1 has only 1 reflection -> under-determined for min_nref_per_parameter=3
    exp1 = deepcopy(sv.experiments[0])
    expts = ExperimentList([sv.experiments[0], exp1])
    refs1 = deepcopy(refs0[:1])
    refs1["id"] = refs1["id"] + 1
    all_refs = deepcopy(refs0)
    all_refs.extend(refs1)
    ScansExperimentsPredictor(expts)(all_refs)

    rm_params = refman_phil_scope.extract()
    rm_params.outlier.algorithm = "null"
    refman = ReflectionManagerFactory.from_parameters_reflections_experiments(
        rm_params, all_refs, expts
    )
    refman.finalise()
    BlockCalculator(expts, refman.get_obs()).per_width(2.0, deg=True)

    ar = expts[0].scan.get_array_range()
    det_p = DetectorParameterisationSinglePanel(
        expts[0].detector, experiment_ids=[0, 1]
    )
    det_p.model_identifier = "Detector1"
    xlo1 = ScanVaryingCrystalOrientationParameterisation(
        expts[0].crystal, ar, xlo1_intervals, experiment_ids=[0]
    )
    xlo1.model_identifier = "Crystal1"
    xlo2 = ScanVaryingCrystalOrientationParameterisation(
        expts[1].crystal, ar, 1, experiment_ids=[1]
    )
    xlo2.model_identifier = "Crystal2"
    xluc1 = ScanVaryingCrystalUnitCellParameterisation(
        expts[0].crystal, ar, 1, experiment_ids=[0]
    )
    xluc1.model_identifier = "Crystal1"
    xluc2 = ScanVaryingCrystalUnitCellParameterisation(
        expts[1].crystal, ar, 1, experiment_ids=[1]
    )
    xluc2.model_identifier = "Crystal2"

    pred_param = ScanVaryingPredictionParameterisation(
        expts,
        detector_parameterisations=[det_p],
        xl_orientation_parameterisations=[xlo1, xlo2],
        xl_unit_cell_parameterisations=[xluc1, xluc2],
    )
    return refman, pred_param, det_p, xlo1, xlo2, xluc1, xluc2


def test_scan_varying_auto_reduce_fix(caplog):
    """AutoReduce.check_and_fix fixes scan-varying parameter sets without leaving
    0-free-parameter models broken during subsequent gradient calculation."""
    refman, pred_param, _, xlo1, xlo2, xluc1, xluc2 = _make_two_crystal_sv_case()
    n_obs_before = len(refman.get_obs())
    options = ar_phil_scope.extract()
    options.min_nref_per_parameter = 3
    ar = AutoReduce(options, pred_param=pred_param, reflection_manager=refman)
    with caplog.at_level(logging.WARNING):
        ar.check_and_fix()

    assert "entire parameter set(s)" in caplog.text
    assert "Crystal2Phi1" in caplog.text
    assert xlo1.num_free() > 0 and xluc1.num_free() > 0
    assert xlo2.num_free() == 0 and xluc2.num_free() == 0
    assert len(refman.get_obs()) == n_obs_before
    # Verify get_gradients does not raise TypeError on 0-free-parameter SV models
    pred_param.compose(refman.get_obs())
    grads = pred_param.get_gradients(refman.get_obs())
    assert len(grads) == len(pred_param)


def test_scan_varying_auto_reduce_remove(caplog):
    """AutoReduce.check_and_remove terminates cleanly, removes under-determined
    reflections, and refreshes param_names across iterations."""
    refman, pred_param, _, _, xlo2, _, xluc2 = _make_two_crystal_sv_case()
    n_obs_before = len(refman.get_obs())
    options = ar_phil_scope.extract()
    options.min_nref_per_parameter = 3
    ar = AutoReduce(options, pred_param=pred_param, reflection_manager=refman)
    with caplog.at_level(logging.WARNING):
        ar.check_and_remove()

    assert "entire parameter set(s)" in caplog.text
    assert xlo2.num_free() == 0 and xluc2.num_free() == 0
    assert len(refman.get_obs()) == n_obs_before - 1
    assert ar.param_names == pred_param.get_param_names()
    assert all("Crystal2" not in name for name in ar.param_names)


def test_scan_varying_auto_reduce_fixes_whole_set_when_one_sample_underdetermined(
    caplog,
):
    """When only an edge sample of a scan-varying parameter set falls below
    min_nref_per_parameter (while interior samples exceed it), the whole set is
    fixed (`any` semantics rather than `all`) while well-determined sets stay free."""
    refman, pred_param, det_p, xlo1, xlo2, xluc1, xluc2 = _make_two_crystal_sv_case(
        xlo1_intervals=5
    )
    probe_opts = ar_phil_scope.extract()
    probe = AutoReduce(probe_opts, pred_param=pred_param, reflection_manager=refman)
    counts = list(probe._nref_per_param())
    names = probe.param_names

    xlo1_phi1_counts = [
        c for n, c in zip(names, counts) if n.startswith("Crystal1Phi1_sample")
    ]
    xluc1_counts = [
        c for n, c in zip(names, counts) if n.startswith("Crystal1g_param_")
    ]
    min_phi1, max_phi1 = min(xlo1_phi1_counts), max(xlo1_phi1_counts)
    assert min_phi1 < max_phi1
    threshold = min_phi1 + 1
    assert threshold <= max_phi1
    assert threshold <= min(xluc1_counts)

    options = ar_phil_scope.extract()
    options.min_nref_per_parameter = threshold
    ar = AutoReduce(options, pred_param=pred_param, reflection_manager=refman)
    with caplog.at_level(logging.WARNING):
        ar.check_and_fix()

    # Some samples of xlo1 were >= threshold, yet the entire xlo1 orientation sets are fixed
    assert xlo1.num_free() == 0
    # xluc1 (1 interval, all samples >= threshold) and static det_p remain completely free
    assert xluc1.num_free() > 0
    assert det_p.num_free() == 6
    assert xlo2.num_free() == 0 and xluc2.num_free() == 0
    assert "Crystal1Phi1" in caplog.text
