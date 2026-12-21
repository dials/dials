from __future__ import annotations

from math import pi

import pytest

from dxtbx.model.experiment_list import Experiment, ExperimentList
from scitbx.array_family import flex

from dials.algorithms.refinement.parameterisation.scan_varying_beam_parameters import (
    ScanVaryingBeamParameterisation,
)
from dials.algorithms.refinement.parameterisation.scan_varying_crystal_parameters import (
    ScanVaryingCrystalOrientationParameterisation,
    ScanVaryingCrystalUnitCellParameterisation,
)
from dials.algorithms.refinement.parameterisation.scan_varying_detector_parameters import (
    ScanVaryingDetectorParameterisationSinglePanel,
)
from dials.algorithms.refinement.parameterisation.scan_varying_goniometer_parameters import (
    ScanVaryingGoniometerParameterisation,
)
from dials.algorithms.refinement.parameterisation.scan_varying_prediction_parameters import (
    ScanVaryingPredictionParameterisation,
)
from dials.algorithms.refinement.prediction.managed_predictors import (
    ScansExperimentsPredictor,
    ScansRayPredictor,
)


class _Test:
    def create_models(self, cmdline_overrides=None):
        from dxtbx.model import ScanFactory
        from libtbx.phil import parse

        from . import geometry_phil
        from .setup_geometry import Extract

        if cmdline_overrides is None:
            cmdline_overrides = []
        overrides = """geometry.parameters.crystal.a.length.range = 10 50
geometry.parameters.crystal.b.length.range = 10 50
geometry.parameters.crystal.c.length.range = 10 50"""

        master_phil = parse(geometry_phil)

        # Extract models
        models = Extract(master_phil, overrides, cmdline_args=cmdline_overrides)
        self.detector = models.detector
        self.goniometer = models.goniometer
        self.crystal = models.crystal
        self.beam = models.beam

        # Make a scan of 1-20 * 0.5 deg images
        sf = ScanFactory()
        self.scan = sf.make_scan((1, 20), 0.5, (0, 0.5), list(range(20)))

        # Generate an ExperimentList
        self.experiments = ExperimentList()
        self.experiments.append(
            Experiment(
                beam=self.beam,
                detector=self.detector,
                goniometer=self.goniometer,
                scan=self.scan,
                crystal=self.crystal,
                imageset=None,
            )
        )

        # Create a reflection predictor for the experiments
        self.ref_predictor = ScansExperimentsPredictor(self.experiments)

        # Create scan-varying parameterisations of these models, with 3 samples
        self.det_param = ScanVaryingDetectorParameterisationSinglePanel(
            self.detector, self.scan.get_array_range(), 3
        )
        self.s0_param = ScanVaryingBeamParameterisation(
            self.beam, self.scan.get_array_range(), 3, self.goniometer
        )
        self.xlo_param = ScanVaryingCrystalOrientationParameterisation(
            self.crystal, self.scan.get_array_range(), 3
        )
        self.xluc_param = ScanVaryingCrystalUnitCellParameterisation(
            self.crystal, self.scan.get_array_range(), 3
        )
        self.gon_param = ScanVaryingGoniometerParameterisation(
            self.goniometer, self.scan.get_array_range(), 3, self.beam
        )

    def generate_reflections(self):
        from cctbx.sgtbx import space_group, space_group_symbols

        from dials.algorithms.spot_prediction import IndexGenerator, ray_intersection

        sequence_range = self.scan.get_oscillation_range(deg=False)
        resolution = 2.0
        index_generator = IndexGenerator(
            self.crystal.get_unit_cell(),
            space_group(space_group_symbols(1).hall()).type(),
            resolution,
        )
        indices = index_generator.to_array()

        # Predict rays within the sequence range
        ray_predictor = ScansRayPredictor(self.experiments, sequence_range)
        obs_refs = ray_predictor(indices)

        # Take only those rays that intersect the detector
        intersects = ray_intersection(self.detector, obs_refs)
        obs_refs = obs_refs.select(intersects)

        # Re-predict using the Experiments predictor for all these reflections. The
        # result is the same, but we gain also the flags and xyzcal.px columns
        obs_refs["id"] = flex.int(len(obs_refs), 0)
        obs_refs = self.ref_predictor(obs_refs)

        # Set 'observed' centroids from the predicted ones
        obs_refs["xyzobs.mm.value"] = obs_refs["xyzcal.mm"]

        # Invent some variances for the centroid positions of the simulated data
        im_width = 0.1 * pi / 180.0
        px_size = self.detector[0].get_pixel_size()
        var_x = flex.double(len(obs_refs), (px_size[0] / 2.0) ** 2)
        var_y = flex.double(len(obs_refs), (px_size[1] / 2.0) ** 2)
        var_phi = flex.double(len(obs_refs), (im_width / 2.0) ** 2)
        obs_refs["xyzobs.mm.variance"] = flex.vec3_double(var_x, var_y, var_phi)

        # set the flex random seed to an 'uninteresting' number
        flex.set_random_seed(12407)

        # take 10 random reflections for speed
        reflections = obs_refs.select(flex.random_selection(len(obs_refs), 10))

        # use a BlockCalculator to calculate the blocks per image
        from dials.algorithms.refinement.reflection_manager import BlockCalculator

        block_calculator = BlockCalculator(self.experiments, reflections)
        reflections = block_calculator.per_image()

        return reflections


def test(cmdline_overrides=[]):
    tc = _Test()
    tc.create_models(cmdline_overrides)
    reflections = tc.generate_reflections()

    # use a ReflectionManager to exclude reflections too close to the spindle,
    # plus set the frame numbers
    from dials.algorithms.refinement.reflection_manager import ReflectionManager

    refman = ReflectionManager(reflections, tc.experiments, outlier_detector=None)
    refman.finalise()

    # create prediction parameterisation of the requested type
    pred_param = ScanVaryingPredictionParameterisation(
        tc.experiments,
        [tc.det_param],
        [tc.s0_param],
        [tc.xlo_param],
        [tc.xluc_param],
        [tc.gon_param],
    )

    # keep only those reflections that pass inclusion criteria and have predictions
    reflections = refman.get_matches()

    # get analytical gradients
    pred_param.compose(reflections)
    an_grads = pred_param.get_gradients(reflections)

    # get finite difference gradients
    p_vals = pred_param.get_param_vals()
    p_names = pred_param.get_param_names()
    deltas = [1.0e-7] * len(p_vals)

    for i, delta in enumerate(deltas):
        val = p_vals[i]

        p_vals[i] -= delta / 2.0
        pred_param.set_param_vals(p_vals)
        pred_param.compose(reflections)

        tc.ref_predictor(reflections)

        rev_state = reflections["xyzcal.mm"].deep_copy()

        p_vals[i] += delta
        pred_param.set_param_vals(p_vals)
        pred_param.compose(reflections)

        tc.ref_predictor(reflections)

        fwd_state = reflections["xyzcal.mm"].deep_copy()
        p_vals[i] = val

        fd = fwd_state - rev_state
        x_grads, y_grads, phi_grads = fd.parts()
        x_grads /= delta
        y_grads /= delta
        phi_grads /= delta

        try:
            for a, b in zip(x_grads, an_grads[i]["dX_dp"]):
                assert a == pytest.approx(b, abs=1e-5)
            for a, b in zip(y_grads, an_grads[i]["dY_dp"]):
                assert a == pytest.approx(b, abs=1e-5)
            for a, b in zip(phi_grads, an_grads[i]["dphi_dp"]):
                assert a == pytest.approx(b, abs=1e-5)
        except AssertionError:
            print(f"Failure for {p_names[i]}")
            raise

    # return to the initial state
    pred_param.set_param_vals(p_vals)
    pred_param.compose(reflections)


def test_gradients_of_a_block_equal_those_of_the_whole_table():
    tc = _Test()
    tc.create_models()
    reflections = tc.generate_reflections()

    from dials.algorithms.refinement.reflection_manager import ReflectionManager

    refman = ReflectionManager(reflections, tc.experiments, outlier_detector=None)
    refman.finalise()

    pred_param = ScanVaryingPredictionParameterisation(
        tc.experiments,
        [tc.det_param],
        [tc.s0_param],
        [tc.xlo_param],
        [tc.xluc_param],
        [tc.gon_param],
    )

    reflections = refman.get_matches()
    pred_param.compose(reflections)
    whole = pred_param.get_gradients(reflections)

    # A block of the composed reflections, out of order; compose() populated imatch
    rows = flex.size_t(range(len(reflections) - 1, -1, -2))
    assert len(rows) > 1
    block = pred_param.get_gradients(reflections.select(rows))

    assert len(block) == len(whole)
    for block_grads, whole_grads in zip(block, whole):
        for name in ("dX_dp", "dY_dp", "dphi_dp"):
            assert list(block_grads[name]) == list(whole_grads[name].select(rows))


def test_gradients_when_some_observations_are_unpredicted_and_after_free_prediction():
    """Verify scan-varying gradients stay aligned with composed observations when
    a working reflection fails prediction at a later step, and are not clobbered
    by out-of-sample predictions."""
    from dials.algorithms.refinement.reflection_manager import ReflectionManager
    from dials.algorithms.refinement.target import (
        LeastSquaresPositionalResidualWithRmsdCutoff,
    )

    tc = _Test()
    tc.create_models()
    reflections = tc.generate_reflections()

    # Keep a free subset so predict_for_free_reflections exercises _predict_core
    refman = ReflectionManager(
        reflections, tc.experiments, max_sample_size=7, outlier_detector=None
    )
    refman.finalise()
    assert len(refman.get_free_reflections()) > 0

    pred_param = ScanVaryingPredictionParameterisation(
        tc.experiments,
        [tc.det_param],
        [tc.s0_param],
        [tc.xlo_param],
        [tc.xluc_param],
        [tc.gon_param],
    )
    target = LeastSquaresPositionalResidualWithRmsdCutoff(
        tc.experiments,
        tc.ref_predictor,
        refman,
        pred_param,
        restraints_parameterisation=None,
    )

    # Make the first working observation fail prediction, as can happen after a
    # parameter shift during refinement, so len(matches) < len(get_obs()).
    obs = refman.get_obs()
    obs["miller_index"][0] = (999, 999, 999)

    target.predict()
    assert len(target._matches) == len(obs) - 1

    # Auxiliary predictions must not overwrite the cached state derivatives
    target.predict_for_free_reflections()
    target.predict_for_reflection_table(refman.get_free_reflections().copy())

    blocks = target.split_matches_into_blocks(nproc=1)
    an_grads = target.calculate_gradients(blocks[0])

    p_vals = pred_param.get_param_vals()
    delta = 1.0e-7
    for i, val in enumerate(p_vals):
        p_vals[i] = val - delta / 2.0
        pred_param.set_param_vals(p_vals)
        target.predict()
        rev_state = target._matches["xyzcal.mm"].deep_copy()

        p_vals[i] = val + delta / 2.0
        pred_param.set_param_vals(p_vals)
        target.predict()
        fwd_state = target._matches["xyzcal.mm"].deep_copy()
        p_vals[i] = val

        x_grads, y_grads, phi_grads = ((fwd_state - rev_state) * (1.0 / delta)).parts()
        assert list(an_grads[i]["dX_dp"]) == pytest.approx(list(x_grads), abs=1e-5)
        assert list(an_grads[i]["dY_dp"]) == pytest.approx(list(y_grads), abs=1e-5)
        assert list(an_grads[i]["dphi_dp"]) == pytest.approx(list(phi_grads), abs=1e-5)


def test_scan_varying_detector_gradients_after_detector_shift_and_multi_panel():
    """Verify scan-varying detector compose() updates D_matrix from the composed
    d_matrix once detector parameters move away from the initial model, and uses
    the per-panel selection subsel2 for multi-state scan-varying detectors."""
    from copy import deepcopy

    from dxtbx.model import Detector
    from scitbx import matrix

    from dials.algorithms.refinement.reflection_manager import ReflectionManager

    tc = _Test()
    tc.create_models()
    reflections = tc.generate_reflections()

    refman = ReflectionManager(reflections, tc.experiments, outlier_detector=None)
    refman.finalise()

    pred_param = ScanVaryingPredictionParameterisation(
        tc.experiments,
        [tc.det_param],
        [tc.s0_param],
        [tc.xlo_param],
        [tc.xluc_param],
        [tc.gon_param],
    )

    # Shift the scan-varying detector orientation/distance away from exp.detector[0]
    p_names = pred_param.get_param_names()
    p_vals = [
        v + (20.0 if ("Tau1" in n or "Tau2" in n) else 0.0)
        for v, n in zip(pred_param.get_param_vals(), p_names)
    ]
    pred_param.set_param_vals(p_vals)

    matches = refman.get_matches()
    pred_param.compose(matches)
    an_grads = pred_param.get_gradients(matches)

    delta = 1.0e-7
    for i, val in enumerate(p_vals):
        p_vals[i] = val - delta / 2.0
        pred_param.set_param_vals(p_vals)
        pred_param.compose(matches)
        tc.ref_predictor(matches)
        rev_state = matches["xyzcal.mm"].deep_copy()

        p_vals[i] = val + delta / 2.0
        pred_param.set_param_vals(p_vals)
        pred_param.compose(matches)
        tc.ref_predictor(matches)
        fwd_state = matches["xyzcal.mm"].deep_copy()
        p_vals[i] = val

        x_grads, y_grads, phi_grads = ((fwd_state - rev_state) * (1.0 / delta)).parts()
        assert list(an_grads[i]["dX_dp"]) == pytest.approx(list(x_grads), abs=1e-5)
        assert list(an_grads[i]["dY_dp"]) == pytest.approx(list(y_grads), abs=1e-5)
        assert list(an_grads[i]["dphi_dp"]) == pytest.approx(list(phi_grads), abs=1e-5)

    # Multi-state scan-varying detector adapter hitting two panels in the same block.
    # Note: configure.py currently rejects multi-panel scan-varying detectors in user
    # runs ("Scan-varying multiple panel detectors are not currently supported"), so
    # this exercises the multi-state branch of compose() directly with distinct
    # per-panel states and derivatives against finite differences.
    from dials.algorithms.refinement.prediction.managed_predictors import (
        ScansExperimentsPredictor,
    )

    panel0 = deepcopy(tc.detector[0])
    panel1 = deepcopy(tc.detector[0])
    multi_det = Detector()
    multi_det.add_panel(panel0)
    multi_det.add_panel(panel1)
    tc.experiments[0].detector = multi_det
    panel1_rot = matrix.col((0, 0, 1)).axis_and_angle_as_r3_rotation_matrix(0.25)

    class _MultiPanelSVDetector(ScanVaryingDetectorParameterisationSinglePanel):
        def is_multi_state(self):
            return True

        def get_state(self, multi_state_elt=0):
            assert multi_state_elt in (0, 1)
            state = super().get_state()
            return state if multi_state_elt == 0 else panel1_rot * state

        def get_ds_dp(self, only_free=True, multi_state_elt=0, use_none_as_null=False):
            assert multi_state_elt in (0, 1)
            grads = super().get_ds_dp(
                only_free=only_free, use_none_as_null=use_none_as_null
            )
            if multi_state_elt == 0:
                return grads
            return [None if g is None else panel1_rot * g for g in grads]

    sv_multi_det = _MultiPanelSVDetector(multi_det, tc.scan.get_array_range(), 3)
    # Put two reflections into the same block on different panels
    two_panel_refs = matches.select(flex.size_t([0, 1]))
    two_panel_refs["block"] = flex.size_t([0, 0])
    two_panel_refs["block_centre"] = flex.double([0.5, 0.5])
    two_panel_refs["panel"] = flex.size_t([0, 1])

    pp_multi = ScanVaryingPredictionParameterisation(
        tc.experiments, [sv_multi_det], [], [tc.xlo_param], [], []
    )
    multi_p_vals = [
        v + (15.0 if "Tau1" in n else 0.0)
        for v, n in zip(pp_multi.get_param_vals(), pp_multi.get_param_names())
    ]
    pp_multi.set_param_vals(multi_p_vals)
    pp_multi.compose(two_panel_refs)
    # Verify D_matrix is the inverse of the composed d_matrix on both panels
    for row in range(len(two_panel_refs)):
        d = matrix.sqr(two_panel_refs["d_matrix"][row])
        D = matrix.sqr(two_panel_refs["D_matrix"][row])
        assert list((d * D).elems) == pytest.approx([1, 0, 0, 0, 1, 0, 0, 0, 1])
    assert list(two_panel_refs["d_matrix"][0]) != pytest.approx(
        list(two_panel_refs["d_matrix"][1])
    )

    grads_multi = pp_multi.get_gradients(two_panel_refs)
    multi_predictor = ScansExperimentsPredictor(tc.experiments)
    for i, val in enumerate(multi_p_vals):
        multi_p_vals[i] = val - delta / 2.0
        pp_multi.set_param_vals(multi_p_vals)
        pp_multi.compose(two_panel_refs)
        multi_predictor(two_panel_refs)
        rev_state = two_panel_refs["xyzcal.mm"].deep_copy()

        multi_p_vals[i] = val + delta / 2.0
        pp_multi.set_param_vals(multi_p_vals)
        pp_multi.compose(two_panel_refs)
        multi_predictor(two_panel_refs)
        fwd_state = two_panel_refs["xyzcal.mm"].deep_copy()
        multi_p_vals[i] = val

        x_grads, y_grads, phi_grads = ((fwd_state - rev_state) * (1.0 / delta)).parts()
        assert list(grads_multi[i]["dX_dp"]) == pytest.approx(list(x_grads), abs=1e-5)
        assert list(grads_multi[i]["dY_dp"]) == pytest.approx(list(y_grads), abs=1e-5)
        assert list(grads_multi[i]["dphi_dp"]) == pytest.approx(
            list(phi_grads), abs=1e-5
        )


def test_get_varying_states_when_one_experiment_models_are_fixed():
    """In multi-experiment scan-varying refinement where one experiment's beam,
    goniometer, or crystal is fixed, get_varying_* must return None for the fixed
    experiment rather than [None, ...] (which crashes ScanVaryingRefiner._update_models)."""
    from copy import deepcopy

    tc = _Test()
    tc.create_models()
    reflections = tc.generate_reflections()

    exp2 = deepcopy(tc.experiments[0])
    tc.experiments.append(exp2)

    # Parameterisations only cover experiment 0; experiment 1's models are all fixed
    pred_param = ScanVaryingPredictionParameterisation(
        tc.experiments,
        [tc.det_param],
        [tc.s0_param],
        [tc.xlo_param],
        [tc.xluc_param],
        [tc.gon_param],
    )
    pred_param.compose(reflections)

    ar_range = exp2.scan.get_array_range()
    frames = list(range(ar_range[0], ar_range[1] + 1))

    assert pred_param.get_varying_s0(frames, 0) is not None
    assert pred_param.get_varying_setting_rotation(frames, 0) is not None
    assert pred_param.get_varying_UB(frames, 0) is not None

    assert pred_param.get_varying_s0(frames, 1) is None
    assert pred_param.get_varying_setting_rotation(frames, 1) is None
    assert pred_param.get_varying_UB(frames, 1) is None

    # Pre-existing scan points on a fixed/static experiment must be cleared by
    # ScanVaryingRefiner._update_models() so the output models match what compose() used.
    from dials.algorithms.refinement.refiner import ScanVaryingRefiner

    exp2.beam.set_s0_at_scan_points([exp2.beam.get_s0()] * len(frames))
    exp2.goniometer.set_setting_rotation_at_scan_points(
        [exp2.goniometer.get_setting_rotation()] * len(frames)
    )
    exp2.crystal.set_A_at_scan_points([exp2.crystal.get_A()] * len(frames))
    assert exp2.crystal.num_scan_points == len(frames)

    # _update_models() only reads self._experiments and self._pred_param
    dummy_sv_refiner = ScanVaryingRefiner.__new__(ScanVaryingRefiner)
    dummy_sv_refiner._experiments = tc.experiments
    dummy_sv_refiner._pred_param = pred_param
    dummy_sv_refiner._update_models()

    assert tc.experiments[0].crystal.num_scan_points == len(frames)
    assert exp2.beam.num_scan_points == 0
    assert exp2.goniometer.num_scan_points == 0
    assert exp2.crystal.num_scan_points == 0


def test_current_frame_cache_initialisation_and_invalidation():
    """Verify _current_frame exists before compose(), is cleared when parameter
    values change, and stays synchronised across calculate_model_state_uncertainties."""
    tc = _Test()
    tc.create_models()

    pred_param = ScanVaryingPredictionParameterisation(
        tc.experiments,
        [tc.det_param],
        [tc.s0_param],
        [tc.xlo_param],
        [tc.xluc_param],
        [tc.gon_param],
    )

    # 1. Calling get_varying_* before compose() must not raise AttributeError
    ub_before = pred_param.get_varying_UB([5], 0)[0]
    s0_before = pred_param.get_varying_s0([5], 0)[0]
    S_before = pred_param.get_varying_setting_rotation([5], 0)[0]

    # 2. Updating parameter values must invalidate _current_frame so frame 5 recomposes
    p_names = pred_param.get_param_names()
    p_vals = [
        v + (25.0 if ("Phi1" in n or "Mu1" in n or "Gamma1" in n) else 0.0)
        for v, n in zip(pred_param.get_param_vals(), p_names)
    ]
    pred_param.set_param_vals(p_vals)

    ub_after = pred_param.get_varying_UB([5], 0)[0]
    s0_after = pred_param.get_varying_s0([5], 0)[0]
    S_after = pred_param.get_varying_setting_rotation([5], 0)[0]
    assert list(ub_after) != pytest.approx(list(ub_before))
    assert list(s0_after) != pytest.approx(list(s0_before))
    assert list(S_after) != pytest.approx(list(S_before))

    # Give parameter values a clear slope across the scan so frame 0 != frame 19.
    # _Test.create_models() constructs each smoother with num_intervals=3, which
    # produces 3 + 2 = 5 Gaussian smoother control points (sample0 .. sample4).
    sloped_vals = [
        v + (30.0 if "sample0" in n else -30.0 if "sample4" in n else 0.0)
        for v, n in zip(pred_param.get_param_vals(), p_names)
    ]
    pred_param.set_param_vals(sloped_vals)
    ub_at_0 = pred_param.get_varying_UB([0], 0)[0]
    ub_at_19 = pred_param.get_varying_UB([19], 0)[0]
    assert list(ub_at_0) != pytest.approx(list(ub_at_19))

    # 3. Cache is now at frame 19. First populate the per-parameterisation
    # variance-covariance matrices (required setup before per-frame uncertainty
    # queries), then query uncertainties at frame 0 — which composes xl_op and
    # xl_ucp directly at frame 0 and must update _current_frame so querying
    # frame 19 again does not return frame 0's state.
    n = len(pred_param)
    var_cov = flex.double(flex.grid(n, n), 0.0)
    for k in range(n):
        var_cov[k, k] = 1.0
    pred_param.calculate_model_state_uncertainties(var_cov=var_cov)
    pred_param.calculate_model_state_uncertainties(obs_image_number=0, experiment_id=0)

    ub_at_19_again = pred_param.get_varying_UB([19], 0)[0]
    assert list(ub_at_19_again) == pytest.approx(list(ub_at_19))
