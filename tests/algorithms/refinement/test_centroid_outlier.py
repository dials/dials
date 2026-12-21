from __future__ import annotations

import copy
import math

import pytest

from dxtbx.model.experiment_list import (
    Experiment,
    ExperimentList,
    ExperimentListFactory,
)

from dials.algorithms.refinement import DialsRefineConfigError
from dials.algorithms.refinement.outlier_detection import CentroidOutlierFactory
from dials.algorithms.refinement.outlier_detection.outlier_base import phil_scope
from dials.algorithms.refinement.prediction.managed_predictors import (
    ExperimentsPredictorFactory,
)
from dials.algorithms.refinement.refinement_helpers import (
    compute_radial_and_transverse_residuals,
)
from dials.algorithms.refinement.refiner import RefinerFactory
from dials.algorithms.refinement.reflection_manager import (
    phil_scope as refman_phil_scope,
)
from dials.array_family import flex
from dials.command_line.refine import working_phil


def _make_still_from_l_cysteine(dials_data):
    data_dir = dials_data("l_cysteine_dials_output")
    experiments = ExperimentListFactory.from_json_file(
        data_dir / "indexed.expt", check_format=False
    )[0:1]
    reflections = flex.reflection_table.from_file(data_dir / "indexed.refl")
    reflections = reflections.select(reflections["id"] == 0)

    still_beam = copy.deepcopy(experiments[0].beam)
    still_beam.set_wavelength(0.5)
    still_expts = ExperimentList(
        [
            Experiment(
                beam=still_beam,
                detector=copy.deepcopy(experiments[0].detector),
                crystal=copy.deepcopy(experiments[0].crystal),
            )
        ]
    )
    return experiments, still_expts, reflections


@pytest.mark.parametrize(
    "method,colnames,expected_nout",
    [
        ("tukey", ("x_resid", "y_resid", "phi_resid"), 34),
        pytest.param("mcd", ("x_resid", "y_resid", "phi_resid"), 35),
        pytest.param("mcd", ("x_resid", "y_resid", "phi_resid"), 35),
        pytest.param(
            "sauter_poon", ("miller_index", "xyzobs.px.value", "xyzcal.px"), 34
        ),
    ],
)
def test_centroid_outlier(dials_data, method, colnames, expected_nout):
    flex.set_random_seed(42)
    data_dir = dials_data("refinement_test_data")
    residuals = flex.reflection_table.from_file(
        data_dir / "centroid_outlier_residuals.refl"
    )
    params = phil_scope.extract()
    params.outlier.algorithm = method
    params.outlier.sauter_poon.px_sz = (0.1, 0.1)  # must be set for SauterPoon
    outlier_detector = CentroidOutlierFactory.from_parameters_and_colnames(
        params, colnames
    )
    outlier_detector(residuals)
    outliers = residuals.get_flags(residuals.flags.centroid_outlier)

    assert outliers.count(True) == expected_nout


def test_centroid_outlier_combined_experiments_and_empty_subsets(dials_data):
    data_dir = dials_data("refinement_test_data")
    residuals = flex.reflection_table.from_file(
        data_dir / "centroid_outlier_residuals.refl"
    )

    # List block_width with separate_experiments=False (exp_id == "all")
    params = phil_scope.extract()
    params.outlier.algorithm = "tukey"
    params.outlier.separate_experiments = False
    od = CentroidOutlierFactory.from_parameters_and_colnames(
        params, ("x_resid", "y_resid", "phi_resid")
    )
    od.set_block_width([18.0, 24.0])
    assert od.get_block_width("all") == 24.0
    r1 = residuals.copy()
    assert od(r1) is True

    # Empty predicted set returns False cleanly
    r_empty = residuals.copy()
    r_empty.unset_flags(flex.bool(len(r_empty), True), r_empty.flags.predicted)
    assert od(r_empty) is False

    # Missing experiment id (empty experiment 0) with separate_experiments and separate_panels
    r_gap_exp = residuals.copy()
    r_gap_exp["id"] = flex.int(len(r_gap_exp), 1)
    params_panels = phil_scope.extract()
    params_panels.outlier.algorithm = "tukey"
    params_panels.outlier.separate_experiments = True
    params_panels.outlier.separate_panels = True
    od_panels = CentroidOutlierFactory.from_parameters_and_colnames(
        params_panels, ("x_resid", "y_resid", "phi_resid")
    )
    assert od_panels(r_gap_exp) is True
    assert od_panels.nreject == 21

    # Gap image (no reflections on intermediate image 2) with separate_images=True
    r_gap_img = residuals.copy()
    x_px, y_px, z_px = r_gap_img["xyzobs.px.value"].parts()
    z_gap = flex.double(len(z_px), 1.0)
    z_gap.set_selected(flex.size_t_range(len(z_px) // 2, len(z_px)), 3.0)
    r_gap_img["xyzobs.px.value"] = flex.vec3_double(x_px, y_px, z_gap)
    params_img = phil_scope.extract()
    params_img.outlier.algorithm = "tukey"
    params_img.outlier.separate_images = True
    od_img = CentroidOutlierFactory.from_parameters_and_colnames(
        params_img, ("x_resid", "y_resid", "phi_resid")
    )
    assert od_img(r_gap_img) is True
    assert od_img.nreject > 0


def test_centroid_outlier_nreject_reset_and_random_seed(dials_data, monkeypatch):
    data_dir = dials_data("refinement_test_data")
    residuals = flex.reflection_table.from_file(
        data_dir / "centroid_outlier_residuals.refl"
    )
    # centroid_outlier_residuals.refl on disk already carries 34 pre-existing
    # centroid_outlier flags (set_flags only adds flags), whereas Tukey with
    # default block settings newly rejects 21 rows. Clearing pre-existing flags
    # shows nreject matches the newly set centroid_outlier flag count (21).
    assert residuals.get_flags(residuals.flags.centroid_outlier).count(True) == 34

    params = refman_phil_scope.extract()
    params.outlier.algorithm = "mcd"
    params.outlier.mcd.n_trials = 50
    params.random_seed = 101
    od_101 = CentroidOutlierFactory.from_parameters_and_colnames(
        params, ("x_resid", "y_resid", "phi_resid")
    )

    orig_set_seed = flex.set_random_seed
    seed_calls = []

    def record_seed(seed):
        seed_calls.append(seed)
        orig_set_seed(seed)

    monkeypatch.setattr(flex, "set_random_seed", record_seed)

    r_first = residuals.copy()
    assert od_101(r_first) is True
    assert 101 in seed_calls
    assert all(s == 101 for s in seed_calls)
    first_nreject = od_101.nreject
    assert first_nreject > 0

    # Calling the same detector instance again resets nreject rather than accumulating
    r_second = residuals.copy()
    assert od_101(r_second) is True
    assert od_101.nreject == first_nreject
    assert r_first.get_flags(r_first.flags.centroid_outlier).all_eq(
        r_second.get_flags(r_second.flags.centroid_outlier)
    )

    # Calling the same Tukey detector on zeroed residuals resets nreject to 0 and returns False
    r_clean = residuals.copy()
    r_clean["x_resid"] = flex.double(len(r_clean), 0.0)
    r_clean["y_resid"] = flex.double(len(r_clean), 0.0)
    r_clean["phi_resid"] = flex.double(len(r_clean), 0.0)
    params_tukey = refman_phil_scope.extract()
    params_tukey.outlier.algorithm = "tukey"
    od_tukey = CentroidOutlierFactory.from_parameters_and_colnames(
        params_tukey, ("x_resid", "y_resid", "phi_resid")
    )
    r_tukey = residuals.copy()
    r_tukey.unset_flags(flex.bool(len(r_tukey), True), r_tukey.flags.centroid_outlier)
    assert od_tukey(r_tukey) is True
    assert od_tukey.nreject == 21
    assert (
        r_tukey.get_flags(r_tukey.flags.centroid_outlier).count(True)
        == od_tukey.nreject
    )
    assert od_tukey(r_clean) is False
    assert od_tukey.nreject == 0

    # Setting random_seed=None disables reseeding inside _run_job
    seed_calls.clear()
    params.random_seed = None
    od_none = CentroidOutlierFactory.from_parameters_and_colnames(
        params, ("x_resid", "y_resid", "phi_resid")
    )
    assert od_none(residuals.copy()) is True
    assert seed_calls == []


def test_radial_transverse_bragg_law_delpsidstar(dials_data):
    _, still_expts, reflections = _make_still_from_l_cysteine(dials_data)
    still_beam = still_expts[0].beam
    # Verify non-unit wavelength (lambda = 0.5 A -> |s0| = 2 A^-1 distinguishes 1/|s0| from |s0|)
    assert math.isclose(
        math.sqrt(sum(c * c for c in still_beam.get_s0())), 2.0, rel_tol=1e-12
    )
    still_refs = reflections.copy()
    predictor = ExperimentsPredictorFactory.from_experiments(
        still_expts, force_stills=True
    )
    predictor(still_refs)
    still_refs = still_refs.select(still_refs.get_flags(still_refs.flags.predicted))[
        0:50
    ]
    compute_radial_and_transverse_residuals(
        still_expts, still_refs, two_theta=True, delpsidstar=True
    )
    panel = still_expts[0].detector[still_refs["panel"][0]]
    s0 = flex.vec3_double([still_beam.get_s0()])
    calc_lab = flex.vec3_double([panel.get_lab_coord(still_refs["xyzcal.mm"][0][0:2])])
    ttc0 = calc_lab.angle(s0)[0]
    expected_d0 = still_beam.get_wavelength() / (2.0 * math.sin(ttc0 / 2.0))
    expected_delpsidstar0 = still_refs["delpsical.rad"][0] * math.sqrt(
        4.0 / expected_d0
    )
    assert still_refs["delpsidstar"][0] == pytest.approx(
        expected_delpsidstar0, rel=1e-12
    )


def test_scan_mcd_deltatt_transverse(dials_data):
    scan_expts, _, reflections = _make_still_from_l_cysteine(dials_data)
    scan_params = working_phil.extract()
    scan_params.refinement.reflections.outlier.algorithm = "mcd"
    scan_params.refinement.reflections.outlier.mcd.n_trials = 50
    scan_params.refinement.reflections.outlier.mcd.positional_coordinates = (
        "deltatt_transverse"
    )
    RefinerFactory.from_parameters_data_experiments(
        scan_params, reflections.copy(), copy.deepcopy(scan_expts)
    )


def test_scan_rejects_stills_only_delpsidstar(dials_data):
    scan_expts, _, reflections = _make_still_from_l_cysteine(dials_data)
    bad_params = working_phil.extract()
    bad_params.refinement.reflections.outlier.algorithm = "mcd"
    bad_params.refinement.reflections.outlier.mcd.rotational_coordinates = "delpsidstar"
    with pytest.raises(DialsRefineConfigError, match="stills"):
        RefinerFactory.from_parameters_data_experiments(
            bad_params, reflections.copy(), copy.deepcopy(scan_expts)
        )


@pytest.mark.parametrize(
    "pos_coords", ["xy", "radial_transverse", "deltatt_transverse"]
)
def test_stills_mcd_with_delpsidstar(dials_data, pos_coords):
    _, still_expts, reflections = _make_still_from_l_cysteine(dials_data)
    stills_params = working_phil.extract()
    stills_params.refinement.reflections.outlier.algorithm = "mcd"
    stills_params.refinement.reflections.outlier.mcd.n_trials = 50
    stills_params.refinement.reflections.outlier.mcd.positional_coordinates = pos_coords
    stills_params.refinement.reflections.outlier.mcd.rotational_coordinates = (
        "delpsidstar"
    )
    refiner = RefinerFactory.from_parameters_data_experiments(
        stills_params, reflections.copy(), copy.deepcopy(still_expts)
    )
    obs = refiner._refman.get_obs()
    assert "delpsidstar" in obs
    if pos_coords == "xy":
        assert "r_resid" not in obs
        assert "t_resid" not in obs
