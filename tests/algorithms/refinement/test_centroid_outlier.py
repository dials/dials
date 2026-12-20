from __future__ import annotations

import pytest

from dials.algorithms.refinement.outlier_detection import CentroidOutlierFactory
from dials.algorithms.refinement.outlier_detection.outlier_base import phil_scope
from dials.array_family import flex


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
    od_panels(r_gap_exp)

    # Gap image (no reflections on intermediate image) with separate_images=True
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
    od_img(r_gap_img)


def test_centroid_outlier_nreject_reset_and_random_seed(dials_data):
    from dials.algorithms.refinement.reflection_manager import (
        phil_scope as refman_phil_scope,
    )

    data_dir = dials_data("refinement_test_data")
    residuals = flex.reflection_table.from_file(
        data_dir / "centroid_outlier_residuals.refl"
    )

    params = refman_phil_scope.extract()
    params.outlier.algorithm = "mcd"
    params.outlier.mcd.n_trials = 50
    params.random_seed = 101
    od_101 = CentroidOutlierFactory.from_parameters_and_colnames(
        params, ("x_resid", "y_resid", "phi_resid")
    )
    assert od_101._random_seed == 101

    r_first = residuals.copy()
    assert od_101(r_first) is True
    first_nreject = od_101.nreject
    assert first_nreject > 0

    # Calling the same detector instance again resets nreject rather than accumulating
    r_second = residuals.copy()
    assert od_101(r_second) is True
    assert od_101.nreject == first_nreject
    assert r_first.get_flags(r_first.flags.centroid_outlier).all_eq(
        r_second.get_flags(r_second.flags.centroid_outlier)
    )

    # A second call on already-filtered inliers with no remaining outliers returns False
    r_clean = residuals.copy()
    r_clean["x_resid"] = flex.double(len(r_clean), 0.0)
    r_clean["y_resid"] = flex.double(len(r_clean), 0.0)
    r_clean["phi_resid"] = flex.double(len(r_clean), 0.0)
    params_tukey = refman_phil_scope.extract()
    params_tukey.outlier.algorithm = "tukey"
    od_tukey = CentroidOutlierFactory.from_parameters_and_colnames(
        params_tukey, ("x_resid", "y_resid", "phi_resid")
    )
    assert od_tukey(residuals.copy()) is True
    assert od_tukey.nreject == 21
    assert od_tukey(r_clean) is False
    assert od_tukey.nreject == 0

    # Setting random_seed=None disables re-seeding to 42 inside _run_job
    params.random_seed = None
    od_none = CentroidOutlierFactory.from_parameters_and_colnames(
        params, ("x_resid", "y_resid", "phi_resid")
    )
    assert od_none._random_seed is None


def test_radial_transverse_bragg_law_and_mcd_coordinates(dials_data):
    import math

    from dxtbx.model.experiment_list import (
        Experiment,
        ExperimentList,
        ExperimentListFactory,
    )

    from dials.algorithms.refinement import DialsRefineConfigError
    from dials.algorithms.refinement.prediction.managed_predictors import (
        ExperimentsPredictorFactory,
    )
    from dials.algorithms.refinement.refinement_helpers import (
        compute_radial_and_transverse_residuals,
    )
    from dials.algorithms.refinement.refiner import RefinerFactory
    from dials.command_line.refine import working_phil

    data_dir = dials_data("l_cysteine_dials_output")
    experiments = ExperimentListFactory.from_json_file(
        data_dir / "indexed.expt", check_format=False
    )[0:1]
    reflections = flex.reflection_table.from_file(data_dir / "indexed.refl")
    reflections = reflections.select(reflections["id"] == 0)

    # 1. Verify Bragg's law d-spacing in compute_radial_and_transverse_residuals
    # at a non-unit wavelength (lambda != 1 A distinguishes 1/|s0| from |s0|).
    still_beam = experiments[0].beam
    still_beam.set_wavelength(0.5)
    assert math.isclose(
        math.sqrt(sum(c * c for c in still_beam.get_s0())), 2.0, rel_tol=1e-12
    )
    still_expts = ExperimentList(
        [
            Experiment(
                beam=still_beam,
                detector=experiments[0].detector,
                crystal=experiments[0].crystal,
            )
        ]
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

    # 2. Rotation scan with mcd.positional_coordinates = deltatt_transverse
    scan_expts = ExperimentListFactory.from_json_file(
        data_dir / "indexed.expt", check_format=False
    )[0:1]
    scan_params = working_phil.extract()
    scan_params.refinement.reflections.outlier.algorithm = "mcd"
    scan_params.refinement.reflections.outlier.mcd.n_trials = 50
    scan_params.refinement.reflections.outlier.mcd.positional_coordinates = (
        "deltatt_transverse"
    )
    RefinerFactory.from_parameters_data_experiments(
        scan_params, reflections.copy(), scan_expts
    )

    # 3. Rotation scan rejects stills-only rotational_coordinates = delpsidstar
    bad_params = working_phil.extract()
    bad_params.refinement.reflections.outlier.algorithm = "mcd"
    bad_params.refinement.reflections.outlier.mcd.rotational_coordinates = "delpsidstar"
    with pytest.raises(DialsRefineConfigError, match="stills"):
        RefinerFactory.from_parameters_data_experiments(
            bad_params, reflections.copy(), scan_expts
        )

    # 4. Stills with positional_coordinates = xy or radial_transverse + delpsidstar
    for pos_coords in ("xy", "radial_transverse", "deltatt_transverse"):
        stills_params = working_phil.extract()
        stills_params.refinement.reflections.outlier.algorithm = "mcd"
        stills_params.refinement.reflections.outlier.mcd.n_trials = 50
        stills_params.refinement.reflections.outlier.mcd.positional_coordinates = (
            pos_coords
        )
        stills_params.refinement.reflections.outlier.mcd.rotational_coordinates = (
            "delpsidstar"
        )
        RefinerFactory.from_parameters_data_experiments(
            stills_params, reflections.copy(), still_expts
        )
