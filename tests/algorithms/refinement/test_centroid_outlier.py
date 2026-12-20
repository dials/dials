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
