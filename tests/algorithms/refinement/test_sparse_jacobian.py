"""Test that the sparse Jacobian built directly from located gradients is
identical to the one assembled from sparse gradient vectors"""

from __future__ import annotations

import copy

import pytest

from dxtbx.model.experiment_list import ExperimentListFactory
from libtbx import phil

from dials.algorithms.refinement import RefinerFactory
from dials.algorithms.refinement.refiner import phil_scope
from dials.algorithms.refinement.target import SparseGradientsMixin, Target
from dials.array_family import flex


def _check_jacobians(experiments, reflections, phil_str):
    params = phil_scope.fetch(source=phil.parse(phil_str)).extract()
    refiner = RefinerFactory.from_parameters_data_experiments(
        params, reflections, experiments
    )
    target = refiner._target
    assert isinstance(target, SparseGradientsMixin)
    # Check the Jacobian will be built directly from located gradients
    assert hasattr(target._prediction_parameterisation, "get_located_gradients")
    target.predict()

    residuals, jacobian, weights = target.compute_residuals_and_gradients()

    # The base class method assembles the Jacobian from sparse gradient vectors
    ref_residuals, ref_jacobian, ref_weights = Target.compute_residuals_and_gradients(
        target
    )

    assert (residuals == ref_residuals).all_eq(True)
    assert (weights == ref_weights).all_eq(True)
    assert jacobian.n_rows == ref_jacobian.n_rows
    assert jacobian.n_cols == ref_jacobian.n_cols
    assert jacobian.non_zeroes == ref_jacobian.non_zeroes
    assert (jacobian.as_dense_matrix() == ref_jacobian.as_dense_matrix()).all_eq(True)


@pytest.mark.parametrize("scan_varying", [False, True])
def test_sparse_jacobian_scans(dials_data, scan_varying):
    # Four sweeps, so the Jacobian is block-structured across experiments
    data_dir = dials_data("l_cysteine_dials_output")
    experiments = ExperimentListFactory.from_json_file(
        data_dir / "indexed.expt", check_format=False
    )
    reflections = flex.reflection_table.from_file(data_dir / "indexed.refl")
    if scan_varying:
        # A scan-varying crystal model must be associated with a single scan
        for experiment in experiments:
            experiment.crystal = copy.deepcopy(experiment.crystal)
    _check_jacobians(
        experiments,
        reflections,
        f"refinement.parameterisation.sparse=True\n"
        f"refinement.parameterisation.scan_varying={scan_varying}\n"
        "refinement.reflections.outlier.algorithm=null",
    )


def test_sparse_jacobian_stills(dials_data):
    # Multi-panel stills, so detector gradients come in chunks for each panel
    data_dir = dials_data("iterative_cspad_refinement")
    experiments = ExperimentListFactory.from_json_file(
        data_dir / "cspad_refined_experiments_step6_level2_300.json",
        check_format=False,
    )
    reflections = flex.reflection_table.from_file(
        data_dir / "cspad_reflections_step7_300.pickle"
    )
    _check_jacobians(
        experiments,
        reflections,
        "refinement.parameterisation.sparse=True\n"
        "refinement.parameterisation.detector.panels=hierarchical\n"
        "refinement.parameterisation.detector.hierarchy_level=1\n"
        "refinement.reflections.outlier.algorithm=null",
    )
