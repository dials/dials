"""Test that the sparse Jacobian built directly from located gradients is
identical to the one assembled from sparse gradient vectors and to the dense
Jacobian"""

from __future__ import annotations

import copy

import pytest

from dxtbx.model.experiment_list import ExperimentList, ExperimentListFactory
from libtbx import phil
from scitbx import sparse

from dials.algorithms.refinement import RefinerFactory
from dials.algorithms.refinement.refiner import phil_scope
from dials.algorithms.refinement.target import SparseGradientsMixin
from dials.array_family import flex
from dials_refinement_helpers_ext import build_sparse_jacobian


def _reference_sparse_jacobian(target):
    """Assemble the sparse Jacobian via the former 3-stage sparse-vector path."""
    gradients = target.calculate_gradients()
    nref = len(target._matches)
    ndim = len(target._grad_names)
    nparam = len(gradients)
    blocks = [sparse.matrix(nref, nparam) for _ in target._grad_names]
    for i, g in enumerate(gradients):
        for block, key in zip(blocks, target._grad_names):
            block[:, i] = g[key]
    jacobian = sparse.matrix(nref * ndim, nparam)
    for d, block in enumerate(blocks):
        jacobian.assign_block(block, d * nref, 0)
    return jacobian


def _check_jacobians(experiments, reflections, phil_str):
    sparse_params = phil_scope.fetch(
        source=phil.parse("refinement.parameterisation.sparse=True\n" + phil_str)
    ).extract()
    sparse_refiner = RefinerFactory.from_parameters_data_experiments(
        sparse_params, reflections.copy(), copy.deepcopy(experiments)
    )
    sparse_target = sparse_refiner._target
    assert isinstance(sparse_target, SparseGradientsMixin)
    sparse_target.predict()
    residuals, jacobian, weights = sparse_target.compute_residuals_and_gradients()

    # Every column must already be compacted (sorted, deduplicated row indices)
    # before any mutating call such as non_zeroes or as_dense_matrix
    for col in jacobian.cols():
        rows = [row for row, _ in col]
        assert rows == sorted(rows)
        assert len(rows) == len(set(rows))

    # Element-for-element stored sparsity (including explicit zeros) must match
    # the former sparse-vector assembly path
    ref_sparse = _reference_sparse_jacobian(sparse_target)
    assert (jacobian.n_rows, jacobian.n_cols) == (ref_sparse.n_rows, ref_sparse.n_cols)
    for col, ref_col in zip(jacobian.cols(), ref_sparse.cols()):
        assert list(col) == list(ref_col)

    dense_params = phil_scope.fetch(
        source=phil.parse("refinement.parameterisation.sparse=False\n" + phil_str)
    ).extract()
    dense_refiner = RefinerFactory.from_parameters_data_experiments(
        dense_params, reflections.copy(), copy.deepcopy(experiments)
    )
    dense_target = dense_refiner._target
    assert not isinstance(dense_target, SparseGradientsMixin)
    dense_target.predict()
    ref_residuals, ref_jacobian, ref_weights = (
        dense_target.compute_residuals_and_gradients()
    )

    assert (residuals == ref_residuals).all_eq(True)
    assert (weights == ref_weights).all_eq(True)
    assert (jacobian.n_rows, jacobian.n_cols) == ref_jacobian.all()
    assert (jacobian.as_dense_matrix() == ref_jacobian).all_eq(True)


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
    # The first 10 of the 300 crystals already put reflections on all 64 panels,
    # and keep the dense comparison Jacobian small
    n_crystals = 10
    experiments = ExperimentList(list(experiments)[:n_crystals])
    reflections = reflections.select(reflections["id"] < n_crystals)
    assert len(set(reflections["panel"])) == len(experiments[0].detector)
    _check_jacobians(
        experiments,
        reflections,
        "refinement.parameterisation.detector.panels=hierarchical\n"
        "refinement.parameterisation.detector.hierarchy_level=1\n"
        "refinement.reflections.outlier.algorithm=null",
    )


def test_build_sparse_jacobian_releases_located_and_compacts():
    # Unsorted / multi-chunk entries (including a duplicate index where last
    # assignment wins) are compacted and their list slots cleared
    located = [
        [
            [(flex.size_t([2]), flex.double([3.0])), None],
            [
                (flex.size_t([0, 2]), flex.double([1.0, 5.0])),
                (flex.size_t([1]), flex.double([2.0])),
            ],
        ],
        [],
    ]
    jac = build_sparse_jacobian(nref=3, ndim=2, located=located)
    assert located == [None, None]
    assert list(jac.col(0)) == [(0, 1.0), (2, 5.0), (4, 2.0)]
    assert list(jac.col(1)) == []
