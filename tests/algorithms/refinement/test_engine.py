from __future__ import annotations

import copy

import pytest

from dxtbx.model.experiment_list import ExperimentListFactory

from dials.algorithms.refinement.engine import DOF_TOO_LOW
from dials.algorithms.refinement.refiner import RefinerFactory
from dials.array_family import flex
from dials.command_line.refine import working_phil


def _single_sweep_inputs(dials_data):
    data_dir = dials_data("l_cysteine_dials_output")
    experiments = ExperimentListFactory.from_json_file(
        data_dir / "indexed.expt", check_format=False
    )[0:1]
    reflections = flex.reflection_table.from_file(data_dir / "indexed.refl")
    reflections = reflections.select(reflections["id"] == 0)
    return experiments, reflections


def test_sparse_and_dense_dof_and_reduced_chi_squared(dials_data):
    experiments, reflections = _single_sweep_inputs(dials_data)

    dense_params = working_phil.extract()
    dense_params.refinement.parameterisation.scan_varying = False
    dense_params.refinement.parameterisation.sparse = False
    dense_params.refinement.reflections.outlier.algorithm = "null"
    dense_params.refinement.refinery.engine = "LevMar"
    dense_params.refinement.refinery.max_iterations = 2

    sparse_params = copy.deepcopy(dense_params)
    sparse_params.refinement.parameterisation.sparse = True
    sparse_params.refinement.refinery.engine = "SparseLevMar"

    dense_refiner = RefinerFactory.from_parameters_data_experiments(
        dense_params, reflections.copy(), copy.deepcopy(experiments)
    )
    sparse_refiner = RefinerFactory.from_parameters_data_experiments(
        sparse_params, reflections.copy(), copy.deepcopy(experiments)
    )

    dense_history = dense_refiner.run()
    sparse_history = sparse_refiner.run()

    assert sparse_refiner._refinery.dof == dense_refiner._refinery.dof
    assert sparse_refiner._refinery.dof == (
        sparse_refiner._refinery.n_equations - len(sparse_refiner._refinery.x)
    )
    assert sparse_history["reduced_chi_squared"] == pytest.approx(
        dense_history["reduced_chi_squared"], rel=1e-10
    )


@pytest.mark.parametrize("engine_name", ["GaussNewton", "LevMar"])
def test_signed_dof_too_low_when_equations_fewer_than_parameters(
    dials_data, engine_name
):
    experiments, reflections = _single_sweep_inputs(dials_data)

    params = working_phil.extract()
    params.refinement.parameterisation.scan_varying = False
    params.refinement.parameterisation.auto_reduction.action = "none"
    params.refinement.parameterisation.beam.fix = "all"
    params.refinement.parameterisation.detector.fix = "all"
    params.refinement.reflections.outlier.algorithm = "null"
    params.refinement.refinery.engine = engine_name

    # Build refiner with enough reflections, then keep 1 matched reflection (3 equations < 6 crystal params)
    refiner = RefinerFactory.from_parameters_data_experiments(
        params, reflections.copy(), copy.deepcopy(experiments)
    )
    matches = refiner._refman.get_obs()
    keep_one = flex.size_t([0])
    refiner._refman._reflections = matches.select(keep_one)

    history = refiner.run()
    assert refiner._refinery.dof == 3 - len(refiner._refinery.x)
    assert refiner._refinery.dof < 0
    assert history.reason_for_termination == DOF_TOO_LOW
    assert history.get_nrows() == 0
