from __future__ import annotations

import copy

import pytest

from dxtbx.model.experiment_list import ExperimentListFactory
from scitbx import lbfgs

from dials.algorithms.refinement.engine import (
    DOF_TOO_LOW,
    MAX_ITERATIONS,
    MAX_TRIAL_ITERATIONS,
    OBJECTIVE_INCREASE,
    STEP_TOO_SMALL,
    GaussNewtonIterations,
    Journal,
)
from dials.algorithms.refinement.refiner import RefinerFactory
from dials.algorithms.refinement.sparse_engine import (
    GaussNewtonIterations as SparseGaussNewtonIterations,
)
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


def _make_params(
    engine: str,
    sparse: bool | None = False,
    fix_beam_detector: bool = True,
    max_iterations: int | None = None,
):
    params = working_phil.extract()
    params.refinement.parameterisation.scan_varying = False
    if sparse is not None:
        params.refinement.parameterisation.sparse = sparse
    if fix_beam_detector:
        params.refinement.parameterisation.beam.fix = "all"
        params.refinement.parameterisation.detector.fix = "all"
    params.refinement.reflections.outlier.algorithm = "null"
    params.refinement.refinery.engine = engine
    if max_iterations is not None:
        params.refinement.refinery.max_iterations = max_iterations
    return params


def test_sparse_and_dense_dof_and_reduced_chi_squared(dials_data):
    experiments, reflections = _single_sweep_inputs(dials_data)

    dense_params = _make_params(
        "LevMar", sparse=False, fix_beam_detector=False, max_iterations=1
    )
    sparse_params = _make_params(
        "SparseLevMar", sparse=True, fix_beam_detector=False, max_iterations=1
    )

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
    # Compare step 0 reduced_chi_squared (depends only on x_0 and dof, independent of solver)
    assert sparse_history["reduced_chi_squared"][0] == pytest.approx(
        dense_history["reduced_chi_squared"][0], rel=1e-12
    )


@pytest.mark.parametrize("engine_name", ["GaussNewton", "LevMar", "SparseLevMar"])
def test_signed_dof_too_low_when_equations_fewer_than_parameters(
    dials_data, engine_name
):
    experiments, reflections = _single_sweep_inputs(dials_data)

    params = _make_params(engine_name, sparse=None, fix_beam_detector=True)
    params.refinement.parameterisation.auto_reduction.action = "none"

    # Build refiner with enough reflections to pass ReflectionManager minimum-count
    # checks, then shrink _refman._reflections directly to 1 matched reflection
    # (3 equations < 9 free crystal parameters) to test the engine dof guard.
    refiner = RefinerFactory.from_parameters_data_experiments(
        params, reflections.copy(), copy.deepcopy(experiments)
    )
    matches = refiner._refman.get_obs()
    refiner._refman._reflections = matches.select(flex.size_t([0]))

    history = refiner.run()
    assert refiner._refinery.dof == 3 - len(refiner._refinery.x)
    assert refiner._refinery.dof < 0
    assert history.reason_for_termination == DOF_TOO_LOW
    assert history.get_nrows() == 0


def test_lbfgs_rollback_restores_models_after_rejected_trial(dials_data, monkeypatch):
    experiments, reflections = _single_sweep_inputs(dials_data)
    params = _make_params("SimpleLBFGS")

    refiner = RefinerFactory.from_parameters_data_experiments(
        params, reflections.copy(), copy.deepcopy(experiments)
    )
    engine = refiner._refinery
    orig_x = engine.x.deep_copy()

    def fake_lbfgs_run(target_evaluator, termination_params=None, log=None):
        # Simulate L-BFGS evaluating an extreme rejected line-search step, then
        # rolling target_evaluator.x back in place before returning.
        target_evaluator.x = orig_x + 5.0
        target_evaluator.compute_functional_and_gradients()
        target_evaluator.x.clear()
        target_evaluator.x.extend(orig_x)

        class DummyMinimizer:
            error = "line_search_failed_rounding_errors"

        return DummyMinimizer()

    monkeypatch.setattr(lbfgs, "run", fake_lbfgs_run)
    refiner.run()

    assert list(engine._parameters.get_param_vals()) == pytest.approx(list(orig_x))


def test_gauss_newton_rollback_restores_history_and_esds(dials_data, monkeypatch):
    experiments, reflections = _single_sweep_inputs(dials_data)
    params = _make_params("GaussNewton", max_iterations=5)

    # Baseline step-0 solve & ESDs at x_0 (_max_iterations = 0 stops before step 1)
    base_refiner = RefinerFactory.from_parameters_data_experiments(
        copy.deepcopy(params), reflections.copy(), copy.deepcopy(experiments)
    )
    base_refiner._refinery._max_iterations = 0
    base_history = base_refiner.run()
    expected_esds = list(
        base_refiner.get_experiments()[0].crystal.get_cell_parameter_sd()
    )

    # Force step 1 of Gauss-Newton to take an exploding step so step_backward() triggers
    div_refiner = RefinerFactory.from_parameters_data_experiments(
        params, reflections.copy(), copy.deepcopy(experiments)
    )
    div_engine = div_refiner._refinery

    def exploding_step_forward():
        div_engine.old_x = div_engine.x.deep_copy()
        div_engine.x += 2.5
        div_engine.prepare_for_step()

    monkeypatch.setattr(div_engine, "step_forward", exploding_step_forward)
    div_history = div_refiner.run()

    assert div_history.reason_for_termination.startswith(OBJECTIVE_INCREASE)
    assert div_history.get_nrows() == 1
    assert div_history["parameter_vector"][-1] == pytest.approx(
        base_history["parameter_vector"][-1]
    )
    assert list(
        div_refiner.get_experiments()[0].crystal.get_cell_parameter_sd()
    ) == pytest.approx(expected_esds, rel=1e-10)


def test_gauss_newton_step_threshold_terminates_cleanly(dials_data):
    experiments, reflections = _single_sweep_inputs(dials_data)
    params = _make_params("GaussNewton")
    refiner = RefinerFactory.from_parameters_data_experiments(
        params, reflections.copy(), copy.deepcopy(experiments)
    )
    gn = GaussNewtonIterations(
        target=refiner._target,
        prediction_parameterisation=refiner._pred_param,
        step_threshold=1.0,
    )
    gn.run()
    assert gn.history.reason_for_termination == STEP_TOO_SMALL


def test_levmar_max_trial_iterations_preserves_accepted_history_and_esds(
    dials_data, monkeypatch
):
    experiments, reflections = _single_sweep_inputs(dials_data)
    params = _make_params("LevMar")

    # Reference 1-accepted-step LevMar run (terminating cleanly at step 1)
    ref_params = _make_params("LevMar", max_iterations=1)
    ref_refiner = RefinerFactory.from_parameters_data_experiments(
        ref_params, reflections.copy(), copy.deepcopy(experiments)
    )
    ref_history = ref_refiner.run()
    expected_x1 = ref_history["parameter_vector"][-1]
    expected_sd = list(ref_refiner.get_experiments()[0].crystal.get_cell_parameter_sd())

    # Let the first trial evaluation succeed (step 0 -> step 1), then reject every
    # subsequent trial evaluation independent of n_iterations so MAX_TRIAL_ITERATIONS
    # triggers after one accepted step.
    trial_refiner = RefinerFactory.from_parameters_data_experiments(
        params, reflections.copy(), copy.deepcopy(experiments)
    )
    trial_engine = trial_refiner._refinery
    orig_build_up = trial_engine.build_up
    orig_objective = trial_engine.objective
    n_trials = {"n": 0}
    in_trial_eval = {"reject": False}

    def wrapped_build_up(objective_only=False):
        orig_build_up(objective_only=objective_only)
        if objective_only:
            n_trials["n"] += 1
        in_trial_eval["reject"] = objective_only and n_trials["n"] > 1

    def wrapped_objective():
        val = orig_objective()
        if in_trial_eval["reject"]:
            return val + 1.0e9
        return val

    monkeypatch.setattr(trial_engine, "build_up", wrapped_build_up)
    monkeypatch.setattr(trial_engine, "objective", wrapped_objective)

    trial_history = trial_refiner.run()
    assert trial_history.reason_for_termination == MAX_TRIAL_ITERATIONS
    assert trial_history.get_nrows() == 2
    assert trial_history["parameter_vector"][-1] == pytest.approx(expected_x1)
    assert trial_history["solution_norm"][-1] == pytest.approx(
        ref_history["solution_norm"][-1]
    )
    actual_sd = list(trial_refiner.get_experiments()[0].crystal.get_cell_parameter_sd())
    assert actual_sd == pytest.approx(expected_sd, rel=1e-10)


def test_levmar_max_trial_iterations_with_no_accepted_step(dials_data, monkeypatch):
    experiments, reflections = _single_sweep_inputs(dials_data)
    base = RefinerFactory.from_parameters_data_experiments(
        _make_params("LevMar"), reflections.copy(), copy.deepcopy(experiments)
    )
    base._refinery._max_iterations = 0
    base.run()
    expected_sd = list(base.get_experiments()[0].crystal.get_cell_parameter_sd())

    refiner = RefinerFactory.from_parameters_data_experiments(
        _make_params("LevMar"), reflections.copy(), copy.deepcopy(experiments)
    )
    engine = refiner._refinery
    orig_build_up, orig_objective = engine.build_up, engine.objective
    state = {"trial": False}

    def wrapped_build_up(objective_only=False):
        orig_build_up(objective_only=objective_only)
        state["trial"] = objective_only

    monkeypatch.setattr(engine, "build_up", wrapped_build_up)
    monkeypatch.setattr(
        engine,
        "objective",
        lambda: orig_objective() + (1.0e9 if state["trial"] else 0.0),
    )
    history = refiner.run()
    assert history.reason_for_termination == MAX_TRIAL_ITERATIONS
    assert history.get_nrows() == 1
    assert list(
        refiner.get_experiments()[0].crystal.get_cell_parameter_sd()
    ) == pytest.approx(expected_sd, rel=1e-10)


def test_levmar_max_iterations_counts_only_accepted_steps(dials_data, monkeypatch):
    experiments, reflections = _single_sweep_inputs(dials_data)
    params = _make_params("LevMar", max_iterations=2)

    refiner = RefinerFactory.from_parameters_data_experiments(
        params, reflections.copy(), copy.deepcopy(experiments)
    )
    engine = refiner._refinery
    orig_build_up = engine.build_up
    orig_objective = engine.objective
    n_trials = {"n": 0}
    in_trial_eval = {"reject": False}

    def wrapped_build_up(objective_only=False):
        orig_build_up(objective_only=objective_only)
        if objective_only:
            n_trials["n"] += 1
        # Reject every odd trial (trials 1 and 3), accept trials 2 and 4
        in_trial_eval["reject"] = objective_only and (n_trials["n"] % 2 == 1)

    def wrapped_objective():
        val = orig_objective()
        if in_trial_eval["reject"]:
            return val + 1.0e9
        return val

    monkeypatch.setattr(engine, "build_up", wrapped_build_up)
    monkeypatch.setattr(engine, "objective", wrapped_objective)

    history = refiner.run()
    assert history.reason_for_termination == MAX_ITERATIONS
    assert n_trials["n"] == 4
    assert history.get_nrows() == 3


@pytest.mark.parametrize(
    "engine_name,sparse",
    [
        ("GaussNewton", False),
        ("LevMar", False),
        ("SparseLevMar", True),
    ],
)
def test_journaling_track_step_gradient_and_jacobian_structure(
    dials_data, tmp_path, engine_name, sparse
):
    experiments, reflections = _single_sweep_inputs(dials_data)
    params = _make_params(
        engine_name, sparse=sparse, fix_beam_detector=False, max_iterations=1
    )
    params.refinement.refinery.journal.track_step = True
    params.refinement.refinery.journal.track_gradient = True
    params.refinement.refinery.journal.track_jacobian_structure = True

    refiner = RefinerFactory.from_parameters_data_experiments(
        params, reflections.copy(), copy.deepcopy(experiments)
    )
    history = refiner.run()

    assert len(history["solution"]) == history.get_nrows()
    assert len(history["solution"][0]) == len(refiner._refinery.x)
    assert len(history["gradient"][0]) == len(refiner._refinery.x)
    assert len(history["jacobian_structure"][0]) == len(refiner._refinery.x)
    if not sparse:
        assert all(
            col["structural_zeroes"] == 0 for col in history["jacobian_structure"][0]
        )

    json_path = tmp_path / f"history_{engine_name}.json"
    history.to_json_file(json_path)
    reloaded = Journal.from_json_file(json_path)
    assert reloaded["solution"] == history["solution"]


def test_lbfgs_curvs_zero_matches(dials_data):
    experiments, reflections = _single_sweep_inputs(dials_data)
    lbfgs_params = _make_params("LBFGScurvs", fix_beam_detector=False)
    lbfgs_refiner = RefinerFactory.from_parameters_data_experiments(
        lbfgs_params, reflections.copy(), copy.deepcopy(experiments)
    )
    f, g, c = lbfgs_refiner._target.compute_functional_gradients_and_curvatures(
        flex.reflection_table()
    )
    assert f == 1.0e12
    assert len(g) == len(lbfgs_refiner._pred_param)
    assert len(c) == len(lbfgs_refiner._pred_param)


def test_sparse_gauss_newton_runs_cleanly(dials_data):
    experiments, reflections = _single_sweep_inputs(dials_data)
    sparse_params = _make_params("SparseLevMar", sparse=True, fix_beam_detector=False)
    sparse_refiner = RefinerFactory.from_parameters_data_experiments(
        sparse_params, reflections.copy(), copy.deepcopy(experiments)
    )
    gn_sparse = SparseGaussNewtonIterations(
        target=sparse_refiner._target,
        prediction_parameterisation=sparse_refiner._pred_param,
        max_iterations=1,
    )
    gn_sparse.run()
    assert gn_sparse.history.get_nrows() == 2
