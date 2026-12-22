"""
Tests for the constraints system used in refinement
"""

from __future__ import annotations

import logging
import shutil
import subprocess
from copy import deepcopy

import pytest

from dxtbx.model import Experiment, ExperimentList, PolychromaticBeam, Scan
from dxtbx.model.experiment_list import ExperimentListFactory
from libtbx import phil
from libtbx.test_utils import approx_equal
from scitbx import matrix, sparse

from dials.algorithms.refinement import (
    DialsRefineConfigError,
    DialsRefineRuntimeError,
    RefinerFactory,
)
from dials.algorithms.refinement.constraints import (
    ConstraintManager,
    ConstraintManagerFactory,
    EqualShiftConstraint,
    SparseConstraintManager,
)
from dials.algorithms.refinement.engine import Journal
from dials.algorithms.refinement.parameterisation.configure import (
    build_prediction_parameterisation,
)
from dials.algorithms.refinement.refiner import phil_scope as refiner_phil_scope
from dials.algorithms.refinement.reflection_manager import ReflectionManager
from dials.array_family import flex
from dials.command_line.refine import working_phil


def _load_multi_xds(dials_data, n_copies: int = 2):
    data_dir = dials_data("refinement_test_data")
    base_el = ExperimentListFactory.from_json_file(
        data_dir / "from-xds.json", check_format=False
    )
    base_rt = flex.reflection_table.from_file(data_dir / "from-xds-1000.pickle")

    el = deepcopy(base_el)
    rt = deepcopy(base_rt)
    for i in range(1, n_copies):
        el.append(deepcopy(base_el[0]))
        rti = deepcopy(base_rt)
        rti["id"] = rti["id"] + i
        rt.extend(rti)
    return el, rt


def test_contraints_manager_simple_test():
    x = flex.random_double(10)

    # constrain parameters 2 and 4 and 6, 7 and 8
    c1 = EqualShiftConstraint([1, 3], x)
    c2 = EqualShiftConstraint([5, 6, 7], x)

    cm = ConstraintManager([c1, c2], len(x))
    constrained_x = cm.constrain_parameters(x)

    # check the constrained parameters are as expected
    assert len(constrained_x) == 7
    assert constrained_x[5] == flex.mean(x.select([1, 3]))
    assert constrained_x[6] == flex.mean(x[5:8])

    # minimiser would modify the constrained parameters
    mod_constrained_x = constrained_x + 10.0

    # check the expanded parameters are as expected
    expanded = cm.expand_parameters(mod_constrained_x)
    assert x + 10.0 == expanded

    # make a matrix to exercise jacobian compaction
    j = flex.random_double(20 * 10)
    j.reshape(flex.grid(20, 10))

    # for constrained columns, elements that are non-zero in one column are
    # zero in the other columns. Enforce that in this example
    mask2 = flex.bool([True] * 10 + [False] * 10)
    mask4 = ~mask2
    col2 = j.matrix_copy_column(1)
    col2.set_selected(mask2, 0)
    j.matrix_paste_column_in_place(col2, 1)
    col4 = j.matrix_copy_column(3)
    col4.set_selected(mask4, 0)
    j.matrix_paste_column_in_place(col4, 3)

    mask6 = flex.bool([False] * 7 + [True] * 13)
    mask7 = mask6.reversed()
    mask8 = ~(mask6 & mask7)
    col6 = j.matrix_copy_column(5)
    col6.set_selected(mask6, 0)
    j.matrix_paste_column_in_place(col6, 5)
    col7 = j.matrix_copy_column(6)
    col7.set_selected(mask7, 0)
    j.matrix_paste_column_in_place(col7, 6)
    col8 = j.matrix_copy_column(7)
    col8.set_selected(mask8, 0)
    j.matrix_paste_column_in_place(col8, 7)

    cj = cm.constrain_jacobian(j)

    # check expected dimensions
    assert cj.all() == (20, 7)

    # check that the constrained columns are equal to sums of the relevant
    # columns in the original Jacobian
    tmp = j.matrix_copy_column(1) + j.matrix_copy_column(3)
    assert (cj.matrix_copy_column(5) == tmp).all_eq(True)

    tmp = j.matrix_copy_column(5) + j.matrix_copy_column(6) + j.matrix_copy_column(7)
    assert (cj.matrix_copy_column(6) == tmp).all_eq(True)

    # convert to a sparse matrix to exercise the sparse Jacobian compaction
    j2 = sparse.matrix(20, 10)
    mask = flex.bool(20, True)
    for i, c in enumerate(j2.cols()):
        c.set_selected(mask, j.matrix_copy_column(i))
    assert (j2.as_dense_matrix() == j).all_eq(True)

    cm2 = SparseConstraintManager([c1, c2], len(x))
    cj2 = cm2.constrain_jacobian(j2)

    # ensure dense and sparse calculations give the same result
    assert (cj2.as_dense_matrix() == cj).all_eq(True)

    # construct derivatives of the objective dL/dp from the Jacobian to test
    # constrain_gradient_vector. Here assume unit weights
    dL_dp = [sum(col.as_dense_vector()) for col in j2.cols()]
    constr_dL_dp = cm.constrain_gradient_vector(dL_dp)

    # check constrained values are equal to sums of relevant elements in the
    # original gradient vector
    assert constr_dL_dp[5] == pytest.approx(dL_dp[1] + dL_dp[3], abs=1e-12)
    assert constr_dL_dp[6] == pytest.approx(dL_dp[5] + dL_dp[6] + dL_dp[7], abs=1e-12)


def test_constrained_refinement(dials_data, tmp_path):
    """Test joint refinement where two detectors are constrained to enforce a
    differential distance (along the shared initial normal vector) of 1 mm."""
    el, rt = _load_multi_xds(dials_data, n_copies=2)

    # adjust the first detector distance by -0.5 mm and the second by +0.5 mm (1 mm apart)
    for expt, dz in zip(el, (0.5, -0.5)):
        panel = expt.detector[0]
        origin = panel.get_origin()
        panel.set_frame(
            panel.get_fast_axis(),
            panel.get_slow_axis(),
            origin[0:2] + (origin[2] + dz,),
        )

    el.as_json(tmp_path / "foo.expt")
    rt.as_file(tmp_path / "foo.refl")

    # Set up refinement, constraining the "Dist" parameter. We have to also
    # fix the tilt and twist type parameters to ensure this actually constrains
    # the distance between the models.
    result = subprocess.run(
        (
            shutil.which("dials.refine"),
            "foo.expt",
            "foo.refl",
            "history=history.json",
            "refinement.parameterisation.detector.constraints.parameter=Dist",
            "refinement.parameterisation.detector.fix_list=Tau2,Tau3",
            "refinement.reflections.outlier.algorithm=null",
            "scan_varying=False",
        ),
        cwd=tmp_path,
        capture_output=True,
    )
    assert result.returncode == 0 and not result.stderr

    # load refinement history
    history = Journal.from_json_file(tmp_path / "history.json")
    ref_exp = ExperimentListFactory.from_json_file(
        tmp_path / "refined.expt", check_format=False
    )

    # get parameter vector from the final step
    pvec = history["parameter_vector"][-1]

    # the constrained parameters have indices 0 and 4 in this case. Check they
    # are still exactly 1 mm apart
    assert pvec[0] == pvec[4] - 1.0

    # check also the refined distances remain 1 mm different
    det1, det2 = ref_exp.detectors()
    p1 = det1[0]
    p2 = det2[0]
    assert approx_equal(p2.get_distance() - p1.get_distance(), 1.0, eps=1e-6)


def test_constraint_factory_with_fixed_earlier_model(dials_data, caplog):
    """Fixing an earlier model must not shift constraint prefixes onto the wrong
    parameterisations, an unmatched id must warn and return None, and overlapping
    constraints must report the duplicated parameter name."""
    full_el, full_rt = _load_multi_xds(dials_data, n_copies=4)
    full_rt.set_flags(flex.bool(len(full_rt), True), full_rt.flags.predicted)

    # Fix Crystal1 completely, and constrain Phi1 between experiments 2 and 3 (Crystal3 & Crystal4)
    user_phil = phil.parse(
        """
refinement.parameterisation {
  scan_varying = False
  sparse = False
  crystal {
    orientation {
      fix_list = Crystal1
      constraints {
        id = 2 3
        parameter = Phi1
      }
    }
    unit_cell.fix_list = Crystal1
  }
}
"""
    )
    params = refiner_phil_scope.fetch(source=user_phil).extract()
    refman = ReflectionManager(full_rt, full_el)
    refman.finalise()
    pred_param = build_prediction_parameterisation(
        params.refinement.parameterisation, full_el, refman
    )
    cmf = ConstraintManagerFactory(params, pred_param)
    cm = cmf()
    assert cm is not None

    all_names = pred_param.get_param_names()
    constrained_names = [
        [all_names[i] for i in gp] for gp in cm.get_constrained_parameter_indices()
    ]
    assert constrained_names == [["Crystal3Phi1", "Crystal4Phi1"]]

    # An id targeting only the fixed Crystal1 (exp 0) logs a specific warning and returns None
    scope_fixed = params.refinement.parameterisation.crystal.orientation.constraints[0]
    scope_fixed.id = [0]
    with caplog.at_level(logging.WARNING):
        res = cmf.build_constraint(
            scope_fixed,
            pred_param.get_crystal_orientation_parameterisations(),
            "Crystal",
        )
    assert res is None
    assert "no free Crystal parameterisation matches experiment id(s) [0]" in (
        caplog.text
    )

    # Missing parameter name raises DialsRefineConfigError
    scope_fixed.parameter = None
    with pytest.raises(DialsRefineConfigError, match="parameter name"):
        cmf.build_constraint(
            scope_fixed,
            pred_param.get_crystal_orientation_parameterisations(),
            "Crystal",
        )

    # Overlapping constraints report the shared parameter name via factory (or index directly)
    dup_phil = phil.parse(
        """
refinement.parameterisation {
  scan_varying = False
  detector {
    constraints {
      parameter = Dist
    }
    constraints {
      id = 0 1
      parameter = Dist
    }
  }
}
"""
    )
    dup_params = refiner_phil_scope.fetch(source=dup_phil).extract()
    with pytest.raises(DialsRefineConfigError, match="Detector1Dist"):
        ConstraintManagerFactory(dup_params, pred_param)()

    x = flex.double(5, 1.0)
    with pytest.raises(DialsRefineConfigError, match=r"share the same parameter \(1\)"):
        ConstraintManager(
            [EqualShiftConstraint([0, 1], x), EqualShiftConstraint([1, 2], x)], 5
        )


def test_constraint_factory_fewer_than_two_parameters_returns_none(dials_data, caplog):
    """When every configured constraint matches fewer than two free parameters,
    ConstraintManagerFactory() logs a specific warning and returns None."""
    el, rt = _load_multi_xds(dials_data, n_copies=1)
    rt.set_flags(flex.bool(len(rt), True), rt.flags.predicted)

    user_phil = phil.parse(
        """
refinement.parameterisation {
  scan_varying = False
  detector.constraints.parameter = Dist
}
"""
    )
    params = refiner_phil_scope.fetch(source=user_phil).extract()
    refman = ReflectionManager(rt, el)
    refman.finalise()
    pred_param = build_prediction_parameterisation(
        params.refinement.parameterisation, el, refman
    )
    with caplog.at_level(logging.WARNING):
        result = ConstraintManagerFactory(params, pred_param)()
    assert result is None
    assert "Constraint on Dist" in caplog.text
    assert "matched 1 free parameter(s)" in caplog.text


def test_goniometer_constraints(dials_data):
    """goniometer.constraints must constrain matching goniometer parameters to
    shift equally during refinement."""
    el, rt = _load_multi_xds(dials_data, n_copies=2)

    # Perturb goniometer 1 and goniometer 2 by +0.2 deg and -0.4 deg around X
    rot1 = matrix.col((1, 0, 0)).axis_and_angle_as_r3_rotation_matrix(0.2, deg=True)
    rot2 = matrix.col((1, 0, 0)).axis_and_angle_as_r3_rotation_matrix(-0.4, deg=True)
    el[0].goniometer.set_setting_rotation(
        rot1 * matrix.sqr(el[0].goniometer.get_setting_rotation())
    )
    el[1].goniometer.set_setting_rotation(
        rot2 * matrix.sqr(el[1].goniometer.get_setting_rotation())
    )

    user_phil = phil.parse(
        """
refinement {
  parameterisation {
    scan_varying = False
    goniometer {
      fix = in_beam_plane
      constraints {
        parameter = Gamma2
      }
    }
  }
  reflections.outlier.algorithm = null
}
"""
    )
    params = working_phil.fetch(source=user_phil).extract()
    refiner = RefinerFactory.from_parameters_data_experiments(params, rt, el)
    history = refiner.run()

    names = refiner._pred_param.get_param_names()
    i1 = names.index("Goniometer1Gamma2")
    i2 = names.index("Goniometer2Gamma2")
    p0 = history["parameter_vector"][0]
    pf = history["parameter_vector"][-1]
    assert (pf[i1] - p0[i1]) == pytest.approx(pf[i2] - p0[i2], abs=1e-12)
    assert abs(pf[i1] - p0[i1]) > 1e-3


def test_constraints_with_dense_jacobian_and_sparse_restraints(dials_data):
    """Combining equal-shift constraints with unit-cell restraints when sparse=False
    must constrain both the dense observation Jacobian and sparse restraints Jacobian."""
    el, rt = _load_multi_xds(dials_data, n_copies=2)

    p2 = el[1].detector[0]
    p2.set_frame(
        p2.get_fast_axis(),
        p2.get_slow_axis(),
        p2.get_origin()[0:2] + (p2.get_origin()[2] - 1.0,),
    )

    uc = el[0].crystal.get_unit_cell().parameters()
    uc_str = " ".join(f"{v:.6f}" for v in uc)
    user_phil = phil.parse(
        f"""
refinement {{
  parameterisation {{
    scan_varying = False
    sparse = False
    detector {{
      fix_list = Tau2,Tau3
      constraints.parameter = Dist
    }}
    crystal.unit_cell.restraints.tie_to_target {{
      values = {uc_str}
      sigmas = 0.05 0.05 0.05 0 0 0
    }}
  }}
  reflections.outlier.algorithm = null
}}
"""
    )
    params = working_phil.fetch(source=user_phil).extract()
    refiner = RefinerFactory.from_parameters_data_experiments(params, rt, el)
    refiner.run()
    det1, det2 = refiner.get_experiments().detectors()
    assert (det2[0].get_distance() - det1[0].get_distance()) == pytest.approx(
        1.0, abs=1e-6
    )


def test_config_sparse_laue_and_tof(caplog):
    """config_sparse must resolve sparse=Auto/True to False (logging a warning for True)
    and reject engine=SparseLevMar for both multi-experiment Laue and ToF datasets."""
    laue_el = ExperimentList(
        [
            Experiment(beam=PolychromaticBeam()),
            Experiment(beam=PolychromaticBeam()),
        ]
    )
    tof_scan = Scan(
        (1, 5),
        {"time_of_flight": flex.double([1000.0, 2000.0, 3000.0, 4000.0, 5000.0])},
    )
    tof_el = ExperimentList(
        [
            Experiment(beam=PolychromaticBeam(), scan=tof_scan),
            Experiment(beam=PolychromaticBeam(), scan=tof_scan),
        ]
    )
    assert laue_el.all_laue()
    assert tof_el.all_tof()

    for poly_el in (laue_el, tof_el):
        auto_params = working_phil.extract()
        RefinerFactory.config_sparse(auto_params, poly_el)
        assert auto_params.refinement.parameterisation.sparse is False

        true_params = working_phil.extract()
        true_params.refinement.parameterisation.sparse = True
        caplog.clear()
        with caplog.at_level(logging.WARNING):
            RefinerFactory.config_sparse(true_params, poly_el)
        assert true_params.refinement.parameterisation.sparse is False
        assert "Sparse gradients are not implemented for Laue or ToF" in caplog.text

        bad_params = working_phil.extract()
        bad_params.refinement.refinery.engine = "SparseLevMar"
        with pytest.raises(DialsRefineConfigError, match="SparseLevMar"):
            RefinerFactory.config_sparse(bad_params, poly_el)


def test_constrained_refinement_journal_correlation(dials_data):
    """Parameter correlation matrices and Jacobian structure tracking must keep
    the full unconstrained parameter dimension and labels when constraints are active."""
    el, rt = _load_multi_xds(dials_data, n_copies=2)

    user_phil = phil.parse(
        """
refinement {
  parameterisation {
    scan_varying = False
    sparse = True
    detector {
      fix_list = Tau2,Tau3
      constraints.parameter = Dist
    }
  }
  refinery.journal {
    track_parameter_correlation = True
    track_jacobian_structure = True
  }
  reflections.outlier.algorithm = null
}
"""
    )
    params = working_phil.fetch(source=user_phil).extract()
    refiner = RefinerFactory.from_parameters_data_experiments(params, rt, el)
    history = refiner.run()

    expected_names = refiner._pred_param.get_param_names()
    # get_correlation_matrix_for_step (checked via mat.all()) and jstruct verify that
    # _jacobian kept all unconstrained columns rather than raising IndexError / truncating.
    corrmats, _ = refiner.get_parameter_correlation_matrix(history.get_nrows() - 1)
    for mat in corrmats.values():
        assert mat.all() == (len(expected_names), len(expected_names))

    jstruct = history["jacobian_structure"][-1]
    assert [entry["parameter"] for entry in jstruct] == expected_names


def test_constrained_levmar_indeterminate_rhs_parameter_names(dials_data, monkeypatch):
    """When normal equations have a zero RHS entry under active constraints,
    LevenbergMarquardtIterations._run_core must report the constrained parameter
    name (or unshifted unconstrained name) rather than misaligned names."""
    el, rt = _load_multi_xds(dials_data, n_copies=2)

    user_phil = phil.parse(
        """
refinement {
  parameterisation {
    scan_varying = False
    sparse = False
    detector {
      fix_list = Tau2,Tau3
      constraints.parameter = Dist
    }
  }
  refinery.engine = LevMar
  reflections.outlier.algorithm = null
}
"""
    )

    def run_with_zeroed_columns(col_names_to_zero):
        params = working_phil.fetch(source=user_phil).extract()
        refiner = RefinerFactory.from_parameters_data_experiments(
            params, deepcopy(rt), deepcopy(el)
        )
        all_names = refiner._pred_param.get_param_names()
        zero_cols = [all_names.index(n) for n in col_names_to_zero]
        orig_fn = refiner._target.compute_residuals_and_gradients

        def zeroed_compute(block=None):
            res, jac, weights = orig_fn(block)
            zero_vec = flex.double(jac.all()[0], 0.0)
            for col_idx in zero_cols:
                jac.matrix_paste_column_in_place(zero_vec, col_idx)
            return res, jac, weights

        monkeypatch.setattr(
            refiner._target, "compute_residuals_and_gradients", zeroed_compute
        )
        refiner.run()

    # 1. Zeroing the constrained pair reports the combined "A+B" name at the end of RHS
    with pytest.raises(
        DialsRefineRuntimeError,
        match=r"problematic parameters are Detector1Dist\+Detector2Dist\.",
    ):
        run_with_zeroed_columns(["Detector1Dist", "Detector2Dist"])

    # 2. Zeroing an unconstrained parameter after the constrained indices reports its
    # unshifted name (Detector2Shift1, not Detector1Tau1)
    with pytest.raises(
        DialsRefineRuntimeError,
        match=r"problematic parameters are Detector2Shift1\.",
    ):
        run_with_zeroed_columns(["Detector2Shift1"])
