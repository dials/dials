"""
Tests for the constraints system used in refinement
"""

from __future__ import annotations

import shutil
import subprocess
from copy import deepcopy

import pytest

from dxtbx.model.experiment_list import ExperimentListFactory
from libtbx.test_utils import approx_equal
from scitbx import sparse

from dials.algorithms.refinement.constraints import (
    ConstraintManager,
    EqualShiftConstraint,
    SparseConstraintManager,
)
from dials.algorithms.refinement.engine import Journal
from dials.array_family import flex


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
    differential distance (along the shared initial normal vector) of 1 mm.
    This test can be constructed on the fly from data already in
    dials_data"""

    # use the 'centroid' data for this test. The 'regularized' experiments are
    # useful because the detector has fast and slow exactly aligned with X, -Y
    # so the distance is exactly along the normal vector and can be altered
    # directly by changing the Z component of the origin vector
    data_dir = dials_data("refinement_test_data")
    experiments_path = data_dir / "from-xds.json"
    pickle_path = data_dir / "from-xds-1000.pickle"

    # load the experiments and spots
    el = ExperimentListFactory.from_json_file(experiments_path, check_format=False)
    rt = flex.reflection_table.from_file(pickle_path)

    # adjust the detector distance by -0.5 mm
    detector = el[0].detector
    panel = detector[0]
    fast = panel.get_fast_axis()
    slow = panel.get_slow_axis()
    origin = panel.get_origin()
    panel.set_frame(fast, slow, origin[0:2] + (origin[2] + 0.5,))

    # duplicate the experiment and adjust distance by +1 mm
    e2 = deepcopy(el[0])
    detector = e2.detector
    panel = detector[0]
    fast = panel.get_fast_axis()
    slow = panel.get_slow_axis()
    origin = panel.get_origin()
    panel.set_frame(fast, slow, origin[0:2] + (origin[2] - 1.0,))

    # append to the experiment list and write out
    el.append(e2)
    el.as_json(tmp_path / "foo.expt")

    # duplicate the reflections and increment the experiment id
    rt2 = deepcopy(rt)
    rt2["id"] = rt2["id"] + 1

    # concatenate reflections and write out
    rt.extend(rt2)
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


def test_constraint_factory_with_fixed_earlier_model(dials_data):
    """Fixing an earlier model must not shift constraint prefixes onto the wrong
    parameterisations, and an unmatched id must not match all models."""
    from libtbx import phil

    from dials.algorithms.refinement import DialsRefineConfigError
    from dials.algorithms.refinement.constraints import ConstraintManagerFactory
    from dials.algorithms.refinement.parameterisation.configure import (
        build_prediction_parameterisation,
    )
    from dials.algorithms.refinement.refiner import phil_scope as refiner_phil_scope
    from dials.algorithms.refinement.reflection_manager import ReflectionManager

    data_dir = dials_data("refinement_test_data")
    el = ExperimentListFactory.from_json_file(
        data_dir / "from-xds.json", check_format=False
    )
    rt = flex.reflection_table.from_file(data_dir / "from-xds-1000.pickle")
    rt.set_flags(flex.bool(len(rt), True), rt.flags.predicted)

    # Build 4 experiments with 4 distinct crystals
    full_el = deepcopy(el)
    full_rt = deepcopy(rt)
    for i in range(1, 4):
        full_el.append(deepcopy(el[0]))
        rti = deepcopy(rt)
        rti["id"] = rti["id"] + i
        full_rt.extend(rti)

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

    # An id targeting only the fixed Crystal1 (exp 0) must return None, not match everything
    scope_fixed = params.refinement.parameterisation.crystal.orientation.constraints[0]
    scope_fixed.id = [0]
    assert (
        cmf.build_constraint(
            scope_fixed,
            pred_param.get_crystal_orientation_parameterisations(),
            "Crystal",
        )
        is None
    )

    # Missing parameter name and overlapping constraints must raise DialsRefineConfigError
    scope_fixed.parameter = None
    with pytest.raises(DialsRefineConfigError, match="parameter name"):
        cmf.build_constraint(
            scope_fixed,
            pred_param.get_crystal_orientation_parameterisations(),
            "Crystal",
        )

    x = flex.double(5, 1.0)
    with pytest.raises(DialsRefineConfigError, match="share the same parameter"):
        ConstraintManager(
            [EqualShiftConstraint([0, 1], x), EqualShiftConstraint([1, 2], x)], 5
        )


def test_constraint_factory_fewer_than_two_parameters_returns_none(dials_data):
    """When every configured constraint matches fewer than two free parameters,
    ConstraintManagerFactory() must return None rather than crashing."""
    from libtbx import phil

    from dials.algorithms.refinement.constraints import ConstraintManagerFactory
    from dials.algorithms.refinement.parameterisation.configure import (
        build_prediction_parameterisation,
    )
    from dials.algorithms.refinement.refiner import phil_scope as refiner_phil_scope
    from dials.algorithms.refinement.reflection_manager import ReflectionManager

    data_dir = dials_data("refinement_test_data")
    el = ExperimentListFactory.from_json_file(
        data_dir / "from-xds.json", check_format=False
    )
    rt = flex.reflection_table.from_file(data_dir / "from-xds-1000.pickle")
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
    assert ConstraintManagerFactory(params, pred_param)() is None


def test_goniometer_constraints(dials_data):
    """goniometer.constraints must constrain matching goniometer parameters to
    shift equally during refinement."""
    from libtbx import phil
    from scitbx import matrix

    from dials.algorithms.refinement import RefinerFactory
    from dials.command_line.refine import working_phil

    data_dir = dials_data("refinement_test_data")
    el = ExperimentListFactory.from_json_file(
        data_dir / "from-xds.json", check_format=False
    )
    rt = flex.reflection_table.from_file(data_dir / "from-xds-1000.pickle")

    # Perturb goniometer 1 and goniometer 2 by +0.2 deg and -0.4 deg around X
    rot1 = matrix.col((1, 0, 0)).axis_and_angle_as_r3_rotation_matrix(0.2, deg=True)
    rot2 = matrix.col((1, 0, 0)).axis_and_angle_as_r3_rotation_matrix(-0.4, deg=True)
    e2 = deepcopy(el[0])
    el[0].goniometer.set_setting_rotation(
        rot1 * matrix.sqr(el[0].goniometer.get_setting_rotation())
    )
    e2.goniometer.set_setting_rotation(
        rot2 * matrix.sqr(e2.goniometer.get_setting_rotation())
    )
    el.append(e2)

    rt2 = deepcopy(rt)
    rt2["id"] = rt2["id"] + 1
    rt.extend(rt2)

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
    must constrain both the dense observation Jacobian and sparse restraints Jacobian,
    and config_sparse must keep Laue/ToF datasets non-sparse."""
    from dxtbx.model import Experiment, ExperimentList, PolychromaticBeam
    from libtbx import phil

    from dials.algorithms.refinement import DialsRefineConfigError, RefinerFactory
    from dials.command_line.refine import working_phil

    data_dir = dials_data("refinement_test_data")
    el = ExperimentListFactory.from_json_file(
        data_dir / "from-xds.json", check_format=False
    )
    rt = flex.reflection_table.from_file(data_dir / "from-xds-1000.pickle")

    e2 = deepcopy(el[0])
    p2 = e2.detector[0]
    p2.set_frame(
        p2.get_fast_axis(),
        p2.get_slow_axis(),
        p2.get_origin()[0:2] + (p2.get_origin()[2] - 1.0,),
    )
    el.append(e2)
    rt2 = deepcopy(rt)
    rt2["id"] = rt2["id"] + 1
    rt.extend(rt2)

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

    # Multi-experiment Laue must resolve sparse=Auto to False and reject SparseLevMar
    laue_el = ExperimentList(
        [
            Experiment(beam=PolychromaticBeam()),
            Experiment(beam=PolychromaticBeam()),
        ]
    )
    auto_params = working_phil.extract()
    RefinerFactory.config_sparse(auto_params, laue_el)
    assert auto_params.refinement.parameterisation.sparse is False

    bad_params = working_phil.extract()
    bad_params.refinement.refinery.engine = "SparseLevMar"
    with pytest.raises(DialsRefineConfigError, match="SparseLevMar"):
        RefinerFactory.config_sparse(bad_params, laue_el)


def test_constrained_refinement_journal_correlation(dials_data):
    """Parameter correlation matrices and Jacobian structure tracking must keep
    the full unconstrained parameter dimension and labels when constraints are active."""
    from libtbx import phil

    from dials.algorithms.refinement import RefinerFactory
    from dials.command_line.refine import working_phil

    data_dir = dials_data("refinement_test_data")
    el = ExperimentListFactory.from_json_file(
        data_dir / "from-xds.json", check_format=False
    )
    rt = flex.reflection_table.from_file(data_dir / "from-xds-1000.pickle")

    e2 = deepcopy(el[0])
    el.append(e2)
    rt2 = deepcopy(rt)
    rt2["id"] = rt2["id"] + 1
    rt.extend(rt2)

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
    corrmats, labels = refiner.get_parameter_correlation_matrix(history.get_nrows() - 1)
    assert labels == expected_names
    for mat in corrmats.values():
        assert mat.all() == (len(expected_names), len(expected_names))

    jstruct = history["jacobian_structure"][-1]
    assert [entry["parameter"] for entry in jstruct] == expected_names

    cm = refiner._refinery._constr_manager
    cnames = cm.constrain_parameter_names(expected_names)
    assert len(cnames) == len(expected_names) - 1
    assert cnames[-1] == "Detector1Dist+Detector2Dist"
