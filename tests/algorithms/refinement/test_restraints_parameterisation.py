"""Tests for RestraintsParameterisation and associated classes used in refinement"""

from __future__ import annotations

import logging
import random
from copy import deepcopy

import pytest

from dxtbx.model import Crystal, Experiment, ExperimentList, ScanFactory
from dxtbx.model.experiment_list import ExperimentListFactory
from libtbx.phil import parse

from dials.algorithms.refinement import DialsRefineConfigError, RefinerFactory
from dials.algorithms.refinement.parameterisation.beam_parameters import (
    BeamParameterisation,
)
from dials.algorithms.refinement.parameterisation.crystal_parameters import (
    CrystalOrientationParameterisation,
    CrystalUnitCellParameterisation,
)
from dials.algorithms.refinement.parameterisation.detector_parameters import (
    DetectorParameterisationSinglePanel,
)
from dials.algorithms.refinement.parameterisation.prediction_parameters import (
    XYPhiPredictionParameterisation,
)
from dials.algorithms.refinement.refiner import phil_scope as refiner_phil_scope
from dials.algorithms.refinement.restraints import RestraintsParameterisation
from dials.algorithms.refinement.restraints.restraints import MeanUnitCellTie
from dials.array_family import flex

from . import geometry_phil
from .setup_geometry import Extract


def test_single_crystal_restraints_gradients():
    """Simple test with a single triclinic crystal restrained to a target unit cell"""

    from dxtbx.model.experiment_list import Experiment, ExperimentList

    from dials.algorithms.refinement.parameterisation.beam_parameters import (
        BeamParameterisation,
    )
    from dials.algorithms.refinement.parameterisation.crystal_parameters import (
        CrystalOrientationParameterisation,
        CrystalUnitCellParameterisation,
    )
    from dials.algorithms.refinement.parameterisation.detector_parameters import (
        DetectorParameterisationSinglePanel,
    )
    from dials.algorithms.refinement.parameterisation.prediction_parameters import (
        XYPhiPredictionParameterisation,
    )

    from . import geometry_phil
    from .setup_geometry import Extract

    overrides = """geometry.parameters.crystal.a.length.range = 10 50
  geometry.parameters.crystal.b.length.range = 10 50
  geometry.parameters.crystal.c.length.range = 10 50"""

    master_phil = parse(geometry_phil)

    models = Extract(master_phil, overrides)

    mydetector = models.detector
    mygonio = models.goniometer
    mycrystal = models.crystal
    mybeam = models.beam

    # Build a mock scan for a 72 degree sequence
    from dxtbx.model import ScanFactory

    sf = ScanFactory()
    myscan = sf.make_scan(
        image_range=(1, 720),
        exposure_times=0.1,
        oscillation=(0, 0.1),
        epochs=list(range(720)),
        deg=True,
    )

    # Create parameterisations of these models
    det_param = DetectorParameterisationSinglePanel(mydetector)
    s0_param = BeamParameterisation(mybeam, mygonio)
    xlo_param = CrystalOrientationParameterisation(mycrystal)
    xluc_param = CrystalUnitCellParameterisation(mycrystal)

    # Create an ExperimentList
    experiments = ExperimentList()
    experiments.append(
        Experiment(
            beam=mybeam,
            detector=mydetector,
            goniometer=mygonio,
            scan=myscan,
            crystal=mycrystal,
            imageset=None,
        )
    )

    # Build a prediction parameterisation
    pred_param = XYPhiPredictionParameterisation(
        experiments,
        detector_parameterisations=[det_param],
        beam_parameterisations=[s0_param],
        xl_orientation_parameterisations=[xlo_param],
        xl_unit_cell_parameterisations=[xluc_param],
    )

    # Build a restraints parameterisation
    rp = RestraintsParameterisation(
        detector_parameterisations=[det_param],
        beam_parameterisations=[s0_param],
        xl_orientation_parameterisations=[xlo_param],
        xl_unit_cell_parameterisations=[xluc_param],
    )

    # make a unit cell target
    sigma = 1.0
    uc = mycrystal.get_unit_cell().parameters()
    target_uc = [random.gauss(e, sigma) for e in uc]

    rp.add_restraints_to_target_xl_unit_cell(
        experiment_id=0, values=target_uc, sigma=[sigma] * 6
    )

    # get analytical values and gradients
    vals, grads, weights = rp.get_residuals_gradients_and_weights()
    assert len(vals) == rp.num_residuals

    # get finite difference gradients
    p_vals = pred_param.get_param_vals()
    deltas = [1.0e-7] * len(p_vals)

    fd_grad = []

    for i, delta in enumerate(deltas):
        val = p_vals[i]

        p_vals[i] -= delta / 2.0
        pred_param.set_param_vals(p_vals)

        rev_state, foo, bar = rp.get_residuals_gradients_and_weights()
        rev_state = flex.double(rev_state)

        p_vals[i] += delta
        pred_param.set_param_vals(p_vals)

        fwd_state, foo, bar = rp.get_residuals_gradients_and_weights()
        fwd_state = flex.double(fwd_state)

        p_vals[i] = val

        fd = (fwd_state - rev_state) / delta
        fd_grad.append(fd)

    # for comparison, fd_grad is a list of flex.doubles, each of which corresponds
    # to a column of the sparse matrix grads.
    for i, fd in enumerate(fd_grad):
        # extract dense column from the sparse matrix
        an = grads.col(i).as_dense_vector()

        assert an == pytest.approx(fd, abs=1e-5)


def test_two_triclinic_crystals():
    """Simple test with two triclinic crystals restrained to a target unit cell"""

    from dxtbx.model.experiment_list import Experiment, ExperimentList

    from dials.algorithms.refinement.parameterisation.beam_parameters import (
        BeamParameterisation,
    )
    from dials.algorithms.refinement.parameterisation.crystal_parameters import (
        CrystalOrientationParameterisation,
        CrystalUnitCellParameterisation,
    )
    from dials.algorithms.refinement.parameterisation.detector_parameters import (
        DetectorParameterisationSinglePanel,
    )

    #### Import model parameterisations
    from dials.algorithms.refinement.parameterisation.prediction_parameters import (
        XYPhiPredictionParameterisation,
    )

    from . import geometry_phil
    from .setup_geometry import Extract

    overrides = """geometry.parameters.crystal.a.length.range = 10 50
  geometry.parameters.crystal.b.length.range = 10 50
  geometry.parameters.crystal.c.length.range = 10 50"""

    master_phil = parse(geometry_phil)

    models = Extract(master_phil, overrides)

    mydetector = models.detector
    mygonio = models.goniometer
    mycrystal = models.crystal
    # duplicate the crystal
    from copy import deepcopy

    mycrystal2 = deepcopy(mycrystal)
    mybeam = models.beam

    # Build a mock scan for a 72 degree sequence
    from dxtbx.model import ScanFactory

    sf = ScanFactory()
    myscan = sf.make_scan(
        image_range=(1, 720),
        exposure_times=0.1,
        oscillation=(0, 0.1),
        epochs=list(range(720)),
        deg=True,
    )

    # Create parameterisations of these models
    det_param = DetectorParameterisationSinglePanel(mydetector)
    s0_param = BeamParameterisation(mybeam, mygonio)
    xlo_param = CrystalOrientationParameterisation(mycrystal)
    xluc_param = CrystalUnitCellParameterisation(mycrystal)
    xluc_param2 = CrystalUnitCellParameterisation(mycrystal2, experiment_ids=[1])

    # Create an ExperimentList with the crystal duplicated
    experiments = ExperimentList()
    experiments.append(
        Experiment(
            beam=mybeam,
            detector=mydetector,
            goniometer=mygonio,
            scan=myscan,
            crystal=mycrystal,
            imageset=None,
        )
    )
    experiments.append(
        Experiment(
            beam=mybeam,
            detector=mydetector,
            goniometer=mygonio,
            scan=myscan,
            crystal=mycrystal2,
            imageset=None,
        )
    )

    # Build a prediction parameterisation
    pred_param = XYPhiPredictionParameterisation(
        experiments,
        detector_parameterisations=[det_param],
        beam_parameterisations=[s0_param],
        xl_orientation_parameterisations=[xlo_param],
        xl_unit_cell_parameterisations=[xluc_param, xluc_param2],
    )

    # Build a restraints parameterisation
    rp = RestraintsParameterisation(
        detector_parameterisations=[det_param],
        beam_parameterisations=[s0_param],
        xl_orientation_parameterisations=[xlo_param],
        xl_unit_cell_parameterisations=[xluc_param, xluc_param2],
    )

    # make a unit cell target
    sigma = 1.0
    uc = mycrystal.get_unit_cell().parameters()
    target_uc = [random.gauss(e, sigma) for e in uc]

    rp.add_restraints_to_target_xl_unit_cell(
        experiment_id=0, values=target_uc, sigma=[sigma] * 6
    )
    rp.add_restraints_to_target_xl_unit_cell(
        experiment_id=1, values=target_uc, sigma=[sigma] * 6
    )

    # get analytical values and gradients
    vals, grads, weights = rp.get_residuals_gradients_and_weights()
    assert len(vals) == rp.num_residuals

    # get finite difference gradients
    p_vals = pred_param.get_param_vals()
    deltas = [1.0e-7] * len(p_vals)

    fd_grad = []

    for i, delta in enumerate(deltas):
        val = p_vals[i]

        p_vals[i] -= delta / 2.0
        pred_param.set_param_vals(p_vals)

        rev_state, foo, bar = rp.get_residuals_gradients_and_weights()
        rev_state = flex.double(rev_state)

        p_vals[i] += delta
        pred_param.set_param_vals(p_vals)

        fwd_state, foo, bar = rp.get_residuals_gradients_and_weights()
        fwd_state = flex.double(fwd_state)

        p_vals[i] = val

        fd = (fwd_state - rev_state) / delta
        fd_grad.append(fd)

    # for comparison, fd_grad is a list of flex.doubles, each of which corresponds
    # to a column of the sparse matrix grads.
    for i, fd in enumerate(fd_grad):
        # extract dense column from the sparse matrix
        an = grads.col(i).as_dense_vector()
        assert an == pytest.approx(fd, abs=1e-5)


def test_10_crystals_with_stills_parameterisation(dials_data):
    """Test with multiple crystals, and a stills refiner"""

    # The phil scope
    from dials.algorithms.refinement.refiner import phil_scope

    user_phil = parse(
        """
  refinement
  {
    parameterisation
    {
      crystal
      {
        unit_cell
        {
          restraints
          {
            tie_to_target
            {
              values=95,95,132,90,90,120
              sigmas=1,1,1,0,0,0
              id=0,1,2,3,4,5,6,7,8,9
            }
          }
        }
      }
    }
  }
  """
    )

    working_phil = phil_scope.fetch(source=user_phil)
    working_params = working_phil.extract()

    # use the multi stills test data
    data_dir = dials_data("refinement_test_data")
    experiments_path = data_dir / "multi_stills_combined.json"
    pickle_path = data_dir / "multi_stills_combined.pickle"

    experiments = ExperimentListFactory.from_json_file(
        experiments_path, check_format=False
    )
    reflections = flex.reflection_table.from_file(pickle_path)

    refiner = RefinerFactory.from_parameters_data_experiments(
        working_params, reflections, experiments
    )

    # hack to extract the objects needed from the Refiner
    rp = refiner._target._restraints_parameterisation
    pred_param = refiner._pred_param

    # get analytical values and gradients
    vals, grads, weights = rp.get_residuals_gradients_and_weights()
    assert len(vals) == rp.num_residuals

    # get finite difference gradients
    p_vals = pred_param.get_param_vals()
    deltas = [1.0e-7] * len(p_vals)

    fd_grad = []

    for i, delta in enumerate(deltas):
        val = p_vals[i]

        p_vals[i] -= delta / 2.0
        pred_param.set_param_vals(p_vals)

        rev_state, foo, bar = rp.get_residuals_gradients_and_weights()
        rev_state = flex.double(rev_state)

        p_vals[i] += delta
        pred_param.set_param_vals(p_vals)

        fwd_state, foo, bar = rp.get_residuals_gradients_and_weights()
        fwd_state = flex.double(fwd_state)

        p_vals[i] = val

        fd = (fwd_state - rev_state) / delta
        fd_grad.append(fd)

    # for comparison, fd_grad is a list of flex.doubles, each of which corresponds
    # to a column of the sparse matrix grads.
    pnames = pred_param.get_param_names()
    for i, (pname, fd) in enumerate(zip(pnames, fd_grad)):
        # extract dense column from the sparse matrix
        an = grads.col(i).as_dense_vector()

        # print pname
        # print list(an.round(6))
        # print list(fd.round(6))
        # print
        assert an == pytest.approx(fd, abs=1e-5)


def test_group_restraint_with_multiple_crystals_and_a_stills_refiner(dials_data):
    # The phil scope
    from dials.algorithms.refinement.refiner import phil_scope

    user_phil = parse(
        """
  refinement
  {
    parameterisation
    {
      crystal
      {
        unit_cell
        {
          restraints
          {
            tie_to_group
            {
              sigmas=1,0,2,0,0,0
            }
          }
        }
      }
    }
  }
  """
    )

    working_phil = phil_scope.fetch(source=user_phil)
    working_params = working_phil.extract()

    # use the multi stills test data
    data_dir = dials_data("refinement_test_data")
    experiments_path = data_dir / "multi_stills_combined.json"
    pickle_path = data_dir / "multi_stills_combined.pickle"

    experiments = ExperimentListFactory.from_json_file(
        experiments_path, check_format=False
    )
    reflections = flex.reflection_table.from_file(pickle_path)

    refiner = RefinerFactory.from_parameters_data_experiments(
        working_params, reflections, experiments
    )

    # hack to extract the objects needed from the Refiner
    rp = refiner._target._restraints_parameterisation
    pred_param = refiner._pred_param

    # get analytical values and gradients
    vals, grads, weights = rp.get_residuals_gradients_and_weights()
    assert len(vals) == rp.num_residuals

    # get finite difference gradients
    p_vals = pred_param.get_param_vals()
    deltas = [1.0e-7] * len(p_vals)

    fd_grad = []

    for i, delta in enumerate(deltas):
        val = p_vals[i]

        p_vals[i] -= delta / 2.0
        pred_param.set_param_vals(p_vals)

        rev_state, foo, bar = rp.get_residuals_gradients_and_weights()
        rev_state = flex.double(rev_state)

        p_vals[i] += delta
        pred_param.set_param_vals(p_vals)

        fwd_state, foo, bar = rp.get_residuals_gradients_and_weights()
        fwd_state = flex.double(fwd_state)

        p_vals[i] = val

        fd = (fwd_state - rev_state) / delta
        fd_grad.append(fd)

    # for comparison, fd_grad is a list of flex.doubles, each of which corresponds
    # to the gradients of the residuals wrt to a single parameter.
    pnames = pred_param.get_param_names()
    for i, (pname, fd) in enumerate(zip(pnames, fd_grad)):
        # extract dense column from the sparse matrix
        an = grads.col(i).as_dense_vector()

        # print pname
        # print list(an.round(6))
        # print list(fd.round(6))
        # print
        assert an == pytest.approx(fd, abs=1e-5)


def _make_shared_crystal_setup():
    models = Extract(parse(geometry_phil))
    scan = ScanFactory().make_scan(
        image_range=(1, 100),
        exposure_times=0.1,
        oscillation=(0, 0.1),
        epochs=list(range(100)),
        deg=True,
    )
    crystal1 = Crystal(
        (12.0, 0.0, 0.0), (0.1, 15.0, 0.0), (0.2, 0.3, 18.0), space_group_symbol="P 1"
    )
    crystal2 = Crystal(
        (12.4, 0.0, 0.0), (0.1, 14.7, 0.0), (0.2, 0.3, 18.3), space_group_symbol="P 1"
    )

    # Experiments 0 and 1 share crystal1; experiment 2 has crystal2
    experiments = ExperimentList(
        [
            Experiment(
                beam=models.beam,
                detector=models.detector,
                goniometer=models.goniometer,
                scan=deepcopy(scan),
                crystal=crystal1,
            ),
            Experiment(
                beam=models.beam,
                detector=models.detector,
                goniometer=models.goniometer,
                scan=deepcopy(scan),
                crystal=crystal1,
            ),
            Experiment(
                beam=models.beam,
                detector=models.detector,
                goniometer=models.goniometer,
                scan=deepcopy(scan),
                crystal=crystal2,
            ),
        ]
    )

    det_p = DetectorParameterisationSinglePanel(
        models.detector, experiment_ids=[0, 1, 2]
    )
    beam_p = BeamParameterisation(
        models.beam, models.goniometer, experiment_ids=[0, 1, 2]
    )
    xlo1 = CrystalOrientationParameterisation(crystal1, experiment_ids=[0, 1])
    xlo2 = CrystalOrientationParameterisation(crystal2, experiment_ids=[2])
    xluc1 = CrystalUnitCellParameterisation(crystal1, experiment_ids=[0, 1])
    xluc2 = CrystalUnitCellParameterisation(crystal2, experiment_ids=[2])

    pred_param = XYPhiPredictionParameterisation(
        experiments,
        detector_parameterisations=[det_p],
        beam_parameterisations=[beam_p],
        xl_orientation_parameterisations=[xlo1, xlo2],
        xl_unit_cell_parameterisations=[xluc1, xluc2],
    )
    rp = RestraintsParameterisation(
        detector_parameterisations=[det_p],
        beam_parameterisations=[beam_p],
        xl_orientation_parameterisations=[xlo1, xlo2],
        xl_unit_cell_parameterisations=[xluc1, xluc2],
    )
    return experiments, pred_param, rp, crystal1, xluc1, xluc2


def _make_mixed_symmetry_setup():
    # Crystal 0: tetragonal (a = b = 20, c = 30, 90, 90, 90) -> 2 free dimensions (a, c)
    c_tet = Crystal(
        (20.0, 0.0, 0.0), (0.0, 20.0, 0.0), (0.0, 0.0, 30.0), space_group_symbol="P 4"
    )
    # Crystal 1: triclinic (a != b != c) -> all 6 cell dimensions free
    c_tri = Crystal(
        (20.2, 0.0, 0.0), (0.3, 20.8, 0.0), (0.2, 0.4, 30.5), space_group_symbol="P 1"
    )
    xluc0 = CrystalUnitCellParameterisation(c_tet, experiment_ids=[0])
    xluc1 = CrystalUnitCellParameterisation(c_tri, experiment_ids=[1])
    experiments = ExperimentList([Experiment(crystal=c_tet), Experiment(crystal=c_tri)])
    pred_param = XYPhiPredictionParameterisation(
        experiments, xl_unit_cell_parameterisations=[xluc0, xluc1]
    )
    return pred_param, xluc0, xluc1


def test_group_restraint_deduplicates_shared_crystal_gradients():
    """tie_to_group must deduplicate multi-sweep shared crystals so residual counts
    and Jacobian columns match finite differences."""
    _, pred_param, rp, _, _, _ = _make_shared_crystal_setup()

    rp.add_restraints_to_group_xl_unit_cell("mean", "all", [0.1] * 6)
    # 2 distinct crystals * 6 cell parameters = 12 residuals (not 3 * 6 = 18)
    assert rp.num_residuals == 12

    vals, grads, _ = rp.get_residuals_gradients_and_weights()
    assert len(vals) == 12

    p_vals = pred_param.get_param_vals()
    delta = 1.0e-7
    for i in range(len(p_vals)):
        orig = p_vals[i]
        p_vals[i] = orig - 0.5 * delta
        pred_param.set_param_vals(p_vals)
        rev, _, _ = rp.get_residuals_gradients_and_weights()
        p_vals[i] = orig + 0.5 * delta
        pred_param.set_param_vals(p_vals)
        fwd, _, _ = rp.get_residuals_gradients_and_weights()
        p_vals[i] = orig
        pred_param.set_param_vals(p_vals)
        fd = (fwd - rev) / delta
        assert grads.col(i).as_dense_vector() == pytest.approx(fd, abs=1e-5)


def test_overlapping_restraints_rejected_and_shared_target_ids_deduplicated(caplog):
    """Overlapping tie_to_group/tie_to_target blocks on the same crystal are rejected,
    while listing both experiment IDs of a shared crystal in one tie_to_target block
    is deduplicated cleanly, and < 2 distinct free crystals logs an actionable warning."""
    _, pred_param, rp, crystal1, xluc1, _ = _make_shared_crystal_setup()
    rp.add_restraints_to_group_xl_unit_cell("mean", "all", [0.1] * 6)

    with pytest.raises(DialsRefineConfigError, match="already restrained"):
        rp.add_restraints_to_group_xl_unit_cell("mean", [0, 2], [0.1] * 6)
    with pytest.raises(DialsRefineConfigError, match="already restrained"):
        rp.add_restraints_to_target_xl_unit_cell(
            0, crystal1.get_unit_cell().parameters(), [0.1] * 6
        )

    # Single tie_to_target block listing both experiments (0 and 1) sharing crystal1 is deduplicated
    target_phil = parse(
        """
refinement.parameterisation.crystal.unit_cell.restraints.tie_to_target {
  values = 12 15 18 90 90 90
  sigmas = 0.1 0.1 0.1 0.1 0.1 0.1
  id = 0 1
}
"""
    )
    target_params = refiner_phil_scope.fetch(source=target_phil).extract()
    rp_target = RefinerFactory.config_restraints(
        target_params.refinement.parameterisation, pred_param
    )
    assert rp_target.num_residuals == 6

    # Group restraint with < 2 distinct free crystals logs experiment IDs and count
    rp_single = RestraintsParameterisation(xl_unit_cell_parameterisations=[xluc1])
    with caplog.at_level(logging.WARNING):
        rp_single.add_restraints_to_group_xl_unit_cell("mean", [0, 1], [0.1] * 6)
    assert rp_single.num_residuals == 0
    assert "[0, 1]" in caplog.text
    assert "matched 1 distinct" in caplog.text

    rp_empty = RestraintsParameterisation(xl_unit_cell_parameterisations=[])
    rp_empty.add_restraints_to_group_xl_unit_cell("mean", "all", [0.1] * 6)
    assert rp_empty.num_residuals == 0


def test_restraints_do_not_mutate_sigmas_or_id_across_crystals():
    """Symmetry-constrained zeroing of sigmas on a higher-symmetry crystal must
    not mutate tie.sigmas in-place and drop restraints on lower-symmetry crystals."""
    pred_param, _, _ = _make_mixed_symmetry_setup()

    user_phil = parse(
        """
refinement.parameterisation.crystal.unit_cell.restraints.tie_to_target {
  values = 20 20 30 90 90 90
  sigmas = 0.1 0.2 0.3 0.4 0.5 0.6
}
"""
    )
    params = refiner_phil_scope.fetch(source=user_phil).extract()
    rp = RefinerFactory.config_restraints(
        params.refinement.parameterisation, pred_param
    )
    tie = params.refinement.parameterisation.crystal.unit_cell.restraints.tie_to_target[
        0
    ]
    assert list(tie.sigmas) == [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
    assert tie.id is None
    # 2 residuals for tetragonal (a, c) + all 6 residuals for triclinic = 8
    assert rp.num_residuals == 8


def test_mean_unit_cell_tie_preserves_sigmas_and_formats_debug_log(caplog):
    """MeanUnitCellTie must not mutate input sigmas or overwrite equal_msg with fixed_msg."""
    _, xluc0, xluc1 = _make_mixed_symmetry_setup()
    sigmas = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
    rp_group = RestraintsParameterisation(xl_unit_cell_parameterisations=[xluc1, xluc0])
    with caplog.at_level(logging.DEBUG):
        rp_group.add_restraints_to_group_xl_unit_cell("mean", [1, 0], sigmas)
    assert sigmas == [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]
    assert "for the crystal in experiment 0 these are constrained to be equal" in (
        caplog.text
    )
    assert "experiment b" not in caplog.text


@pytest.mark.parametrize(
    "phil_str,expected_match",
    [
        (
            """
refinement.parameterisation.crystal.unit_cell.restraints.tie_to_target {
  sigmas = 0.1 0.2 0.3 0.4 0.5 0.6
}
""",
            "6 cell parameters",
        ),
        (
            """
refinement.parameterisation.crystal.unit_cell.restraints.tie_to_target {
  values = 20 20 30 90 90 90
}
""",
            "6 sigmas",
        ),
        (
            """
refinement.parameterisation.crystal.unit_cell.restraints.tie_to_group {
  target = median
}
""",
            "6 sigmas",
        ),
    ],
)
def test_config_restraints_rejects_missing_values_or_sigmas(phil_str, expected_match):
    pred_param, _, _ = _make_mixed_symmetry_setup()
    bad_params = refiner_phil_scope.fetch(source=parse(phil_str)).extract()
    with pytest.raises(DialsRefineConfigError, match=expected_match):
        RefinerFactory.config_restraints(
            bad_params.refinement.parameterisation, pred_param
        )


def test_all_symmetry_zeroed_restraints_warn_and_return_none(caplog):
    """Restraints whose non-zero sigmas all fall on symmetry-fixed parameters
    yield 0 residuals cleanly and log a warning when config_restraints drops all ties."""
    c1 = Crystal(
        (20.0, 0.0, 0.0), (0.0, 20.0, 0.0), (0.0, 0.0, 30.0), space_group_symbol="P 4"
    )
    c2 = Crystal(
        (20.5, 0.0, 0.0), (0.0, 20.5, 0.0), (0.0, 0.0, 30.5), space_group_symbol="P 4"
    )
    xluc1 = CrystalUnitCellParameterisation(c1, experiment_ids=[0])
    xluc2 = CrystalUnitCellParameterisation(c2, experiment_ids=[1])

    # SingleUnitCellTie with only angle sigmas on tetragonal crystal -> 0 active residuals
    rp_single = RestraintsParameterisation(xl_unit_cell_parameterisations=[xluc1])
    rp_single.add_restraints_to_target_xl_unit_cell(
        0, [20, 20, 30, 90, 90, 90], [0.0, 0.0, 0.0, 0.5, 0.5, 0.5]
    )
    assert rp_single.num_residuals == 0
    res, grads, weights = rp_single.get_residuals_gradients_and_weights()
    assert len(res) == 0 and grads.n_rows == 0 and len(weights) == 0

    # MeanUnitCellTie with only angle sigmas on tetragonal crystals -> 0 active residuals
    rp_group = RestraintsParameterisation(xl_unit_cell_parameterisations=[xluc1, xluc2])
    rp_group.add_restraints_to_group_xl_unit_cell(
        "mean", [0, 1], [0.0, 0.0, 0.0, 0.5, 0.5, 0.5]
    )
    assert rp_group.num_residuals == 0
    res, grads, weights = rp_group.get_residuals_gradients_and_weights()
    assert len(res) == 0 and grads.n_rows == 0 and len(weights) == 0

    # Direct MeanUnitCellTie with < 2 crystals raises ValueError
    with pytest.raises(ValueError, match="At least two crystals"):
        MeanUnitCellTie([xluc1], [0.1] * 6)

    # config_restraints logs a warning and returns None when all restraints reduce to 0 residuals
    experiments = ExperimentList([Experiment(crystal=c1), Experiment(crystal=c2)])
    pred_param = XYPhiPredictionParameterisation(
        experiments, xl_unit_cell_parameterisations=[xluc1, xluc2]
    )
    user_phil = parse(
        """
refinement.parameterisation.crystal.unit_cell.restraints.tie_to_group {
  sigmas = 0 0 0 0.5 0.5 0.5
}
"""
    )
    params = refiner_phil_scope.fetch(source=user_phil).extract()
    with caplog.at_level(logging.WARNING, logger="dials.algorithms.refinement.refiner"):
        result = RefinerFactory.config_restraints(
            params.refinement.parameterisation, pred_param
        )
    assert result is None
    assert "All requested unit cell restraints" in caplog.text
