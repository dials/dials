"""Test Refiners can be constructed with various configurations"""

from __future__ import annotations

from copy import deepcopy

import pytest

from dxtbx.model.experiment_list import ExperimentListFactory
from libtbx import phil

from dials.algorithms.refinement import DialsRefineConfigError, RefinerFactory
from dials.algorithms.refinement.refiner import _trim_scans_to_observations, phil_scope
from dials.array_family import flex
from dials.util.slice import slice_reflections


@pytest.mark.parametrize(
    "detector_parameterisation_choice",
    ["automatic", "single", "multiple", "hierarchical"],
)
def test_multi_panel_parameterisations(dials_data, detector_parameterisation_choice):
    data_dir = dials_data("iterative_cspad_refinement")
    exp_file = data_dir / "cspad_refined_experiments_step6_level2_300.json"
    ref_file = data_dir / "cspad_reflections_step7_300.pickle"

    reflections = flex.reflection_table.from_file(ref_file)
    experiments = ExperimentListFactory.from_json_file(exp_file, check_format=False)

    # Set refinement parameters
    params = phil_scope.fetch(source=phil.parse("")).extract()
    params.refinement.parameterisation.detector.panels = (
        detector_parameterisation_choice
    )

    # Construct refiner

    if detector_parameterisation_choice == "single":
        with pytest.raises(DialsRefineConfigError):
            # Cannot create a single panel parameterisation for a multi-panel detector
            RefinerFactory.from_parameters_data_experiments(
                params, reflections, experiments
            )
    else:
        refiner = RefinerFactory.from_parameters_data_experiments(
            params, reflections, experiments
        )
        assert refiner.experiment_type == "stills"


def test_trim_scans_to_observations(dials_data):
    # Use 4 scan data for this test
    data_dir = dials_data("l_cysteine_dials_output")
    experiments = ExperimentListFactory.from_json_file(
        data_dir / "indexed.expt", check_format=False
    )
    reflections = flex.reflection_table.from_file(data_dir / "indexed.refl")

    # Check the image and oscillation range are what we expect
    image_ranges = [e.scan.get_image_range() for e in experiments]
    osc_ranges = [e.scan.get_oscillation_range() for e in experiments]
    for a, b in zip(image_ranges, [(1, 1700), (1, 1700), (1, 1700), (1, 1800)]):
        assert a == b
    for a, b in zip(
        osc_ranges, [(-145.0, 25.0), (-145.0, 25.0), (-145.0, 25.0), (0.0, 180.0)]
    ):
        assert a == pytest.approx(b)

    # If image range unchanged, nothing should happen
    trim_expt = _trim_scans_to_observations(deepcopy(experiments), reflections)
    new_im_ranges = [e.scan.get_image_range() for e in trim_expt]
    for a, b in zip(image_ranges, new_im_ranges):
        assert a == b

    # Slice 20 images off head and tail
    sliced_ranges = [(r[0] + 20, r[1] - 20) for r in image_ranges]
    sliced = slice_reflections(reflections, sliced_ranges)

    # Now trimmed scans should have array ranges equal to their min, max
    # shoebox z coords
    trim_expt = _trim_scans_to_observations(deepcopy(experiments), sliced)
    new_array_ranges = [e.scan.get_array_range() for e in trim_expt]

    for i, e in enumerate(trim_expt):
        refs = sliced.select(sliced["id"] == i)
        bb = refs["shoebox"].bounding_boxes()
        z_min, z_max = bb.parts()[4:]
        assert new_array_ranges[i] == (min(z_min), max(z_max))

    # Oscillation ranges should be trimmed so that the associated angle is the
    # same in the original and trimmed scans
    new_osc_ranges = [e.scan.get_oscillation_range() for e in trim_expt]
    for exp, r1, r2 in zip(experiments, new_array_ranges, new_osc_ranges):
        assert exp.scan.get_angle_from_array_index(r1[0]) == pytest.approx(r2[0])
        assert exp.scan.get_angle_from_array_index(r1[1]) == pytest.approx(r2[1])

    # Now delete shoebox data. Trimmed scans will be wider than the observed
    # range by >0.5 deg at each end
    del sliced["shoebox"]
    trim_expt = _trim_scans_to_observations(deepcopy(experiments), sliced)
    new_array_ranges = [e.scan.get_array_range() for e in trim_expt]

    for i, e in enumerate(trim_expt):
        refs = sliced.select(sliced["id"] == i)
        z = refs["xyzobs.px.value"].parts()[2]
        im_width = e.scan.get_oscillation()[1]
        assert ((min(z) - new_array_ranges[i][0]) / im_width) > 0.5
        assert ((new_array_ranges[i][1] - max(z)) / im_width) > 0.5

    # Oscillation ranges should be trimmed so that the associated angle is the
    # same in the original and trimmed scans
    new_osc_ranges = [e.scan.get_oscillation_range() for e in trim_expt]
    for exp, r1, r2 in zip(experiments, new_array_ranges, new_osc_ranges):
        assert exp.scan.get_angle_from_array_index(r1[0]) == pytest.approx(r2[0])
        assert exp.scan.get_angle_from_array_index(r1[1]) == pytest.approx(r2[1])


def test_fix_list_does_not_unfix_parameters_already_fixed_by_fix(dials_data):
    """Combining fix=... (including default goniometer.fix=all) with fix_list=...
    must not unfix parameters already fixed by fix=..."""
    from dials.algorithms.refinement.parameterisation.configure import (
        build_prediction_parameterisation,
    )

    data_dir = dials_data("refinement_test_data")
    experiments = ExperimentListFactory.from_json_file(
        data_dir / "from-xds.json", check_format=False
    )

    user_phil = phil.parse(
        """
refinement.parameterisation {
  scan_varying = False
  beam {
    fix = all
    fix_list = Mu1
  }
  crystal {
    fix = cell
    unit_cell.fix_list = g_param_0
    orientation.fix_list = Phi1
  }
  detector {
    fix = all
    fix_list = Dist
  }
  goniometer {
    fix = all
    fix_list = Gamma1
  }
}
"""
    )
    params = phil_scope.fetch(source=user_phil).extract()
    pred_param = build_prediction_parameterisation(
        params.refinement.parameterisation, experiments, None
    )
    # Only Crystal1Phi2 and Crystal1Phi3 should remain free
    assert pred_param.get_param_names() == ["Crystal1Phi2", "Crystal1Phi3"]


def test_mixed_single_and_multi_panel_detectors_automatic(dials_data):
    """detector.panels=automatic must resolve per detector without mutating
    options.detector.panels in-place and failing on a second detector."""
    from dxtbx.model import Detector

    from dials.algorithms.refinement.parameterisation.configure import (
        build_prediction_parameterisation,
    )
    from dials.algorithms.refinement.parameterisation.detector_parameters import (
        DetectorParameterisationHierarchical,
        DetectorParameterisationSinglePanel,
    )

    from .test_multi_panel_detector_parameterisation import make_panel_in_array

    data_dir = dials_data("refinement_test_data")
    experiments = ExperimentListFactory.from_json_file(
        data_dir / "from-xds.json", check_format=False
    )
    e2 = deepcopy(experiments[0])
    multi_det = Detector()
    for x in range(2):
        multi_det.add_panel(make_panel_in_array((x, 0), experiments[0].detector[0]))
    e2.detector = multi_det
    experiments.append(e2)

    params = phil_scope.fetch(
        source=phil.parse("refinement.parameterisation.scan_varying=False")
    ).extract()
    assert params.refinement.parameterisation.detector.panels == "automatic"

    pred_param = build_prediction_parameterisation(
        params.refinement.parameterisation, experiments, None
    )
    assert params.refinement.parameterisation.detector.panels == "automatic"
    det_params = pred_param.get_detector_parameterisations()
    assert isinstance(det_params[0], DetectorParameterisationSinglePanel)
    assert isinstance(det_params[1], DetectorParameterisationHierarchical)


def test_string_sel_index_bounds_and_digit_boundaries():
    """string_sel must not fall through out-of-range integer indices to substring
    matching, accept negative indices, or match multi-digit suffixes like Crystal10
    when given Crystal1."""
    from dials.algorithms.refinement.refinement_helpers import string_sel

    # Out-of-range index "3" on a 3-parameter Crystal3 must select nothing, not all of Crystal3
    names = ["g_param_0", "g_param_1", "g_param_2"]
    assert string_sel(["3"], names, prefix="Crystal3") == [False, False, False]
    assert string_sel(["-1"], names, prefix="Crystal3") == [False, False, False]
    assert string_sel(["1"], names, prefix="Crystal3") == [False, True, False]

    # "Crystal1" must match Crystal1* but not Crystal10*
    assert string_sel(["Crystal1"], names, prefix="Crystal1") == [True, True, True]
    assert string_sel(["Crystal1"], names, prefix="Crystal10") == [False, False, False]

    # "Group1" must match Group1* but not Group10*; stem "Tau" must still match Tau1..3
    det_names = [
        "Group1Dist",
        "Group1Tau1",
        "Group1Tau2",
        "Group10Dist",
        "Group10Tau1",
    ]
    assert string_sel(["Group1"], det_names, prefix="Detector1") == [
        True,
        True,
        True,
        False,
        False,
    ]
    assert string_sel(["Tau"], det_names, prefix="Detector1") == [
        False,
        True,
        True,
        False,
        True,
    ]

    # Scan-varying sample indices in correlation col_select: _sample1 must not match _sample10
    sv_names = ["Crystal1Phi1_sample1", "Crystal1Phi1_sample10"]
    assert string_sel(["Crystal1Phi1_sample1"], sv_names) == [True, False]
