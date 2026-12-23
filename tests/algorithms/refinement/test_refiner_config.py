"""Test Refiners can be constructed with various configurations"""

from __future__ import annotations

from copy import deepcopy

import pytest

from dxtbx.model.experiment_list import ExperimentList, ExperimentListFactory
from libtbx import phil

from dials.algorithms.refinement import DialsRefineConfigError, RefinerFactory
from dials.algorithms.refinement.parameterisation.configure import (
    build_prediction_parameterisation,
)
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
    # Construction does not need all 300 crystals; the first 10 cover every panel
    experiments = ExperimentList(list(experiments)[:10])
    reflections = reflections.select(reflections["id"] < 10)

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


def test_trim_scans_to_observations_negative_oscillation():
    """Without shoeboxes, _trim_scans_to_observations must pad outward by 0.5 deg
    at both ends even when oscillation width is negative."""
    from dxtbx.model import Experiment, ExperimentList, Scan

    scan = Scan(image_range=(1, 200), oscillation=(20.0, -0.1))
    experiments = ExperimentList([Experiment(scan=scan)])

    # Observations span array indices 30..170 (angles 17.0 down to 3.0 deg)
    rt = flex.reflection_table()
    rt["id"] = flex.int(2, 0)
    rt["xyzobs.px.value"] = flex.vec3_double([(0.0, 0.0, 30.2), (0.0, 0.0, 169.8)])
    rt["xyzobs.mm.value"] = flex.vec3_double(
        [
            (0.0, 0.0, scan.get_angle_from_array_index(30.2, deg=False)),
            (0.0, 0.0, scan.get_angle_from_array_index(169.8, deg=False)),
        ]
    )

    trimmed = _trim_scans_to_observations(deepcopy(experiments), rt)
    r_start, r_stop = trimmed[0].scan.get_array_range()
    im_width = abs(scan.get_oscillation()[1])
    assert (30.2 - r_start) * im_width >= 0.5
    assert (r_stop - 169.8) * im_width >= 0.5

    osc_start, osc_stop = trimmed[0].scan.get_oscillation_range()
    assert scan.get_angle_from_array_index(r_start) == pytest.approx(osc_start)
    assert scan.get_angle_from_array_index(r_stop) == pytest.approx(osc_stop)


def test_scan_varying_refine_and_predict_negative_oscillation(dials_data):
    """End-to-end scan-varying refinement and predict_for_indexed must work on
    negative-oscillation scans and match the equivalent forward scan."""
    from dxtbx.model import ExperimentList

    from dials.command_line.refine import working_phil

    from . import reverse_scans_and_reflections

    data_dir = dials_data("l_cysteine_dials_output")
    experiments = ExperimentList(
        ExperimentListFactory.from_json_file(
            data_dir / "indexed.expt", check_format=False
        )[0:1]
    )
    reflections = flex.reflection_table.from_file(data_dir / "indexed.refl")
    reflections = reflections.select(reflections["id"] == 0)
    del reflections["bbox"]

    ar_start, ar_stop = experiments[0].scan.get_array_range()
    rev_experiments, rev_reflections = reverse_scans_and_reflections(
        experiments, reflections
    )

    params = working_phil.extract()
    params.refinement.parameterisation.scan_varying = True

    refiner_fwd = RefinerFactory.from_parameters_data_experiments(
        params, reflections.copy(), deepcopy(experiments)
    )
    refiner_fwd.run()
    refiner_rev = RefinerFactory.from_parameters_data_experiments(
        params, rev_reflections.copy(), deepcopy(rev_experiments)
    )
    refiner_rev.run()

    assert refiner_rev.rmsds() == pytest.approx(refiner_fwd.rmsds(), rel=1e-3)

    c_fwd = refiner_fwd.get_experiments()[0].crystal
    c_rev = refiner_rev.get_experiments()[0].crystal
    nsp = c_fwd.num_scan_points
    for i in range(nsp):
        assert c_rev.get_A_at_scan_point(nsp - 1 - i) == pytest.approx(
            c_fwd.get_A_at_scan_point(i), abs=1e-4
        )

    pred_fwd = refiner_fwd.predict_for_indexed()
    pred_rev = refiner_rev.predict_for_indexed()
    sel_pred_fwd = pred_fwd.get_flags(pred_fwd.flags.predicted)
    sel_pred_rev = pred_rev.get_flags(pred_rev.flags.predicted)
    assert list(sel_pred_rev) == list(sel_pred_fwd)
    assert sel_pred_rev.count(True) > 0

    for col_fwd, col_rev in zip(
        pred_fwd["xyzcal.mm"].select(sel_pred_fwd).parts(),
        pred_rev["xyzcal.mm"].select(sel_pred_rev).parts(),
    ):
        assert list(col_rev) == pytest.approx(list(col_fwd), abs=2e-2)
    z_cal_fwd = pred_fwd["xyzcal.px"].select(sel_pred_fwd).parts()[2]
    z_cal_rev = pred_rev["xyzcal.px"].select(sel_pred_rev).parts()[2]
    assert list(z_cal_rev) == pytest.approx(
        list((ar_start + ar_stop) - z_cal_fwd), abs=0.2
    )


def test_fix_list_replaces_fix_all(dials_data):
    """A fix_list replaces, rather than adds to, the fixing done by fix=all (or
    crystal.fix=cell etc.), so parameters it does not match are refined. This is
    long-standing behaviour that user processing relies on (e.g. dials.stills_process
    defaults to detector.fix=all and is used with detector.fix_list=...), so keep it."""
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
    # Only the parameters named in each fix_list are fixed
    assert pred_param.get_param_names() == [
        "Detector1Shift1",
        "Detector1Shift2",
        "Detector1Tau1",
        "Detector1Tau2",
        "Detector1Tau3",
        "Beam1Mu2",
        "Beam1nu",
        "Crystal1Phi2",
        "Crystal1Phi3",
        "Crystal1g_param_1",
        "Goniometer1Gamma2",
    ]


def test_mixed_single_and_multi_panel_detectors_automatic(dials_data):
    """detector.panels=automatic must resolve per detector without mutating
    options.detector.panels in-place and failing on a second detector."""
    from dxtbx.model import Detector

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
