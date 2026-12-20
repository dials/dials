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

    data_dir = dials_data("l_cysteine_dials_output")
    experiments = ExperimentList(
        ExperimentListFactory.from_json_file(
            data_dir / "indexed.expt", check_format=False
        )[0:1]
    )
    reflections = flex.reflection_table.from_file(data_dir / "indexed.refl")
    reflections = reflections.select(reflections["id"] == 0)
    del reflections["bbox"]

    rev_experiments = deepcopy(experiments)
    rev_reflections = reflections.copy()
    x_px, y_px, z_px = rev_reflections["xyzobs.px.value"].parts()
    exp = rev_experiments[0]
    _, osc_stop = exp.scan.get_oscillation_range()
    _, osc_width = exp.scan.get_oscillation()
    ar_start, ar_stop = exp.scan.get_array_range()
    exp.scan.set_oscillation((osc_stop, -osc_width))
    rev_reflections["xyzobs.px.value"] = flex.vec3_double(
        x_px, y_px, (ar_start + ar_stop) - z_px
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
