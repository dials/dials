from __future__ import annotations

import math

import pytest

from dxtbx.model.experiment_list import ExperimentListFactory

from dials.algorithms.refinement.refinement_helpers import ordered_oscillation_range
from dials.algorithms.refinement.reflection_manager import ReflectionManager
from dials.array_family import flex

from . import reverse_scans_and_reflections


def test_scan_margin(dials_data):
    # Use 4 scan data for this test
    data_dir = dials_data("l_cysteine_dials_output")
    experiments = ExperimentListFactory.from_json_file(
        data_dir / "indexed.expt", check_format=False
    )
    reflections = flex.reflection_table.from_file(data_dir / "indexed.refl")
    orig_phi = reflections["xyzobs.mm.value"].parts()[2]

    # Reflection Manager works on predictions, but this dataset has none, so
    # need to set the predictions flag
    reflections.set_flags(
        flex.bool(len(reflections), True), reflections.flags.predicted
    )

    # Create a reflection manager without trimming scan margins
    refman = ReflectionManager(reflections, experiments)
    refman.finalise()
    refs1 = refman.get_matches()
    phi1 = refs1["xyzobs.mm.value"].parts()[2]

    # Create a reflection manager with 1 degree width scan margins
    margin = 1.0
    refman2 = ReflectionManager(reflections, experiments, scan_margin=margin)
    refman2.finalise()
    refs2 = refman2.get_matches()
    phi2 = refs2["xyzobs.mm.value"].parts()[2]

    # Check zero scan margins do not trim
    assert min(orig_phi) == min(phi1)
    assert max(orig_phi) == max(phi1)

    # Check 1 degree scan margin trims approximately 1 degree
    assert min(phi2) == pytest.approx(min(phi1) + math.radians(margin), abs=1e-3)
    assert max(phi2) == pytest.approx(max(phi1) - math.radians(margin), abs=1e-3)


def test_block_calculator_per_width_negative_oscillation():
    """BlockCalculator.per_width must assign increasing blocks and positive
    block_centre array indices when a scan has negative oscillation width."""
    from dxtbx.model import Experiment, ExperimentList, Scan

    from dials.algorithms.refinement.reflection_manager import BlockCalculator

    # Forward 0 -> 10 deg (100 images of +0.1 deg) vs reverse 10 -> 0 deg (-0.1 deg)
    scan_fwd = Scan(image_range=(1, 100), oscillation=(0.0, 0.1))
    scan_rev = Scan(image_range=(1, 100), oscillation=(10.0, -0.1))

    angles_deg = [0.2, 2.5, 5.1, 7.8, 9.9]
    rt_fwd = flex.reflection_table()
    rt_fwd["id"] = flex.int(len(angles_deg), 0)
    rt_fwd["xyzobs.mm.value"] = flex.vec3_double(
        [(0.0, 0.0, math.radians(a)) for a in angles_deg]
    )

    # Mirror angles (10 - a) sit at the exact same 0-based array positions on scan_rev
    rt_rev = flex.reflection_table()
    rt_rev["id"] = flex.int(len(angles_deg), 0)
    rt_rev["xyzobs.mm.value"] = flex.vec3_double(
        [(0.0, 0.0, math.radians(10.0 - a)) for a in angles_deg]
    )

    rt_fwd = BlockCalculator(
        ExperimentList([Experiment(scan=scan_fwd)]), rt_fwd
    ).per_width(2.0, deg=True)
    rt_rev = BlockCalculator(
        ExperimentList([Experiment(scan=scan_rev)]), rt_rev
    ).per_width(2.0, deg=True)

    assert list(rt_rev["block"]) == list(rt_fwd["block"])
    assert len(set(rt_rev["block"])) > 1
    assert list(rt_rev["block_centre"]) == pytest.approx(list(rt_fwd["block_centre"]))


def test_valid_scan_angles_full_turn_negative_oscillation():
    """ReflectionManager must accept reflections across a >= 360-degree reverse
    scan (where dxtbx Scan.is_angle_valid checks range[1] - range[0] >= 2*pi,
    which is negative and rejects every angle)."""
    from dxtbx.model import Beam, Experiment, ExperimentList, Goniometer, Scan

    beam = Beam((0.0, 0.0, 1.0), 1.0)
    goniometer = Goniometer((1.0, 0.0, 0.0))
    # 360-degree reverse scan from +180 deg down to -180 deg
    scan_rev_360 = Scan(image_range=(1, 3600), oscillation=(180.0, -0.1))

    angles_deg = [-179.5, -90.0, 0.0, 90.0, 179.5, 195.0, -210.0]
    rt = flex.reflection_table()
    rt["id"] = flex.int(len(angles_deg), 0)
    rt["panel"] = flex.size_t(len(angles_deg), 0)
    rt["miller_index"] = flex.miller_index([(1, 1, 1)] * len(angles_deg))
    rt["s1"] = flex.vec3_double(len(angles_deg), (0.0, 0.6, 0.8))
    rt["xyzobs.mm.value"] = flex.vec3_double(
        [(0.0, 0.0, math.radians(a)) for a in angles_deg]
    )
    rt["xyzobs.mm.variance"] = flex.vec3_double(len(angles_deg), (1.0, 1.0, 1.0))
    rt.set_flags(
        flex.bool(len(angles_deg), True), rt.flags.indexed | rt.flags.predicted
    )

    expts = ExperimentList(
        [Experiment(beam=beam, goniometer=goniometer, scan=scan_rev_360)]
    )
    refman = ReflectionManager(rt, expts)
    refman.finalise()
    assert len(refman.get_matches()) == len(angles_deg)


def test_valid_scan_angles_negative_oscillation(dials_data):
    """ReflectionManager must accept in-range reflections and reject out-of-range
    reflections when scans have negative oscillation widths."""
    data_dir = dials_data("l_cysteine_dials_output")
    experiments = ExperimentListFactory.from_json_file(
        data_dir / "indexed.expt", check_format=False
    )
    reflections = flex.reflection_table.from_file(data_dir / "indexed.refl")
    reflections.set_flags(
        flex.bool(len(reflections), True), reflections.flags.predicted
    )

    rev_experiments, rev_reflections = reverse_scans_and_reflections(
        experiments, reflections
    )

    # Shift one reflection outside experiment 0's oscillation range to ensure it is rejected
    x_mm, y_mm, phi_mm = rev_reflections["xyzobs.mm.value"].parts()
    first_exp0 = int((rev_reflections["id"] == 0).iselection()[0])
    _, osc_max = ordered_oscillation_range(rev_experiments[0].scan, deg=False)
    phi_mm[first_exp0] = osc_max + math.radians(10.0)
    rev_reflections["xyzobs.mm.value"] = flex.vec3_double(x_mm, y_mm, phi_mm)

    refman_fwd = ReflectionManager(reflections.copy(), experiments)
    refman_fwd.finalise()
    refman_rev = ReflectionManager(rev_reflections, rev_experiments)
    refman_rev.finalise()

    assert len(refman_rev.get_matches()) == len(refman_fwd.get_matches()) - 1


def test_scan_margin_negative_oscillation(dials_data):
    """scan_margin must trim reflections from both scan edges identically when
    scans have negative oscillation widths."""
    data_dir = dials_data("l_cysteine_dials_output")
    experiments = ExperimentListFactory.from_json_file(
        data_dir / "indexed.expt", check_format=False
    )
    reflections = flex.reflection_table.from_file(data_dir / "indexed.refl")
    reflections.set_flags(
        flex.bool(len(reflections), True), reflections.flags.predicted
    )

    rev_experiments, rev_reflections = reverse_scans_and_reflections(
        experiments, reflections
    )

    margin = 1.0
    refman_fwd = ReflectionManager(reflections.copy(), experiments, scan_margin=margin)
    refman_fwd.finalise()
    phi_fwd = refman_fwd.get_matches()["xyzobs.mm.value"].parts()[2]

    refman_rev = ReflectionManager(rev_reflections, rev_experiments, scan_margin=margin)
    refman_rev.finalise()
    phi_rev = refman_rev.get_matches()["xyzobs.mm.value"].parts()[2]

    assert len(phi_rev) == len(phi_fwd)
    assert min(phi_rev) == pytest.approx(min(phi_fwd))
    assert max(phi_rev) == pytest.approx(max(phi_fwd))


def test_exclusion_flags_are_recalculated(dials_data):
    # A table refined before (e.g. by a static macrocycle) may carry
    # excluded_for_refinement flags. They must not survive into a new manager,
    # or a reflection can end up both excluded and used in refinement.
    data_dir = dials_data("l_cysteine_dials_output")
    experiments = ExperimentListFactory.from_json_file(
        data_dir / "indexed.expt", check_format=False
    )
    reflections = flex.reflection_table.from_file(data_dir / "indexed.refl")
    reflections.set_flags(
        flex.bool(len(reflections), True), reflections.flags.predicted
    )
    reflections.set_flags(
        flex.bool(len(reflections), True),
        reflections.flags.excluded_for_refinement,
    )

    refman = ReflectionManager(reflections, experiments)
    refman.finalise()

    indexed = refman.get_indexed()
    excluded = indexed.get_flags(indexed.flags.excluded_for_refinement)
    assert excluded.count(True) == len(indexed) - refman.get_accepted_refs_size()
