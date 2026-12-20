from __future__ import annotations

import math

import pytest

from dxtbx.model.experiment_list import ExperimentListFactory

from dials.algorithms.refinement.reflection_manager import ReflectionManager
from dials.array_family import flex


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
