from __future__ import annotations

import math

import pytest

from dxtbx.model.experiment_list import (
    Experiment,
    ExperimentList,
    ExperimentListFactory,
)

from dials.algorithms.refinement.reflection_manager import (
    ReflectionManager,
    ReflectionManagerFactory,
    phil_scope,
)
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


def test_constant_weighting_strategy_override_for_stills(dials_data):
    data_dir = dials_data("l_cysteine_dials_output")
    experiments = ExperimentListFactory.from_json_file(
        data_dir / "indexed.expt", check_format=False
    )
    still_expts = ExperimentList(
        [
            Experiment(
                beam=experiments[0].beam,
                detector=experiments[0].detector,
                crystal=experiments[0].crystal,
            )
        ]
    )
    reflections = flex.reflection_table.from_file(data_dir / "indexed.refl")
    reflections = reflections.select(reflections["id"] == 0)
    reflections.set_flags(
        flex.bool(len(reflections), True), reflections.flags.predicted
    )

    params = phil_scope.extract()
    params.outlier.algorithm = "null"
    params.weighting_strategy.override = "constant"
    params.weighting_strategy.constants = [2.0, 3.0, 5.0]

    refman = ReflectionManagerFactory.from_parameters_reflections_experiments(
        params, reflections, still_expts, do_stills=True
    )
    assert params.weighting_strategy.override == "constant"
    # Verify extracted params can still be formatted cleanly back into PHIL
    phil_scope.format(python_object=params)

    refman.finalise()
    matches = refman.get_matches()
    wx, wy, wz = matches["xyzobs.mm.weights"].parts()
    assert wx.all_eq(2.0)
    assert wy.all_eq(3.0)
    assert wz.all_eq(0.0)
    assert matches["delpsical.weights"].all_eq(5.0)
