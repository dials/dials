"""
Tests for the reindex_to_reference module.
"""

from __future__ import annotations

import pytest

from cctbx import sgtbx

from dials.algorithms.symmetry.cosym._generate_test_data import generate_test_data
from dials.algorithms.symmetry.reindex_to_reference import (
    determine_reindex_operator_against_reference,
)
from dials.util import Sorry


def test_determine_reindex_operator_against_reference():
    """Test that the correct reindex operator is returned by the function."""

    # create a test dataset of random intensities
    data, _ = generate_test_data(
        space_group=sgtbx.space_group_info(symbol="P4").group(), sample_size=1
    )

    # reindexing operator is a,-b,-c
    op = "a,-b,-c"
    # reindex the data into a new array, so that the function should determine
    # that the same change of basis operator should be applied to give consistent
    # indexing back to the original data.
    reindexed_data = data[0].change_basis(op)

    cb_op = determine_reindex_operator_against_reference(data[0], reindexed_data)
    assert cb_op.as_abc() == "a,-b,-c"

    # Repeat but with no reindexing
    cb_op = determine_reindex_operator_against_reference(data[0], data[0])
    assert cb_op.as_abc() == "a,b,c"

    # Test that a Sorry is raised if inconsistent indexing
    data_2, _ = generate_test_data(
        space_group=sgtbx.space_group_info(symbol="P1").group(), sample_size=1
    )
    with pytest.raises(Sorry):
        cb_op = determine_reindex_operator_against_reference(data[0], data_2[0])

    # Test case for a simple space group with no ambiguity
    data, _ = generate_test_data(
        space_group=sgtbx.space_group_info(symbol="P1").group(), sample_size=1
    )
    cb_op = determine_reindex_operator_against_reference(data[0], data[0])
    assert cb_op.as_abc() == "a,b,c"


def test_determine_reindex_operator_against_reference_same_laue_group():
    """Test reindexing against a reference in a different space group with the
    same Laue group, e.g. the enantiomorph."""
    data, _ = generate_test_data(
        space_group=sgtbx.space_group_info(symbol="P41").group(), sample_size=1
    )
    reference = (
        data[0]
        .change_basis("a,-b,-c")
        .customized_copy(space_group_info=sgtbx.space_group_info(symbol="P43"))
    )
    cb_op = determine_reindex_operator_against_reference(data[0], reference)
    assert cb_op.as_abc() == "a,-b,-c"

    # A reference with a different Laue group is rejected
    reference = data[0].customized_copy(
        space_group_info=sgtbx.space_group_info(symbol="P422")
    )
    with pytest.raises(Sorry):
        determine_reindex_operator_against_reference(data[0], reference)


@pytest.mark.parametrize("space_group", ["P4", "P1"])
def test_determine_reindex_operator_against_reference_no_overlap(space_group):
    """Test that a reference with no reflections in common is rejected, whether
    or not there are alternative indexing operators to test."""
    data, _ = generate_test_data(
        space_group=sgtbx.space_group_info(symbol=space_group).group(),
        sample_size=1,
    )
    low_resolution = data[0].resolution_filter(d_min=3)
    high_resolution = data[0].resolution_filter(d_max=2.9)
    with pytest.raises(Sorry, match="no reflections in common"):
        determine_reindex_operator_against_reference(high_resolution, low_resolution)


def test_determine_reindex_operator_against_reference_unmerged():
    """Test that unmerged data are compared in the asymmetric unit, so that
    observations recorded at symmetry-equivalent indices are all used."""
    data, _ = generate_test_data(
        space_group=sgtbx.space_group_info(symbol="P4").group(), sample_size=1
    )
    merged = data[0]
    # Simulate unmerged data, keeping only observations whose indices are not
    # in the asymmetric unit, either as observed or after reindexing, so that
    # none would match the reference without mapping to the asymmetric unit.
    unmerged = merged.expand_to_p1().customized_copy(
        space_group_info=merged.space_group_info()
    )
    reindexed = unmerged.change_basis("a,-b,-c")
    outside_asu = (unmerged.indices() != unmerged.map_to_asu().indices()) & (
        reindexed.indices() != reindexed.map_to_asu().indices()
    )
    unmerged = unmerged.select(outside_asu)
    assert unmerged.size() > 0
    reference = merged.change_basis("a,-b,-c").map_to_asu()

    cb_op = determine_reindex_operator_against_reference(unmerged, reference)
    assert cb_op.as_abc() == "a,-b,-c"
