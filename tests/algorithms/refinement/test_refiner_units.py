"""
Testing for other refiner/refinement small utilities that can be tested
alone.
"""

from __future__ import annotations

import logging
from unittest.mock import Mock, patch

import pytest

from dials.algorithms.refinement import DialsRefineConfigError
from dials.algorithms.refinement.parameterisation.autoreduce import (
    _format_auto_reduce_warning,
)
from dials.algorithms.refinement.refinement_helpers import string_sel
from dials.algorithms.refinement.refiner import Refiner, _copy_experiments_for_refining
from dials.array_family import flex


def test_that_the_experiment_reduced_copier_works_as_intended():
    sample = Mock()
    with patch("dials.algorithms.refinement.refiner.ExperimentList", new=list):
        dupe = _copy_experiments_for_refining(sample)[0]
    assert dupe is not sample
    # Make sure that anything refined is unique
    for att in ["beam", "goniometer", "detector", "crystal"]:
        assert getattr(sample, att) is not getattr(dupe, att)
    # Anything read-only should be untouched
    for att in ["scan", "profile", "imageset", "scaling_model"]:
        assert getattr(sample, att) is getattr(dupe, att)


def test_string_sel_index_bounds_whitespace_and_digit_boundaries():
    """string_sel must raise on out-of-range or negative integer indices (naming the
    prefix and valid parameters), strip whitespace around comma-separated tokens, and
    not match multi-digit suffixes like Crystal10 when given Crystal1."""
    names = ["g_param_0", "g_param_1", "g_param_2"]
    with pytest.raises(
        DialsRefineConfigError,
        match=r"Parameter index 3 out of range for Crystal3 \(3 parameters: Crystal3g_param_0",
    ):
        string_sel(["3"], names, prefix="Crystal3")
    with pytest.raises(DialsRefineConfigError, match="out of range for Crystal3"):
        string_sel(["-1"], names, prefix="Crystal3")
    assert string_sel(["1"], names, prefix="Crystal3") == [False, True, False]

    # Whitespace around comma-separated tokens (e.g. fix_list="Dist, Tau2") is stripped
    assert string_sel(
        ["Dist, Tau2"], ["Dist", "Shift1", "Tau1", "Tau2"], prefix="Detector1"
    ) == [True, False, False, True]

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


def test_get_parameter_correlation_matrix_out_of_range_col_select_warns(caplog):
    """An out-of-range integer in col_select must log a warning and return (None, None)
    rather than crashing dials.refine after refinement completes."""
    refiner = Refiner.__new__(Refiner)
    mat = flex.double(flex.grid(2, 2), 1.0)
    refiner._refinery = Mock()
    refiner._refinery.get_correlation_matrix_for_step.return_value = {"RMSD_X": mat}
    refiner._pred_param = Mock()
    refiner._pred_param.get_param_names.return_value = ["Detector1Dist", "Crystal1Phi1"]

    with caplog.at_level(logging.WARNING, logger="dials.algorithms.refinement.refiner"):
        corrmats, labels = refiner.get_parameter_correlation_matrix(0, col_select=["5"])

    assert corrmats is None and labels is None
    assert "Invalid parameter correlation col_select" in caplog.text


def test_format_auto_reduce_warning_mixed_static_and_scan_varying():
    msg = _format_auto_reduce_warning(
        ["Detector1Dist", "Crystal1Phi1_sample0", "Crystal1Phi1_sample4"],
        remove_refs=True,
    )
    assert "Static parameter(s) (Detector1Dist) will be fixed" in msg
    assert "entire parameter set(s) (Crystal1Phi1) will be fixed across the scan" in msg
    assert "reflections associated with the under-determined parameter(s)" in msg
