from __future__ import annotations

import dataclasses
import logging

import pytest

from dxtbx.model.experiment_list import Experiment, ExperimentList
from dxtbx.serialize import load

from dials.algorithms.integration.bbox_params import (
    default_bbox_params,
    resolve_bbox_params,
)
from dials.algorithms.integration.integrator import Parameters, phil_scope
from dials.algorithms.profile_model.gaussian_rs import Model, inflate_bboxes
from dials.array_family import flex
from dials.util import Sorry


@pytest.fixture
def predicted(dials_data):
    data = dials_data("centroid_test_data")
    sequence = load.imageset(data / "sweep.json")
    crystal = load.crystal(str(data / "crystal.json"))
    experiments = ExperimentList(
        [
            Experiment(
                imageset=sequence,
                beam=sequence.get_beam(),
                detector=sequence.get_detector(),
                goniometer=sequence.get_goniometer(),
                scan=sequence.get_scan(),
                crystal=crystal,
                profile=Model(
                    None,
                    3,
                    sequence.get_beam().get_sigma_divergence(deg=True),
                    crystal.get_mosaicity(deg=True),
                    deg=True,
                ),
            )
        ]
    )
    reflections = flex.reflection_table.from_predictions(experiments[0])
    reflections["id"] = flex.int(len(reflections), 0)
    return experiments, reflections


def bboxes(predicted, args):
    # Interpret the arguments as on the command line, with short names
    experiments, reflections = predicted
    interpreter = phil_scope.command_line_argument_interpreter()
    sources = [interpreter.process(arg) for arg in args.split()]
    params = phil_scope.fetch(sources=sources).extract().integration
    assert args.count("=") == len(sources)
    from_phil = Parameters.from_phil(params).bbox
    result = list(reflections.compute_bbox(experiments, bbox_params=params.bbox))
    # Parameters.from_phil, used by the integrator, must give the same boxes
    assert list(reflections.compute_bbox(experiments, bbox_params=from_phil)) == result
    return result


def test_setting_sigma_b_multiplier_selects_its_method(predicted):
    default = bboxes(predicted, "")
    method = bboxes(predicted, "background_region_method=sigma_b_multiplier")
    method_3 = bboxes(
        predicted, "background_region_method=sigma_b_multiplier sigma_b_multiplier=3"
    )
    implicit_2 = bboxes(predicted, "sigma_b_multiplier=2")
    implicit_3 = bboxes(predicted, "sigma_b_multiplier=3")

    # Choosing the method without a multiplier uses 2.0
    assert implicit_2 == method
    # Setting a multiplier alone selects the method
    assert implicit_3 == method_3
    assert implicit_3 != implicit_2
    assert method != default


def test_compute_bbox_defaults_match_dials_integrate(predicted):
    experiments, reflections = predicted
    assert list(reflections.compute_bbox(experiments)) == bboxes(predicted, "")
    # The profile model's own fallback gives the same boxes
    profile = experiments[0].profile
    expected = profile.compute_bbox(
        reflections,
        experiments[0].crystal,
        experiments[0].beam,
        experiments[0].detector,
        experiments[0].goniometer,
        experiments[0].scan,
    )
    assert list(expected) == bboxes(predicted, "")


def test_compute_bbox_sigma_b_multiplier_keyword(predicted):
    experiments, reflections = predicted
    result = reflections.compute_bbox(experiments, sigma_b_multiplier=3)
    assert list(result) == bboxes(predicted, "sigma_b_multiplier=3")
    # The keyword overrides the method in explicit bbox_params too
    result = reflections.compute_bbox(
        experiments, bbox_params=default_bbox_params(), sigma_b_multiplier=3
    )
    assert list(result) == bboxes(predicted, "sigma_b_multiplier=3")
    # The cached defaults are not modified
    assert default_bbox_params().sigma_b_multiplier is None


def test_default_bbox_params_are_built_once():
    assert default_bbox_params() is default_bbox_params()
    assert Parameters.Bbox().min_added_volume == default_bbox_params().min_added_volume


def test_model_compute_bbox_sigma_b_multiplier_keyword(predicted):
    experiments, reflections = predicted
    expt = experiments[0]
    result = expt.profile.compute_bbox(
        reflections,
        expt.crystal,
        expt.beam,
        expt.detector,
        expt.goniometer,
        expt.scan,
        sigma_b_multiplier=3,
    )
    assert list(result) == bboxes(predicted, "sigma_b_multiplier=3")


def test_explicit_min_added_volume_overrides_sigma_b_multiplier(predicted, caplog):
    # e.g. a base phil file sets sigma_b_multiplier and the command line
    # chooses min_added_volume
    with caplog.at_level(logging.WARNING):
        result = bboxes(
            predicted, "sigma_b_multiplier=3 background_region_method=min_added_volume"
        )
    assert result == bboxes(predicted, "")
    assert "sigma_b_multiplier=3.0 is ignored" in caplog.text


def test_bbox_params_are_validated():
    interpreter = phil_scope.command_line_argument_interpreter()
    with pytest.raises(Sorry):
        phil_scope.fetch(sources=[interpreter.process("background_region_method=None")])
    for arg in ("min_added_volume=None", "margin_range=None"):
        params = phil_scope.fetch(sources=[interpreter.process(arg)])
        with pytest.raises(Sorry, match="must be set"):
            resolve_bbox_params(params.extract().integration.bbox)
    with pytest.raises(dataclasses.FrozenInstanceError):
        default_bbox_params().min_added_volume = 1


def _inflate(bbox, margin_min=3, margin_max=16, min_added_volume=4400):
    return list(
        inflate_bboxes(flex.int6(bbox), margin_min, margin_max, min_added_volume)
    )


def test_inflate_bboxes():
    # Large box: the minimum margin already adds enough pixels
    assert _inflate([(0, 500, 0, 500, 0, 1)]) == [(-3, 503, -3, 503, 0, 1)]
    # Small single-frame box: capped at margin_max
    assert _inflate([(0, 5, 0, 5, 0, 1)]) == [(-16, 21, -16, 21, 0, 1)]
    # Exact boundary: a margin of m adds (2m(nx + ny) + 4m^2) nz pixels
    nx, ny, nz, m = 10, 20, 5, 7
    added = (2 * m * (nx + ny) + 4 * m * m) * nz
    box = [(0, nx, 0, ny, 2, 2 + nz)]
    assert _inflate(box, min_added_volume=added) == [
        (-m, nx + m, -m, ny + m, 2, 2 + nz)
    ]
    assert _inflate(box, min_added_volume=added + 1)[0][0] == -(m + 1)
    # margin_min == margin_max
    assert _inflate(box, 4, 4) == [(-4, nx + 4, -4, ny + 4, 2, 2 + nz)]
    # The z extent is never changed, and empty input gives empty output
    assert _inflate([]) == []


def test_inflate_bboxes_large_volume_does_not_overflow():
    # (nx + 2m)(ny + 2m) nz would overflow a 32-bit int here
    box = [(0, 2000, 0, 2000, 0, 2000)]
    assert _inflate(box, min_added_volume=2_000_000_000) == [
        (-16, 2016, -16, 2016, 0, 2000)
    ]
    assert _inflate(box) == [(-3, 2003, -3, 2003, 0, 2000)]
