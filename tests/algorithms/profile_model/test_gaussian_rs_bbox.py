from __future__ import annotations

import pytest

from dxtbx.model.experiment_list import Experiment, ExperimentList
from dxtbx.serialize import load

from dials.algorithms.integration.bbox_params import default_bbox_params
from dials.algorithms.integration.integrator import Parameters, phil_scope
from dials.algorithms.profile_model.gaussian_rs import Model
from dials.array_family import flex


@pytest.fixture
def predicted(dials_data):
    data = dials_data("centroid_test_data", pathlib=True)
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
