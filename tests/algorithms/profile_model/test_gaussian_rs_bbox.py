from __future__ import annotations

import pytest

from dxtbx.model.experiment_list import Experiment, ExperimentList
from dxtbx.serialize import load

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
