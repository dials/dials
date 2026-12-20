from __future__ import annotations

import copy
from os.path import join

from dxtbx.format.FormatISISSXD import FormatISISSXD
from dxtbx.model import CrystalFactory
from dxtbx.model.experiment_list import Experiment, ExperimentList

from dials.algorithms.refinement.prediction.managed_predictors import (
    LaueExperimentsPredictor,
    TOFExperimentsPredictor,
)
from dials.algorithms.refinement.refiner import RefinerFactory
from dials.algorithms.spot_prediction import LaueReflectionPredictor
from dials.array_family import flex
from dials.command_line.refine import working_phil


def _make_laue_or_tof_inputs(dials_data, tof=False):
    fmt = FormatISISSXD(join(dials_data("isis_sxd_example_data"), "sxd_nacl_run.nxs"))
    beam = fmt.get_beam()
    detector = fmt.get_detector()
    goniometer = fmt.get_goniometer()
    scan = fmt.get_scan() if tof else None
    crystal = CrystalFactory.from_dict(
        {
            "__id__": "crystal",
            "real_space_a": (
                0.5681647125795644,
                -2.9735716012061135,
                -2.707784412005687,
            ),
            "real_space_b": (
                -2.4994848902125884,
                -2.3900344014694066,
                2.091613643314567,
            ),
            "real_space_c": (
                -1.2771711635863638,
                3.676428861690809,
                -1.226011051463438,
            ),
            "space_group_hall_symbol": " P 1",
        }
    )
    experiments = ExperimentList(
        [
            Experiment(
                beam=beam,
                detector=detector,
                goniometer=goniometer,
                scan=scan,
                crystal=crystal,
                imageset=None,
            )
        ]
    )
    predictor = LaueReflectionPredictor(experiments[0], 1.0)
    obs_refs = predictor.all_reflections_for_asu(0.0)
    obs_refs["id"] = flex.int(len(obs_refs), 0)
    obs_refs["wavelength"] = obs_refs["wavelength_cal"]
    if tof:
        TOFExperimentsPredictor(experiments)(obs_refs)
        tof_range = experiments[0].scan.get_property("time_of_flight")
        tof_cal = obs_refs["xyzcal.mm"].parts()[2]
        obs_refs = obs_refs.select(
            (tof_cal > min(tof_range)) & (tof_cal < max(tof_range))
        )
    obs_refs["xyzobs.mm.value"] = obs_refs["xyzcal.mm"]
    obs_refs["xyzobs.px.value"] = obs_refs["xyzcal.px"]
    px_size = detector[0].get_pixel_size()
    var_x = flex.double(len(obs_refs), (px_size[0] / 2.0) ** 2)
    var_y = flex.double(len(obs_refs), (px_size[1] / 2.0) ** 2)
    var_z = flex.double(len(obs_refs), 100.0 if tof else 0.0)
    obs_refs["xyzobs.mm.variance"] = flex.vec3_double(var_x, var_y, var_z)
    obs_refs.set_flags(flex.bool(len(obs_refs), True), obs_refs.flags.indexed)
    return experiments, obs_refs


def test_polychromatic_without_s0_unindexed_spots_and_empty_subset_prediction(
    dials_data,
):
    experiments, obs_refs = _make_laue_or_tof_inputs(dials_data, tof=False)

    # Remove optional "s0" column and zero out "s1", and append an unindexed (id == -1) spot
    assert "s0" not in obs_refs
    del obs_refs["s0_cal"]
    obs_refs["s1"] = flex.vec3_double(len(obs_refs), (0.0, 0.0, 0.0))
    unindexed = obs_refs[0:1].copy()
    unindexed["id"] = flex.int([-1])
    unindexed["miller_index"] = flex.miller_index([(0, 0, 0)])
    unindexed["wavelength"] = flex.double([0.0])
    obs_refs.extend(unindexed)

    params = working_phil.extract()
    params.refinement.parameterisation.scan_varying = False
    params.refinement.reflections.outlier.algorithm = "null"
    params.refinement.refinery.max_iterations = 1

    refiner = RefinerFactory.from_parameters_data_experiments(
        params, obs_refs, copy.deepcopy(experiments)
    )
    refiner.run()
    predicted = refiner.predict_for_indexed()
    assert len(predicted) == len(obs_refs)

    # Multi-experiment Laue & ToF predictors handle 0 reflections for one experiment
    two_laue = ExperimentList(
        [copy.deepcopy(experiments[0]), copy.deepcopy(experiments[0])]
    )
    only_exp0 = obs_refs.select(obs_refs["id"] == 0)[0:10]
    LaueExperimentsPredictor(two_laue)(only_exp0)

    tof_expts, tof_refs = _make_laue_or_tof_inputs(dials_data, tof=True)
    two_tof = ExperimentList([copy.deepcopy(tof_expts[0]), copy.deepcopy(tof_expts[0])])
    TOFExperimentsPredictor(two_tof)(tof_refs[0:10])
