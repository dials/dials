"""
Test the output of targeted scaling - by calling the scale_against_target
scaling_library function and by directly invoking the perform method scaling
of a TargetScaler.
"""

from __future__ import annotations

import os
from math import log

import pytest

from cctbx import crystal, miller, sgtbx, uctbx
from dxtbx.model import (
    Beam,
    Crystal,
    Detector,
    Experiment,
    ExperimentList,
    Goniometer,
    Scan,
)
from libtbx import phil

from dials.algorithms.scaling.model.model import KBScalingModel
from dials.algorithms.scaling.scaler_factory import TargetScalerFactory
from dials.algorithms.scaling.scaling_library import (
    create_datastructures_for_reference_file,
    scale_against_target,
)
from dials.array_family import flex
from dials.util.options import ArgumentParser


def generated_target_refl():
    """Test target reflection table."""
    reflections = flex.reflection_table()
    reflections["intensity.prf.value"] = flex.double([1.0, 10.0, 1.0])
    reflections["intensity.prf.variance"] = flex.double([1.0, 10.0, 1.0])
    reflections["intensity.sum.value"] = flex.double([1.0, 10.0, 1.0])
    reflections["intensity.sum.variance"] = flex.double([1.0, 10.0, 1.0])
    reflections["miller_index"] = flex.miller_index(
        [(1, 0, 0), (0, 0, 1), (1, 0, 0)]
    )  # don't change
    reflections["d"] = flex.double([1.0, 2.0, 1.0])
    reflections["partiality"] = flex.double([1.0, 1.0, 1.0])
    reflections.set_flags(flex.bool([True, True, True]), reflections.flags.integrated)
    reflections["id"] = flex.int(3, 0)
    reflections.experiment_identifiers()[0] = str(0)
    return reflections


def generated_refl_to_scale():
    """Generate a reflection table for targeted scaling."""
    reflections = flex.reflection_table()
    reflections["intensity.prf.value"] = flex.double([2.0, 5.0, 2.0, 1.0])
    reflections["intensity.prf.variance"] = flex.double([2.0, 5.0, 2.0, 1.0])
    reflections["intensity.sum.value"] = flex.double([2.0, 5.0, 2.0, 1.0])
    reflections["intensity.sum.variance"] = flex.double([2.0, 5.0, 2.0, 1.0])
    reflections["miller_index"] = flex.miller_index(
        [(1, 0, 0), (0, 0, 1), (1, 0, 0), (10, 0, 0)]
    )  # don't change
    reflections["d"] = flex.double([1.0, 2.0, 1.0, (4.0 / 3.0) ** 0.5])
    reflections["partiality"] = flex.double([1.0, 1.0, 1.0, 1.0])
    reflections.set_flags(
        flex.bool([True, True, True, True]), reflections.flags.integrated
    )
    reflections["id"] = flex.int(4, 1)
    reflections.experiment_identifiers()[1] = str(1)
    return reflections


def generate_test_expt(idval=0):
    """Test experiments object."""
    experiments = ExperimentList()
    exp_dict = {
        "__id__": "crystal",
        "real_space_a": [1.0, 0.0, 0.0],
        "real_space_b": [0.0, 1.0, 0.0],
        "real_space_c": [0.0, 0.0, 2.0],
        "space_group_hall_symbol": " C 2y",
    }
    crystal = Crystal.from_dict(exp_dict)
    experiments.append(Experiment(crystal=crystal))
    experiments[0].identifier = str(idval)
    return experiments


@pytest.fixture
def KB_test_param():
    """Generate a params phil scope."""
    phil_scope = phil.parse(
        """
      include scope dials.algorithms.scaling.scaling_options.phil_scope
      include scope dials.algorithms.scaling.model.model.model_phil_scope
      include scope dials.algorithms.scaling.scaling_refiner.scaling_refinery_phil_str
  """,
        process_includes=True,
    )

    parser = ArgumentParser(phil=phil_scope, check_format=False)
    parameters, _ = parser.parse_args(args=[], quick_parse=True, show_diff_phil=False)
    parameters.model = "KB"
    parameters.reflection_selection.method = "use_all"
    return parameters


def test_scale_against_target(KB_test_param):
    """Integration testing of the scale_against_target library function/targeted
    scaling."""
    # Based on input - have Target Ih of 1.0, 10.0 and d of 1.0, 2.0. Then refl to
    # target have I's of 2 and 5, (with the same ds). Therefore for a KB model the
    # problem can be minimised exactly by solving the equations:
    # 2 = K * exp(B/2)
    # 1/2 = K * exp(B/8)
    # Solving these gives the form tested for at the end of this test.
    target_reflections = generated_target_refl()
    reflections = generated_refl_to_scale()
    target_experiments = generate_test_expt()
    experiments = generate_test_expt(idval=1)
    scaled_reflections = scale_against_target(
        reflections, experiments, target_reflections, target_experiments, KB_test_param
    )
    assert list(scaled_reflections["inverse_scale_factor"]) == pytest.approx(
        [2.0, 0.5, 2.0, 2.0 * (4.0 ** (-1.0 / 3.0))]
    )

    experiments = generate_test_expt()
    experiments.append(generate_test_expt(idval=1)[0])
    experiments[0].scaling_model = KBScalingModel.from_data(KB_test_param, [], [])
    experiments[0].scaling_model.set_scaling_model_as_scaled()
    experiments[1].scaling_model = KBScalingModel.from_data(KB_test_param, [], [])
    target_reflections = generated_target_refl()
    reflections = generated_refl_to_scale()
    # Repeat the test but calling the TargetScaler directly, to allow inspection
    # of the model components.
    targetscaler = TargetScalerFactory.create(
        KB_test_param, experiments, [target_reflections, reflections]
    )
    targetscaler.perform_scaling()
    assert list(
        targetscaler.unscaled_scalers[0].components["scale"].parameters
    ) == pytest.approx([(4.0 ** (-1.0 / 3.0)) / 2.0])
    assert list(
        targetscaler.unscaled_scalers[0].components["decay"].parameters
    ) == pytest.approx([(log(4.0) * 8.0 / 3.0)])


def _make_orthorhombic_experiment(idval=0, is_sweep=True):
    experiments = ExperimentList()
    crystal_obj = Crystal(
        real_space_a=(20.0, 0.0, 0.0),
        real_space_b=(0.0, 22.0, 0.0),
        real_space_c=(0.0, 0.0, 24.0),
        space_group=sgtbx.space_group_info("P 2 2 2").group(),
    )
    beam = Beam(s0=(0.0, 0.0, 1.0))
    scan = Scan(image_range=[1, 90], oscillation=[0.0, 1.0]) if is_sweep else None
    goniometer = Goniometer((1.0, 0.0, 0.0)) if is_sweep else None
    expt = Experiment(
        crystal=crystal_obj,
        beam=beam,
        scan=scan,
        goniometer=goniometer,
        detector=Detector(),
    )
    expt.identifier = str(idval)
    experiments.append(expt)
    return experiments


def test_reference_free_set_exclusion_and_sigma_a_init(tmp_path):
    """Verify FreeR exclusion and fractional variance initialisation for model references."""
    expts = _make_orthorhombic_experiment(idval=0, is_sweep=True)
    cs = crystal.symmetry(
        unit_cell=expts[0].crystal.get_unit_cell(),
        space_group=expts[0].crystal.get_space_group(),
    )
    indices = flex.miller_index([(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)])
    ms = miller.set(crystal_symmetry=cs, indices=indices, anomalous_flag=False)
    fc = miller.array(
        ms, data=flex.complex_double([10.0 + 0j, 20.0 + 0j, 30.0 + 0j, 40.0 + 0j])
    )
    free_flags = miller.array(ms, data=flex.int([0, 1, 0, 2]))

    ds = fc.as_mtz_dataset(column_root_label="FC_ALL_LS")
    ds.add_miller_array(free_flags, column_root_label="FreeR_flag")
    ref_mtz = os.fspath(tmp_path / "ref_model.mtz")
    ds.mtz_object().write(ref_mtz)

    ref_expt, ref_table = create_datastructures_for_reference_file(
        expts,
        ref_mtz,
        anomalous=False,
        exclude_free_set="auto",
        sigma_a_weighting=True,
        min_fractional_error=0.05,
    )
    assert ref_expt.scaling_model.configdict.get("is_model_reference") is True
    # FreeR_flag == 0 indices (1,0,0) and (0,0,1) excluded; only working indices remain
    assert set(ref_table["miller_index"]) == {(0, 1, 0), (1, 1, 1)}
    assert list(ref_table["variance"]) == pytest.approx(
        [(0.05 * 400.0) ** 2, (0.05 * 1600.0) ** 2]
    )

    # Separate free_set_file also works when reference MTZ lacks FreeR_flag
    fc_only_mtz = os.fspath(tmp_path / "fc_only.mtz")
    fc.as_mtz_dataset(column_root_label="FC_ALL_LS").mtz_object().write(fc_only_mtz)
    free_only_mtz = os.fspath(tmp_path / "free_only.mtz")
    free_flags.as_mtz_dataset(column_root_label="FreeR_flag").mtz_object().write(
        free_only_mtz
    )
    _, ref_table_ext = create_datastructures_for_reference_file(
        expts,
        fc_only_mtz,
        anomalous=False,
        exclude_free_set="auto",
        free_set_file=free_only_mtz,
    )
    assert set(ref_table_ext["miller_index"]) == {(0, 1, 0), (1, 1, 1)}

    # Disabling exclude_free_set keeps all 4 reflections
    _, ref_table_all = create_datastructures_for_reference_file(
        expts,
        ref_mtz,
        anomalous=False,
        exclude_free_set=False,
    )
    assert ref_table_all.size() == 4


def test_targeted_outlier_rejection_decoupled_for_sweeps(KB_test_param):
    """
    Verify rotation sweeps default to internal symmetry-based outlier rejection
    (preserving internally consistent unmodelled structural differences while
    rejecting genuine single-observation glitches), whereas stills default to
    targeted outlier rejection.
    """
    sweep_expts = _make_orthorhombic_experiment(idval=0, is_sweep=True)
    target_expts = _make_orthorhombic_experiment(idval=1, is_sweep=False)
    expts = ExperimentList([sweep_expts[0], target_expts[0]])
    expts[0].scaling_model = KBScalingModel.from_data(KB_test_param, [], [])
    expts[1].scaling_model = KBScalingModel.from_data(KB_test_param, [], [])
    expts[1].scaling_model.set_scaling_model_as_scaled()
    expts[1].scaling_model.configdict["is_model_reference"] = True

    # Target model predicts I(1,0,0)=100 and I(0,0,2)=100
    target_refl = flex.reflection_table()
    target_refl["intensity"] = flex.double([100.0, 100.0])
    target_refl["variance"] = flex.double([25.0, 25.0])
    target_refl["miller_index"] = flex.miller_index([(1, 0, 0), (0, 0, 2)])
    target_refl["d"] = flex.double([20.0, 12.0])
    target_refl.set_flags(flex.bool(2, True), target_refl.flags.integrated)
    target_refl["id"] = flex.int(2, 1)
    target_refl.experiment_identifiers()[1] = "1"

    # Sweep has:
    # - Group (1,0,0): 3 consistent obs (~100) + 1 huge glitch (5000) -> index 3 is outlier
    # - Group (0,0,2): 4 internally consistent obs (~400, e.g. unmodelled ligand delta-F)
    obs = flex.reflection_table()
    intensities = [100.0, 101.0, 99.0, 5000.0, 400.0, 402.0, 398.0, 401.0]
    variances = [4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0, 4.0]
    obs["intensity.sum.value"] = flex.double(intensities)
    obs["intensity.sum.variance"] = flex.double(variances)
    obs["miller_index"] = flex.miller_index(
        [
            (1, 0, 0),
            (-1, 0, 0),
            (1, 0, 0),
            (-1, 0, 0),
            (0, 0, 2),
            (0, 0, -2),
            (0, 0, 2),
            (0, 0, -2),
        ]
    )
    obs["d"] = flex.double([20.0] * 4 + [12.0] * 4)
    obs["partiality"] = flex.double(8, 1.0)
    obs.set_flags(flex.bool(8, True), obs.flags.integrated_sum)
    obs["id"] = flex.int(8, 0)
    obs.experiment_identifiers()[0] = "0"

    KB_test_param.reflection_selection.intensity_choice = "sum"
    KB_test_param.scaling_options.targeted_outlier_rejection = "auto"
    KB_test_param.scaling_options.emax = 0

    scaler = TargetScalerFactory.create_for_target_against_reference(
        KB_test_param, expts, [obs, target_refl]
    )
    assert scaler.resolve_targeted_outlier_mode() == "internal"
    scaler.active_scalers[0].reflection_table["inverse_scale_factor"] = flex.double(
        8, 1.0
    )
    scaler.global_Ih_table.update_data_in_blocks(
        flex.double(8, 1.0), dataset_id=0, column="inverse_scale_factor"
    )
    scaler.round_of_outlier_rejection()
    # Only the true glitch (index 3) is rejected; all 4 unmodelled-feature obs survive!
    assert list(scaler.active_scalers[0].outliers) == [
        False,
        False,
        False,
        True,
        False,
        False,
        False,
        False,
    ]

    # Legacy mode="target" falsely rejects all 4 consistent observations of (0,0,2)
    KB_test_param.scaling_options.targeted_outlier_rejection = "target"
    scaler.round_of_outlier_rejection()
    assert list(scaler.active_scalers[0].outliers) == [
        False,
        False,
        False,
        True,
        True,
        True,
        True,
        True,
    ]

    # Still-shot datasets resolve "auto" -> "target"
    still_expts = ExperimentList(
        [
            _make_orthorhombic_experiment(0, False)[0],
            _make_orthorhombic_experiment(1, False)[0],
        ]
    )
    still_expts[0].scaling_model = KBScalingModel.from_data(KB_test_param, [], [])
    still_expts[1].scaling_model = expts[1].scaling_model
    KB_test_param.scaling_options.targeted_outlier_rejection = "auto"
    still_scaler = TargetScalerFactory.create_for_target_against_reference(
        KB_test_param, still_expts, [obs.copy(), target_refl.copy()]
    )
    assert still_scaler.resolve_targeted_outlier_mode() == "target"


def test_update_model_reference_variances_calibration(KB_test_param):
    """Verify resolution-dependent empirical sigma_A variance calibration on TargetScaler."""
    uc = uctbx.unit_cell((30.0, 31.0, 32.0, 90.0, 90.0, 90.0))
    sweep_expts = _make_orthorhombic_experiment(idval=0, is_sweep=True)
    target_expts = _make_orthorhombic_experiment(idval=1, is_sweep=False)
    sweep_expts[0].crystal.set_unit_cell(uc)
    target_expts[0].crystal.set_unit_cell(uc)
    expts = ExperimentList([sweep_expts[0], target_expts[0]])
    expts[0].scaling_model = KBScalingModel.from_data(KB_test_param, [], [])
    expts[1].scaling_model = KBScalingModel.from_data(KB_test_param, [], [])
    expts[1].scaling_model.set_scaling_model_as_scaled()
    expts[1].scaling_model.configdict["is_model_reference"] = True

    hkls = [(h, k, 1) for h in range(1, 10) for k in range(1, 11)]  # 90 unique HKLs
    ds = [uc.d(hkl) for hkl in hkls]
    d_max = max(ds)
    d_min = min(ds)

    t_int = flex.double()
    t_var = flex.double()
    t_hkl = flex.miller_index()
    t_d = flex.double()

    o_int = flex.double()
    o_var = flex.double()
    o_hkl = flex.miller_index()
    o_d = flex.double()

    for idx, (hkl, d_val) in enumerate(zip(hkls, ds)):
        i_mod = 1000.0
        # Fractional discrepancy increases from ~4% at low res to ~32% at high res
        frac = 0.04 + 0.28 * (
            (1.0 / d_val**2 - 1.0 / d_max**2) / (1.0 / d_min**2 - 1.0 / d_max**2)
        )
        sign = 1.0 if (idx % 2 == 0) else -1.0
        i_true = i_mod * (1.0 + sign * frac)

        t_hkl.append(hkl)
        t_int.append(i_mod)
        t_var.append((0.05 * i_mod) ** 2)
        t_d.append(d_val)

        # Two redundant symmetry observations per reflection
        for sym_sign in (1, -1):
            o_hkl.append((sym_sign * hkl[0], hkl[1], hkl[2]))
            o_int.append(i_true)
            o_var.append(4.0)
            o_d.append(d_val)

    target_refl = flex.reflection_table()
    target_refl["intensity"] = t_int
    target_refl["variance"] = t_var
    target_refl["miller_index"] = t_hkl
    target_refl["d"] = t_d
    target_refl.set_flags(flex.bool(len(hkls), True), target_refl.flags.integrated)
    target_refl["id"] = flex.int(len(hkls), 1)
    target_refl.experiment_identifiers()[1] = "1"

    obs_refl = flex.reflection_table()
    obs_refl["intensity.sum.value"] = o_int
    obs_refl["intensity.sum.variance"] = o_var
    obs_refl["miller_index"] = o_hkl
    obs_refl["d"] = o_d
    obs_refl["partiality"] = flex.double(o_int.size(), 1.0)
    obs_refl.set_flags(flex.bool(o_int.size(), True), obs_refl.flags.integrated_sum)
    obs_refl["id"] = flex.int(o_int.size(), 0)
    obs_refl.experiment_identifiers()[0] = "0"

    KB_test_param.reflection_selection.intensity_choice = "sum"
    scaler = TargetScalerFactory.create_for_target_against_reference(
        KB_test_param, expts, [obs_refl, target_refl]
    )
    scaler.active_scalers[0].reflection_table["inverse_scale_factor"] = flex.double(
        o_int.size(), 1.0
    )
    scaler.update_model_reference_variances()

    updated_var = scaler.single_scalers[0].reflection_table["variance"]
    low_res_sel = t_d > 7.0
    high_res_sel = t_d < 3.5
    mean_low_var = flex.mean(updated_var.select(low_res_sel))
    mean_high_var = flex.mean(updated_var.select(high_res_sel))
    assert mean_high_var > 4.0 * mean_low_var


def test_precondition_and_restore_target_scale(KB_test_param):
    """Verify large target/data intensity offsets (>10x) precondition cleanly and restore exact absolute scale."""
    target_reflections = generated_target_refl()
    # Inflate target intensities by 1e5 (typical |F_model|^2 vs detector counts)
    scale_mult = 1e5
    target_reflections["intensity.prf.value"] *= scale_mult
    target_reflections["intensity.prf.variance"] *= scale_mult**2
    target_reflections["intensity.sum.value"] *= scale_mult
    target_reflections["intensity.sum.variance"] *= scale_mult**2

    reflections = generated_refl_to_scale()
    experiments = generate_test_expt()
    experiments.append(generate_test_expt(idval=1)[0])
    experiments[0].scaling_model = KBScalingModel.from_data(KB_test_param, [], [])
    experiments[0].scaling_model.set_scaling_model_as_scaled()
    experiments[1].scaling_model = KBScalingModel.from_data(KB_test_param, [], [])

    targetscaler = TargetScalerFactory.create(
        KB_test_param, experiments, [target_reflections, reflections]
    )
    targetscaler.precondition_target_scale()
    assert targetscaler._target_scale_factor > 1e4
    targetscaler.perform_scaling()
    targetscaler.restore_target_scale(rebuild_Ih=True)
    assert targetscaler._target_scale_factor == 1.0

    # Restored scale parameter must include the 1 / scale_mult factor while decay B is invariant
    assert list(
        targetscaler.unscaled_scalers[0].components["scale"].parameters
    ) == pytest.approx([((4.0 ** (-1.0 / 3.0)) / 2.0) / scale_mult], rel=1e-4)
    assert list(
        targetscaler.unscaled_scalers[0].components["decay"].parameters
    ) == pytest.approx([(log(4.0) * 8.0 / 3.0)], rel=1e-4)
