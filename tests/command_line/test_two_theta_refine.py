"""
Test command line program dials.two_theta_refine by running a job with saved
data and comparing with expected output.
"""

from __future__ import annotations

import shutil
import subprocess

import gemmi
import pytest

from dxtbx.model.experiment_list import ExperimentListFactory


def test(dials_data, tmp_path):
    """Test two theta refine on integrated data."""
    # use multiple scan small molecule data for this test
    data_dir = dials_data("l_cysteine_dials_output")
    prefix = (20, 25, 30, 35)
    exp_path = [data_dir / ("%d_integrated_experiments.json" % p) for p in prefix]
    pkl_path = [data_dir / ("%d_integrated.pickle" % p) for p in prefix]

    for pth in exp_path + pkl_path:
        assert pth.is_file(), f"{str(pth)} missing"

    cmd = (
        [
            shutil.which("dials.two_theta_refine"),
            "cif=refined_cell.cif",
            "mmcif=refined_cell.mmcif",
            "output.correlation_plot.filename=corrplot.png",
        ]
        + [str(p) for p in exp_path]
        + [str(p) for p in pkl_path]
    )

    print(cmd)

    # work in a temporary directory
    result = subprocess.run(cmd, cwd=tmp_path, capture_output=True)
    assert not result.returncode and not result.stderr
    assert (tmp_path / "refined_cell.expt").is_file()

    # _diffrn_reflns items describe all measured reflections, not those used
    # for cell refinement, so should not be written (#3290)
    for filename in ("refined_cell.cif", "refined_cell.mmcif"):
        block = gemmi.cif.read_file(str(tmp_path / filename)).sole_block()
        assert block.find_value("_cell_measurement_reflns_used") or block.find_value(
            "_cell_measurement.reflns_used"
        )
        assert not [
            item for item in block if item.pair and "_diffrn_reflns" in item.pair[0]
        ]

    ref_exp = ExperimentListFactory.from_json_file(
        tmp_path / "refined_cell.expt", check_format=False
    )

    xls = ref_exp.crystals()
    assert len(xls) == 4
    for xl in xls:
        assert xl.get_unit_cell() != xl.get_recalculated_unit_cell()
        # test refined crystal model against expected values
        assert xl.get_recalculated_unit_cell().parameters() == pytest.approx(
            (5.428022880, 8.144145476, 12.039666971, 90.0, 90.0, 90.0), 1e-4
        )
        assert xl.get_recalculated_cell_parameter_sd() == pytest.approx(
            (9.58081e-5, 0.000149909, 0.000215765, 0, 0, 0), 1e-4
        )
        assert xl.get_recalculated_cell_volume_sd() == pytest.approx(0.0116254298, 1e-4)


def test_two_theta_refine_scaled_data(dials_data, tmp_path):
    """Test two theta refine on scaled data."""
    location = dials_data("l_cysteine_4_sweeps_scaled")
    refls = str(location / "scaled_20_25.refl")
    expts = str(location / "scaled_20_25.expt")

    command = [
        shutil.which("dials.two_theta_refine"),
        refls,
        expts,
        "output.experiments=refined_cell.expt",
        "partiality_threshold=0.99",
    ]
    result = subprocess.run(command, cwd=tmp_path, capture_output=True)
    assert not result.returncode and not result.stderr
    assert (tmp_path / "refined_cell.expt").is_file()

    ref_exp = ExperimentListFactory.from_json_file(
        tmp_path / "refined_cell.expt", check_format=False
    )

    assert len(ref_exp.crystals()) == 2
    for xl in ref_exp.crystals():
        # test refined crystal model against expected values
        assert xl.get_recalculated_unit_cell().parameters() == pytest.approx(
            (5.426921, 8.146654, 12.037366, 90.0, 90.0, 90.0), 1e-4
        )
        assert xl.get_recalculated_cell_parameter_sd() == pytest.approx(
            (2.0123e-04, 2.8039e-04, 4.5284e-04, 0, 0, 0), 1e-4
        )
        assert xl.get_recalculated_cell_volume_sd() == pytest.approx(0.0237364, 1e-4)


def test_two_theta_refine_triclinic_centred_lattice(dials_data, tmp_path):
    """triclinic=True on a centred crystal (I 2 3) must refine all 6 cell
    parameters in the input crystal's centred lattice basis rather than writing
    a primitive P 1 cell onto the centred crystal."""
    location = dials_data("insulin_processed")
    expts = str(location / "integrated.expt")
    refls = str(location / "integrated.refl")
    orig_xl = ExperimentListFactory.from_json_file(expts, check_format=False)[0].crystal

    command = [
        shutil.which("dials.two_theta_refine"),
        expts,
        refls,
        "triclinic=True",
        "output.experiments=refined_cell.expt",
        "cif=refined_cell.cif",
        "mmcif=refined_cell.mmcif",
        "p4p=refined_cell.p4p",
    ]
    result = subprocess.run(command, cwd=tmp_path, capture_output=True)
    assert not result.returncode and not result.stderr

    ref_xl = ExperimentListFactory.from_json_file(
        tmp_path / "refined_cell.expt", check_format=False
    )[0].crystal
    assert ref_xl.get_space_group() == orig_xl.get_space_group()

    recalc_uc = ref_xl.get_recalculated_unit_cell()
    recalc_sd = ref_xl.get_recalculated_cell_parameter_sd()
    assert recalc_uc.parameters() == pytest.approx(
        orig_xl.get_unit_cell().parameters(), abs=0.2
    )
    assert recalc_uc.volume() == pytest.approx(
        orig_xl.get_unit_cell().volume(), rel=0.01
    )
    # All 6 lengths and angles were refined freely without cubic constraints
    a, b, c, alpha, beta, gamma = recalc_uc.parameters()
    assert max(a, b, c) - min(a, b, c) > 1e-3
    assert any(abs(angle - 90.0) > 1e-3 for angle in (alpha, beta, gamma))
    assert all(sd > 0 for sd in recalc_sd)
    assert ref_xl.get_recalculated_cell_volume_sd() > 0

    cif_block = gemmi.cif.read_file(str(tmp_path / "refined_cell.cif")).sole_block()
    assert float(cif_block.find_value("_cell_length_a").split("(")[0]) == pytest.approx(
        a, abs=1e-3
    )
    assert float(cif_block.find_value("_cell_volume").split("(")[0]) == pytest.approx(
        recalc_uc.volume(), abs=1.0
    )

    mmcif_block = gemmi.cif.read_file(str(tmp_path / "refined_cell.mmcif")).sole_block()
    assert float(mmcif_block.find_value("_cell.volume")) == pytest.approx(
        recalc_uc.volume(), abs=1e-3
    )

    p4p_lines = (tmp_path / "refined_cell.p4p").read_text().splitlines()
    cell_line = next(line for line in p4p_lines if line.startswith("CELL "))
    p4p_vals = [float(tok) for tok in cell_line.split()[1:]]
    assert p4p_vals == pytest.approx(
        [a, b, c, alpha, beta, gamma, recalc_uc.volume()], abs=1e-3
    )
