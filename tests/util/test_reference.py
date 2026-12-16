from __future__ import annotations

import os

import pytest

from cctbx import crystal, miller, sgtbx, uctbx
from iotbx import mtz
from mmtbx.command_line import cif_as_mtz

from dials.array_family import flex
from dials.util.reference import (
    extract_free_set_indices,
    intensities_from_reference_data_file,
    intensities_from_reference_file,
    intensities_from_reference_model_file,
)


def test_intensities_from_reference_model(dials_data):
    "Test importing from a pdb/cif model"

    pdb_file = os.fspath(dials_data("cunir_serial") / "2BW4.pdb")
    intensities = intensities_from_reference_file(pdb_file)
    assert intensities.data()
    assert not intensities.anomalous_flag()

    i2 = intensities_from_reference_model_file(pdb_file, wavelength=1.0)
    assert i2.data()
    assert i2.anomalous_flag()

    bad_input = "bad.pdbb"
    with pytest.raises(ValueError):
        _ = intensities_from_reference_file(bad_input)
    with pytest.raises(ValueError):
        _ = intensities_from_reference_model_file(bad_input)

    # Now try with the cif model
    cif_file = os.fspath(dials_data("cunir_serial") / "2bw4.cif")
    i3 = intensities_from_reference_file(cif_file, wavelength=1.0)
    assert i3.data()
    assert i3.anomalous_flag()


def test_intensities_from_reference_data_file(dials_data, tmp_path):
    "Test importing from an mtz/cif datafile"

    mtz_file = os.fspath(
        dials_data("x4wide_processed") / "AUTOMATIC_DEFAULT_scaled.mtz"
    )
    intensities = intensities_from_reference_file(mtz_file)
    assert intensities.data()
    assert intensities.anomalous_flag()

    i2 = intensities_from_reference_data_file(mtz_file)
    assert i2.data() == intensities.data()

    bad_input = "bad.mtzz"
    with pytest.raises(ValueError):
        _ = intensities_from_reference_data_file(bad_input)

    # Now try with the cif data file from PDB entry 2BW4
    cif_file = os.fspath(dials_data("cunir_serial") / "2bw4-sf.cif")
    i3 = intensities_from_reference_file(cif_file)
    assert i3.data()
    # In this file, the data is not anomalous
    assert not i3.anomalous_flag()

    mtz_file = os.fspath(tmp_path / "2bw4.mtz")
    cif_as_mtz.process_files(
        file_name=cif_file,
        crystal_symmetry=crystal.symmetry(unit_cell=None, space_group=None),
        output_file_name=os.fspath(mtz_file),
        wavelength_id=None,
        crystal_id=None,
        show_details_if_error=False,
        output_r_free_label="FREERFLAG",
    )

    i4 = intensities_from_reference_file(mtz_file)
    assert i4.data()
    # In this file, the data is not anomalous
    assert not i4.anomalous_flag()


def test_intensity_array_from_mtz_labels_and_model_fallback(tmp_path):
    """Test explicit mtz_labels selection and calculated model-column fallback."""
    cs = crystal.symmetry(
        unit_cell=uctbx.unit_cell((10.0, 11.0, 12.0, 90.0, 90.0, 90.0)),
        space_group_info=sgtbx.space_group_info("P 21 21 21"),
    )
    indices = flex.miller_index([(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)])
    ms = miller.set(crystal_symmetry=cs, indices=indices, anomalous_flag=False)

    f_obs = miller.array(
        ms,
        data=flex.double([10.0, 20.0, 30.0, 40.0]),
        sigmas=flex.double([1.0, 2.0, 3.0, 4.0]),
    ).set_observation_type_xray_amplitude()
    f_calc = miller.array(
        ms,
        data=flex.complex_double([3.0 + 4.0j, 6.0 + 8.0j, 5.0 + 12.0j, 8.0 + 15.0j]),
    )
    f_model = miller.array(
        ms,
        data=flex.complex_double([2.0 + 0.0j, 3.0 + 0.0j, 4.0 + 0.0j, 5.0 + 0.0j]),
    )

    ds = f_obs.as_mtz_dataset(column_root_label="F")
    ds.add_miller_array(f_calc, column_root_label="FC_ALL_LS")
    ds.add_miller_array(f_model, column_root_label="FMODEL")
    mtz_obj = ds.mtz_object()
    mtz_obj.get_column("PHIFC_ALL_LS").set_label("PHIC_ALL_LS")
    combined_mtz = os.fspath(tmp_path / "combined_refmac.mtz")
    mtz_obj.write(combined_mtz)

    # Default behaviour prefers experimental F/SIGF over model columns
    i_default = intensities_from_reference_file(combined_mtz)
    assert i_default.sigmas() is not None
    assert list(i_default.data()) == pytest.approx([100.0, 400.0, 900.0, 1600.0])

    # Explicit mtz_labels selects calculated model columns (sigmas is None)
    i_fc = intensities_from_reference_file(
        combined_mtz, mtz_labels="FC_ALL_LS,PHIC_ALL_LS"
    )
    assert i_fc.sigmas() is None
    assert list(i_fc.data()) == pytest.approx([25.0, 100.0, 169.0, 289.0])

    i_fmodel = intensities_from_reference_file(
        combined_mtz, mtz_labels=["FMODEL", "PHIFMODEL"]
    )
    assert i_fmodel.sigmas() is None
    assert list(i_fmodel.data()) == pytest.approx([4.0, 9.0, 16.0, 25.0])

    with pytest.raises(KeyError, match="Requested mtz_labels"):
        intensities_from_reference_file(combined_mtz, mtz_labels="NO_SUCH_COL")

    # Model-only MTZ automatically falls back to model columns
    model_only_mtz = os.fspath(tmp_path / "model_only.mtz")
    f_calc.as_mtz_dataset(column_root_label="FC_ALL_LS").mtz_object().write(
        model_only_mtz
    )
    i_fallback = intensities_from_reference_file(model_only_mtz)
    assert i_fallback.sigmas() is None
    assert list(i_fallback.data()) == pytest.approx([25.0, 100.0, 169.0, 289.0])


def test_extract_free_set_indices(tmp_path):
    """Test extraction of FreeR test-set Miller indices across CCP4, Phenix and mmCIF conventions."""
    cs = crystal.symmetry(
        unit_cell=uctbx.unit_cell((10.0, 11.0, 12.0, 90.0, 90.0, 90.0)),
        space_group_info=sgtbx.space_group_info("P 21 21 21"),
    )
    indices = flex.miller_index(
        [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1)]
    )
    ms = miller.set(crystal_symmetry=cs, indices=indices, anomalous_flag=False)

    # CCP4 integer convention: 0 = free, 1..19 = work
    ccp4_flags = miller.array(ms, data=flex.int([0, 1, 2, 0, 3, 4]))
    ccp4_mtz = os.fspath(tmp_path / "ccp4_free.mtz")
    ccp4_flags.as_mtz_dataset(column_root_label="FreeR_flag").mtz_object().write(
        ccp4_mtz
    )
    assert list(extract_free_set_indices(ccp4_mtz, free_set_value=0)) == [
        (1, 0, 0),
        (1, 1, 0),
    ]
    assert list(extract_free_set_indices(ccp4_mtz, free_set_value=3)) == [(1, 0, 1)]

    # Phenix 0/1 integer convention where 1 is the minority free set and 0 is work
    phenix_flags = miller.array(ms, data=flex.int([0, 0, 1, 0, 0, 0]))
    phenix_mtz = os.fspath(tmp_path / "phenix_free.mtz")
    phenix_flags.as_mtz_dataset(column_root_label="R-free-flags").mtz_object().write(
        phenix_mtz
    )
    assert list(extract_free_set_indices(phenix_mtz, free_set_value=0)) == [(0, 0, 1)]

    # MTZ without FreeR column returns None
    no_free_mtz = os.fspath(tmp_path / "no_free.mtz")
    mtz_ds = miller.array(ms, data=flex.double([1, 2, 3, 4, 5, 6])).as_mtz_dataset(
        column_root_label="I"
    )
    assert isinstance(mtz_ds.mtz_object(), mtz.object)
    mtz_ds.mtz_object().write(no_free_mtz)
    assert extract_free_set_indices(no_free_mtz) is None

    # Structure-factor mmCIF with _refln.status == 'f'
    sf_cif = tmp_path / "test_sf.cif"
    sf_cif.write_text(
        """data_rtesthf
loop_
_refln.index_h
_refln.index_k
_refln.index_l
_refln.status
_refln.F_meas_au
1 0 0 o 12.3
0 1 0 f 45.6
0 0 1 o 78.9
1 1 1 f 23.4
"""
    )
    assert list(extract_free_set_indices(os.fspath(sf_cif))) == [(0, 1, 0), (1, 1, 1)]
