from __future__ import annotations

from iotbx import cif, mtz, pdb

from dials.array_family import flex

reference_phil_str = """
reference_model {
  k_sol = 0.35
    .type = float
    .help = "Average solvent density to use when calculating the bulk solvent"
            "contribution to the structure factors from a structural model."
            "See Fokine and Urzhumtsev, Acta Cryst. (2002). D58, 1387-1392"
            "for further details on the meaning of this parameter."
    .expert_level = 3
  b_sol = 46.0
    .type = float
    .help = "Average solvent B-factor to use when calculating the bulk solvent"
            "contribution to the structure factors from a structural model."
            "See Fokine and Urzhumtsev, Acta Cryst. (2002). D58, 1387-1392"
            "for further details on the meaning of this parameter."
    .expert_level = 3
}
"""


def intensities_from_reference_file(
    filename,
    d_min=2.0,
    wavelength=None,
    k_sol=0.35,
    b_sol=46.0,
    mtz_labels=None,
):
    """
    Extract/calculate intensities from a reference file - which may contain data
    or a model, from a pdb, cif or mtz file. For cif, this can be a file
    containing measured data, or a pdb model conforming to mmcif, or an inorgranic
    cif conforming to core_cif.
    """
    if filename.endswith(".pdb"):
        return intensity_array_from_pdb_model_file(
            filename, d_min, wavelength, k_sol, b_sol
        )
    elif filename.endswith(".cif"):
        # need to see if file is a datafile or model file.
        # First try to interpret as a data file (quick and cheap to try)
        try:
            return intensity_array_from_cif_data_file(filename)
        except KeyError:
            return intensity_array_from_cif_model_file(
                filename, d_min, wavelength, k_sol, b_sol
            )
    elif filename.endswith(".mtz"):
        return intensity_array_from_mtz_file(filename, mtz_labels=mtz_labels)
    else:
        raise ValueError(
            "Unrecognised input format for reference file (expected .pdb, .cif or .mtz)"
        )


def intensities_from_reference_data_file(filename, mtz_labels=None):
    """
    Extract intensities from a reference data file (i.e. cif or mtz containing
    intensities/measured F values.
    """
    if filename.endswith(".cif"):
        return intensity_array_from_cif_data_file(filename)
    elif filename.endswith(".mtz"):
        return intensity_array_from_mtz_file(filename, mtz_labels=mtz_labels)
    else:
        raise ValueError(
            "Unrecognised input format for reference data file (expected .cif or .mtz)"
        )


def intensities_from_reference_model_file(
    filename, d_min=2.0, wavelength=None, k_sol=0.35, b_sol=46.0
):
    """
    Calculate intensities from a reference model file (i.e. cif or pdb containing
    a crystal structure).
    """
    if filename.endswith(".cif"):
        return intensity_array_from_cif_model_file(
            filename, d_min, wavelength, k_sol, b_sol
        )
    elif filename.endswith(".pdb"):
        return intensity_array_from_pdb_model_file(
            filename, d_min, wavelength, k_sol, b_sol
        )
    else:
        raise ValueError(
            "Unrecognised input format for reference model file (expected .cif or .pdb)"
        )


def intensity_array_from_cif_model_file(
    cif_file, d_min=2.0, wavelength=None, k_sol=0.35, b_sol=46.0
):
    """Return an intensity miller array from a cif file."""
    try:
        # First try to interpret as a MX cif data structure
        xray_structure = pdb.hierarchy.input(cif_file).xray_structure_simple()
    except AssertionError:
        # If this is not understood, try to read as an inorganic cif, using
        # direct methods to calculate the intensities.
        r = cif.reader(file_path=cif_file)
        xray_structure = list(r.build_crystal_structures().values())[0]
        ic = (
            xray_structure.structure_factors(
                anomalous_flag=True, d_min=d_min, algorithm="direct"
            )
            .f_calc()
            .as_intensity_array()
        )
    else:
        # Use the mmtbx methods for quick calculation of fs from model.
        ic = _mmtbx_intensity_from_structure(
            xray_structure, d_min, wavelength, k_sol, b_sol
        )
    return ic


def intensity_array_from_pdb_model_file(
    pdb_file, d_min=2.0, wavelength=None, k_sol=0.35, b_sol=46.0
):
    xray_structure = pdb.hierarchy.input(pdb_file).xray_structure_simple()
    ic = _mmtbx_intensity_from_structure(
        xray_structure, d_min, wavelength, k_sol, b_sol
    )
    return ic


def _mmtbx_intensity_from_structure(
    xray_structure, d_min, wavelength=None, k_sol=0.35, b_sol=46.0
):
    """Use the mmtbx methods for quick calculation of fs from model."""

    from mmtbx.utils import fmodel_from_xray_structure

    try:
        from mmtbx.command_line.fmodel import (
            fmodel_from_xray_structure_master_params as fmodel_phil,
        )
    except ImportError:
        from mmtbx.programs.fmodel import master_phil as fmodel_phil

    if wavelength:
        xray_structure.set_inelastic_form_factors(photon=wavelength, table="sasaki")
    params = fmodel_phil.extract()
    if d_min:
        params.high_resolution = d_min
    params.fmodel.k_sol = k_sol
    params.fmodel.b_sol = b_sol
    if wavelength:
        params.wavelength = wavelength
    fm = fmodel_from_xray_structure(xray_structure, params=params)
    ic = fm.f_model.as_intensity_array()
    return ic


def intensity_array_from_cif_data_file(cif_file):
    f = cif.reader(file_path=cif_file)
    # N.B. in mmcif files, the item is _refln.F_meas (or _refln.F_meas_au),
    # whereas for 'core_cif' inorganic cif the item is _refln_F_meas. This will
    # pick up both cases.
    for ma in f.as_miller_arrays():
        for l in ma.info().labels:
            if "F_meas" in l:
                return ma.as_intensity_array()
    raise KeyError("Unable to find F_meas in cif file")


def _array_to_intensities(ma):
    if ma.is_xray_intensity_array():
        return ma
    if ma.is_complex_array() or ma.is_xray_amplitude_array():
        return ma.as_intensity_array()
    if isinstance(ma.data(), flex.double):
        return ma.set_observation_type_xray_intensity()
    raise ValueError(
        f"Cannot convert MTZ columns {ma.info().labels} to xray intensity array"
    )


def intensity_array_from_mtz_file(filename, mtz_labels=None):
    m = mtz.object(filename)
    miller_arrays = m.as_miller_arrays()

    if mtz_labels:
        if isinstance(mtz_labels, str):
            requested = [s.strip() for s in mtz_labels.split(",") if s.strip()]
        else:
            requested = [
                s.strip() for item in mtz_labels for s in item.split(",") if s.strip()
            ]
        for ma in miller_arrays:
            if ma.info().labels == requested or (
                len(requested) == 1 and ma.info().labels[0] == requested[0]
            ):
                return _array_to_intensities(ma)
        available = [ma.info().labels for ma in miller_arrays]
        raise KeyError(
            f"Requested mtz_labels {requested} not found in {filename}. "
            f"Available column groups: {available}"
        )

    col_keys = [c.label() for c in m.columns()]
    I_labels_to_try = [
        ["I(+)", "SIGI(+)", "I(-)", "SIGI(-)"],
        ["I", "SIGI"],
        ["IMEAN", "SIGIMEAN"],
        ["IOBS", "SIGIOBS"],  # generated by phenix.cif_as_mtz
    ]
    F_labels_to_try = [
        ["F(+)", "SIGF(+)", "F(-)", "SIGF(-)"],
        ["F", "SIGF"],
        ["FOBS", "SIGFOBS"],  # generated by phenix.cif_as_mtz
    ]
    model_labels_to_try = [
        ["FMODEL", "PHIFMODEL"],
        ["F-model", "PHIF-model"],
        ["F-model(+)", "PHIF-model(+)", "F-model(-)", "PHIF-model(-)"],
        ["FC_ALL_LS", "PHIC_ALL_LS"],
        ["FC_ALL_LS", "PHIFC_ALL_LS"],
        ["FC_ALL", "PHIC_ALL"],
        ["FC_ALL", "PHIFC_ALL"],
        ["FC", "PHIC"],
        ["FC", "PHIFC"],
        ["IC"],
        ["FMODEL"],
        ["FC_ALL_LS"],
        ["FC_ALL"],
        ["FC"],
    ]
    for labels in I_labels_to_try:
        if all(k in col_keys for k in labels):
            for ma in miller_arrays:
                if ma.info().labels == labels:
                    return ma
    for labels in F_labels_to_try:
        if all(k in col_keys for k in labels):
            for ma in miller_arrays:
                if ma.info().labels == labels:
                    return ma.as_intensity_array()
    for labels in model_labels_to_try:
        if all(k in col_keys for k in labels):
            for ma in miller_arrays:
                if ma.info().labels == labels:
                    return _array_to_intensities(ma)
    raise KeyError("Unable to extract intensity array from mtz file")


def extract_free_set_indices(filename, free_set_value=0):
    """
    Extract Miller indices belonging to the crystallographic FreeR test set from
    an MTZ or structure-factor mmCIF file, or return None if no FreeR column is
    present.
    """
    if filename.endswith(".mtz"):
        m = mtz.object(filename)
        candidate_names = {
            "freer_flag",
            "free",
            "freerflag",
            "r-free-flags",
            "r-free-flags(+)",
            "rfree",
        }
        for ma in m.as_miller_arrays():
            first_label = ma.info().labels[0].lower()
            if (
                first_label in candidate_names
                or "freer" in first_label
                or "r-free" in first_label
            ):
                data = ma.data()
                if isinstance(data, flex.bool):
                    sel = data
                elif isinstance(data, flex.int):
                    sel = data == int(free_set_value)
                    # Handle Phenix-style 0/1 integer R-free flags where 1 is the minority free set
                    if sel.count(True) > 0.5 * data.size():
                        alt_sel = data == 1
                        if 0 < alt_sel.count(True) <= 0.5 * data.size():
                            sel = alt_sel
                else:
                    rounded = flex.int([int(round(x)) for x in data])
                    sel = rounded == int(free_set_value)
                    if sel.count(True) > 0.5 * rounded.size():
                        alt_sel = rounded == 1
                        if 0 < alt_sel.count(True) <= 0.5 * rounded.size():
                            sel = alt_sel
                if sel.count(True) > 0:
                    return ma.indices().select(sel)
        return None
    elif filename.endswith(".cif"):
        reader = cif.reader(file_path=filename)
        for block in reader.model().values():
            if "_refln.status" in block and ("_refln.index_h" in block):
                statuses = block["_refln.status"]
                hs = block["_refln.index_h"]
                ks = block["_refln.index_k"]
                ls = block["_refln.index_l"]
                free_idx = flex.miller_index()
                for h, k, l, st in zip(hs, ks, ls, statuses):
                    if st.strip().lower() == "f":
                        free_idx.append((int(h), int(k), int(l)))
                if free_idx.size() > 0:
                    return free_idx
        return None
    return None
