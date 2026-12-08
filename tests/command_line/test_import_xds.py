from __future__ import annotations

import shutil
import subprocess

import pytest

from dxtbx.model.experiment_list import ExperimentListFactory

from dials.array_family import flex


def test_import_integrate_hkl(dials_data, tmp_path):
    data = dials_data("centroid_test_data")
    result = subprocess.run(
        [shutil.which("dials.import_xds"), data / "INTEGRATE.HKL"],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    assert (tmp_path / "integrate_hkl.refl").is_file()

    table = flex.reflection_table.from_file(tmp_path / "integrate_hkl.refl")
    assert "miller_index" in table
    assert "id" in table
    assert "panel" in table
    assert "xyzcal.px" in table
    assert "xyzobs.px.value" in table
    assert "intensity.cor.value" in table
    assert "intensity.cor.variance" in table
    assert len(table) == 174911


def check_imported_positions(table, experiments):
    """xyzcal.mm is xyzcal.px in mm/rad; unobserved reflections (XDS's zero
    xyzobs) have xyzobs set to xyzcal; s1, zeta and lp of every reflection
    are those of the calculated position."""
    expt = experiments[0]
    unobserved = table.get_flags(table.flags.not_suitable_for_refinement)
    assert unobserved.count(True) > 0
    xyzcal_mm = flex.vec3_double()
    for (x, y, z), p in zip(table["xyzcal.px"], table["panel"]):
        mm = expt.detector[p].pixel_to_millimeter((x, y))
        xyzcal_mm.append((*mm, expt.scan.get_angle_from_array_index(z, deg=False)))
    assert table["xyzcal.mm"].as_numpy_array() == pytest.approx(
        xyzcal_mm.as_numpy_array(), abs=1e-6
    )
    sel = table.select(unobserved)
    assert sel["xyzobs.px.value"].as_numpy_array() == pytest.approx(
        sel["xyzcal.px"].as_numpy_array()
    )
    assert sel["xyzobs.mm.value"].as_numpy_array() == pytest.approx(
        sel["xyzcal.mm"].as_numpy_array()
    )
    recomputed = table.copy()
    recomputed["xyzobs.mm.value"] = xyzcal_mm
    recomputed.map_centroids_to_reciprocal_space(experiments)
    recomputed.compute_zeta(expt)
    recomputed.compute_corrections(experiments)
    for column in ("s1", "zeta", "lp"):
        assert table[column].as_numpy_array() == pytest.approx(
            recomputed[column].as_numpy_array()
        )


def test_import_integrate_hkl_calculated_positions(dials_data, tmp_path):
    # XDS integrates at, and computes the RLP of INTEGRATE.HKL for, the
    # calculated position: the s1, zeta and Lorentz-polarisation correction of
    # the import must be those of the calculated position too, for every
    # reflection.  For those that XDS did not observe as strong (XOBS = YOBS =
    # ZOBS = 0) the observed position would be pixel (0,0) on the first image.
    result = subprocess.run(
        [shutil.which("dials.import_xds"), dials_data("insulin_processed_xds_1")],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    table = flex.reflection_table.from_file(tmp_path / "integrate_hkl.refl")
    experiments = ExperimentListFactory.from_json_file(
        tmp_path / "xds_models.expt", check_format=False
    )
    check_imported_positions(table, experiments)


def test_import_spot_xds(dials_data, tmp_path):
    ## Make sure we can run this in a folder which just contains SPOT.XDS, as this
    ## is relied on by xia2 running XDS.
    shutil.copy(dials_data("centroid_test_data") / "SPOT.XDS", tmp_path)
    result = subprocess.run(
        [
            shutil.which("dials.import_xds"),
            tmp_path / "SPOT.XDS",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    assert (tmp_path / "spot_xds.refl").is_file()
    assert not (
        tmp_path / "xds_models.expt"
    ).is_file()  # Don't expect this to be created in this case.

    table = flex.reflection_table.from_file(tmp_path / "spot_xds.refl")
    assert "miller_index" in table
    assert "id" in table
    assert "panel" in table
    assert "xyzobs.px.value" in table
    assert "intensity.sum.value" in table
    assert len(table) == 742


def test_import_spot_xds_with_filtering(dials_data, tmp_path):
    result = subprocess.run(
        [
            shutil.which("dials.import_xds"),
            dials_data("centroid_test_data") / "SPOT.XDS",
            "remove_invalid=True",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    assert (tmp_path / "spot_xds.refl").is_file()

    table = flex.reflection_table.from_file(tmp_path / "spot_xds.refl")
    assert "miller_index" in table
    assert "id" in table
    assert "panel" in table
    assert "xyzobs.px.value" in table
    assert "intensity.sum.value" in table
    assert len(table) == 664


def test_from_xds_files(dials_data, tmp_path):
    # Import from the image files
    result = subprocess.run(
        [
            shutil.which("dials.import_xds"),
            dials_data("centroid_test_data"),
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr

    assert (tmp_path / "xds_models.expt").is_file()
    assert (tmp_path / "integrate_hkl.refl").is_file()


def test_from_xds_files_new(dials_data, tmp_path):
    # Import from more recent processed data.
    result = subprocess.run(
        [
            shutil.which("dials.import_xds"),
            dials_data("insulin_processed_xds_1"),
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr

    assert (tmp_path / "xds_models.expt").is_file()
    assert (tmp_path / "integrate_hkl.refl").is_file()

    # also use this as an opportunity to test mmcif export
    # of this data ends with the correct citation.
    result = subprocess.run(
        [
            shutil.which("dials.export"),
            tmp_path / "xds_models.expt",
            tmp_path / "integrate_hkl.refl",
            "format=mmcif",
        ],
        cwd=tmp_path,
        capture_output=True,
    )

    assert not result.returncode and not result.stderr
    assert (tmp_path / "integrated.cif").is_file()

    expected_phrase = "Data integration with the XDS package"
    with open(tmp_path / "integrated.cif", "r") as f:
        for line in f.readlines():
            if expected_phrase in line:
                return
        # reached end and wasn't found
        assert False, "Expected phrase not in integrated.cif"
