from __future__ import annotations

import json
import math
import os
import pickle
import shutil
import subprocess
from unittest import mock

import pytest

from dxtbx.serialize import load
from scitbx import matrix

import dials.command_line.integrate
from dials.algorithms.integration.processor import _average_bbox_size
from dials.array_family import flex


def test_basic_integrate(dials_data, tmp_path):
    # Call dials.integrate

    exp = load.experiment_list(dials_data("centroid_test_data") / "experiments.json")
    exp[0].identifier = "foo"
    exp.as_json(tmp_path / "modified_input.json")

    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            "nproc=1",
            "modified_input.json",
            "profile.fitting=False",
            "integration.integrator=3d",
            "prediction.padding=0",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr

    experiments = load.experiment_list(tmp_path / "integrated.expt")
    assert experiments[0].identifier == "foo"

    table = flex.reflection_table.from_file(tmp_path / "integrated.refl")
    mask = table.get_flags(table.flags.integrated, all=False)
    assert len(table) == 1666
    assert mask.count(True) == 1666
    assert "id" in table
    for row in table.rows():
        assert row["id"] == 0

    assert dict(table.experiment_identifiers()) == {0: "foo"}

    originaltable = table

    (tmp_path / "integrated.refl").unlink()
    for i in range(1, 10):
        source = dials_data("centroid_test_data") / f"centroid_000{i}.cbf"
        destination = tmp_path / f"centroid_001{i}.cbf"
        try:
            destination.symlink_to(source)
        except OSError:
            shutil.copyfile(source, destination)

    with dials_data("centroid_test_data").joinpath("experiments.json").open("r") as fh:
        j = json.load(fh)
    assert j["scan"][0]["image_range"] == [1, 9]
    j["scan"][0]["image_range"] = [11, 19]
    assert j["scan"][0]["oscillation"] == [0.0, 0.2]
    j["scan"][0]["oscillation"] = [360.0, 0.2]
    j["experiment"][0]["identifier"] = "bar"
    with (tmp_path / "models.expt").open("w") as fh:
        json.dump(j, fh)

    # Call dials.integrate
    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            "nproc=1",
            "models.expt",
            "profile.fitting=False",
            "integration.integrator=3d",
            "prediction.padding=0",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr

    experiments = load.experiment_list(tmp_path / "integrated.expt")
    assert experiments[0].identifier == "bar"

    table = flex.reflection_table.from_file(tmp_path / "integrated.refl")
    assert dict(table.experiment_identifiers()) == {0: "bar"}
    mask1 = table.get_flags(table.flags.integrated, all=False)
    assert len(table) == 1666
    assert mask1.count(True) == 1666
    mask2 = originaltable.get_flags(table.flags.integrated, all=False)
    assert mask1.all_eq(mask2)
    t1 = table.select(mask1)
    t2 = originaltable.select(mask1)
    Cal_P1 = t1["xyzcal.mm"].parts()[2]
    Cal_Z1 = t1["xyzcal.px"].parts()[2]
    Obs_Z1 = t1["xyzobs.px.value"].parts()[2]
    # Obs_P1 = t1['xyzobs.mm.value'].parts()[2]
    Cal_Z2 = t2["xyzcal.px"].parts()[2]
    Cal_P2 = t2["xyzcal.mm"].parts()[2]
    Obs_Z2 = t2["xyzobs.px.value"].parts()[2]
    # Obs_P2 = t2['xyzobs.mm.value'].parts()[2]
    diff_I = t1["intensity.sum.value"] - t2["intensity.sum.value"]
    diff_Cal_Z = Cal_Z1 - (Cal_Z2 + 10)
    diff_Obs_Z = Obs_Z1 - (Obs_Z2 + 10)
    diff_Cal_P = Cal_P1 - (Cal_P2 + 2 * math.pi)
    # diff_Obs_P = Obs_P1 - (Obs_P2 + 2*math.pi)
    assert flex.abs(diff_I).all_lt(1e-7)
    assert flex.abs(diff_Cal_Z).all_lt(1e-7)
    assert flex.abs(diff_Cal_P).all_lt(1e-7)
    assert flex.abs(diff_Obs_Z).all_lt(1e-7)
    # assert(flex.abs(diff_Obs_P).all_lt(1e-7))


@pytest.mark.parametrize(
    ("block_size", "block_units"),
    [(None, None), (1, "degrees"), (2, "frames"), (1, "frames")],
)
def test_basic_blocking_options(dials_data, tmp_path, block_size, block_units):
    exp = load.experiment_list(dials_data("centroid_test_data") / "experiments.json")
    exp[0].identifier = "foo"
    exp.as_json(tmp_path / "modified_input.json")

    args = [shutil.which("dials.integrate"), "modified_input.json", "nproc=2"]
    if block_size:
        args.append(f"block.size={block_size}")
    if block_units:
        args.append(f"block.units={block_units}")

    result = subprocess.run(args, cwd=tmp_path, capture_output=True)
    assert not result.returncode and not result.stderr


@pytest.mark.skip(reason="3d threaded integrator")
def test_basic_threaded_integrate(dials_data, tmp_path):
    """Test the threaded integrator on single imageset data."""

    expts = dials_data("centroid_test_data") / "indexed.expt"
    refls = dials_data("centroid_test_data") / "indexed.refl"

    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            "nproc=1",
            "integration.integrator=3d_threaded",
            "background.algorithm=glm",
            "njobs=2",
            "nproc=2",
            refls,
            expts,
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    assert tmp_path.joinpath("integrated.refl").is_file()
    assert tmp_path.joinpath("integrated.expt").is_file()

    table = flex.reflection_table.from_file(tmp_path / "integrated.refl")
    assert table.size() == 3526
    assert set(table["id"]) == {0}
    assert table.select(table["id"] == 0).size() == 3526


@pytest.mark.parametrize("fitting", [True, False])
def test_mp_threads_same_as_serial(dials_data, tmp_path, fitting):
    """mp.threads integrates in one process, the same as one serial block."""
    expts = dials_data("centroid_test_data") / "indexed.expt"
    refls = dials_data("centroid_test_data") / "indexed.refl"
    tables = []
    for name, options in (
        ("serial", ["nproc=1"]),
        ("threads", ["nproc=3", "mp.threads=True"]),
    ):
        cwd = tmp_path / name
        cwd.mkdir()
        result = subprocess.run(
            [
                shutil.which("dials.integrate"),
                expts,
                refls,
                f"profile.fitting={fitting}",
                "background.algorithm=glm",
                *options,
            ],
            cwd=cwd,
            capture_output=True,
        )
        assert not result.returncode and not result.stderr
        tables.append(flex.reflection_table.from_file(cwd / "integrated.refl"))
    serial, threaded = tables
    assert serial.size() == threaded.size() > 0
    keys = ["miller_index", "flags", "xyzobs.px.value", "intensity.sum.value"]
    keys.append("background.mean")
    if fitting:
        keys.extend(["intensity.prf.value", "intensity.prf.variance"])
    for key in keys:
        assert list(serial[key]) == list(threaded[key]), key


def test_basic_integrate_output_integrated_only(dials_data, tmp_path):
    exp = load.experiment_list(dials_data("centroid_test_data") / "experiments.json")
    exp[0].identifier = "bar"
    exp.as_json(tmp_path / "modified_input.json")

    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            "nproc=1",
            "modified_input.json",
            "profile.fitting=False",
            "integration.integrator=3d",
            "output_unintegrated_reflections=False",
            "prediction.padding=0",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr

    experiments = load.experiment_list(tmp_path / "integrated.expt")
    assert experiments[0].identifier == "bar"

    table = flex.reflection_table.from_file(tmp_path / "integrated.refl")
    mask = table.get_flags(table.flags.integrated, all=False)
    assert len(table) == 1666
    assert mask.count(False) == 0
    assert "id" in table
    for row in table.rows():
        assert row["id"] == 0

    assert dict(table.experiment_identifiers()) == {0: "bar"}


def test_integration_with_sampling(dials_data, tmp_path):
    exp = load.experiment_list(dials_data("centroid_test_data") / "experiments.json")
    exp[0].identifier = "foo"
    exp.as_json(tmp_path / "modified_input.json")

    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            "nproc=1",
            "modified_input.json",
            "profile.fitting=False",
            "sampling.integrate_all_reflections=False",
            "sampling.random_seed=42",
            "prediction.padding=0",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    experiments = load.experiment_list(tmp_path / "integrated.expt")
    assert experiments[0].identifier == "foo"

    table = flex.reflection_table.from_file(tmp_path / "integrated.refl")

    # account for random number generator in sampling
    assert len(table) == 839

    assert dict(table.experiment_identifiers()) == {0: "foo"}


def test_integration_with_sample_size(dials_data, tmp_path):
    exp = load.experiment_list(dials_data("centroid_test_data") / "experiments.json")
    exp[0].identifier = "foo"
    exp.as_json(tmp_path / "modified_input.json")

    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            "nproc=1",
            "modified_input.json",
            "profile.fitting=False",
            "sampling.integrate_all_reflections=False",
            "sampling.random_seed=42",
            "sampling.minimum_sample_size=500",
            "prediction.padding=0",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    experiments = load.experiment_list(tmp_path / "integrated.expt")
    assert experiments[0].identifier == "foo"
    table = flex.reflection_table.from_file(tmp_path / "integrated.refl")
    assert len(table) == 415
    assert dict(table.experiment_identifiers()) == {0: "foo"}


def test_integration_with_image_exclusions(dials_data, tmp_path):
    exp = load.experiment_list(dials_data("centroid_test_data") / "experiments.json")
    exp[0].identifier = "foo"
    exp.as_json(tmp_path / "modified_input.json")

    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            "nproc=1",
            "modified_input.json",
            "profile.fitting=False",
            "exclude_images=4:6",
            "sampling.random_seed=42",
            "prediction.padding=0",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    experiments = load.experiment_list(tmp_path / "integrated.expt")
    assert experiments[0].identifier == "foo"

    table = flex.reflection_table.from_file(tmp_path / "integrated.refl")

    assert len(table) == 91

    # NB the excluded range of centroids is actually wider than the
    # exclude_images specification, because reflections that extend onto the
    # excluded images are also rejected.
    _, _, z = table["xyzcal.px"].parts()
    assert len(z.select((z > 3) & (z < 7))) == 0


def test_imageset_id_output_with_multi_sweep(dials_data, tmp_path):
    """Test that imageset ids are correctly output for multi-sweep integration."""
    # Just integrate 15 images for each sweep

    images1 = dials_data("l_cysteine_dials_output") / "l-cyst_01_000*.cbf"
    images2 = dials_data("l_cysteine_dials_output") / "l-cyst_02_000*.cbf"

    result = subprocess.run(
        [shutil.which("dials.import"), images1, images2],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    result = subprocess.run(
        [shutil.which("dials.find_spots"), tmp_path / "imported.expt", "nproc=1"],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    result = subprocess.run(
        [
            shutil.which("dials.index"),
            tmp_path / "imported.expt",
            tmp_path / "strong.refl",
            "joint_indexing=True",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr

    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            "nproc=1",
            tmp_path / "indexed.expt",
            tmp_path / "indexed.refl",
            "profile.fitting=False",
            "gaussian_rs.min_spots.overall=0",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    table = flex.reflection_table.from_file(tmp_path / "integrated.refl")
    assert set(table["imageset_id"]) == {0, 1}
    # check that we have approx 50% in each
    n0 = (table["imageset_id"] == 0).count(True)
    n = table.size()
    n1 = (table["imageset_id"] == 1).count(True)
    assert (n0 / n > 0.4) and (n0 / n < 0.6)
    assert (n1 / n > 0.4) and (n1 / n < 0.6)

    # now try again with adding unintegrated reflections
    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            "nproc=1",
            tmp_path / "indexed.expt",
            tmp_path / "indexed.refl",
            "profile.fitting=False",
            "gaussian_rs.min_spots.overall=0",
            "output_unintegrated_reflections=False",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    table = flex.reflection_table.from_file(tmp_path / "integrated.refl")
    assert set(table["imageset_id"]) == {0, 1}
    # check that we have approx 50% in each
    n0 = (table["imageset_id"] == 0).count(True)
    n = table.size()
    n1 = (table["imageset_id"] == 1).count(True)
    assert (n0 / n > 0.4) and (n0 / n < 0.6)
    assert (n1 / n > 0.4) and (n1 / n < 0.6)


def test_basic_integration_with_profile_fitting(dials_data, tmp_path):
    expts = dials_data("centroid_test_data") / "indexed.expt"
    refls = dials_data("centroid_test_data") / "indexed.refl"
    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            "nproc=1",
            expts,
            refls,
            "profile.fitting=True",
            "sampling.integrate_all_reflections=False",
            "sampling.random_seed=42",
            "sampling.minimum_sample_size=500",
            "prediction.padding=0",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    table = flex.reflection_table.from_file(tmp_path / "integrated.refl")
    assert len(table) == 436

    prf = table.get_flags(table.flags.integrated_prf)
    zero = table["intensity.prf.value"] == 0.0
    prf_and_zero = prf & zero
    assert prf_and_zero.count(True) == 0


def test_frame_slice_shoeboxes(dials_data, tmp_path):
    expts = dials_data("centroid_test_data") / "indexed.expt"
    refls = dials_data("centroid_test_data") / "indexed.refl"
    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            # More than one process, so the tables are passed back by pickling
            "nproc=2",
            expts,
            refls,
            "frame_slice_shoeboxes=True",
            "prediction.padding=0",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    table = flex.reflection_table.from_file(tmp_path / "integrated.refl")
    assert "frame_sliced_shoebox" in table

    # Every reflection should have been sliced over the frames of its bounding box
    sliced = table["frame_sliced_shoebox"]
    zsize = flex.size_t(bbox[5] - bbox[4] for bbox in table["bbox"])
    assert (sliced.num_frames() == zsize).all_eq(True)

    # The rotation angle of each frame should be the scan angle at its centre.
    # A one-based image number f covers array indices f - 1 to f
    expt = load.experiment_list(tmp_path / "integrated.expt")[0]
    scan = expt.scan
    for i in (0, len(table) // 2, len(table) - 1):
        expected = [
            scan.get_angle_from_array_index(f - 0.5, deg=False)
            for f in sliced[i].frames
        ]
        assert list(sliced[i].phi) == pytest.approx(expected)

    # The excitation error of each frame should be the distance of the rotated
    # reciprocal lattice point from the surface of the Ewald sphere, measured
    # along the beam. Here the crystal, the beam and the goniometer are all
    # stationary over the scan
    gonio = expt.goniometer
    axis = matrix.col(gonio.get_rotation_axis_datum())
    S = matrix.sqr(gonio.get_setting_rotation())
    F = matrix.sqr(gonio.get_fixed_rotation())
    A = matrix.sqr(expt.crystal.get_A())
    s0 = matrix.col(expt.beam.get_s0())
    beam = s0.normalize()
    for i in range(len(table)):
        h = matrix.col(table["miller_index"][i])
        expected = []
        for phi in sliced[i].phi:
            R = matrix.sqr(axis.axis_and_angle_as_r3_rotation_matrix(phi, deg=False))
            r = S * R * F * A * h
            along = r.dot(beam)
            across_sq = r.length_sq() - along**2
            expected.append(math.sqrt(s0.length_sq() - across_sq) - s0.length() - along)
        assert list(sliced[i].excitation_error) == pytest.approx(expected)

    # The per-frame partialities partition the rocking curve of the reflection
    # over its frames, so they should sum to the partiality of the whole
    # reflection, as calculated independently by PartialityCalculator3D
    summed_partiality = flex.double(
        sum(sliced[i].partiality) for i in range(len(table))
    )
    assert list(summed_partiality) == pytest.approx(list(table["partiality"]))

    # Summing the per-frame summation intensities should recover the summation
    # intensity of the whole reflection
    integrated = table.get_flags(table.flags.integrated_sum)
    summed = flex.double(sum(sliced[i].summation_intensity) for i in range(len(table)))
    difference = flex.abs(summed - table["intensity.sum.value"]).select(integrated)
    # The shoebox data are single precision, so scale the tolerance accordingly
    tolerance = 1e-6 * flex.max(flex.abs(table["intensity.sum.value"]))
    assert (difference < tolerance).all_eq(True)

    # So should summing the per-frame variances. Where the intensity of the
    # whole reflection is negative though, the variance of the whole reflection
    # takes its absolute value, which adds twice that intensity to a total that
    # the frames, which make no such adjustment, cannot reproduce
    intensity = table["intensity.sum.value"]
    negative = intensity < 0.0
    expected = table["intensity.sum.variance"].deep_copy()
    expected.set_selected(
        negative, expected.select(negative) + 2.0 * intensity.select(negative)
    )
    summed = flex.double(
        sum(sliced[i].summation_intensity_variance) for i in range(len(table))
    )
    difference = flex.abs(summed - expected).select(integrated)
    tolerance = 1e-6 * flex.max(flex.abs(expected))
    assert (difference < tolerance).all_eq(True)


def test_frame_slice_shoeboxes_not_available_for_flat3d(dials_data, tmp_path):
    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            "nproc=1",
            dials_data("centroid_test_data") / "indexed.expt",
            dials_data("centroid_test_data") / "indexed.refl",
            "frame_slice_shoeboxes=True",
            "integrator=flat3d",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert result.returncode
    assert b"cannot be used with integrator=flat3d" in result.stderr


def test_multi_sweep(dials_data, tmp_path):
    expts = str(dials_data("centroid_test_data") / "multi_sweep_indexed.expt")
    refls = str(dials_data("centroid_test_data") / "multi_sweep_indexed.refl")
    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            "nproc=1",
            expts,
            refls,
            "prediction.padding=0",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    assert (tmp_path / "integrated.refl").is_file()
    assert (tmp_path / "integrated.expt").is_file()

    experiments = load.experiment_list(tmp_path / "integrated.expt")
    for i, expt in enumerate(experiments):
        assert expt.identifier == str(100 + i)

    table = flex.reflection_table.from_file(tmp_path / "integrated.refl")
    assert len(table) == 3530
    assert dict(table.experiment_identifiers()) == {0: "100", 1: "101"}

    # Check the results
    T1 = table[:1765]
    T2 = table[1765:]
    ID1 = list(set(T1["id"]))
    ID2 = list(set(T2["id"]))
    assert len(ID1) == 1
    assert len(ID2) == 1
    assert ID1[0] == 0
    assert ID2[0] == 1
    I1 = T1["intensity.prf.value"]
    I2 = T2["intensity.prf.value"]
    F1 = T1.get_flags(T1.flags.integrated_prf)
    F2 = T2.get_flags(T2.flags.integrated_prf)
    assert F1 == F2
    I1 = I1.select(F1)
    I2 = I2.select(F2)
    assert flex.abs(I1 - I2) < 1e-6


def test_multi_lattice(dials_data, tmp_path):
    expt = str(dials_data("trypsin_multi_lattice") / "refined.expt")
    refl = str(dials_data("trypsin_multi_lattice") / "refined.refl")

    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            "nproc=1",
            "d_min=4",
            "prediction.padding=0",
            expt,
            refl,
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    assert (tmp_path / "integrated.refl").is_file()
    assert (tmp_path / "integrated.expt").is_file()

    # Expected identifiers (should be unchanged from the input)
    expected_identifiers = {
        0: "54924b82-9a0e-4b39-840d-0e14b780534b",
        1: "6c80adf7-3e6f-47a6-abca-916ec3c056a7",
        2: "7a8dbd6a-11be-429a-ba1f-2d855babaaa5",
        3: "1b0937cc-e16d-4778-b5b5-4ddc0f772b91",
        4: "6c745eeb-b835-4c4e-9a31-348ecd4607d8",
        5: "1584899c-8f81-4d82-b093-44abe1a6f859",
    }
    experiments = load.experiment_list(tmp_path / "integrated.expt")
    assert [e.identifier for e in experiments] == list(expected_identifiers.values())

    table = flex.reflection_table.from_file(tmp_path / "integrated.refl")
    assert len(table) == 4020
    assert dict(table.experiment_identifiers()) == expected_identifiers

    # all 6 experiments should have an imageset_id of zero as they share an imageset
    assert set(table["imageset_id"]) == {0}

    # Check output contains from six lattices
    exp_id = list(set(table["id"]))
    assert len(exp_id) == 6

    # Check all lattices have integrated reflections
    mask = table.get_flags(table.flags.integrated_prf)
    table = table.select(mask)
    exp_id = list(set(table["id"]))
    assert len(exp_id) == 6


def test_output_rubbish(dials_data, tmp_path):
    result = subprocess.run(
        [
            shutil.which("dials.index"),
            dials_data("centroid_test_data") / "imported_experiments.json",
            dials_data("centroid_test_data") / "strong.pickle",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    assert (tmp_path / "indexed.expt").is_file()
    assert (tmp_path / "indexed.refl").is_file()

    # Call dials.integrate
    result = subprocess.run(
        [
            shutil.which("dials.integrate"),
            "nproc=1",
            "indexed.expt",
            "indexed.refl",
            "profile.fitting=False",
            "prediction.padding=0",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr
    assert (tmp_path / "integrated.refl").is_file()

    table = flex.reflection_table.from_file(tmp_path / "integrated.refl")
    assert "id" in table
    for row in table.rows():
        assert row["id"] == 0

    assert list(table.experiment_identifiers().keys()) == [0]
    assert list(table.experiment_identifiers().values())  # not empty


def test_integrate_with_kapton(dials_data, tmp_path):
    data_dir = dials_data("integration_test_data")
    refl_path = str(data_dir / "kapton-idx-20161021225550223_indexed.refl")
    expt_path = str(data_dir / "kapton-idx-20161021225550223_refined.expt")
    image_path = str(data_dir / "kapton-20161021225550223.pickle")
    mask_path = str(data_dir / "kapton-mask.pickle")

    assert os.path.exists(refl_path)
    assert os.path.exists(expt_path)
    shutil.copy(refl_path, tmp_path)
    shutil.copy(image_path, tmp_path)

    templ_phil = """
      output {
        experiments = 'idx-20161021225550223_integrated_experiments_%s.expt'
        reflections = 'idx-20161021225550223_integrated_%s.refl'
      }
      integration {
        lookup.mask = '%s'
        integrator = stills
        profile.fitting = False
        background.algorithm = simple
        debug {
          output = True
          separate_files = False
          split_experiments = False
        }
      }
      profile {
        gaussian_rs.min_spots.overall = 0
      }
      absorption_correction {
        apply = %s
        algorithm = fuller_kapton
        fuller_kapton {
          smart_sigmas = True
        }
      }
"""
    without_kapton_phil = templ_phil % (
        "nokapton",
        "nokapton",
        mask_path,
        "False",
    )
    with_kapton_phil = templ_phil % (
        "kapton",
        "kapton",
        mask_path,
        "True",
    )

    (tmp_path / "integrate_without_kapton.phil").write_text(without_kapton_phil)

    (tmp_path / "integrate_with_kapton.phil").write_text(with_kapton_phil)

    # Call dials.integrate with and without kapton correction
    for phil in "integrate_without_kapton.phil", "integrate_with_kapton.phil":
        result = subprocess.run(
            [shutil.which("dials.integrate"), "nproc=1", refl_path, expt_path, phil],
            cwd=tmp_path,
            capture_output=True,
        )
        assert not result.returncode and not result.stderr

    results = []
    for mode in "kapton", "nokapton":
        table = flex.reflection_table.from_file(
            tmp_path / f"idx-20161021225550223_integrated_{mode}.refl"
        )
        millers = table["miller_index"]
        test_indices = {"zero": (-5, 2, -6), "low": (-2, -20, 7), "high": (-1, -10, 4)}
        test_rows = {k: millers.first_index(v) for k, v in test_indices.items()}
        test_I_sigsqI = {
            k: (table[v]["intensity.sum.value"], table[v]["intensity.sum.variance"])
            for k, v in test_rows.items()
        }
        results.append(test_I_sigsqI)
    assert results[0]["zero"][0] == results[1]["zero"][0]
    assert results[0]["zero"][1] - results[1]["zero"][1] < 0.0001
    assert False not in [results[0]["low"][i] > results[1]["low"][i] for i in (0, 1)]
    assert False not in [results[0]["high"][i] > results[1]["high"][i] for i in (0, 1)]


def test_average_bbox_size():
    """Test behaviour of function for obtaining average bbox size."""
    reflections = flex.reflection_table()
    reflections["bbox"] = flex.int6(*(flex.int(10, i) for i in range(6)))
    assert _average_bbox_size(reflections) == (1, 1, 1)


def test_reference_shoeboxes_freed_after_profile_modelling(dials_data):
    # The reference shoeboxes are only needed for the profile model. Check they
    # are deleted from the input table before integration starts.
    data = dials_data("centroid_test_data")
    experiments = load.experiment_list(data / "indexed.expt", check_format=True)
    reference = flex.reflection_table.from_file(data / "indexed.refl")
    assert "shoebox" in reference
    params = dials.command_line.integrate.working_phil.extract()

    def fake_create_integrator(params, experiments, predicted):
        assert "shoebox" not in reference
        raise RuntimeError("Stop before integrating")

    with mock.patch.object(
        dials.command_line.integrate, "create_integrator", fake_create_integrator
    ):
        with pytest.raises(RuntimeError, match="Stop before integrating"):
            dials.command_line.integrate.run_integration(params, experiments, reference)
    assert "shoebox" not in reference


def test_input_data_not_pickled_with_params(dials_data, tmp_path, monkeypatch):
    # The profile model keeps params.profile, and each sub-extract refers back to
    # the whole params tree. Check the input data are not part of it, otherwise
    # they are pickled into every task sent to a spawned worker process.
    monkeypatch.chdir(tmp_path)
    data = dials_data("centroid_test_data")
    sizes = {}

    def fake_run_integration(params, experiments, reference):
        sizes["profile"] = len(pickle.dumps(params.profile))
        sizes["integration"] = len(pickle.dumps(params.integration))
        raise RuntimeError("Stop before integrating")

    with mock.patch.object(
        dials.command_line.integrate, "run_integration", fake_run_integration
    ):
        with pytest.raises(SystemExit):
            dials.command_line.integrate.run(
                [str(data / "indexed.expt"), str(data / "indexed.refl")]
            )
    # About 4 kB without the input data, and 337 kB with them
    assert sizes["profile"] < 50_000
    assert sizes["integration"] < 50_000
