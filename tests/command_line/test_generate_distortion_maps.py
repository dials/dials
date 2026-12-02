from __future__ import annotations

import math
import pickle
import random
import shutil
import subprocess

import mrcfile
import numpy as np
import pytest
from skimage.measure import EllipseModel

from dxtbx import flumpy
from dxtbx.format.Format import Reader
from dxtbx.format.FormatCBFMini import FormatCBFMini
from dxtbx.imageset import ImageSet, ImageSetData, ImageSetFactory
from dxtbx.model import (
    BeamFactory,
    Crystal,
    Experiment,
    GoniometerFactory,
    ScanFactory,
)
from dxtbx.model.beam import Beam
from dxtbx.model.detector import Detector
from dxtbx.model.experiment_list import ExperimentList, ExperimentListFactory
from iotbx import phil
from libtbx import easy_run
from scitbx import matrix

from dials.algorithms.image.distortion.lens import (
    DistortionPlane,
    LensDistortionModel,
    lens_distortion_maps,
)
from dials.algorithms.spot_prediction import ScanStaticReflectionPredictor
from dials.array_family import flex
from dials.command_line.generate_distortion_maps import (
    circle_to_ellipse_transform,
    ellipse_to_circle_transform,
    run,
    scope,
)
from dials.util.image_viewer.slip_viewer.ellipse_frame import extract_ellipse_parameters


def make_detector():
    """Make a dummy 4 panel detector"""
    pixel_size_x = 0.1
    pixel_size_y = 0.1
    npixels_per_panel_x = 120
    npixels_per_panel_y = 160
    distance = 100
    fast = matrix.col((1, 0, 0))
    slow = matrix.col((0, -1, 0))
    s0u = matrix.col((0, 0, -1))

    shift_x = -1.0 * npixels_per_panel_x * pixel_size_x * fast
    shift_y = -1.0 * npixels_per_panel_y * pixel_size_y * slow
    beam_centre = distance * s0u
    orig = beam_centre + shift_x + shift_y

    d = Detector()
    root = d.hierarchy()
    root.set_local_frame(fast.elems, slow.elems, orig.elems)

    local_fast = matrix.col((1.0, 0.0, 0.0))
    local_slow = matrix.col((0.0, 1.0, 0.0))
    span_x = npixels_per_panel_x * pixel_size_x * local_fast
    span_y = npixels_per_panel_y * pixel_size_y * local_slow

    local_origins = [matrix.col((0, 0, 0)), span_x, span_y, span_x + span_y]

    for i, lo in enumerate(local_origins):
        p = d.add_panel()
        p.set_image_size((npixels_per_panel_x, npixels_per_panel_y))
        p.set_pixel_size((pixel_size_x, pixel_size_y))
        p.set_local_frame(local_fast.elems, local_slow.elems, lo.elems)

    return d


def test_translate(dials_data, run_in_tmp_path):
    """Test as written in https://github.com/dials/dials/issues/471. This
    is pretty slow!"""

    data_dir = dials_data("centroid_test_data")
    image_path = data_dir / "centroid_0001.cbf"

    # Generate distortion maps
    cmd = f"dials.generate_distortion_maps {image_path} dx=1 dy=2"
    easy_run.fully_buffered(command=cmd).raise_if_errors()

    # Import without correction
    cmd = f"dials.import {image_path}"
    easy_run.fully_buffered(command=cmd).raise_if_errors()
    expt1 = ExperimentListFactory.from_serialized_format("imported.expt")[0]

    # Should be no dx/dy lookup files
    assert not expt1.imageset.external_lookup.dx.filename
    assert not expt1.imageset.external_lookup.dy.filename

    # Import with correction
    cmd = f"dials.import {image_path} dx=dx.pickle dy=dy.pickle output.experiments=corrected.expt"

    easy_run.fully_buffered(command=cmd).raise_if_errors()
    expt2 = ExperimentListFactory.from_serialized_format("corrected.expt")[0]

    # Check that dx/dy lookup files have been set
    assert expt2.imageset.external_lookup.dx.filename
    assert expt2.imageset.external_lookup.dy.filename

    # Check mm positions are unaffected, but px positions are corrected
    mm1 = expt1.detector[0].get_beam_centre(expt1.beam.get_s0())
    mm2 = expt2.detector[0].get_beam_centre(expt2.beam.get_s0())
    px1 = expt1.detector[0].get_beam_centre_px(expt1.beam.get_s0())
    px2 = expt2.detector[0].get_beam_centre_px(expt2.beam.get_s0())
    assert mm1 == mm2
    assert px1[0] == px2[0] - 1
    assert px1[1] == px2[1] - 2


def test_ellipse_transforms():
    """See https://www.le.ac.uk/users/dsgp1/COURSES/TOPICS/quadrat.pdf for definitions"""

    # Generate random ellipse parameters
    phi = random.uniform(0, 360)
    l1 = random.uniform(0.5, 1.5)
    l2 = random.uniform(0.5, 1.5)

    # Check the transforms are inverses
    m1 = ellipse_to_circle_transform(phi, l1, l2)
    m2 = circle_to_ellipse_transform(phi, l1, l2)
    assert m2.elems == pytest.approx(m1.inverse().elems)

    # Generate some points around a circle
    ticks = np.arange(0, 2 * math.pi, math.pi / 10)
    radius = 5
    x = radius * np.cos(ticks)
    y = radius * np.sin(ticks)
    p1 = flex.vec2_double(zip(x, y))

    # Transform the points to an ellipse
    p2 = p1.__rmul__(m2)

    # Form the coefficients of the general ellipse equation,
    # a11 x^2 + 2 a12 xy + a22 y^2 = r^2
    cphi = math.cos(math.radians(phi))
    sphi = math.sin(math.radians(phi))
    a11 = l1 * cphi**2 + l2 * sphi**2
    a12 = (l2 - l1) * sphi * cphi
    a21 = a12
    a22 = l1 * sphi**2 + l2 * cphi**2
    A = matrix.sqr((a11, a12, a21, a22))

    # Calculate r^2 for the points on the ellipse, using the quadratic form x^T A x = r^2
    r_sq = p2.dot(p2.__rmul__(A))

    # Check that the points give the expected r^2
    assert r_sq == pytest.approx(radius**2)

    # When one of the scale parameters is 1.0, then the offsets should all have the same absolute
    # angle (the rotation fix from https://github.com/dials/dials/issues/3124#issuecomment-4109235695)
    l1 = 1.0
    m2 = circle_to_ellipse_transform(phi, l1, l2)
    p2 = p1.__rmul__(m2)
    offsets = p2 - p1
    x = flex.vec2_double(len(offsets), (1, 0))
    angles = abs(offsets.each_normalize().dot(x))
    assert angles.all_approx_equal(angles[0])


def test_elliptical_distortion_simple(run_in_tmp_path):
    """Create distortion maps for elliptical distortion using a dummy experiments
    with a small detector, for speed. Check those maps seem sensible"""

    # Make a detector model
    d = make_detector()

    # The beam is also essential for a experiments to be serialisable
    b = Beam((0, 0, 1), 1.0)

    # Create and write out a experiments
    imageset = ImageSet(ImageSetData(Reader(None, ["non-existent.cbf"]), None))
    imageset.set_detector(d)
    imageset.set_beam(b)
    experiments = ExperimentListFactory.from_imageset_and_crystal(imageset, None)
    experiments.as_json("dummy.expt")

    # Centre of distortion will be the far corner from the origin of the first
    # panel
    centre_xy = d[0].get_image_size_mm()

    # Generate distortion maps
    cmd = (
        "dials.generate_distortion_maps dummy.expt "
        "mode=ellipse centre_xy={},{} "
        "phi=90 l1=1.0 l2=0.95"
    ).format(*centre_xy)
    easy_run.fully_buffered(command=cmd).raise_if_errors()

    # Load the maps
    with open("dx.pickle", "rb") as f:
        dx = pickle.load(f)
    with open("dy.pickle", "rb") as f:
        dy = pickle.load(f)

    # Check there are 4 maps each
    assert len(dx) == len(dy) == 4

    # Ellipse has phi=90, so all correction is in the dx map. This is simplest
    # to understand because the fast direction is along the X axis.
    for arr in dy:
        assert min(arr) == pytest.approx(0.0)
        assert max(arr) == pytest.approx(0.0)

    # The ellipse correction is centred at the middle of the detector and all in
    # the X direction. Therefore we expect a few things from the dx maps:
    #
    # (1) Within each panel the columns of the array are identical.
    # (2) The two leftmost panels should be the same
    # (3) The two rightmost panels should be the same.
    # (4) One row from a panel on the left is a negated, reversed column from a
    #     panel on the right.
    #
    # All together expect the 4 dx maps to look something like this (indicative
    # values only):
    #
    # /------------\ /------------\
    # | 6  4  2  0 | | 0 -2 -4 -6 |
    # | 6  4  2  0 | | 0 -2 -4 -6 |
    # | 6  4  2  0 | | 0 -2 -4 -6 |
    # | 6  4  2  0 | | 0 -2 -4 -6 |
    # | 6  4  2  0 | | 0 -2 -4 -6 |
    # \------------/ \------------/
    # /------------\ /------------\
    # | 6  4  2  0 | | 0 -2 -4 -6 |
    # | 6  4  2  0 | | 0 -2 -4 -6 |
    # | 6  4  2  0 | | 0 -2 -4 -6 |
    # | 6  4  2  0 | | 0 -2 -4 -6 |
    # | 6  4  2  0 | | 0 -2 -4 -6 |
    # \------------/ \------------/

    # So the fundamental data is all in the first row of first panel's map
    dx0t = dx[0].matrix_transpose()
    row0 = dx0t.matrix_copy_column(0)

    # Test (1) from the above list for panel 0
    for i in range(1, d[0].get_image_size()[0]):
        assert row0 == pytest.approx(dx0t.matrix_copy_column(i))

    # Test (2)
    assert dx[0] == pytest.approx(dx[2])

    # Test (3)
    assert dx[1] == pytest.approx(dx[3])

    # Test (4)
    assert row0 == pytest.approx(
        -1.0 * dx[1].matrix_transpose().matrix_copy_column(0).reversed()
    )

    # Test (1) for panel 1 as well
    dx1t = dx[1].matrix_transpose()
    row0 = dx1t.matrix_copy_column(0)
    for i in range(1, d[0].get_image_size()[0]):
        assert row0 == pytest.approx(dx1t.matrix_copy_column(i))

    # The distortion is an ellipse pinched in by 5% (l2 = 0.95) horizontally.
    # The values in the correction map are _subtracted_ from the pixel positions
    # to correct for the distortion, which therefore pushes the pixel positions
    # outward horizontally to make the ellipse more circular.
    #
    # Check that the naive distance is 95% of the corrected distance for
    # the upper left pixel of the first panel.
    vec_centre_to_first_px = matrix.col(
        d[0].get_pixel_lab_coord((0.5, 0.5))
    ) - matrix.col(d[0].get_lab_coord(centre_xy))
    vec_distortion = matrix.col(
        (
            dx[0][0, 0] * d[0].get_pixel_size()[0],
            dy[0][0, 0] * d[0].get_pixel_size()[1],
            0.0,
        )
    )
    vec_corrected = vec_centre_to_first_px - vec_distortion
    fast = matrix.col(d[0].get_fast_axis())
    assert vec_centre_to_first_px.dot(fast) == pytest.approx(
        0.95 * vec_corrected.dot(fast)
    )


def create_ellipse_intersections(experiments, phi, l2):
    beam = experiments[0].beam
    panel = experiments[0].detector[0]

    # Put centre of distortion at the beam centre
    centre_xy = panel.get_beam_centre(beam.get_s0())

    # Get beam vector and two orthogonal vectors
    beamvec = matrix.col(beam.get_s0())
    bor1 = beamvec.ortho()
    bor2 = beamvec.cross(bor1)

    # Generate rays around a 2θ circle out to halfway to the panel edge
    d_min = panel.get_max_resolution_ellipse(beam)
    theta = math.asin(beam.get_wavelength() / (2 * d_min)) / 2
    n_rays = 100
    cone_base_centre = beamvec * math.cos(2.0 * theta)
    cone_base_radius = (beamvec * math.sin(2.0 * theta)).length()
    rad1 = bor1.normalize() * cone_base_radius
    rad2 = bor2.normalize() * cone_base_radius
    ticks = (2.0 * math.pi / n_rays) * flex.double_range(n_rays)
    offset1 = flex.vec3_double(n_rays, rad1) * flex.cos(ticks)
    offset2 = flex.vec3_double(n_rays, rad2) * flex.sin(ticks)
    rays = flex.vec3_double(n_rays, cone_base_centre) + offset1 + offset2

    # Get undistorted mm intersections on the detector
    circle_mm = flex.vec2_double((panel.get_ray_intersection(ray) for ray in rays))
    # from matplotlib import pyplot as plt
    # plt.scatter(*zip(*circle_mm))

    # Get the matrix to distort to the points to an ellipse
    l1 = 1.0
    m2 = circle_to_ellipse_transform(phi, l1, l2)

    # Distort the intersection points
    ellipse_mm = (circle_mm - centre_xy).__rmul__(m2) + centre_xy
    # plt.scatter(*zip(*ellipse_mm))
    # plt.gca().set_aspect("equal")
    # plt.show()

    # Get rays for the distorted intersections and get new intersections
    lab_coords = panel.get_lab_coord(ellipse_mm)
    rays = lab_coords.each_normalize() * (1.0 / beam.get_wavelength())
    panel = experiments[0].detector[0]
    intersections_px = flex.vec2_double(
        (panel.get_ray_intersection_px(ray) for ray in rays)
    )
    return intersections_px


def create_distorted_ellipse_image(image_path, tmp_path, beam_centre_px, phi, l2):
    """Helper function to write an image consisting of 100 points around an ellipse"""

    subprocess.run(
        [
            shutil.which("dials.import"),
            image_path,
            f"fast_slow_beam_centre={beam_centre_px[0]},{beam_centre_px[1]}",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    experiments = ExperimentList.from_file(tmp_path / "imported.expt")
    intersections_px = create_ellipse_intersections(experiments, phi, l2)

    # Now write out a new image consisting only of the points around the ellipse
    with mrcfile.open(image_path, permissive=True) as mrc_in:
        data = mrc_in.data.copy()
        exttyp = mrc_in.header["exttyp"]
        extended_header = mrc_in.extended_header.copy()

    # Set the data to zero, then set the points around the ellipse to 100
    data[:] = 0
    for f, s in intersections_px:
        data[int(s), int(f)] = 100

    with mrcfile.new(tmp_path / "ellipse_001.mrc", overwrite=True) as mrc_out:
        mrc_out.set_data(data.astype(np.float32))
        mrc_out.header["exttyp"] = exttyp
        mrc_out.set_extended_header(extended_header)


def test_undistort_an_ellipse(dials_data, tmp_path):
    """Check that impact points around an ellipse in lab space on a simple
    detector can be undistorted into a circle in pixel space"""

    # Create an image containing spots in an ellipse with the minor axis 80% the
    # length of the major axis, with the orientation of the major axis rotated by
    # a random angle from the fast axis. Shift the beam centre away from the image
    # centre for a more general test. Put it in the centre of a pixel so that the
    # correction at that pixel should be zero.
    beam_centre_px = (1040.5, 1010.5)
    phi = np.random.uniform(low=0.0, high=180.0)
    print(f"ellipse angle: φ={phi:.1f}°")
    l2 = 0.8
    image_path = dials_data("aluminium_standard") / "0p67_5s_0000.mrc"
    create_distorted_ellipse_image(image_path, tmp_path, beam_centre_px, phi, l2)

    # Import the new image and find the spots
    result = subprocess.run(
        [
            shutil.which("dials.import"),
            tmp_path / "ellipse_001.mrc",
            f"fast_slow_beam_centre={beam_centre_px[0]},{beam_centre_px[1]}",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    result = subprocess.run(
        [
            shutil.which("dials.find_spots"),
            tmp_path / "imported.expt",
            "min_spot_size=1",
        ],
        cwd=tmp_path,
        capture_output=True,
    )

    # Check that the the correct number of spots are found
    assert result.returncode == 0
    assert b"Saved 100 reflections to strong.refl" in result.stdout

    # Load the spots and calculate ellipse parameters as we would with the ellipse
    # tool in dials.image_viewer.
    strong = flex.reflection_table.from_file(tmp_path / "strong.refl")
    intersections_f, intersections_s, _ = strong["xyzobs.px.value"].parts()
    intersections_px = flex.vec2_double(intersections_f, intersections_s)
    try:
        ellipse = EllipseModel.from_estimate(np.array(intersections_px))
    except AttributeError:
        # Deprecated from skimage 0.26
        ellipse = EllipseModel()
        ellipse.estimate(np.array(intersections_px))
    phi_, a, b, centre_ = extract_ellipse_parameters(ellipse)
    l2_ = b / a
    assert phi_ == pytest.approx(phi, 0.1)
    assert l2_ == pytest.approx(l2, 0.01)
    assert centre_ == pytest.approx((beam_centre_px))

    # Generate and apply distortion maps using the ellipse parameters. Note the centre
    # must be in millimetres, not pixels.
    experiments = ExperimentList.from_file(tmp_path / "imported.expt")
    beam = experiments[0].beam
    panel = experiments[0].detector[0]
    centre_xy = panel.get_beam_centre(beam.get_s0())
    result = subprocess.run(
        [
            shutil.which("dials.generate_distortion_maps"),
            tmp_path / "imported.expt",
            "mode=ellipse",
            f"centre_xy={centre_xy[0]},{centre_xy[1]}",
            f"phi={phi_}",
            "l1=1.0",
            f"l2={l2_}",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr

    result = subprocess.run(
        [
            shutil.which("dials.import"),
            tmp_path / "ellipse_001.mrc",
            f"fast_slow_beam_centre={beam_centre_px[0]},{beam_centre_px[1]}",
            f"lookup.dx={tmp_path / 'dx.pickle'}",
            f"lookup.dy={tmp_path / 'dy.pickle'}",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr

    # Now find spots again
    result = subprocess.run(
        [
            shutil.which("dials.find_spots"),
            tmp_path / "imported.expt",
            "min_spot_size=1",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert result.returncode == 0
    strong = flex.reflection_table.from_file(tmp_path / "strong.refl")

    # The pixel positions should be unchanged.
    intersections_f_, intersections_s_, _ = strong["xyzobs.px.value"].parts()
    assert intersections_f_.all_eq(intersections_f)
    assert intersections_s_.all_eq(intersections_s)
    intersections_px = flex.vec2_double(intersections_f_, intersections_s_)

    # Now calculate mm positions, which should be undistorted into a circle
    experiments = ExperimentList.from_file(tmp_path / "imported.expt")
    beam = experiments[0].beam
    panel = experiments[0].detector[0]
    intersections_mm = panel.pixel_to_millimeter(intersections_px)

    # Get the radius of each of the intersections and check fractional error.
    # This seems to be less than 0.3% for l2=0.8
    shifted = intersections_mm - centre_xy
    x, y = shifted.parts()
    radius = flex.sqrt(x * x + y * y)
    mm_error = (max(radius) - min(radius)) / flex.mean(radius)
    print(f"mm_error = {mm_error * 100:.1f}%")
    assert mm_error < 0.0031

    # We will accept a radial error of up to 1 pixel
    assert radius.as_numpy_array() == pytest.approx(
        flex.mean(radius), abs=panel.get_pixel_size()[0]
    )

    # Visually inspect the mm corrected positions
    # import matplotlib.pyplot as plt
    # fig, ax = plt.subplots()
    # intersections_x, intersections_y = intersections_mm.parts()
    # ax.scatter(intersections_x, intersections_y)
    # ax.yaxis.set_inverted(True)
    # ax.set_xlim(0, 2048 * panel.get_pixel_size()[0])
    # ax.set_ylim(0, 2048 * panel.get_pixel_size()[1])
    # plt.gca().set_aspect("equal", adjustable="box")
    # plt.title("mm corrected intersections")
    # plt.savefig(tmp_path / "mm_intersections.png")

    # Load the experiment and extract the correction maps
    experiments = ExperimentList.from_file(tmp_path / "imported.expt")
    dx = experiments[0].imageset.external_lookup.dx.data.tile(0).data()
    dy = experiments[0].imageset.external_lookup.dy.data.tile(0).data()

    # Check that the correction at the beam centre is close to zero. This
    # is true because the beam centre is in the centre of a pixel.
    assert pytest.approx(dx[int(beam_centre_px[1]), int(beam_centre_px[0])]) == 0.0
    assert pytest.approx(dy[int(beam_centre_px[1]), int(beam_centre_px[0])]) == 0.0

    # For each intersection get the correction encoded by the distortion maps.
    # In the pixel-to-millimetre transform, the dx and dy values are first
    # *subtracted* from the pixel positions and then the result is converted
    # to millimetre via the parallax correction.
    # corrections_f = []
    # corrections_s = []
    # for spot in intersections_px:
    #    index = (int(spot[1]), int(spot[0]))
    #    corrections_f.append(dx[*index])
    #    corrections_s.append(dy[*index])
    # corrections_f = flex.double(corrections_f)
    # corrections_s = flex.double(corrections_s)
    #
    # corrected_intersections_f = intersections_f - corrections_f
    # corrected_intersections_s = intersections_s - corrections_s
    #
    # fig, ax = plt.subplots()
    # ax.scatter(intersections_f, intersections_s)
    # ax.scatter(corrected_intersections_f, corrected_intersections_s)
    # ax.quiver(
    #    corrected_intersections_f,
    #    corrected_intersections_s,
    #    corrections_f,
    #    corrections_s,
    #    angles="xy",
    #    scale_units="xy",
    #    scale=1,
    #    color="red",
    # )
    # ax.yaxis.set_inverted(True)
    # plt.gca().set_aspect("equal", adjustable="box")
    # plt.title("pixel intersections before/after correction")
    # plt.savefig(tmp_path / "pixel_intersections.png")


def test_undistort_an_ellipse_precise(dials_data, tmp_path):
    """Check that impact points around an ellipse in lab space on a simple
    detector can be undistorted into a circle in pixel space, using precise
    points to avoid round-off errors from spot-finding"""

    # Create an image containing spots in an ellipse with the minor axis 90% the
    # langth of the major axis, with the orientation of the major axis rotated by
    # a random angle from the fast axis. Shift the beam centre away from the image
    # centre for a more general test. Put it in the centre of a pixel so that the
    # correction at that pixel should be zero.
    beam_centre_px = (1040.5, 1010.5)
    phi = np.random.uniform(low=0.0, high=180.0)
    print(f"ellipse angle: φ={phi:.1f}°")
    l2 = 0.8
    image_path = dials_data("aluminium_standard") / "0p67_5s_0000.mrc"
    subprocess.run(
        [
            shutil.which("dials.import"),
            image_path,
            f"fast_slow_beam_centre={beam_centre_px[0]},{beam_centre_px[1]}",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    experiments = ExperimentList.from_file(tmp_path / "imported.expt")
    intersections_px = create_ellipse_intersections(experiments, phi, l2)
    try:
        ellipse = EllipseModel.from_estimate(np.array(intersections_px))
    except AttributeError:
        # Deprecated from skimage 0.26
        ellipse = EllipseModel()
        ellipse.estimate(np.array(intersections_px))
    phi_, a, b, centre_ = extract_ellipse_parameters(ellipse)
    l2_ = b / a
    assert phi_ == pytest.approx(phi)
    assert l2_ == pytest.approx(l2)
    assert centre_ == pytest.approx((beam_centre_px))

    # Generate and apply distortion maps using the ellipse parameters. Note the centre
    # must be in millimetres, not pixels.
    experiments = ExperimentList.from_file(tmp_path / "imported.expt")
    beam = experiments[0].beam
    panel = experiments[0].detector[0]
    centre_xy = panel.get_beam_centre(beam.get_s0())
    result = subprocess.run(
        [
            shutil.which("dials.generate_distortion_maps"),
            tmp_path / "imported.expt",
            "mode=ellipse",
            f"centre_xy={centre_xy[0]},{centre_xy[1]}",
            f"phi={phi_}",
            "l1=1.0",
            f"l2={l2_}",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr

    result = subprocess.run(
        [
            shutil.which("dials.import"),
            image_path,
            f"fast_slow_beam_centre={beam_centre_px[0]},{beam_centre_px[1]}",
            f"lookup.dx={tmp_path / 'dx.pickle'}",
            f"lookup.dy={tmp_path / 'dy.pickle'}",
        ],
        cwd=tmp_path,
        capture_output=True,
    )
    assert not result.returncode and not result.stderr

    # Now calculate mm positions, which should be undistorted into a circle
    experiments = ExperimentList.from_file(tmp_path / "imported.expt")
    beam = experiments[0].beam
    panel = experiments[0].detector[0]
    intersections_mm = panel.pixel_to_millimeter(intersections_px)

    # Get the radius of each of the intersections and check fractional error.
    # This seems to be less than 0.1% for l2=0.8
    shifted = intersections_mm - centre_xy
    x, y = shifted.parts()
    radius = flex.sqrt(x * x + y * y)
    mm_error = (max(radius) - min(radius)) / flex.mean(radius)
    print(f"mm_error = {mm_error * 100:.1f}%")
    assert mm_error < 0.001

    # For the precise test, we will accept a radial error of up to 0.2 pixels
    assert radius.as_numpy_array() == pytest.approx(
        flex.mean(radius), abs=0.2 * panel.get_pixel_size()[0]
    )

    # Visually inspect the mm corrected positions
    # import matplotlib.pyplot as plt
    # fig, ax = plt.subplots()
    # intersections_x, intersections_y = intersections_mm.parts()
    # ax.scatter(intersections_x, intersections_y)
    # ax.yaxis.set_inverted(True)
    # ax.set_xlim(0, 2048 * panel.get_pixel_size()[0])
    # ax.set_ylim(0, 2048 * panel.get_pixel_size()[1])
    # plt.gca().set_aspect("equal", adjustable="box")
    # plt.title("mm corrected intersections")
    # plt.savefig(tmp_path / "mm_intersections.png")

    # Load the experiment and extract the correction maps
    experiments = ExperimentList.from_file(tmp_path / "imported.expt")
    dx = experiments[0].imageset.external_lookup.dx.data.tile(0).data()
    dy = experiments[0].imageset.external_lookup.dy.data.tile(0).data()

    # Check that the correction at the beam centre is close to zero. This
    # is true because the beam centre is in the centre of a pixel.
    assert pytest.approx(dx[int(beam_centre_px[1]), int(beam_centre_px[0])]) == 0.0
    assert pytest.approx(dy[int(beam_centre_px[1]), int(beam_centre_px[0])]) == 0.0

    # For each intersection get the correction encoded by the distortion maps.
    # In the pixel-to-millimetre transform, the dx and dy values are first
    # *subtracted* from the pixel positions and then the result is converted
    # to millimetre via the parallax correction.
    # corrections_f = []
    # corrections_s = []
    # for spot in intersections_px:
    #    index = (int(spot[1]), int(spot[0]))
    #    corrections_f.append(dx[*index])
    #    corrections_s.append(dy[*index])
    # corrections_f = flex.double(corrections_f)
    # corrections_s = flex.double(corrections_s)
    #
    # corrected_intersections_f = intersections_f - corrections_f
    # corrected_intersections_s = intersections_s - corrections_s
    #
    # fig, ax = plt.subplots()
    # ax.scatter(intersections_f, intersections_s)
    # ax.scatter(corrected_intersections_f, corrected_intersections_s)
    # ax.quiver(
    #    corrected_intersections_f,
    #    corrected_intersections_s,
    #    corrections_f,
    #    corrections_s,
    #    angles="xy",
    #    scale_units="xy",
    #    scale=1,
    #    color="red",
    # )
    # ax.yaxis.set_inverted(True)
    # plt.gca().set_aspect("equal", adjustable="box")
    # plt.title("pixel intersections before/after correction")
    # plt.savefig(tmp_path / "pixel_intersections.png")


def distorted_reflections(experiment, model):
    """Return reflections observed with the distortion of a model.

    The reflections are predicted for the experiment and placed where the
    model corrects them to the predicted positions (p - e(p) = predicted),
    with 0.1 pixel of noise, as a refined reflection table.
    """
    reflections = ScanStaticReflectionPredictor(experiment, dmin=0.5).for_ub(
        experiment.crystal.get_A()
    )
    # Positions in the plane of the first panel, from dxtbx's panel geometry
    detector = experiment.detector
    fast0 = np.array(detector[0].get_fast_axis())
    slow0 = np.array(detector[0].get_slow_axis())
    centre_lab = np.array(detector[0].get_lab_coord(model.centre))
    panels = flumpy.to_numpy(reflections["panel"]).astype(int)
    u, v, _ = flumpy.to_numpy(reflections["xyzcal.mm"]).T
    lab = np.zeros((len(u), 3))
    for i, panel in enumerate(detector):
        sel = panels == i
        mm = flex.vec2_double(flumpy.from_numpy(u[sel]), flumpy.from_numpy(v[sel]))
        lab[sel] = flumpy.to_numpy(panel.get_lab_coord(mm))
    ideal_x, ideal_y = (lab - centre_lab) @ fast0, (lab - centre_lab) @ slow0
    x, y = ideal_x, ideal_y
    for _ in range(20):
        ex, ey = model.correction(x, y)
        x, y = ideal_x + ex, ideal_y + ey
    # The displacement in the plane, along each reflection's panel axes
    shift = np.outer(x - ideal_x, fast0) + np.outer(y - ideal_y, slow0)
    du = np.einsum(
        "ij,ij->i", shift, [detector[int(p)].get_fast_axis() for p in panels]
    )
    dv = np.einsum(
        "ij,ij->i", shift, [detector[int(p)].get_slow_axis() for p in panels]
    )
    rng = np.random.default_rng(0)
    pixel = 0.05
    fast = (u + du) / pixel + rng.normal(0, 0.1, len(u))
    slow = (v + dv) / pixel + rng.normal(0, 0.1, len(u))
    _, _, z = flumpy.to_numpy(reflections["xyzcal.px"]).T
    z = z + rng.normal(0, 0.01, len(u))
    keep = (fast > 0) & (fast < 512) & (slow > 0) & (slow < 512)
    reflections["xyzobs.px.value"] = flumpy.vec_from_numpy(
        np.column_stack((fast, slow, z))
    )
    reflections = reflections.select(flumpy.from_numpy(keep))
    n = len(reflections)
    reflections["xyzobs.px.variance"] = flex.vec3_double(n, (0.01, 0.01, 0.01))
    reflections["intensity.sum.value"] = flex.double(n, 100)
    reflections["id"] = flex.int(n, 0)
    reflections["imageset_id"] = flex.int(n, 0)
    reflections.experiment_identifiers()[0] = experiment.identifier
    reflections.set_flags(flex.bool(n, True), reflections.flags.indexed)
    # Unindexed reflections, as in any refined reflection table
    unindexed = flex.size_t(range(0, n, 20))
    reflections["id"].set_selected(unindexed, -1)
    reflections["miller_index"].set_selected(unindexed, (0, 0, 0))
    reflections.unset_flags(unindexed, reflections.flags.indexed)
    reflections["ideal.mm"] = reflections["xyzcal.mm"]
    reflections.centroid_px_to_mm(ExperimentList([experiment]))
    return reflections


def two_by_two_experiment(path):
    """Return a rotation experiment on a 2 x 2 detector, beam in the gap.

    The last panel is turned through 90 degrees.
    """
    detector = Detector()
    for j in range(2):
        for i in range(2):
            panel = detector.hierarchy().add_panel()
            origin = (-25.85 + i * 26.1, 25.85 - j * 26.1, -300)
            if i == j == 1:
                panel.set_frame((0, -1, 0), (-1, 0, 0), (25.85, -0.25, -300))
            else:
                panel.set_frame((1, 0, 0), (0, -1, 0), origin)
            panel.set_pixel_size((0.05, 0.05))
            panel.set_image_size((512, 512))
            panel.set_trusted_range((-1, 1e6))
    crystal = Crystal(
        (4.007, 0, 0), (0, 4.007, 0), (0, 0, 4.007), space_group_symbol="P1"
    )
    crystal.set_U(matrix.sqr((0.8, 0.6, 0, -0.48, 0.64, 0.6, 0.36, -0.48, 0.8)))
    beam = BeamFactory.simple(0.025)
    goniometer = GoniometerFactory.known_axis((1, 0, 0))
    scan = ScanFactory.make_scan((1, 300), 0.0, (0.0, 0.25), list(range(300)))
    imageset = ImageSetFactory.make_sequence(
        str(path / "image_#####.cbf"),
        list(range(1, 301)),
        format_class=FormatCBFMini,
        beam=beam,
        detector=detector,
        goniometer=goniometer,
        scan=scan,
        check_format=False,
    )
    return Experiment(
        imageset=imageset,
        beam=beam,
        detector=detector,
        goniometer=goniometer,
        scan=scan,
        crystal=crystal,
    )


def test_fit_lens_distortion_and_apply_the_maps(run_in_tmp_path):
    experiment = two_by_two_experiment(run_in_tmp_path)
    centre = experiment.detector[0].get_bidirectional_ray_intersection(
        experiment.beam.get_s0()
    )
    # Every term, with directions not aligned with the detector axes
    truth = LensDistortionModel(
        {
            "elliptical": (0.004, 0.002),
            "barrel": (6e-6,),
            "spiral": (-4e-6,),
            "parabolic": (5e-5, -3e-5),
        },
        centre,
    )
    ExperimentList([experiment]).as_file("refined.expt")
    distorted_reflections(experiment, truth).as_file("refined.refl")

    run(["refined.expt", "refined.refl", "mode=fit"])

    # The corrected files carry the maps, and the observed positions of the
    # indexed reflections match the predictions to within the noise
    experiments = ExperimentListFactory.from_json_file(
        "distortion_corrected.expt", check_format=False
    )
    for panel in experiments[0].detector:
        assert panel.get_px_mm_strategy().name() == "OffsetPxMmStrategy"
    corrected = flex.reflection_table.from_file("distortion_corrected.refl")
    corrected = corrected.select(corrected["id"] == 0)
    difference = corrected["xyzobs.mm.value"] - corrected["ideal.mm"]
    for d in difference.parts()[:2]:
        assert flex.mean(d * d) ** 0.5 / 0.05 < 0.12

    # Inside the region the reflections cover, the maps match the distortion
    params = scope.fetch(phil.parse(file_name="distortion_model.phil")).extract()
    fitted_radius = params.lens.clip_radius / 1.1
    with open("dx.pickle", "rb") as f:
        dx = pickle.load(f)
    with open("dy.pickle", "rb") as f:
        dy = pickle.load(f)
    true_dx, true_dy = lens_distortion_maps(experiment.detector, truth)
    plane = DistortionPlane(experiment.detector, centre)
    for i, maps in enumerate(zip(dx, dy, true_dx, true_dy)):
        x, y = plane.to_plane(i, *plane.pixel_centres(i))
        inside = np.hypot(x, y) < fitted_radius
        for fitted, true in zip(maps[:2], maps[2:]):
            difference = flumpy.to_numpy(fitted) - flumpy.to_numpy(true)
            assert np.max(np.abs(difference[inside])) < 0.1
