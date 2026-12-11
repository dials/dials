from __future__ import annotations

import logging
import math
import os
import pickle

import libtbx
from iotbx import phil
from scitbx import matrix

from dials.algorithms.image.distortion import PlaneLinearTransformationMaps
from dials.algorithms.image.distortion.lens import (
    LensDistortionModel,
    fit_lens_distortion,
)
from dials.array_family import flex
from dials.util import Sorry, log, show_mail_handle_errors
from dials.util.options import ArgumentParser, reflections_and_experiments_from_files
from dials.util.version import dials_version

logger = logging.getLogger("dials.command_line.generate_distortion_maps")

help_message = """

Correct the distortion of diffraction patterns, either with dx, dy maps or with
a model of the projector lens distortion of electron diffraction.

mode=translate and mode=ellipse write dx.pickle, dy.pickle maps for a detector
model picked up from an image file or experiment.expt, which represent the
distortion within the millimetre to pixel mapping. For mode=ellipse the ellipse
parameters describe the observed ellipse, which is corrected to a circle.

mode=fit fits the elliptical, radial, spiral and parabolic terms of the
projector lens distortion (Brázda et al. 2022, IUCrJ 9, 735-755) to the indexed
reflections of a static refinement. The terms act about the optical axis, by
default the mean beam centre (lens.centre), which is kept at that position on
the detector. It writes copies of the input files with the model in the
detector model (dxtbx Optics) and the observed positions recalculated, and the
model as a PHIL file, with its terms in % at 1/d = 1 A^-1 as normalised by
Brázda et al. mode=phil applies such a PHIL file to other experiments. With
output.maps=True both also write the model as dx, dy maps. The model replaces
any parallax correction: electrons arrive at small angles, and parallax then
acts like a change of camera length.

Workflow::

  1. dials.import, with reference_geometry= for a calibrated multi-panel detector
  2. dials.find_spots
  3. dials.index, with space_group= if it is known
  4. dials.refine_bravais_settings and dials.reindex, if it is not
  5. dials.refine scan_varying=False detector.fix_list=Tau2,Tau3
  6. dials.generate_distortion_maps refined.expt refined.refl mode=fit
  7. dials.refine distortion_corrected.expt distortion_corrected.refl
  8. dials.integrate

The refinement in step 5 must impose the lattice symmetry. A triclinic cell
absorbs elliptical distortion, which at small angles is reproduced by an
anisotropic cell, and detector tilts absorb it too. Refine without a resolution
cut, and several sweeps together with a shared detector. Step 7 may be
scan-varying; keep the detector fixed and the unit cell static, since a
scan-varying cell also absorbs geometry errors.

Distortion depends on the microscope settings, so fit it for each session. Use
the model for other data of the same session with dials.import
reference_geometry=distortion_corrected.expt, or with mode=phil.

Examples::

  dials.generate_distortion_maps image_001.cbf dx=0.5 dy=1.5
  dials.generate_distortion_maps models.expt mode=ellipse phi=10 l2=0.95
  dials.generate_distortion_maps refined.expt refined.refl mode=fit
  dials.generate_distortion_maps models.expt distortion_model.phil
"""

scope = phil.parse(
    """
  mode = *translate ellipse fit phil
    .type = choice

  translate
    .help = "Options for applying separate translation offsets to each panel"
  {
    dx = 0.0
      .type = floats
      .help = "Translation in pixels to be applied along the fast direction."
              "The number of values supplied should equal the number of panels."
    dy = 0.0
      .type = floats
      .help = "Translation in pixels to be applied along the slow direction."
              "The number of values supplied should equal the number of panels."
  }

  ellipse
    .help = "Options for correcting for elliptical distortion of images."
  {
    phi = 45.0
      .type = float(value_min=0, value_max=180)
      .help = "Acute angle of the first axis of the ellipse from the fast"
              "axis of the first panel of the detector"
    l1 = 1.0
      .type = float
      .help = "Scale factor for first axis of the ellipse"

    l2 = 0.95
      .type = float
      .help = "Scale factor for second axis of the ellipse"

    centre_xy = Auto
      .type = floats(size=2)
      .help = "Centre of the ellipse in millimetres along fast, slow of the"
              "first panel. If Auto, this will be set to the beam centre."
  }

  fit
    .help = "Options for fitting a lens distortion model to indexed reflections"
  {
    terms = *elliptical *radial *spiral *parabolic
      .type = choice(multi=True)
      .help = "The terms to fit"

    include scope dials.algorithms.refinement.refiner.phil_scope
  }

  lens
    .help = "A lens distortion model, as fitted by mode=fit and used by"
            "mode=phil. Each term is given by its size in % at 1/d = 1 A^-1,"
            "from the geometry of the first experiment: the displacement"
            "relative to the distance from the optical axis,"
            "radial for elliptical, radial and parabolic distortion and"
            "tangential for spiral distortion. Directions are in degrees from"
            "lab x towards lab y."
  {
    centre = Auto
      .type = floats(size=2)
      .help = "The optical axis in millimetres along fast, slow of the first"
              "panel. For mode=fit, if Auto, the mean beam centre of the"
              "experiments. Needed by mode=phil."
    elliptical = 0 0
      .type = floats(size=2)
      .help = "Elliptical distortion: size (%) and direction of the long axis"
              "of the observed ellipse"
    radial = 0
      .type = float
      .help = "Pincushion (positive) or barrel (negative) distortion (%)"
    spiral = 0
      .type = float
      .help = "Spiral distortion (%), positive from lab x towards lab y"
    parabolic = 0 0
      .type = floats(size=2)
      .help = "Parabolic distortion: size (%) and the direction in which it"
              "moves observed positions"
    clip_radius = 0
      .type = float(value_min=0)
      .help = "Beyond this distance from the optical axis (mm), the correction"
              "is held, along each line from the axis, at its value at this"
              "distance. Needed by mode=phil; set by mode=fit to 1.1 times the"
              "distance of the outermost fitted reflection."
  }

  output {
    x_map = dx.pickle
      .type = str
    y_map = dy.pickle
      .type = str
    maps = False
      .type = bool
      .help = "Also write the lens distortion model as dx, dy maps (mode=fit,"
              "mode=phil)"
    model = distortion_model.phil
      .type = str
      .help = "The fitted model (mode=fit)"
    experiments = distortion_corrected.expt
      .type = str
      .help = "The experiments with the lens distortion model (mode=fit,"
              "mode=phil)"
    reflections = distortion_corrected.refl
      .type = str
      .help = "The reflections with observed positions recalculated with the"
              "model (mode=fit, and mode=phil if reflections are given)"
    log = dials.generate_distortion_maps.log
      .type = str
  }
""",
    process_includes=True,
)


def make_dx_dy_translate(imageset, dx, dy):
    detector = imageset.get_detector()

    if (len(dx) != len(detector)) or (len(dx) != len(detector)):
        raise Sorry(
            "Please provide separate translations for each panel of the detector"
        )

    distortion_map_x = []
    distortion_map_y = []

    for panel, shift_x, shift_y in zip(detector, dx, dy):
        distortion_map_x.append(
            flex.double(flex.grid(reversed(panel.get_image_size())), shift_x)
        )
        distortion_map_y.append(
            flex.double(flex.grid(reversed(panel.get_image_size())), shift_y)
        )

    return tuple(distortion_map_x), tuple(distortion_map_y)


def ellipse_to_circle_transform(phi: float, l1: float, l2: float) -> matrix.sqr:
    """Return the matrix for the transformation from an ellipse to a circle
    where the first axis makes an angle φ in degrees with the X axis and the
    scale factors for the axes are l1 and l2.
    See https://www.le.ac.uk/users/dsgp1/COURSES/TOPICS/quadrat.pdf for
    definitions, noting that l1 = 1 / sqrt(λ1) and l2 = 1 / sqrt(λ2)."""

    phi = math.radians(phi)
    cphi = math.cos(phi)
    sphi = math.sin(phi)
    l1_inv = 1.0 / l1
    l2_inv = 1.0 / l2

    a11 = l1_inv * cphi
    a12 = -l1_inv * sphi
    a21 = l2_inv * sphi
    a22 = l2_inv * cphi

    M = matrix.sqr((a11, a12, a21, a22))

    # We have to rotate the result (https://github.com/dials/dials/issues/3124#issuecomment-4109235695)
    return matrix.sqr((cphi, sphi, -sphi, cphi)) * M


def circle_to_ellipse_transform(phi: float, l1: float, l2: float) -> matrix.sqr:
    """Return the matrix for the transformation from a circle to an ellipse
    where the first axis makes an angle φ in degrees with the X axis and the
    scale factors for the axes are l1 and l2.
    See https://www.le.ac.uk/users/dsgp1/COURSES/TOPICS/quadrat.pdf for
    definitions, noting that l1 = 1 / sqrt(λ1) and l2 = 1 / sqrt(λ2)."""

    phi = math.radians(phi)
    cphi = math.cos(phi)
    sphi = math.sin(phi)

    a11 = l1 * cphi
    a12 = l2 * sphi
    a21 = -l1 * sphi
    a22 = l2 * cphi

    M = matrix.sqr((a11, a12, a21, a22))

    # We have to rotate the result (https://github.com/dials/dials/issues/3124#issuecomment-4109235695)
    return M * matrix.sqr((cphi, -sphi, sphi, cphi))


def make_dx_dy_ellipse(imageset, phi, l1, l2, centre_xy):
    detector = imageset.get_detector()

    # Get fast and slow axes from the first panel. These will form the X and Y
    # directions for the Cartesian coordinates of the correction map
    p0 = detector[0]
    fast, slow = matrix.col(p0.get_fast_axis()), matrix.col(p0.get_slow_axis())

    # Get the lab coordinate of the centre of the ellipse
    topleft = matrix.col(p0.get_pixel_lab_coord((0, 0)))
    mid = topleft + centre_xy[0] * fast + centre_xy[1] * slow

    # The provided parameters describe an ellipse visible in the image.
    # The distortion is present in the pixel coordinates of the image.
    # PlaneLinearTransformationMaps applies a matrix to the pixel array
    # to "undo" the elliptical distortion. Therefore we need the
    # ellipse-to-circle transform matrix.
    M = ellipse_to_circle_transform(phi, l1, l2)

    distortion_map_x = []
    distortion_map_y = []

    for panel in detector:
        map_maker = PlaneLinearTransformationMaps(panel, M, fast, slow, mid)
        distortion_map_x.append(map_maker.get_dx())
        distortion_map_y.append(map_maker.get_dy())

    distortion_map_x = tuple(distortion_map_x)
    distortion_map_y = tuple(distortion_map_y)

    return distortion_map_x, distortion_map_y


def mean_beam_centre(experiments):
    """Return the mean beam centre of the experiments, mm on the first panel."""
    centres = [
        e.detector[0].get_bidirectional_ray_intersection(e.beam.get_s0())
        for e in experiments
    ]
    return tuple(sum(c[i] for c in centres) / len(centres) for i in (0, 1))


def model_as_phil(model, experiment):
    """Return PHIL text that applies a model with mode=phil.

    Args:
        model: The LensDistortionModel
        experiment: The experiment whose geometry sets 1/d = 1 A^-1
    """
    params = scope.extract()
    params.mode = "phil"
    model.set_phil(params.lens, experiment)
    working = scope.format(python_object=params)
    return working.get("mode").as_str() + working.get("lens").as_str()


def check_map_outputs(experiments, params):
    """Stop if the output maps would overwrite maps the experiments use.

    Overwriting them would silently change every file that refers to them.
    """
    outputs = {
        os.path.realpath(params.output.x_map),
        os.path.realpath(params.output.y_map),
    }
    for imageset in experiments.imagesets():
        for lookup in (imageset.external_lookup.dx, imageset.external_lookup.dy):
            if lookup.filename and os.path.realpath(lookup.filename) in outputs:
                raise Sorry(
                    f"The input experiments use the map {lookup.filename}. "
                    "Choose other names with output.x_map and output.y_map."
                )


@show_mail_handle_errors()
def run(args=None):
    usage = (
        "dials.generate_distortion_maps [options] image_*.cbf | models.expt "
        "[observations.refl]"
    )

    parser = ArgumentParser(
        usage=usage,
        phil=scope,
        read_experiments=True,
        read_reflections=True,
        read_experiments_from_images=True,
        check_format=False,
        epilog=help_message,
    )

    params, options = parser.parse_args(args)

    # Configure the logging
    log.config(verbosity=options.verbose, logfile=params.output.log)

    logger.info(dials_version())

    # Log the diff phil
    diff_phil = parser.diff_phil.as_str()
    if diff_phil != "":
        logger.info("The following parameters have been modified:\n")
        logger.info(diff_phil)

    reflections, experiments = reflections_and_experiments_from_files(
        params.input.reflections, params.input.experiments
    )

    if len(experiments) == 0:
        parser.print_help()
        exit()

    lens_modes = ("fit", "phil")
    if params.mode not in lens_modes:
        assert len(experiments) == 1

        imagesets = experiments.imagesets()

        assert len(imagesets) == 1

        imageset = imagesets[0]
    else:
        if len(reflections) > 1:
            raise Sorry(f"mode={params.mode} takes one reflection file")
        if params.mode == "fit" and not reflections:
            raise Sorry("mode=fit needs the reflections of dials.refine")
        if params.output.maps:
            check_map_outputs(experiments, params)
        if params.lens.centre is not libtbx.Auto:
            centre = tuple(params.lens.centre)
        elif params.mode == "fit":
            centre = mean_beam_centre(experiments)
        else:
            raise Sorry("mode=phil needs lens.centre, the optical axis")
        if params.mode == "fit":
            logger.info("Optical axis: %.3f, %.3f mm on the first panel", *centre)

    if params.mode == "translate":
        op = params.translate
        logger.info(f"Generating translation map with dx={op.dx}, dy={op.dy}")
        dx, dy = make_dx_dy_translate(imageset, op.dx, op.dy)
    elif params.mode == "ellipse":
        op = params.ellipse
        if op.centre_xy is libtbx.Auto:
            s0 = imageset.get_beam().get_s0()
            panel = imageset.get_detector()[0]
            op.centre_xy = panel.get_bidirectional_ray_intersection(s0)
        logger.info(
            "Generating elliptical map with phi={}, l1={}, "
            "l2={}, centre_xy={},{}".format(op.phi, op.l1, op.l2, *op.centre_xy)
        )
        dx, dy = make_dx_dy_ellipse(imageset, op.phi, op.l1, op.l2, op.centre_xy)
    elif params.mode == "fit":
        model = fit_lens_distortion(experiments, reflections[0], params.fit, centre)
    elif params.mode == "phil":
        if not params.lens.clip_radius:
            raise Sorry(
                "mode=phil needs lens.clip_radius, above 0, so that the correction "
                "is not extrapolated: mode=fit writes it"
            )
        params.lens.centre = centre
        model = LensDistortionModel.from_phil(params.lens, experiments[0])
    else:
        raise Sorry("Unrecognised mode")

    if params.mode in lens_modes:
        corrected = reflections[0] if reflections else None
        model.attach(experiments, corrected)
        if params.mode == "fit" and params.output.model:
            logger.info(f"Saving the distortion model to {params.output.model}")
            with open(params.output.model, "w") as f:
                f.write(model_as_phil(model, experiments[0]))
        if params.output.maps:
            dx, dy = model.maps(experiments[0].detector)

    if params.mode not in lens_modes or params.output.maps:
        logger.info(f"Saving X distortion map to {params.output.x_map}")
        with open(params.output.x_map, "wb") as f:
            pickle.dump(dx, f, pickle.HIGHEST_PROTOCOL)

        logger.info(f"Saving Y distortion map to {params.output.y_map}")
        with open(params.output.y_map, "wb") as f:
            pickle.dump(dy, f, pickle.HIGHEST_PROTOCOL)

    if params.mode not in lens_modes:
        return

    if params.output.experiments:
        logger.info(f"Saving experiments with the model to {params.output.experiments}")
        experiments.as_file(params.output.experiments)
    if corrected is not None and params.output.reflections:
        # dials.refine recalculates zero s1 vectors from the observed positions
        corrected["s1"] = flex.vec3_double(len(corrected), (0, 0, 0))
        logger.info(
            f"Saving reflections with corrected positions to {params.output.reflections}"
        )
        corrected.as_file(params.output.reflections)
        if params.output.experiments:
            logger.info(
                "Next, refine the geometry: dials.refine "
                f"{params.output.experiments} {params.output.reflections}"
            )


if __name__ == "__main__":
    run()
