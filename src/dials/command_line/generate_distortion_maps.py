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
    TERMS,
    LensDistortionFit,
    LensDistortionModel,
    centroids_px_to_mm,
    lens_distortion_maps,
)
from dials.algorithms.image.distortion.maps import attach_offset_maps
from dials.array_family import flex
from dials.util import Sorry, log, show_mail_handle_errors
from dials.util.options import ArgumentParser, reflections_and_experiments_from_files
from dials.util.version import dials_version

logger = logging.getLogger("dials.command_line.generate_distortion_maps")

help_message = """

Generate dx.pickle, dy.pickle distortion maps for a detector model picked up
from an image file or experiment.expt. These maps can be used to
represent distortion within the millimetre to pixel mapping. For elliptical
distortion note that the ellipse parameters should describe the observed
ellipse, which will then be corrected to a circle.

mode=fit fits a model of the projector lens distortion of electron diffraction
patterns (elliptical, barrel, spiral and parabolic terms; Brázda et al. 2022,
IUCrJ 9, 735-755) to indexed reflections, about a fixed centre of distortion
(lens.centre, by default the beam centre). Like the maps, the model describes
how observed positions are corrected. Besides the maps, it writes copies of the
input files with the maps attached and the observed positions recalculated,
and the fitted model as a PHIL file that rebuilds the maps with mode=lens, for
example for other data recorded with the same lens settings.

Workflow::

  1. dials.import, with reference_geometry= for a calibrated multi-panel detector
  2. dials.find_spots
  3. dials.index
  4. dials.refine, static, without a resolution cut
  5. dials.generate_distortion_maps refined.expt refined.refl mode=fit
  6. dials.refine distortion_corrected.expt distortion_corrected.refl
  7. dials.integrate

Notes:

- Settle the rotation step before fitting, and constrain the cell by its
  symmetry: a free cell takes up elliptical distortion.
- Fit indexed, not integrated, reflections, and not reflections from
  precession frames.
- The fit does not move panels. If the panel geometry of a multi-panel detector
  also needs refining, alternate dials.refine detector.hierarchy_level=1 and
  mode=fit until neither changes.
- For stills, combine the experiments onto one detector model before fitting,
  and give the maps to dials.stills_process with input.lookup.dx, input.lookup.dy.
- Experiment lists refer to the maps by their absolute paths.

Examples::

  dials.generate_distortion_maps image_001.cbf dx=0.5 dy=1.5
  dials.generate_distortion_maps models.expt mode=ellipse phi=10 l2=0.95
  dials.generate_distortion_maps refined.expt refined.refl mode=fit
  dials.generate_distortion_maps models.expt distortion_model.phil
"""

scope = phil.parse(
    """
  mode = *translate ellipse fit lens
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
    terms = *elliptical *barrel *spiral *parabolic
      .type = choice(multi=True)
      .help = "The terms to fit"

    include scope dials.algorithms.refinement.refiner.phil_scope
  }

  lens
    .help = "A lens distortion model, as fitted by mode=fit and used by"
            "mode=lens. A term with no value is left out. A term with a"
            "direction has components along two perpendicular directions."
  {
    centre = Auto
      .type = floats(size=2)
      .help = "Centre of distortion in millimetres along fast, slow of the"
              "first panel. If Auto, the mean beam centre of the experiments."
    elliptical = None
      .type = floats(size=2)
      .help = "Elliptical distortion (dimensionless)"
    barrel = None
      .type = float
      .help = "Pincushion (positive) or barrel (negative) distortion (mm^-2)"
    spiral = None
      .type = float
      .help = "Spiral distortion (mm^-2)"
    parabolic = None
      .type = floats(size=2)
      .help = "Parabolic distortion (mm^-1)"
    clip_radius = None
      .type = float(value_min=0, allow_none=True)
      .help = "Beyond this distance from the centre (mm), the correction is"
              "held at its value at this distance. Set by mode=fit to 1.1 times"
              "the distance of the outermost fitted reflection."
  }

  output {
    x_map = dx.pickle
      .type = str
    y_map = dy.pickle
      .type = str
    model = distortion_model.phil
      .type = str
      .help = "The fitted model (mode=fit)"
    experiments = distortion_corrected.expt
      .type = str
      .help = "The experiments with the maps attached (mode=fit, mode=lens)"
    reflections = distortion_corrected.refl
      .type = str
      .help = "The reflections with observed positions recalculated with the"
              "maps (mode=fit, and mode=lens if reflections are given)"
    log = dials.generate_distortion_maps.log
      .type = str
  }
""",
    process_includes=True,
)


def make_dx_dy_translate(imageset, dx, dy):
    detector = imageset.get_detector()

    if (len(dx) != len(detector)) or (len(dy) != len(detector)):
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


def model_from_phil(lens, centre):
    """Return the LensDistortionModel given by the lens scope."""
    values = {}
    for term, (n, _) in TERMS.items():
        value = getattr(lens, term)
        if value is not None:
            values[term] = value if n > 1 else [value]
    return LensDistortionModel(values, centre, lens.clip_radius)


def model_as_phil(model):
    """Return PHIL text that rebuilds the model's maps with mode=lens."""
    params = scope.extract()
    params.mode = "lens"
    params.lens.centre = list(model.centre)
    params.lens.clip_radius = model.clip_radius
    for term, (n, _) in TERMS.items():
        if term in model.values:
            values = list(model.values[term])
            setattr(params.lens, term, values if n > 1 else values[0])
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


def write_map(distortion_map, filename):
    """Write a map so that a reader never sees a partly written file."""
    temporary = filename + ".tmp"
    with open(temporary, "wb") as f:
        pickle.dump(distortion_map, f, pickle.HIGHEST_PROTOCOL)
    os.replace(temporary, filename)


def fit_lens_distortion(experiments, reflections, params, centre):
    """Return the lens distortion model fitted to the reflections."""
    if reflections.get_flags(reflections.flags.integrated, all=False).count(True):
        raise Sorry(
            "The reflections have been integrated. The centroids of integrated "
            "reflections are pulled towards their predicted positions, which "
            "hides the distortion. Use the reflections from dials.refine."
        )

    fit = LensDistortionFit(
        experiments, reflections, params.fit, params.fit.terms, centre
    )
    model = fit.run()

    logger.info("\nFitting passes:\n%s", fit.pass_table())
    radius = fit.passes[-1].radius
    logger.info(
        "\nFitted distortion, as dr/r at %.2f mm from the centre, the outermost "
        "fitted reflection:\n%s",
        radius,
        model.term_table(radius),
    )
    for table in fit.rmsd_tables():
        logger.info("\n%s", table)
    logger.info(
        "The RMSDs after the correction are predictions: refine the geometry "
        "with the corrected files to obtain them."
    )
    for i_expt, (shift_x, shift_y, magnification, rotation) in fit.linear.items():
        logger.debug(
            "Experiment %d: shift %.4f, %.4f mm, magnification %.5f, rotation %.4f deg",
            i_expt,
            shift_x,
            shift_y,
            magnification,
            math.degrees(rotation),
        )
    return model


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
        return

    check_map_outputs(experiments, params)

    if params.mode in ("translate", "ellipse"):
        imagesets = experiments.imagesets()
        assert len(imagesets) == 1
        imageset = imagesets[0]
    else:
        detector = experiments[0].detector
        if len(reflections) > 1:
            raise Sorry(f"mode={params.mode} takes one reflection file")
        if params.lens.centre is libtbx.Auto:
            centre = mean_beam_centre(experiments)
        else:
            centre = tuple(params.lens.centre)
        logger.info("Centre of distortion: %.3f, %.3f mm on the first panel", *centre)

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
        model = fit_lens_distortion(experiments, reflections[0], params, centre)
        dx, dy = lens_distortion_maps(detector, model)
    elif params.mode == "lens":
        model = model_from_phil(params.lens, centre)
        dx, dy = lens_distortion_maps(detector, model)
    else:
        raise Sorry("Unrecognised mode")

    logger.info(f"Saving X distortion map to {params.output.x_map}")
    write_map(dx, params.output.x_map)

    logger.info(f"Saving Y distortion map to {params.output.y_map}")
    write_map(dy, params.output.y_map)

    if params.mode not in ("fit", "lens"):
        return

    if params.mode == "fit" and params.output.model:
        logger.info(f"Saving the distortion model to {params.output.model}")
        with open(params.output.model, "w") as f:
            f.write(model_as_phil(model))

    attach_offset_maps(
        experiments,
        dx,
        dy,
        dx_filename=params.output.x_map,
        dy_filename=params.output.y_map,
    )
    if params.output.experiments:
        logger.info(f"Saving experiments with the maps to {params.output.experiments}")
        experiments.as_file(params.output.experiments)
    if reflections and params.output.reflections:
        corrected = reflections[0]
        centroids_px_to_mm(corrected, experiments)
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
