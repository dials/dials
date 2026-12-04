"""
Fit projector lens distortion of electron diffraction to indexed reflections.

The model is dxtbx's Optics: the terms of Brázda et al. (2022), IUCrJ 9,
735-755, written as a correction to observed positions, so that an observed
position p is corrected to the ideal position p - e(p). The terms act along lab
x and y, about the optical axis. The axis is given in mm on the first panel, so
that it moves with the detector, and each panel holds it in its own mm.

Distortion belongs to the camera, so panel positions are always taken from one
detector model, whichever experiment a reflection belongs to.
"""

from __future__ import annotations

import copy
import logging
import math

import numpy as np

from cctbx import uctbx
from dxtbx import flumpy
from dxtbx.model import (
    ExperimentList,
    Optics,
    OpticsPxMmStrategy,
    ParallaxCorrectedPxMmStrategy,
    SimplePxMmStrategy,
)

from dials.algorithms.refinement.refiner import RefinerFactory
from dials.array_family import flex
from dials.util import Sorry, tabulate

logger = logging.getLogger(__name__)


def _radius_1A(experiment):
    """Return the distance (mm) of 1/d = 1 A^-1 from the beam on the first panel.

    The distance is that on a panel normal to the beam, at the distance of the
    first panel.
    """
    two_theta = uctbx.d_star_sq_as_two_theta(1.0, experiment.beam.get_wavelength())
    return experiment.detector[0].get_distance() * math.tan(two_theta)


def _panel_axes(detector, axis):
    """Return the optical axis in each panel's mm.

    The axis runs along lab z, as in OpticsPxMmStrategy, so each panel's axis
    is where that line meets the panel's plane. No dxtbx function gives this:
    its ray intersections are of rays from the sample.

    Args:
        detector: The detector model
        axis: The optical axis, mm on the first panel
    """
    point = np.array(detector[0].get_lab_coord(axis))
    axes = []
    for panel in detector:
        d = point - np.array(panel.get_origin())
        plane = np.array((panel.get_fast_axis()[:2], panel.get_slow_axis()[:2])).T
        axes.append(tuple(float(a) for a in np.linalg.solve(plane, d[:2])))
    return axes


def _check_no_maps(experiments):
    """Stop if an imageset of the experiments has dx, dy maps."""
    for imageset in experiments.imagesets():
        lookups = (imageset.external_lookup.dx, imageset.external_lookup.dy)
        if any(lookup.filename or not lookup.data.empty() for lookup in lookups):
            raise Sorry(
                "The experiments have dx, dy maps, which cannot be combined with "
                "a lens distortion model. Import the images without them."
            )


def _centroids_px_to_mm(reflections, experiments):
    """Convert the centroids of reflections to mm with each imageset's models.

    Several experiments (lattices) may share an imageset.
    """
    # reflection_table.centroid_px_to_mm takes the models of a reflection from
    # experiments[imageset_id] if the table has imageset_id, so it is given one
    # experiment for each imageset, in the order of experiments.imagesets().
    # Better would be for it to look up experiments.imagesets()[imageset_id].
    if "imageset_id" in reflections and experiments.imagesets():
        experiments = ExperimentList(
            [
                experiments[experiments.where(imageset=i)[0]]
                for i in experiments.imagesets()
            ]
        )
    reflections.centroid_px_to_mm(experiments)


class LensDistortionModel:
    """Lens distortion of electron diffraction: dxtbx Optics terms about an axis.

    The coefficients are the Cartesian components of elliptical and parabolic
    distortion and the radial and spiral coefficients, in the units of dxtbx
    Optics, in the order of names.

    Args:
        terms: The distortion terms
        axis: The optical axis, mm on the first panel
        values: The coefficients, in the order of names; zero if not given
        covariance: The covariance of the coefficients, followed by the axis
            if it was fitted
        clip_radius: The clip radius of the Optics (mm), 0 for none
    """

    # The coefficients of each term, by name, with the Optics terms of a unit value
    COEFFICIENTS = {
        "elliptical": (
            ("elliptical_1", {"elliptical": (1, 0)}),
            ("elliptical_2", {"elliptical": (1, 45)}),
        ),
        "radial": (("radial", {"radial": 1}),),
        "spiral": (("spiral", {"spiral": 1}),),
        "parabolic": (
            ("parabolic_1", {"parabolic": (1, 0)}),
            ("parabolic_2", {"parabolic": (1, 90)}),
        ),
    }

    # The radial and tangential components of each term, relative to its size
    # (Brázda et al. 2022, Table 1)
    COMPONENTS = {
        "elliptical": (1, 1),
        "radial": (1, 0),
        "spiral": (0, 1),
        "parabolic": (1, 1 / 3),
    }

    # The power of the radius in each term's displacement relative to the radius
    POWERS = {"elliptical": 0, "radial": 2, "spiral": 2, "parabolic": 1}

    def __init__(self, terms, axis, values=None, covariance=None, clip_radius=0):
        self.terms = [t for t in self.COEFFICIENTS if t in terms]
        self.names = [name for t in self.terms for name, _ in self.COEFFICIENTS[t]]
        self.axis = tuple(float(a) for a in axis)
        if values is None:
            values = np.zeros(len(self.names))
        self.values = np.asarray(values, dtype=float)
        self.covariance = covariance
        self.clip_radius = clip_radius

    @classmethod
    def _percent_scale(cls, term, experiment):
        """Return the factor from a term's size to its size in % at 1 A^-1.

        The size in % is the larger of the term's radial and tangential
        displacement at 1/d = 1 A^-1, relative to its distance from the beam:
        the normalisation of Brázda et al. (2022).
        """
        return 100 * _radius_1A(experiment) ** cls.POWERS[term]

    @classmethod
    def from_phil(cls, lens, experiment):
        """Return the model given by a lens PHIL scope.

        Args:
            lens: The lens scope of dials.generate_distortion_maps: the axis,
                the clip radius and the terms in % at 1/d = 1 A^-1
            experiment: The experiment whose geometry sets 1/d = 1 A^-1
        """
        terms = []
        values = []
        for term in cls.COEFFICIENTS:
            value = getattr(lens, term)
            scale = cls._percent_scale(term, experiment)
            if isinstance(value, float):
                size, direction = value / scale, None
            else:
                size, direction = value[0] / scale, value[1]
            if not size:
                continue
            terms.append(term)
            if term == "elliptical":
                angle = math.radians(2 * direction)
                values += [size * math.cos(angle), size * math.sin(angle)]
            elif term == "parabolic":
                angle = math.radians(direction)
                values += [size * math.cos(angle), size * math.sin(angle)]
            else:
                values.append(size)
        return cls(terms, lens.centre, values, clip_radius=lens.clip_radius)

    def set_phil(self, lens, experiment):
        """Set the parameters of a lens PHIL scope to the model.

        Args:
            lens: The lens scope of dials.generate_distortion_maps
            experiment: The experiment whose geometry sets 1/d = 1 A^-1
        """
        lens.centre = list(self.axis)
        lens.clip_radius = self.clip_radius
        for term, value in self.optics_terms().items():
            scale = self._percent_scale(term, experiment)
            if isinstance(value, tuple):
                setattr(lens, term, [value[0] * scale, value[1]])
            else:
                setattr(lens, term, value * scale)

    def optics_terms(self):
        """Return the terms as keyword arguments of Optics."""
        value = dict(zip(self.names, self.values))
        terms = {}
        if "elliptical" in self.terms:
            c, s = value["elliptical_1"], value["elliptical_2"]
            terms["elliptical"] = (math.hypot(c, s), math.degrees(math.atan2(s, c)) / 2)
        for term in ("radial", "spiral"):
            if term in self.terms:
                terms[term] = value[term]
        if "parabolic" in self.terms:
            c, s = value["parabolic_1"], value["parabolic_2"]
            terms["parabolic"] = (math.hypot(c, s), math.degrees(math.atan2(s, c)))
        return terms

    def optics(self, axis):
        """Return the model as an Optics with an axis in a panel's mm."""
        return Optics(axis, self.clip_radius, **self.optics_terms())

    def derivatives(self, panel, axis, mm):
        """Return the corrections of a unit value of each coefficient.

        Args:
            panel: The panel
            axis: The optical axis, mm on the panel
            mm: The observed positions on the panel, flex.vec2_double

        Returns:
            A list with one flex.vec2_double of corrections (mm, along the
            panel axes) for each coefficient.
        """
        return [
            OpticsPxMmStrategy(Optics(axis, 0, **unit)).correction(panel, mm)
            for term in self.terms
            for _, unit in self.COEFFICIENTS[term]
        ]

    def esds(self):
        """Return {term: esd of its size}, in the units of Optics."""
        esds = {}
        i = 0
        for term in self.terms:
            n = len(self.COEFFICIENTS[term])
            values = self.values[i : i + n]
            length = np.linalg.norm(values)
            gradient = values / length if length else np.eye(n)[0]
            cov = self.covariance[i : i + n, i : i + n]
            esds[term] = math.sqrt(gradient @ cov @ gradient)
            i += n
        return esds

    def axis_esd(self):
        """Return the esds (mm) of the axis, or None if it was not fitted."""
        n = len(self.names)
        if self.covariance is None or len(self.covariance) == n:
            return None
        return tuple(np.sqrt(np.diag(self.covariance)[n:]))

    def term_table(self, experiment):
        """Return a table of the terms at 1/d = 1 A^-1.

        Each term is given by its radial and tangential displacement, in % of
        the distance from the beam and in pixels of the first panel, the esd of
        the larger of the two in %, and for elliptical and parabolic distortion
        its direction in degrees from lab x towards lab y.
        """
        radius = _radius_1A(experiment)
        pixel_size = experiment.detector[0].get_pixel_size()[0]
        terms = self.optics_terms()
        esds = self.esds()
        rows = []
        for term in self.terms:
            size, direction = (
                terms[term] if isinstance(terms[term], tuple) else (terms[term], None)
            )
            scale = self._percent_scale(term, experiment)
            # Adding 0.0 turns -0.0 into 0.0
            percent = [size * scale * c + 0.0 for c in self.COMPONENTS[term]]
            rows.append(
                [term]
                + [f"{p:.4f}" for p in percent]
                + [f"{esds[term] * scale:.4f}"]
                + [f"{p / 100 * radius / pixel_size:.3f}" for p in percent]
                + ["" if direction is None else f"{direction:.1f}"]
            )
        return tabulate(
            rows,
            [
                "Term",
                "Radial\n(%)",
                "Tangential\n(%)",
                "esd\n(%)",
                "Radial\n(px)",
                "Tangential\n(px)",
                "Direction\n(deg)",
            ],
        )

    def attach(self, experiments, reflections=None):
        """Set the model on the detectors of the experiments.

        The model replaces any parallax correction, which it does not include.

        Args:
            experiments: The experiments, changed in place
            reflections: If given, a reflection table whose observed positions
                in mm are recalculated with the model, in place

        Raises:
            Sorry: If an imageset of the experiments has dx, dy maps
        """
        _check_no_maps(experiments)
        for detector in experiments.detectors():
            if any(
                isinstance(panel.get_px_mm_strategy(), ParallaxCorrectedPxMmStrategy)
                for panel in detector
            ):
                logger.info(
                    "The lens distortion model replaces the parallax correction of "
                    "the detector: it has none, as electrons arrive at small angles"
                )
            for panel, panel_axis in zip(detector, _panel_axes(detector, self.axis)):
                try:
                    optics = self.optics(panel_axis)
                except RuntimeError as e:
                    raise Sorry(e)
                panel.set_px_mm_strategy(OpticsPxMmStrategy(optics))
        if reflections is not None:
            _centroids_px_to_mm(reflections, experiments)

    def maps(self, detector):
        """Return dx, dy maps of the model's corrections on a detector's panels.

        The maps hold the correction at each pixel centre, in pixels along the
        panel's own axes, as OffsetPxMmStrategy applies them.

        Returns:
            Tuples dx, dy with one flex.double map per panel.
        """
        detector = copy.deepcopy(detector)
        dx_maps = []
        dy_maps = []
        for panel, panel_axis in zip(detector, _panel_axes(detector, self.axis)):
            panel.set_px_mm_strategy(OpticsPxMmStrategy(self.optics(panel_axis)))
            n_fast, n_slow = panel.get_image_size()
            size_fast, size_slow = panel.get_pixel_size()
            fast, slow = np.meshgrid(np.arange(n_fast) + 0.5, np.arange(n_slow) + 0.5)
            pixels = flex.vec2_double(
                flumpy.from_numpy(fast.ravel()), flumpy.from_numpy(slow.ravel())
            )
            u, v = flumpy.to_numpy(panel.pixel_to_millimeter(pixels)).T
            dx_maps.append(flumpy.from_numpy(fast - u.reshape(fast.shape) / size_fast))
            dy_maps.append(flumpy.from_numpy(slow - v.reshape(slow.shape) / size_slow))
        return tuple(dx_maps), tuple(dy_maps)


def fit_lens_distortion(experiments, reflections, params, axis):
    """Fit a lens distortion model to indexed reflections, and log it.

    Args:
        experiments: The experiments, refined without scan-varying models
        reflections: Their indexed reflections, from dials.refine
        params: The fit scope of dials.generate_distortion_maps: the terms,
            whether to fit the optical axis, and the refinement.reflections
            parameters of dials.refine, which select the reflections and
            reject outliers
        axis: The optical axis, mm on the first panel: fixed, or the start of
            its fit

    Returns:
        The LensDistortionModel, with a clip radius of 1.1 times the distance
        of the outermost fitted reflection from the axis.
    """
    if reflections.get_flags(reflections.flags.integrated, all=False).count(True):
        raise Sorry(
            "The reflections have been integrated. The centroids of integrated "
            "reflections are pulled towards their predicted positions, which "
            "hides the distortion. Use the reflections from dials.refine."
        )
    _check_no_maps(experiments)

    fit = _LensDistortionFit(
        experiments, reflections, params, params.terms, axis, params.optical_axis
    )
    model = fit.run()
    try:
        model.optics(model.axis)
    except RuntimeError:
        raise Sorry(
            "The fitted distortion changes too fast to be inverted within "
            f"{model.clip_radius:.2f} mm of the optical axis. Try fitting fewer "
            "terms."
        )

    logger.info(
        "\nFitting passes:\n%s",
        tabulate(fit.pass_rows, ["Pass", "Nref", "Outermost\n(mm)"] + _RMSD_HEADERS),
    )
    radii = [_radius_1A(e) for e in experiments]
    if max(abs(r / radii[0] - 1) for r in radii) > 0.001:
        logger.info(
            "The distance of 1 A^-1 differs by more than 0.1%% between "
            "experiments (%.2f to %.2f mm): the first is used",
            min(radii),
            max(radii),
        )
    pixel_size = experiments[0].detector[0].get_pixel_size()[0]
    axis_esd = model.axis_esd()
    if axis_esd is None:
        logger.info("\nOptical axis: %.3f, %.3f mm on the first panel", *model.axis)
    else:
        logger.info(
            "\nFitted optical axis: %.3f, %.3f mm on the first panel, esd %.3f, "
            "%.3f mm (%.1f, %.1f pixels)",
            *model.axis,
            *axis_esd,
            *(e / pixel_size for e in axis_esd),
        )
        if max(axis_esd) > pixel_size and "spiral" in model.terms:
            logger.info(
                "The esd of the optical axis exceeds a pixel. The axis is "
                "determined mainly by the spiral term."
            )
    logger.info(
        "\nFitted distortion at 1/d = 1 A^-1, %.2f mm from the beam (the "
        "outermost fitted reflection is %.2f mm from the optical axis):\n%s",
        radii[0],
        fit.outermost,
        model.term_table(experiments[0]),
    )
    for table in fit.rmsd_tables(model):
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


def _without_distortion(experiments):
    """Return shallow copies of the experiments, with no distortion correction.

    The detectors are copied with the simple pixel-to-millimetre conversion:
    no dx, dy maps, optics or parallax correction.
    """
    detectors = {}
    plain = ExperimentList()
    for expt in experiments:
        if id(expt.detector) not in detectors:
            detector = copy.deepcopy(expt.detector)
            for panel in detector:
                panel.set_px_mm_strategy(SimplePxMmStrategy())
            detectors[id(expt.detector)] = detector
        expt = copy.copy(expt)
        expt.detector = detectors[id(expt.detector)]
        plain.append(expt)
    return plain


class _Positions:
    """The observed positions of reflections on a detector.

    Args:
        reflections: A reflection table with xyzobs.mm.value, panel and id
        detector: The detector model
    """

    def __init__(self, reflections, detector):
        self.detector = detector
        self.panels = flumpy.to_numpy(reflections["panel"]).astype(int)
        self.ids = flumpy.to_numpy(reflections["id"])
        u, v, _ = reflections["xyzobs.mm.value"].parts()
        # Lab x, y components of each panel's fast and slow axes
        self._planes = np.array(
            [[p.get_fast_axis()[:2], p.get_slow_axis()[:2]] for p in detector]
        ).transpose(0, 2, 1)
        # For each panel with reflections: the panel number, the selection of
        # its reflections as a numpy bool array, and their flex.vec2_double mm
        self._groups = []
        self._lab_xy = np.zeros((len(reflections), 2))
        for i, panel in enumerate(detector):
            sel = reflections["panel"] == i
            if sel.count(True) == 0:
                continue
            mm = flex.vec2_double(u.select(sel), v.select(sel))
            np_sel = flumpy.to_numpy(sel)
            self._lab_xy[np_sel] = flumpy.to_numpy(panel.get_lab_coord(mm))[:, :2]
            self._groups.append((i, np_sel, mm))

    def plane(self, axis):
        """Return the lab x, y (mm) of the positions from the axis, (n, 2).

        Args:
            axis: The optical axis, mm on the first panel
        """
        point = np.array(self.detector[0].get_lab_coord(tuple(axis)))
        return self._lab_xy - point[:2]

    def to_panel(self, lab_xy):
        """Return the components along the panel axes of lab x, y vectors.

        Args:
            lab_xy: An (n, 2) array of lab x, y components, one for each position
        """
        return np.linalg.solve(self._planes[self.panels], lab_xy[:, :, None])[:, :, 0]

    def corrections(self, model, axis, unit=False):
        """Return corrections (mm) along the panel axes at the positions.

        Args:
            model: The LensDistortionModel
            axis: The optical axis, mm on the first panel
            unit: If True, return the corrections of a unit value of each
                coefficient of the model instead of the model's correction

        Returns:
            A list of (n, 2) arrays, with one item unless unit is True.
        """
        n_columns = len(model.names) if unit else 1
        columns = [np.zeros((len(self.panels), 2)) for _ in range(n_columns)]
        panel_axes = _panel_axes(self.detector, tuple(axis))
        for i, sel, mm in self._groups:
            panel = self.detector[i]
            if unit:
                corrections = model.derivatives(panel, panel_axes[i], mm)
            else:
                optics = Optics(panel_axes[i], 0, **model.optics_terms())
                corrections = [OpticsPxMmStrategy(optics).correction(panel, mm)]
            for column, e in zip(columns, corrections):
                column[sel] = flumpy.to_numpy(e)
        return columns


class _LensDistortionFit:
    """Fit lens distortion terms to the positions of indexed reflections.

    The lens terms are shared by all experiments. Each experiment also has a
    shift, magnification and rotation of its own, which belong to the refined
    geometry and are not part of the model. Observed positions are taken from
    the pixel centroids, ignoring any dx, dy maps, optics or parallax
    correction the experiments have, so the fitted model replaces them rather
    than adding to them.

    The terms are linear in the observed positions. The optical axis, if it is
    fitted, is found by Gauss-Newton iteration, solving for the terms at each
    step.

    Args:
        experiments: The experiments, refined without scan-varying models
        reflections: Their indexed reflections, with pixel centroids
        params: An object with the refinement.reflections parameters of
            dials.refine, which select the reflections and reject outliers
        terms: The distortion terms to fit
        axis: The optical axis, mm on the first panel: fixed, or the start of
            the fit of the axis
        fit_axis: Whether to fit the optical axis
    """

    def __init__(self, experiments, reflections, params, terms, axis, fit_axis):
        self._experiments = _without_distortion(experiments)
        self._detector = self._experiments[0].detector
        self._params = params
        self._terms = terms
        self._axis = np.array(axis, dtype=float)
        self._fit_axis = fit_axis
        self._reflections = reflections.copy()
        _centroids_px_to_mm(self._reflections, self._experiments)
        self._pixel_sizes = np.array([p.get_pixel_size() for p in self._detector])
        self._skipped = None
        # One row of the table of fitting passes for each pass
        self.pass_rows = []
        # The distance (mm) of the outermost reflection of the last pass from
        # the optical axis
        self.outermost = None
        # {experiment id: (shift x, shift y, magnification, rotation)}
        self.linear = {}

    def run(self):
        """Fit in two passes and return the model.

        Outlier rejection in the first pass sees residuals that include the
        distortion. The second pass repeats it with the observed positions
        corrected by the first fit, then refits the raw positions of the
        reflections it keeps, starting from the axis of the first.

        Returns:
            The fitted LensDistortionModel, with a clip radius of 1.1 times the
            distance of the outermost fitted reflection from the axis.
        """
        selected = self._select(self._reflections)
        self._check_predictions(selected)
        model = self._fit(selected)

        reselected = self._select(self._corrected(self._reflections, model))
        reselected["xyzobs.mm.value"] = self._reflections["xyzobs.mm.value"].select(
            reselected["iobs"]
        )
        logger.info(
            "Second pass: %d reflections (first pass %d) after outlier rejection "
            "of the corrected positions",
            len(reselected),
            len(selected),
        )
        self._axis = np.array(model.axis)
        return self._fit(reselected)

    def _select(self, reflections):
        """Return the reflections dials.refine would use after outlier rejection.

        The reflections carry their predicted positions and weights.
        """
        # The factory changes the parameters it is given
        return RefinerFactory.reflections_after_outlier_rejection(
            copy.deepcopy(self._params), reflections, self._experiments
        )

    def _check_predictions(self, selected):
        """Stop unless the input predictions are those of the static models.

        The selection predicts the positions again with the static models.
        After scan-varying refinement the input predictions differ, and the
        fit would take the scan-varying changes for distortion.
        """
        stored = self._reflections["xyzcal.mm"].select(selected["iobs"])
        u, v, _ = flumpy.to_numpy(selected["xyzcal.mm"] - stored).T
        size = self._pixel_sizes[flumpy.to_numpy(selected["panel"]).astype(int)]
        if np.median(np.hypot(u / size[:, 0], v / size[:, 1])) > 0.1:
            raise Sorry(
                "The predicted positions of the reflections are not those of the "
                "static models, as after scan-varying refinement. Fit to the "
                "results of a static dials.refine run."
            )

    def _linear_correction(self, positions, lab_xy):
        """Return the corrections (mm) by each experiment's linear terms.

        The linear terms are a shift, magnification and rotation in lab x, y.
        Reflections of other experiments get no correction.

        Args:
            positions: The _Positions of the reflections
            lab_xy: Their lab x, y from the axis the terms are about, (n, 2)

        Returns:
            An (n, 2) array of corrections along the panel axes.
        """
        e = np.zeros_like(lab_xy)
        x, y = lab_xy.T
        for i_expt, (shift_x, shift_y, magnification, rotation) in self.linear.items():
            sel = positions.ids == i_expt
            e[sel, 0] = shift_x + magnification * x[sel] - rotation * y[sel]
            e[sel, 1] = shift_y + magnification * y[sel] + rotation * x[sel]
        return positions.to_panel(e)

    def _fit(self, reflections):
        """Fit the model by weighted least squares, with the axis if asked.

        Each reflection gives an equation along each of its panel's axes. The
        rows of the least squares problem are those along the fast axes, then
        those along the slow axes.
        """
        positions = _Positions(reflections, self._detector)
        self._positions = positions
        self._start = self._axis.copy()
        obs = flumpy.to_numpy(reflections["xyzobs.mm.value"])[:, :2]
        cal = flumpy.to_numpy(reflections["xyzcal.mm"])[:, :2]
        sqrt_w = np.sqrt(flumpy.to_numpy(reflections["xyzobs.mm.weights"])[:, :2])

        def rows(columns):
            """Weighted equations, one column for each (n, 2) array."""
            return np.column_stack([(c * sqrt_w).T.ravel() for c in columns])

        x, y = positions.plane(self._start).T
        one, zero = np.ones_like(x), np.zeros_like(x)
        linear = rows(
            [
                positions.to_panel(np.column_stack(v))
                for v in ((one, zero), (zero, one), (x, y), (-y, x))
            ]
        )
        self._residual_mm = obs - cal
        target = rows([self._residual_mm])[:, 0]
        self._prepare_blocks(linear, target, np.tile(positions.ids, 2))
        model = LensDistortionModel(self._terms, self._axis)

        def solve(axis, with_axis=False):
            columns = positions.corrections(model, axis, unit=True)
            if with_axis:
                columns += self._axis_derivatives(positions, model, axis)
            return self._solve(rows(columns), with_axis)

        axis = self._axis.copy()
        values, covariance, sum_of_squares = solve(axis)
        model.values = values
        if self._fit_axis:
            # Converged when a step lowers chi-squared by less than 0.001
            converged = 1e-3 * sum_of_squares / self._n_free(len(model.names))
            for _ in range(20):
                values_and_step, _, _ = solve(axis, with_axis=True)
                step = values_and_step[-2:]
                # Steps of at most 1 mm, halved until the fit improves
                step *= min(1, 1 / max(np.linalg.norm(step), 1e-12))
                while np.linalg.norm(step) > 1e-6:
                    trial_values, _, trial_sum = solve(axis + step)
                    if trial_sum <= sum_of_squares:
                        break
                    step /= 2
                else:
                    break
                if sum_of_squares - trial_sum < converged:
                    break
                axis = axis + step
                values, sum_of_squares = trial_values, trial_sum
                model.values = values
            _, covariance, _ = solve(axis, with_axis=True)

        lens = rows(positions.corrections(model, axis, unit=True))
        self.linear = {
            i_expt: tuple(float(t) for t in terms)
            for i_expt, terms in self._linear_terms(lens, values).items()
        }
        self.outermost = float(np.max(np.hypot(*positions.plane(axis).T)))
        model = LensDistortionModel(
            self._terms, axis, values, covariance, clip_radius=1.1 * self.outermost
        )
        before, after = self._residuals(model)
        self.pass_rows.append(
            [len(self.pass_rows) + 1, len(reflections), f"{self.outermost:.2f}"]
            + _rmsds(before, after)
        )
        return model

    def _residuals(self, model):
        """Return the residuals (pixels) of the last pass, before and after.

        Returns:
            Two (n, 2) arrays along the panel axes: observed minus predicted
            positions, and the same less the correction by the model and the
            linear terms.
        """
        positions = self._positions
        size = self._pixel_sizes[positions.panels]
        (lens,) = positions.corrections(model, model.axis)
        linear = self._linear_correction(positions, positions.plane(self._start))
        before = self._residual_mm / size
        after = (self._residual_mm - lens - linear) / size
        return before, after

    def _axis_derivatives(self, positions, model, axis, step=0.01):
        """Return the derivatives of the model's correction by the axis.

        Central differences with a step of 0.01 mm: the terms are polynomials
        of the third order at most, so the error is of the order of the
        coefficients times 1e-4 mm^2, far below the derivatives.

        Returns:
            Two (n, 2) arrays, for the axis along fast and along slow.
        """
        columns = []
        for i in range(2):
            shift = np.zeros(2)
            shift[i] = step
            (plus,) = positions.corrections(model, axis + shift)
            (minus,) = positions.corrections(model, axis - shift)
            columns.append((plus - minus) / (2 * step))
        return columns

    def _prepare_blocks(self, linear, target, ids):
        """Set up the elimination of each experiment's linear terms.

        Experiments with too few reflections to fit their linear terms are
        left out of the fit.

        Args:
            linear: The weighted columns of the linear terms, (rows, 4)
            target: The weighted residuals, (rows,)
            ids: The experiment of each row
        """
        self._target = target
        self._blocks = []
        for i_expt in np.unique(ids):
            sel = ids == i_expt
            a = linear[sel]
            ata = a.T @ a
            if np.linalg.cond(ata) > 1e12:
                continue
            self._blocks.append((int(i_expt), sel, a, np.linalg.inv(ata)))
        skipped = len(np.unique(ids)) - len(self._blocks)
        if skipped and skipped != self._skipped:
            self._skipped = skipped
            logger.info(
                "%d experiments have too few reflections to fit their own "
                "shift, magnification and rotation, and are left out",
                skipped,
            )

    def _n_free(self, n_par):
        """Return the degrees of freedom with n_par lens parameters."""
        n_obs = sum(sel.sum() for _, sel, _, _ in self._blocks)
        return n_obs - n_par - 4 * len(self._blocks)

    def _linear_terms(self, lens, values):
        """Return {experiment id: linear terms} that best fit with the lens values.

        Args:
            lens: The weighted columns of the lens parameters, (rows, n_par)
            values: The values of the lens parameters
        """
        return {
            i_expt: ata_inv @ (a.T @ (self._target[sel] - lens[sel] @ values))
            for i_expt, sel, a, ata_inv in self._blocks
        }

    def _solve(self, lens, with_axis):
        """Solve the weighted linear least squares problem.

        The linear terms of each experiment are eliminated in closed form, so
        the system solved has only the lens parameters, however many
        experiments there are.

        Args:
            lens: The weighted columns of the lens parameters, (rows, n_par)
            with_axis: Whether the last two parameters are steps of the axis

        Returns:
            The values of the lens parameters, their covariance, and the
            weighted sum of squared residuals.
        """
        n_par = lens.shape[1]
        normal = np.zeros((n_par, n_par))
        # The diagonal before elimination, to find parameters it removes
        diagonal = np.zeros(n_par)
        rhs = np.zeros(n_par)
        for _, sel, a, ata_inv in self._blocks:
            b, y = lens[sel], self._target[sel]
            atb = a.T @ b
            normal += b.T @ b - atb.T @ ata_inv @ atb
            diagonal += np.sum(b * b, axis=0)
            rhs += b.T @ y - atb.T @ ata_inv @ (a.T @ y)

        if np.any(np.diag(normal) <= 1e-12 * diagonal):
            scaled = None
        else:
            scale = np.sqrt(np.diag(normal))
            scaled = normal / np.outer(scale, scale)
        if scaled is None or np.linalg.matrix_rank(scaled) < n_par:
            if with_axis:
                raise Sorry(
                    "The optical axis cannot be determined with these terms. Fit "
                    "the spiral term, or set fit.optical_axis=False."
                )
            raise Sorry(
                "The distortion terms cannot be determined from these reflections. "
                "Try fitting fewer terms."
            )
        scaled_inv = np.linalg.inv(scaled)
        values = scaled_inv @ (rhs / scale) / scale

        sum_of_squares = 0.0
        linear = self._linear_terms(lens, values)
        for i_expt, sel, a, _ in self._blocks:
            residual = self._target[sel] - a @ linear[i_expt] - lens[sel] @ values
            sum_of_squares += residual @ residual
        covariance = (
            scaled_inv / np.outer(scale, scale) * sum_of_squares / self._n_free(n_par)
        )
        return values, covariance, sum_of_squares

    def _corrected(self, reflections, model):
        """Return a copy of the reflections with corrected observed positions.

        The observed mm and pixel positions are corrected by the model and the
        linear terms: outlier rejection for stills works on pixel positions.
        """
        corrected = reflections.copy()
        positions = _Positions(corrected, self._detector)
        size = self._pixel_sizes[positions.panels]
        (lens,) = positions.corrections(model, model.axis)
        e = lens + self._linear_correction(positions, positions.plane(self._start))
        mm = flumpy.to_numpy(corrected["xyzobs.mm.value"]).copy()
        px = flumpy.to_numpy(corrected["xyzobs.px.value"]).copy()
        mm[:, :2] -= e
        px[:, :2] -= e / size
        corrected["xyzobs.mm.value"] = flumpy.vec_from_numpy(mm)
        corrected["xyzobs.px.value"] = flumpy.vec_from_numpy(px)
        return corrected

    def rmsd_tables(self, model):
        """Return tables of the RMSDs (pixels) of the last pass.

        The RMSDs before and after the fitted correction are given by
        experiment, and by panel where there are several.
        """
        before, after = self._residuals(model)
        tables = []
        for values, header in (
            (self._positions.ids, "Exp\nid"),
            (self._positions.panels, "Panel\nid"),
        ):
            if len(np.unique(values)) < 2:
                continue
            rows = []
            for value in np.unique(values):
                sel = values == value
                rows.append([value, int(sel.sum())] + _rmsds(before, after, sel))
            tables.append(tabulate(rows, [header, "Nref"] + _RMSD_HEADERS))
        return tables


_RMSD_HEADERS = [
    "RMSD_X\n(px)",
    "RMSD_Y\n(px)",
    "RMSD_X\nafter (px)",
    "RMSD_Y\nafter (px)",
]


def _rmsds(before, after, sel=slice(None)):
    """Return the RMSDs along fast and slow, before and after, as text."""
    return [
        f"{math.sqrt(np.mean(residual[sel, i] ** 2)):.3f}"
        for residual in (before, after)
        for i in range(2)
    ]
