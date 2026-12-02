"""
Projector lens distortion for electron diffraction.

The distortion terms are those of Brázda et al. (2022), IUCrJ 9, 735-755, but
the model is written as a correction to observed positions: an observed
position p is corrected to the ideal position p - e(p). This is how dxtbx
applies dx, dy maps (OffsetPxMmStrategy), so a map holds e evaluated at each
pixel centre.

Positions are in mm in the plane of the first panel, relative to a fixed centre
of distortion, with x along the first panel's fast axis and y along its slow
axis. Distortion belongs to the camera, so panel positions are always taken
from one detector model, whichever experiment a reflection belongs to.
"""

from __future__ import annotations

import copy
import logging
import math
from collections import namedtuple

import numpy as np

from dxtbx import flumpy
from dxtbx.model import (
    ExperimentList,
    ParallaxCorrectedPxMmStrategy,
    SimplePxMmStrategy,
)
from scitbx import matrix

from dials.algorithms.refinement.refiner import RefinerFactory
from dials.util import Sorry, tabulate

logger = logging.getLogger(__name__)

# Each term: the number of parameters, and the power of the radius
TERMS = {"elliptical": (2, 1), "barrel": (1, 3), "spiral": (1, 3), "parabolic": (2, 2)}


def term_basis(term, x, y):
    """Return the basis of a distortion term at plane positions.

    Args:
        term: The name of the term, a key of TERMS
        x, y: Plane coordinates (mm) relative to the centre of distortion

    Returns:
        A list with the correction (bx, by) for a unit value of each of the
        term's parameters.
    """
    r2 = x * x + y * y
    if term == "elliptical":
        return [(x, -y), (y, x)]
    if term == "barrel":
        return [(r2 * x, r2 * y)]
    if term == "spiral":
        return [(-r2 * y, r2 * x)]
    if term == "parabolic":
        return [
            (x * x + y * y / 3, 2 * x * y / 3),
            (2 * x * y / 3, y * y + x * x / 3),
        ]
    raise ValueError(f"Unknown distortion term {term}")


class DistortionPlane:
    """Transformations between panel and plane coordinates.

    Plane coordinates are mm in the plane of the first panel, relative to the
    centre of distortion. Coordinates are numpy arrays, and a panel is a panel
    number or an array of them.

    Args:
        detector: The detector model
        centre: The centre of distortion, mm on the first panel
    """

    def __init__(self, detector, centre):
        fast = matrix.col(detector[0].get_fast_axis())
        slow = matrix.col(detector[0].get_slow_axis())
        origin = matrix.col(detector[0].get_lab_coord(centre))
        frames = []
        for panel in detector:
            panel_fast = matrix.col(panel.get_fast_axis())
            panel_slow = matrix.col(panel.get_slow_axis())
            panel_origin = matrix.col(panel.get_origin()) - origin
            frames.append(
                [
                    panel_origin.dot(fast),
                    panel_origin.dot(slow),
                    panel_fast.dot(fast),
                    panel_fast.dot(slow),
                    panel_slow.dot(fast),
                    panel_slow.dot(slow),
                ]
            )
        self._frames = np.array(frames)
        self._pixel_sizes = np.array([p.get_pixel_size() for p in detector])
        self._detector = detector

    def to_plane(self, panel, u, v):
        """Return the plane coordinates of mm positions u, v on panels."""
        ox, oy, fx, fy, sx, sy = self._frames[panel].T
        return ox + fx * u + sx * v, oy + fy * u + sy * v

    def to_panel(self, panel, ex, ey):
        """Return the components of plane vectors ex, ey along the panel axes."""
        _, _, fx, fy, sx, sy = self._frames[panel].T
        return fx * ex + fy * ey, sx * ex + sy * ey

    def pixel_sizes(self, panel):
        """Return the pixel sizes (mm) along the panels' fast and slow axes."""
        return self._pixel_sizes[panel].T

    def pixel_centres(self, panel):
        """Return the mm coordinates of the centres of a panel's pixels.

        Returns:
            Arrays u, v with the shape of the panel (slow, fast).
        """
        n_fast, n_slow = self._detector[panel].get_image_size()
        size_fast, size_slow = self._pixel_sizes[panel]
        return np.meshgrid(
            (np.arange(n_fast) + 0.5) * size_fast,
            (np.arange(n_slow) + 0.5) * size_slow,
        )


class LensDistortionModel:
    """The correction e(x, y) for a set of distortion terms about a centre.

    Parameter units are mm^(1 - power), where power is 1 for elliptical, 2 for
    parabolic and 3 for barrel and spiral distortion. A term with a direction
    has two parameters, its components along two perpendicular directions.

    Args:
        values: {term: parameter values}
        centre: The centre of distortion, mm on the first panel
        clip_radius: If given, the correction beyond this distance (mm) from
            the centre is held at its value at this distance
        covariance: The covariance of the parameters, if fitted
    """

    def __init__(self, values, centre, clip_radius=None, covariance=None):
        self.values = {
            t: np.array(values[t], dtype=float) for t in TERMS if t in values
        }
        self.centre = tuple(centre)
        self.clip_radius = clip_radius
        self.covariance = covariance

    @property
    def terms(self):
        return list(self.values)

    def basis(self, x, y):
        """Return the columns (bx, by) of all parameters at x, y."""
        return [c for term in self.values for c in term_basis(term, x, y)]

    def correction(self, x, y):
        """Return the correction e at plane positions x, y."""
        if self.clip_radius is not None:
            r = np.hypot(x, y)
            with np.errstate(divide="ignore"):
                scale = np.where(r > self.clip_radius, self.clip_radius / r, 1.0)
            x, y = x * scale, y * scale
        parameters = np.concatenate(list(self.values.values()))
        ex = np.zeros_like(x)
        ey = np.zeros_like(y)
        for value, (bx, by) in zip(parameters, self.basis(x, y)):
            ex += value * bx
            ey += value * by
        return ex, ey

    def term_table(self, radius):
        """Return a table of the terms at a distance from the centre.

        Each term is given as the relative displacement dr/r in % at that
        distance, with its esd if known and its direction in degrees from the
        fast axis.

        Args:
            radius: The distance from the centre (mm)
        """
        rows = []
        i = 0
        for term, values in self.values.items():
            n, power = TERMS[term]
            scale = 100 * radius ** (power - 1)
            cov = (
                None
                if self.covariance is None
                else self.covariance[i : i + n, i : i + n]
            )
            i += n
            if n == 1:
                size, direction = values[0], None
                esd = None if cov is None else math.sqrt(cov[0, 0])
            else:
                size = math.hypot(*values)
                gradient = values / size if size else np.array([1.0, 0.0])
                esd = None if cov is None else math.sqrt(gradient @ cov @ gradient)
                # The axis of an ellipse repeats every 180 degrees
                factor = 0.5 if term == "elliptical" else 1.0
                direction = math.degrees(factor * math.atan2(values[1], values[0]))
            rows.append(
                [
                    term,
                    f"{size * scale:.4f}",
                    "" if esd is None else f"{esd * scale:.4f}",
                    "" if direction is None else f"{direction:.1f}",
                ]
            )
        return tabulate(rows, ["Term", "Size (%)", "esd (%)", "Direction (deg)"])


def lens_distortion_maps(detector, model):
    """Return dx, dy maps of a model for each panel of a detector.

    The maps hold the model's correction at each pixel centre, in pixels along
    the panel's own axes.

    Returns:
        Tuples dx, dy with one flex.double map per panel.
    """
    plane = DistortionPlane(detector, model.centre)
    dx_maps = []
    dy_maps = []
    for i in range(len(detector)):
        u, v = plane.pixel_centres(i)
        ex, ey = model.correction(*plane.to_plane(i, u, v))
        e_fast, e_slow = plane.to_panel(i, ex, ey)
        size_fast, size_slow = plane.pixel_sizes(i)
        dx_maps.append(flumpy.from_numpy(e_fast / size_fast))
        dy_maps.append(flumpy.from_numpy(e_slow / size_slow))
    return tuple(dx_maps), tuple(dy_maps)


def centroids_px_to_mm(reflections, experiments):
    """Convert the centroids of reflections to mm with each imageset's models.

    Several experiments (lattices) may share an imageset.
    """
    if "imageset_id" in reflections and experiments.imagesets():
        experiments = ExperimentList(
            [
                experiments[experiments.where(imageset=i)[0]]
                for i in experiments.imagesets()
            ]
        )
    reflections.centroid_px_to_mm(experiments)


def _without_maps(experiments):
    """Return shallow copies of the experiments, with no dx, dy maps.

    The detectors are copied and keep their parallax correction.
    """
    detectors = {}
    plain = ExperimentList()
    for expt in experiments:
        if id(expt.detector) not in detectors:
            detector = copy.deepcopy(expt.detector)
            for panel in detector:
                name = panel.get_px_mm_strategy().name()
                if name == "OffsetParallaxCorrectedPxMmStrategy":
                    panel.set_px_mm_strategy(
                        ParallaxCorrectedPxMmStrategy(
                            panel.get_mu(), panel.get_thickness()
                        )
                    )
                elif name == "OffsetPxMmStrategy":
                    panel.set_px_mm_strategy(SimplePxMmStrategy())
            detectors[id(expt.detector)] = detector
        expt = copy.copy(expt)
        expt.detector = detectors[id(expt.detector)]
        plain.append(expt)
    return plain


FitPass = namedtuple("FitPass", ["reflections", "radius", "before", "after"])


class LensDistortionFit:
    """Fit a LensDistortionModel to the positions of indexed reflections.

    The lens terms are shared by all experiments. Each experiment also has a
    shift, magnification and rotation of its own, which belong to the refined
    geometry and are not part of the model. Observed positions are taken from
    the pixel centroids, ignoring any dx, dy maps the experiments have, so the
    fitted model replaces those maps rather than adding to them.

    Args:
        experiments: The experiments, refined without scan-varying models
        reflections: Their indexed reflections, with pixel centroids
        params: An object with the refinement.reflections parameters of
            dials.refine, which select the reflections and reject outliers
        terms: The distortion terms to fit
        centre: The centre of distortion, mm on the first panel
    """

    def __init__(self, experiments, reflections, params, terms, centre):
        self._experiments = _without_maps(experiments)
        self._plane = DistortionPlane(self._experiments[0].detector, centre)
        self._params = params
        self._terms = [t for t in TERMS if t in terms]
        self._centre = centre
        self._reflections = reflections.copy()
        centroids_px_to_mm(self._reflections, self._experiments)
        self.passes = []
        self.linear = {}

    def run(self):
        """Fit in two passes and return the model.

        Outlier rejection in the first pass sees residuals that include the
        distortion. The second pass repeats it with the observed positions
        corrected by the first fit, then refits the raw positions of the
        reflections it keeps."""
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
        model = self._fit(reselected)
        model.clip_radius = 1.1 * self.passes[-1].radius
        return model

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
        size_fast, size_slow = self._plane.pixel_sizes(self._panels(selected))
        if np.median(np.hypot(u / size_fast, v / size_slow)) > 0.1:
            raise Sorry(
                "The predicted positions of the reflections are not those of the "
                "static models, as after scan-varying refinement. Fit to the "
                "results of a static dials.refine run."
            )

    def _positions(self, reflections, column):
        """Return plane coordinates of the mm positions in a column."""
        u, v, _ = flumpy.to_numpy(reflections[column]).T
        return self._plane.to_plane(self._panels(reflections), u, v)

    @staticmethod
    def _panels(reflections):
        return flumpy.to_numpy(reflections["panel"]).astype(int)

    def _linear_correction(self, reflections, x, y):
        """Return the correction of each reflection by its experiment's linear terms.

        The linear terms are a shift, magnification and rotation. Reflections
        of other experiments get no correction.
        """
        ex = np.zeros_like(x)
        ey = np.zeros_like(y)
        ids = flumpy.to_numpy(reflections["id"])
        for i_expt, (shift_x, shift_y, magnification, rotation) in self.linear.items():
            sel = ids == i_expt
            ex[sel] = shift_x + magnification * x[sel] - rotation * y[sel]
            ey[sel] = shift_y + magnification * y[sel] + rotation * x[sel]
        return ex, ey

    def _residuals(self, reflections, model=None):
        """Return observed minus predicted positions along the panel axes.

        The residuals are in pixels, less the correction if a model is given.
        """
        xo, yo = self._positions(reflections, "xyzobs.mm.value")
        xc, yc = self._positions(reflections, "xyzcal.mm")
        rx, ry = xo - xc, yo - yc
        if model is not None:
            for ex, ey in (
                model.correction(xo, yo),
                self._linear_correction(reflections, xo, yo),
            ):
                rx, ry = rx - ex, ry - ey
        panels = self._panels(reflections)
        r_fast, r_slow = self._plane.to_panel(panels, rx, ry)
        size_fast, size_slow = self._plane.pixel_sizes(panels)
        return r_fast / size_fast, r_slow / size_slow

    def _fit(self, reflections):
        """Fit the model by weighted linear least squares.

        Each reflection gives an equation along each of its panel's axes. The
        linear terms of each experiment are eliminated in closed form, so the
        work grows with the number of reflections, not of experiments."""
        panels = self._panels(reflections)
        xo, yo = self._positions(reflections, "xyzobs.mm.value")
        r_fast, r_slow = self._residuals(reflections)
        size_fast, size_slow = self._plane.pixel_sizes(panels)
        w_fast, w_slow, _ = flumpy.to_numpy(reflections["xyzobs.mm.weights"]).T

        def rows(columns):
            """Weighted equations along the panel axes, residuals in mm."""
            along = [self._plane.to_panel(panels, bx, by) for bx, by in columns]
            return np.vstack(
                (
                    np.column_stack([f for f, _ in along]) * np.sqrt(w_fast)[:, None],
                    np.column_stack([s for _, s in along]) * np.sqrt(w_slow)[:, None],
                )
            )

        one, zero = np.ones_like(xo), np.zeros_like(xo)
        lens = rows([c for t in self._terms for c in term_basis(t, xo, yo)])
        linear = rows([(one, zero), (zero, one), (xo, yo), (-yo, xo)])
        y = np.concatenate(
            (r_fast * size_fast * np.sqrt(w_fast), r_slow * size_slow * np.sqrt(w_slow))
        )
        ids = np.tile(flumpy.to_numpy(reflections["id"]), 2)

        # Reduce the normal equations to the lens parameters
        n_par = lens.shape[1]
        normal = np.zeros((n_par, n_par))
        rhs = np.zeros(n_par)
        blocks = {}
        for i_expt in np.unique(ids):
            sel = ids == i_expt
            a, b, y_k = linear[sel], lens[sel], y[sel]
            ata = a.T @ a
            if np.linalg.cond(ata) > 1e12:
                continue
            ata_inv = np.linalg.inv(ata)
            atb = a.T @ b
            normal += b.T @ b - atb.T @ ata_inv @ atb
            rhs += b.T @ y_k - atb.T @ ata_inv @ (a.T @ y_k)
            blocks[int(i_expt)] = (sel, ata_inv, atb, a.T @ y_k)
        skipped = len(np.unique(ids)) - len(blocks)
        if skipped:
            logger.info(
                "%d experiments have too few reflections to fit their own "
                "shift, magnification and rotation, and are left out",
                skipped,
            )

        n_obs = sum(sel.sum() for sel, *_ in blocks.values())
        n_free = n_obs - n_par - 4 * len(blocks)
        scale = np.sqrt(np.diag(normal))
        scaled = normal / np.outer(scale, scale)
        if np.linalg.matrix_rank(scaled) < n_par:
            raise Sorry(
                "The distortion terms cannot be determined from these reflections. "
                "Try fitting fewer terms."
            )
        scaled_inv = np.linalg.inv(scaled)
        solution = scaled_inv @ (rhs / scale) / scale

        self.linear = {}
        sum_of_squares = 0.0
        for i_expt, (sel, ata_inv, atb, aty) in blocks.items():
            linear_values = ata_inv @ (aty - atb @ solution)
            self.linear[i_expt] = linear_values
            residual = y[sel] - linear[sel] @ linear_values - lens[sel] @ solution
            sum_of_squares += residual @ residual
        covariance = scaled_inv / np.outer(scale, scale) * sum_of_squares / n_free

        values = {}
        i = 0
        for term in self._terms:
            n = TERMS[term][0]
            values[term] = solution[i : i + n]
            i += n
        model = LensDistortionModel(values, self._centre, covariance=covariance)
        self.passes.append(
            FitPass(
                reflections,
                float(np.max(np.hypot(xo, yo))),
                self._residuals(reflections),
                self._residuals(reflections, model),
            )
        )
        return model

    def _corrected(self, reflections, model):
        """Return a copy of the reflections with corrected observed positions.

        The observed mm positions are corrected by the model and the linear
        terms.
        """
        corrected = reflections.copy()
        x, y = self._positions(corrected, "xyzobs.mm.value")
        panels = self._panels(corrected)
        u, v, z = flumpy.to_numpy(corrected["xyzobs.mm.value"]).T.copy()
        for ex, ey in (
            model.correction(x, y),
            self._linear_correction(corrected, x, y),
        ):
            e_fast, e_slow = self._plane.to_panel(panels, ex, ey)
            u -= e_fast
            v -= e_slow
        corrected["xyzobs.mm.value"] = flumpy.vec_from_numpy(
            np.ascontiguousarray(np.column_stack((u, v, z)))
        )
        return corrected

    def rmsd_tables(self):
        """Return tables of the RMSDs (pixels) of the last pass.

        The RMSDs before and after the fitted correction are given by
        experiment, and by panel where there are several.
        """
        reflections, _, before, after = self.passes[-1]
        tables = []
        for column, header in (("id", "Exp\nid"), ("panel", "Panel\nid")):
            values = flumpy.to_numpy(reflections[column])
            if len(np.unique(values)) < 2:
                continue
            rows = []
            for value in np.unique(values):
                sel = values == value
                rows.append([value, int(sel.sum())] + _rmsds(before, after, sel))
            tables.append(tabulate(rows, [header, "Nref"] + _RMSD_HEADERS))
        return tables

    def pass_table(self):
        """Return a table of the fitting passes."""
        rows = [
            [i, len(p.reflections), f"{p.radius:.2f}"] + _rmsds(p.before, p.after)
            for i, p in enumerate(self.passes, 1)
        ]
        return tabulate(rows, ["Pass", "Nref", "Outermost\n(mm)"] + _RMSD_HEADERS)


_RMSD_HEADERS = [
    "RMSD_X\n(px)",
    "RMSD_Y\n(px)",
    "RMSD_X\nafter (px)",
    "RMSD_Y\nafter (px)",
]


def _rmsds(before, after, sel=slice(None)):
    return [
        f"{math.sqrt(np.mean(residual[sel] ** 2)):.3f}"
        for residual in (*before, *after)
    ]
