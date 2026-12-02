"""A radial background: a per-image radial profile with a local scale.

The ``simple`` and ``glm`` backgrounds are constants over the shoebox: the mean of
every background pixel. Where the image background is curved (it is convex, falling
away from the beam, on a Rayonix detector), that mean over a box exceeds the true level
at the centre of the box, where the foreground is, so every summed intensity is biased
low by about ``1/2 b'' (<x^2>_bg - <x^2>_fg)`` per foreground pixel. Beyond the
resolution of the real signal this gives mean I < 0, and so negative Rmerge and Rpim in
the highest-resolution shells.

Here the *shape* of the background comes from the whole image: the mean pixel value in
1-pixel annuli around the beam centre (two passes, the second clipping pixels further
than ``clip_sigma`` standard deviations of the first from the mean), smoothed. The
*level* comes from the shoebox: the background at each pixel is ``scale * profile(r)``,
with ``scale`` the ratio of the summed background pixels to the summed profile at those
pixels. The profile alone is not enough (the background is not azimuthally symmetric in
level), and a local quadratic fit adds noise (it extrapolates under the foreground); the
one-parameter scale has the noise of the constant mean.

The background is not azimuthally symmetric in level: the polarisation factor alone
varies by tens of percent around a ring at 2theta of 40 degrees, and a tilted detector
adds a solid-angle variation. So the profile is of the image divided by that known
angular dependence (``geometry_correction``), and the model multiplies it back in.

A pure scale still over-corrects where the box is cut by the edge of the image (the real
background is not azimuthally symmetric there, and is flatter than the azimuthal average),
so by default the shoebox also fits a linear modulation: the background is
``profile(r) * (a + b dx + c dy)``, with dx, dy the pixel's offset from the box centre.
The profile still supplies the curvature; the three parameters are fitted to the same
background pixels, which costs no noise (a full local quadratic costs about 30%).

Single-panel detectors only, as the profile is about the beam centre in one panel's
pixel coordinates.
"""

from __future__ import annotations

import numpy as np

from dials.algorithms.shoebox import MaskCode
from dials.array_family import flex

__all__ = ["RadialProfile", "RadialBackgroundCalculator", "geometry_correction"]

_VALID = MaskCode.Valid
_BACKGROUND = MaskCode.Background
_USED = MaskCode.BackgroundUsed
_OVERLAPPED = MaskCode.Overlapped


def geometry_correction(experiment, shape=None):
    """The relative intensity expected at every pixel of the (single) panel from the
    polarisation and solid angle alone: ``P(s1) * cos(alpha)**3``, where ``alpha`` is the
    angle between the scattered ray and the panel normal (a flat panel perpendicular to
    the beam has the same value in every annulus)."""
    panel = experiment.detector[0]
    beam = experiment.beam
    width, height = panel.get_image_size()
    px, py = panel.get_pixel_size()
    xx, yy = np.meshgrid(np.arange(width) + 0.5, np.arange(height) + 0.5)
    origin = np.array(panel.get_origin())
    fast, slow = np.array(panel.get_fast_axis()), np.array(panel.get_slow_axis())
    lab = (
        origin[None, None, :]
        + (xx * px)[..., None] * fast[None, None, :]
        + (yy * py)[..., None] * slow[None, None, :]
    )
    s1 = lab / np.linalg.norm(lab, axis=-1, keepdims=True)
    s0 = np.array(beam.get_s0())
    s0 = s0 / np.linalg.norm(s0)
    pn = np.array(beam.get_polarization_normal())
    pf = beam.get_polarization_fraction()
    p1 = s1 @ pn
    pol = (1.0 - 2.0 * pf) * (1.0 - p1 * p1) + pf * (1.0 + (s1 @ s0) ** 2)
    normal = np.cross(fast, slow)
    cos_a = np.abs(s1 @ (normal / np.linalg.norm(normal)))
    return pol * cos_a**3


class RadialProfile:
    """The mean pixel value of one panel as a function of distance from the beam centre.

    Annulus ``i`` covers ``r`` in ``[i, i+1)`` pixels, so is centred on ``i + 0.5``.
    """

    def __init__(
        self,
        data,
        valid,
        centre,
        clip_sigma=4.0,
        min_annulus_pixels=50,
        smoothing_width=7,
        correction=None,
    ):
        """
        :param data: The panel's pixel values (2D, slow x fast), as corrected counts.
        :param valid: Boolean array, True where the pixel may be used.
        :param centre: The beam centre (x, y) in pixel coordinates, where pixel ``i``
            spans ``[i, i+1)``.
        :param correction: Optional array like ``data``: the relative intensity each
            pixel has from geometry alone (see :func:`geometry_correction`). The profile
            is of ``data / correction``, and the model at a pixel is multiplied by its
            correction.
        """
        data = np.asarray(data, dtype=np.float64)
        self._correction = (
            None if correction is None else np.asarray(correction, dtype=np.float64)
        )
        if self._correction is not None:
            data = data / self._correction
        height, width = data.shape
        yy, xx = np.indices(data.shape)
        r = np.hypot(xx + 0.5 - centre[0], yy + 0.5 - centre[1])
        n = int(r.max()) + 1
        annulus = np.minimum(r.astype(np.intp), n - 1).ravel()
        v = data.ravel()
        ok = np.asarray(valid, dtype=bool).ravel()

        # Pass 1: mean and spread of every annulus.
        cnt = np.bincount(annulus, weights=ok, minlength=n)
        s1 = np.bincount(annulus, weights=ok * v, minlength=n)
        s2 = np.bincount(annulus, weights=ok * v * v, minlength=n)
        m = np.maximum(cnt, 1)
        mean1 = s1 / m
        sd1 = np.sqrt(np.maximum(s2 / m - mean1**2, 0.0))
        # Pass 2: without pixels beyond clip_sigma (Bragg peaks, hot pixels).
        keep = ok & (np.abs(v - mean1[annulus]) <= clip_sigma * sd1[annulus])
        cnt2 = np.bincount(annulus, weights=keep, minlength=n)
        s12 = np.bincount(annulus, weights=keep * v, minlength=n)
        known = np.nonzero(cnt2 >= min_annulus_pixels)[0]
        if len(known) == 0:
            raise ValueError("no annulus has enough valid pixels for a radial profile")
        # Annuli with too few pixels (corners, behind masks) take their value from
        # their neighbours; flat beyond the ends.
        values = np.interp(np.arange(n), known, s12[known] / cnt2[known])
        half = smoothing_width // 2
        padded = np.pad(values, half, mode="edge")
        self._values = np.convolve(
            padded, np.ones(smoothing_width) / smoothing_width, "valid"
        )
        self._centre = (float(centre[0]), float(centre[1]))
        self._centres = np.arange(n) + 0.5

    @property
    def centre(self):
        return self._centre

    def __call__(self, r):
        """The profile at distance(s) ``r`` pixels, interpolated between annulus centres."""
        return np.interp(r, self._centres, self._values)

    def at_pixels(self, x, y):
        """The model at the centres of pixels ``(x, y)`` (integer arrays): the profile
        times the pixel's geometric correction."""
        value = self(np.hypot(x + 0.5 - self._centre[0], y + 0.5 - self._centre[1]))
        if self._correction is None:
            return value
        h, w = self._correction.shape
        return value * self._correction[np.clip(y, 0, h - 1), np.clip(x, 0, w - 1)]


class RadialBackgroundCalculator:
    """Fits the radial background to shoeboxes, as dials' ``simple`` does the constant."""

    def __init__(self, profile, min_pixels=10, local_gradient=True):
        self.profile = profile
        self.min_pixels = min_pixels
        self.local_gradient = local_gradient

    def __call__(self, shoeboxes):
        """Set the background of each shoebox and mark the pixels used.

        :returns: (success, mse, dispersion), one value per shoebox; success is False
            where ``simple`` would fail too (too few pixels, or a negative level).
        """
        n = len(shoeboxes)
        success = flex.bool(n, False)
        mse = flex.double(n, 0.0)
        dispersion = flex.double(n, 0.0)
        for i in range(n):
            self._fit(shoeboxes[i], i, success, mse, dispersion)
        return success, mse, dispersion

    def _fit(self, sb, i, success, mse, dispersion):
        x0, x1, y0, y1, _, _ = sb.bbox
        data = sb.data.as_numpy_array().reshape(y1 - y0, x1 - x0)
        mask = sb.mask.as_numpy_array().reshape(y1 - y0, x1 - x0)
        yy, xx = np.indices(data.shape)
        prof = self.profile.at_pixels(xx + x0, yy + y0)
        is_bg = ((mask & (_VALID | _BACKGROUND)) == (_VALID | _BACKGROUND)) & (
            (mask & _OVERLAPPED) == 0
        )
        mask = np.where(is_bg, mask | _USED, mask)
        used = (mask & _USED) != 0
        count = int(used.sum())
        height, width = data.shape
        # Write the used-pixel marks back (the background is filled even on failure, as
        # for simple, so that later steps see a defined value).
        sb.mask = _to_flex_mask(mask, height, width)
        if count < 2:
            sb.background = _to_flex_float(np.zeros(data.shape), height, width)
            return
        total_data = float(data[used].sum(dtype=np.float64))
        total_prof = float(prof[used].sum())
        if total_prof <= 0.0 or total_data < 0.0:
            sb.background = _to_flex_float(np.zeros(data.shape), height, width)
            return
        bg = prof * (total_data / total_prof)
        if self.local_gradient and count >= 3 + 3:
            bg = self._with_gradient(data, prof, used, bg)
        sb.background = _to_flex_float(bg, height, width)
        resid = data[used] - bg[used]
        mse[i] = float(np.mean(resid**2))
        mean = float(bg[used].mean())
        dispersion[i] = mse[i] / mean if mean > 0 else 0.0
        success[i] = count >= self.min_pixels

    @staticmethod
    def _with_gradient(data, prof, used, scaled):
        """``profile * (a + b dx + c dy)`` fitted to the used pixels, or ``scaled`` (the
        scale alone) where the fit is degenerate or the modulation is not positive."""
        height, width = data.shape
        yy, xx = np.indices(data.shape)
        dx = xx + 0.5 - width / 2.0
        dy = yy + 0.5 - height / 2.0
        design = np.column_stack([prof[used], (prof * dx)[used], (prof * dy)[used]])
        coef, _, rank, _ = np.linalg.lstsq(design, data[used], rcond=None)
        if rank < 3:
            return scaled
        factor = coef[0] + coef[1] * dx + coef[2] * dy
        if not np.all(factor > 0):
            return scaled
        return prof * factor


def _to_flex_float(a, height, width):
    out = flex.float(np.ascontiguousarray(a, dtype=np.float32).ravel())
    out.reshape(flex.grid(1, height, width))
    return out


def _to_flex_mask(a, height, width):
    # The shoebox mask is a flex.uint8: all the MaskCode values fit in a byte.
    out = flex.uint8(np.ascontiguousarray(a, dtype=np.uint8).ravel())
    out.reshape(flex.grid(1, height, width))
    return out
