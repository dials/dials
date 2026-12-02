from __future__ import annotations

import numpy as np
import pytest

from dials.algorithms.background.radial import RadialBackgroundCalculator, RadialProfile
from dials.algorithms.shoebox import MaskCode
from dials.array_family import flex

CENTRE = (60.0, 55.0)
FG = MaskCode.Valid | MaskCode.Foreground
BG = MaskCode.Valid | MaskCode.Background


def image(level=1.0, shape=(120, 160)):
    """A convex, radially symmetric background around CENTRE."""
    yy, xx = np.indices(shape)
    r = np.hypot(xx + 0.5 - CENTRE[0], yy + 0.5 - CENTRE[1])
    return level * (200.0 + 4000.0 / (1.0 + (r / 30.0) ** 2))


def shoebox_on(img, x0, y0, size=20, radius=4.0):
    """A shoebox cut from `img` with a disc foreground at its centre."""
    sb = flex.shoebox(
        flex.size_t([0]),
        flex.int6([(x0, x0 + size, y0, y0 + size, 0, 1)]),
        allocate=True,
    )[0]
    cut = img[y0 : y0 + size, x0 : x0 + size].astype(np.float32)
    yy, xx = np.indices(cut.shape)
    disc = np.hypot(xx - (size - 1) / 2, yy - (size - 1) / 2) < radius
    mask = np.where(disc, FG, BG).astype(np.uint8)
    d = flex.float(cut.ravel())
    d.reshape(flex.grid(1, size, size))
    m = flex.uint8(mask.ravel())
    m.reshape(flex.grid(1, size, size))
    sb.data = d
    sb.mask = m
    return sb, disc


def per_pixel_intensity(sb, disc):
    data = sb.data.as_numpy_array().reshape(disc.shape)
    bg = sb.background.as_numpy_array().reshape(disc.shape)
    return float((data - bg)[disc].mean())


def test_profile_recovers_a_radially_symmetric_image():
    img = image()
    p = RadialProfile(img, np.ones(img.shape, bool), CENTRE)
    for r in (12.0, 20.5, 40.0, 70.0):
        want = 200.0 + 4000.0 / (1.0 + (r / 30.0) ** 2)
        # smoothing's own bias is b''/2 * var(boxcar of 7) = 2 b''
        assert p(r) == pytest.approx(want, rel=0.005)


def test_profile_ignores_bragg_peaks_and_invalid_pixels():
    img = image()
    clean = RadialProfile(img, np.ones(img.shape, bool), CENTRE)
    rng = np.random.default_rng(0)
    noisy = img.copy()
    hot = rng.random(img.shape) < 0.01
    noisy[hot] *= 50  # strong outliers the second pass must drop
    valid = np.ones(img.shape, bool)
    valid[:, :10] = False
    p = RadialProfile(noisy, valid, CENTRE)
    assert p(40.0) == pytest.approx(clean(40.0), rel=0.03)


def test_radial_removes_the_bias_of_a_constant_background():
    """No signal at all: the constant mean over the box over-subtracts a convex
    background, so the foreground sums to a negative; the radial background does not."""
    img = image()
    profile = RadialProfile(img, np.ones(img.shape, bool), CENTRE)

    # What `simple` does: the mean of the used background pixels, everywhere.
    sb, disc = shoebox_on(img, 100, 40)
    data = sb.data.as_numpy_array().reshape(disc.shape)
    const = data[~disc].mean()
    assert (data[disc] - const).mean() < -0.5

    calc = RadialBackgroundCalculator(profile)
    sbs = flex.shoebox(flex.size_t([0]), flex.int6([sb.bbox]), allocate=True)
    sbs[0].data, sbs[0].mask = sb.data, sb.mask
    success, mse, disp = calc(sbs)
    assert success[0]
    assert abs(per_pixel_intensity(sbs[0], disc)) < 0.1
    assert (sbs[0].mask.as_numpy_array() & MaskCode.BackgroundUsed).astype(
        bool
    ).sum() == (~disc).sum()


def test_scale_follows_the_local_level():
    """The profile is of the 1.0 image; the shoebox is cut from 1.2x of it."""
    profile = RadialProfile(image(1.0), np.ones((120, 160), bool), CENTRE)
    sb, disc = shoebox_on(image(1.2), 100, 40)
    sbs = flex.shoebox(flex.size_t([0]), flex.int6([sb.bbox]), allocate=True)
    sbs[0].data, sbs[0].mask = sb.data, sb.mask
    success, _, _ = RadialBackgroundCalculator(profile)(sbs)
    assert success[0]
    assert abs(per_pixel_intensity(sbs[0], disc)) < 0.5


def test_local_gradient_absorbs_an_asymmetric_background():
    """A background that is the radial profile times a local tilt (as at the image edge):
    the scale alone is biased, the linear modulation is not."""
    base = image()
    profile = RadialProfile(base, np.ones(base.shape, bool), CENTRE)
    yy, xx = np.indices(base.shape)
    tilted = base * (1.0 - 0.004 * (xx - 110.0) + 0.002 * (yy - 50.0))
    results = {}
    for gradient in (False, True):
        sb, disc = shoebox_on(tilted, 100, 40)
        sbs = flex.shoebox(flex.size_t([0]), flex.int6([sb.bbox]), allocate=True)
        sbs[0].data, sbs[0].mask = sb.data, sb.mask
        success, _, _ = RadialBackgroundCalculator(profile, local_gradient=gradient)(
            sbs
        )
        assert success[0]
        results[gradient] = per_pixel_intensity(sbs[0], disc)
    # The box is symmetric about its centre, so a pure tilt averages out of the scale;
    # the tilt does not change the answer, but it must not make the gradient fit worse.
    assert abs(results[True]) < 0.1
    assert abs(results[True]) <= abs(results[False]) + 0.05


def test_local_gradient_removes_an_edge_gradient():
    """The box is cut by the image edge, so the background pixels are all on one side of
    the foreground. A steeper local decline than the profile's is only found with the
    gradient term."""
    base = image()
    profile = RadialProfile(base, np.ones(base.shape, bool), CENTRE)
    yy, xx = np.indices(base.shape)
    # Locally flatter than the profile: the true background does not decline as fast.
    flat = base * (1.0 + 0.0015 * (xx - 100.0))
    out = {}
    for gradient in (False, True):
        sb, disc = shoebox_on(flat, 100, 40)
        m = sb.mask.as_numpy_array().reshape(disc.shape).copy()
        m[:, 11:] = 0  # the box is cut at the image edge: those pixels do not exist
        cut = flex.uint8(np.ascontiguousarray(m.ravel()))
        cut.reshape(flex.grid(1, *disc.shape))
        sb.mask = cut
        sbs = flex.shoebox(flex.size_t([0]), flex.int6([sb.bbox]), allocate=True)
        sbs[0].data, sbs[0].mask = sb.data, sb.mask
        success, _, _ = RadialBackgroundCalculator(profile, local_gradient=gradient)(
            sbs
        )
        assert success[0]
        data = sbs[0].data.as_numpy_array().reshape(disc.shape)
        bgm = sbs[0].background.as_numpy_array().reshape(disc.shape)
        fg = disc & (m != 0)
        out[gradient] = float((data - bgm)[fg].mean())
    assert abs(out[True]) < 0.3 * abs(out[False]) + 0.05, out


def test_fails_where_simple_would():
    profile = RadialProfile(image(), np.ones((120, 160), bool), CENTRE)
    # Too few background pixels.
    sb = flex.shoebox(
        flex.size_t([0]), flex.int6([(100, 103, 40, 41, 0, 1)]), allocate=True
    )
    sb[0].data = _flat(3, 1, 5.0)
    sb[0].mask = _mask(3, 1, BG)
    assert not RadialBackgroundCalculator(profile)(sb)[0][0]
    # A negative level.
    sb, disc = shoebox_on(image(), 100, 40)
    sbs = flex.shoebox(flex.size_t([0]), flex.int6([sb.bbox]), allocate=True)
    sbs[0].data = _flat(20, 20, -1.0)
    sbs[0].mask = sb.mask
    assert not RadialBackgroundCalculator(profile)(sbs)[0][0]


def _flat(w, h, v):
    a = flex.float([v] * (w * h))
    a.reshape(flex.grid(1, h, w))
    return a


def _mask(w, h, v):
    a = flex.uint8([int(v)] * (w * h))
    a.reshape(flex.grid(1, h, w))
    return a


def test_extension_is_registered():
    import dials.extensions

    assert dials.extensions.Background.load("radial").name == "radial"
    from libtbx.phil import parse

    scope = dials.extensions.Background.phil_scope()
    params = scope.fetch(parse("background.algorithm=radial")).extract().background
    assert params.algorithm == "radial"
    assert params.radial.min_pixels == 10
    assert params.radial.profile.clip_sigma == 4.0
