from __future__ import annotations

import logging

import libtbx
from scitbx import matrix
from scitbx.array_family import flex

from dials.algorithms.spot_finding.threshold import DispersionExtendedThresholdStrategy

logger = logging.getLogger(
    "dials.extensions.dispersion_extended_spotfinder_threshold_ext"
)


class DispersionExtendedSpotFinderThresholdExt:
    """Extensions to do dispersion threshold."""

    name = "dispersion_extended"

    default = True

    @staticmethod
    def phil():
        return None

    # exp48: the algorithm takes integer images as well as double, and raw
    # counts with the gain they would be divided by (image_gain)
    accepts_integer_images = True
    accepts_image_gain = True

    def __init__(self, params):
        """
        Initialise the algorithm.

        :param params: The input parameters
        """
        self.params = params
        self._algorithm = None

    def compute_threshold(self, image, mask, image_gain=None, **kwargs):
        r"""
        Compute the threshold.

        :param image: The image to process
        :param mask: The pixel mask on the image
        :param image_gain: If given, image holds raw counts and the image to
                           threshold is image / image_gain (exp48: the test is
                           made on the counts, with the gain folded into it)
        :\*\*kwargs: Arbitrary keyword arguments
        :returns: A boolean mask showing foreground/background pixels
        """

        params = self.params
        if params.spotfinder.threshold.dispersion.global_threshold is libtbx.Auto:
            corrected = image
            if image_gain is not None:
                corrected = image.as_double() / image_gain
            elif not isinstance(image, flex.double):
                corrected = image.as_double()
            params.spotfinder.threshold.dispersion.global_threshold = int(
                estimate_global_threshold(corrected, mask)
            )
            logger.info(
                "Setting global_threshold: %i",
                params.spotfinder.threshold.dispersion.global_threshold,
            )

        # exp48: build the strategy (and its C++ algorithm) once per image
        # gain, not per image. For x = raw / g the tests are scale-equivariant:
        # var(x)/mean(x) > G * b  <=>  var(raw)/mean(raw) > g * G * b,
        # x >= m + n * sqrt(G * m)  <=>  raw >= m' + n * sqrt(g * G * m'), and
        # x > t  <=>  raw > g * t.
        if not hasattr(self, "_algorithms"):
            self._algorithms = {}
        algorithm = self._algorithms.get(image_gain)
        if algorithm is None:
            scale = 1.0 if image_gain is None else image_gain
            gain = params.spotfinder.threshold.dispersion.gain
            if image_gain is not None:
                gain = (1.0 if gain is None else gain) * image_gain
            algorithm = DispersionExtendedThresholdStrategy(
                kernel_size=params.spotfinder.threshold.dispersion.kernel_size,
                gain=gain,
                mask=params.spotfinder.lookup.mask,
                n_sigma_b=params.spotfinder.threshold.dispersion.sigma_background,
                n_sigma_s=params.spotfinder.threshold.dispersion.sigma_strong,
                min_count=params.spotfinder.threshold.dispersion.min_local,
                global_threshold=scale
                * params.spotfinder.threshold.dispersion.global_threshold,
            )
            self._algorithms[image_gain] = algorithm
        return algorithm(image, mask)


def estimate_global_threshold(image, mask=None, plot=False):
    n_above_threshold = flex.size_t()
    threshold = flex.double()
    for i in range(1, 20):
        g = 1.5**i
        g = int(g)
        n_above_threshold.append((image > g).count(True))
        threshold.append(g)

    # Find the elbow point of the curve, in the same manner as that used by
    # distl spotfinder for resolution method 1 (Zhang et al 2006).
    # See also dials/algorithms/spot_finding/per_image_analysis.py

    x = threshold.as_double()
    y = n_above_threshold.as_double()
    slopes = (y[-1] - y[:-1]) / (x[-1] - x[:-1])
    p_m = flex.min_index(slopes)

    x1 = matrix.col((x[p_m], y[p_m]))
    x2 = matrix.col((x[-1], y[-1]))

    gaps = flex.double()
    v = matrix.col(((x2[1] - x1[1]), -(x2[0] - x1[0]))).normalize()

    for i in range(p_m, len(x)):
        x0 = matrix.col((x[i], y[i]))
        r = x1 - x0
        g = abs(v.dot(r))
        gaps.append(g)

    p_g = flex.max_index(gaps)

    x_g_ = x[p_g + p_m]
    y_g_ = y[p_g + p_m]

    # more conservative, choose point 2 left of the elbow point
    x_g = x[p_g + p_m - 2]
    # y_g = y[p_g + p_m - 2]

    if plot:
        from matplotlib import pyplot

        pyplot.figure(figsize=(16, 12))
        pyplot.scatter(threshold, n_above_threshold, marker="+")
        # for i in range(len(threshold)-1):
        #  pyplot.plot([threshold[i], threshold[-1]],
        #              [n_above_threshold[i], n_above_threshold[-1]])
        # for i in range(1, len(threshold)):
        #  pyplot.plot([threshold[0], threshold[i]],
        #              [n_above_threshold[0], n_above_threshold[i]])
        pyplot.plot([x_g, x_g], pyplot.ylim())
        pyplot.plot(
            [threshold[p_m], threshold[-1]],
            [n_above_threshold[p_m], n_above_threshold[-1]],
        )
        pyplot.plot([x_g_, threshold[-1]], [y_g_, n_above_threshold[-1]])
        pyplot.xlabel("Threshold")
        pyplot.ylabel("Number of pixels above threshold")
        pyplot.savefig("global_threshold.png")
        pyplot.clf()

    return x_g
