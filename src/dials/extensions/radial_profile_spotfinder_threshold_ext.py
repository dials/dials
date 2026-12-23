from __future__ import annotations

import numpy as np

from scitbx.array_family import flex

from dials.algorithms.image.filter import convolve_separable
from dials.algorithms.image.threshold import lookup_threshold
from dials.algorithms.statistics import BinnedStatistics

# Module-level definition imported by the image viewer
phil_str = """
n_iqr = 6
    .type = int
    .help = "IQR multiplier for determining the threshold value"

blur = narrow wide
    .type = choice
    .help = "Optional preprocessing of the image by a convolution with"
            "a simple Gaussian kernel of size either 3×3 (narrow) or"
            "5×5 (wide). This may help to reduce noise peaks and to"
            "combine split spots."

n_bins = 100
    .type = int
    .help = "Number of 2θ bins in which to calculate background"

subsample = 1.0
    .type = float(value_min=0.001, value_max=1)
    .help = "Fraction of the pixels in each 2θ bin used to calculate the"
            "background and IQR, taken evenly spaced through the image."
            "The threshold is still applied to every pixel."

subsample_min_pixels = 1000
    .type = int(value_min=0)
    .help = "With subsample, 2θ bins that would keep fewer than this many"
            "pixels use all of them."
"""


class RadialProfileSpotFinderThresholdExt:
    """
    Extension to calculate a radial profile threshold. This method calculates
    background value and iqr in 2θ shells, then sets a threshold at a level
    n_iqr above the radial background. As such, it is important to have the
    beam centre correct and to mask out any significant shadows. The method may
    be particularly useful for electron diffraction images, where there can be
    considerable inelastic scatter around low resolution spots. In addition, the
    algorithm is relatively insensitive to noise properties of the detector.
    This helps for the case of integrating detectors with poorly known gain
    and response statistics.

    A similar algorithm is available in other programs. The description of
    'peakfinder 8' in https://doi.org/10.1107/S1600576714007626 was helpful
    in the development of this method.
    """

    name = "radial_profile"

    # Per-panel 2θ bins and blur buffers, kept between instances because
    # dials.stills_process creates one for every image
    _lookups = {}
    _blurred = {}

    @staticmethod
    def phil():
        from libtbx.phil import parse

        phil = parse(phil_str)
        return phil

    def __init__(self, params):
        """
        Initialise the algorithm.

        :param params: The input parameters
        """
        self.params = params

        # Set approximate Gaussian kernel for blurring
        if self.params.spotfinder.threshold.radial_profile.blur == "narrow":
            # A 3×3 Gaussian approximation, applied along the rows then the columns
            self.kernel = flex.double((0.25, 0.5, 0.25))
        elif self.params.spotfinder.threshold.radial_profile.blur == "wide":
            # The 1D kernel whose outer product is closest to the 5×5 Gaussian
            # approximation (1, 4, 7, 4, 1 / 4, 16, 26, 16, 4 / 7, 26, 41, 26, 7) / 273
            self.kernel = flex.double(
                (0.063198, 0.242533, 0.388538, 0.242533, 0.063198)
            )
        else:
            self.kernel = None

    def compute_threshold(
        self, image, mask, *, imageset, i_panel, region_of_interest=None, **kwargs
    ):
        r"""
        Compute the threshold.

        :param image: The image to process
        :param mask: The pixel mask on the image
        :\*\*kwargs: Arbitrary keyword arguments
        :returns: A boolean mask showing foreground/background pixels
        """

        if self.kernel:
            # Blur into an image kept between calls
            blurred = self._blurred.get(i_panel)
            if blurred is None or blurred.all() != image.all():
                blurred = flex.double(flex.grid(image.all()))
                self._blurred[i_panel] = blurred
            convolve_separable(image, self.kernel, blurred)
            image = blurred

        panel = imageset.get_detector()[i_panel]
        beam = imageset.get_beam()

        n_bins = self.params.spotfinder.threshold.radial_profile.n_bins
        subsample = self.params.spotfinder.threshold.radial_profile.subsample
        min_pixels = (
            self.params.spotfinder.threshold.radial_profile.subsample_min_pixels
        )

        # The 2θ bins depend only on the geometry, so reuse them between images
        key = (
            panel.to_dict(),
            beam.get_unit_s0(),
            region_of_interest,
            n_bins,
            subsample,
            min_pixels,
        )
        cached = self._lookups.get(i_panel)
        if cached and cached[0] == key:
            lookup, sample, sample_lookup = cached[1:]
        else:
            # Get 2θ array for the panel or ROI
            two_theta_array = panel.get_two_theta_array(beam.get_unit_s0())
            if region_of_interest:
                x0, x1, y0, y1 = region_of_interest
                two_theta_array = two_theta_array[y0:y1, x0:x1]

            # Convert to 2θ bin selections
            lookup = two_theta_array - flex.min(two_theta_array)
            multiplier = n_bins / flex.max(lookup + 1e-10)
            lookup *= multiplier  # values now in range [0,n_bins+1)
            lookup = (
                flex.floor(lookup).iround().as_size_t()
            )  # values now in range [0,n_bins-1]

            # Evenly spaced pixels for the background statistics, plus every
            # pixel of the bins that would otherwise keep too few pixels
            sample = sample_lookup = None
            if subsample < 1:
                bins = lookup.as_1d().as_numpy_array().astype(np.intp)
                sparse = np.bincount(bins, minlength=n_bins) * subsample < min_pixels
                n_sample = max(1, int(len(bins) * subsample))
                even = np.floor(np.arange(n_sample) / subsample).astype(np.intp)
                sample = np.union1d(
                    even[~sparse[bins[even]]], np.flatnonzero(sparse[bins])
                )
                sample = flex.size_t(sample.astype(np.uint64))
                sample_lookup = lookup.as_1d().select(sample)
            self._lookups[i_panel] = (key, lookup, sample, sample_lookup)

        # Calculate median intensity and IQR within each bin of masked values
        if sample is None:
            masked_lookup = lookup.select(mask.as_1d())
            masked_image = image.select(mask.as_1d())
        else:
            sample_mask = mask.as_1d().select(sample)
            masked_lookup = sample_lookup.select(sample_mask)
            masked_image = image.as_1d().select(sample).select(sample_mask)
        binned_statistics = BinnedStatistics(masked_image, masked_lookup, n_bins)
        med_I = binned_statistics.get_medians()
        iqr = binned_statistics.get_iqrs()

        # Determine the threshold value for each bin. This should be at least
        # 1 quantum greater value than the median to avoid selecting everything
        # in low background cases
        n_iqr = self.params.spotfinder.threshold.radial_profile.n_iqr
        add_level = n_iqr * iqr
        adu = 1 / panel.get_gain()
        add_level.set_selected(add_level <= adu, 2.0 * adu)
        threshold = med_I + add_level

        # Peaks are unmasked pixels greater than the threshold of their bin
        return lookup_threshold(image, mask, lookup.as_1d(), threshold)
