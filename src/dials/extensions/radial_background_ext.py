from __future__ import annotations

from collections import OrderedDict


class RadialBackgroundExt:
    """An extension class implementing a radial-profile background with a local scale.

    The shape of the background is the image's mean pixel value in annuli around the
    beam centre; the level is fitted to each shoebox's background pixels. This removes
    the low bias in summed intensities that a constant (``simple``, ``glm``) background
    has where the image background is curved. See dials.algorithms.background.radial.
    """

    name = "radial"

    # Profiles of the last few images, so that the repeated background passes over one
    # crystal (initial and final, every macro cycle) build each only once.
    _profiles: OrderedDict = OrderedDict()
    _cache_size = 4

    @staticmethod
    def phil():
        from libtbx.phil import parse

        return parse(
            """
      min_pixels = 10
        .type = int(value_min=2)
        .help = "The minimum number of background pixels in a shoebox"

      local_gradient = True
        .type = bool
        .help = "Also fit a linear modulation, profile * (a + b dx + c dy), to each"
                "shoebox. With False only the scale of the profile is fitted, which"
                "over-corrects where the shoebox is cut by the image edge."

      profile
        .help = "The radial profile of the image"
        .expert_level = 1
      {
        clip_sigma = 4.0
          .type = float(value_min=0)
          .help = "The second pass of the annulus mean drops pixels further than this"
                  "many standard deviations from the first pass's mean"

        min_annulus_pixels = 50
          .type = int(value_min=1)
          .help = "Annuli with fewer valid pixels take their value from neighbours"

        smoothing_width = 7
          .type = int(value_min=1)
          .help = "Width (annuli) of the boxcar the profile is smoothed with"

        geometry_correction = True
          .type = bool
          .help = "Divide the image by the polarisation and solid-angle variation"
                  "before averaging, and multiply the model by it, so that the"
                  "profile only needs to describe an azimuthally symmetric background"
      }
    """
        )

    def __init__(self, params, experiments):
        """Initialise the algorithm.

        :param params: The input phil parameters
        :param experiments: The experiment list (one experiment, one image)
        """
        from libtbx.phil import parse

        from dials.algorithms.background.radial import RadialBackgroundCalculator

        if params is None:
            params = self.phil().fetch(parse("")).extract()
        else:
            params = params.integration.background.radial
        if len(experiments) != 1:
            raise RuntimeError("The radial background needs a single experiment")
        experiment = experiments[0]
        if len(experiment.detector) != 1:
            raise RuntimeError(
                "The radial background supports single-panel detectors only"
            )
        profile = self._profile(experiment, params.profile)
        self._calculator = RadialBackgroundCalculator(
            profile, min_pixels=params.min_pixels, local_gradient=params.local_gradient
        )

    @classmethod
    def _profile(cls, experiment, p):
        from dials.algorithms.background.radial import RadialProfile, geometry_correction

        iset = experiment.imageset
        key = (
            tuple(iset.paths()),
            tuple(int(i) for i in iset.indices()),
            p.clip_sigma,
            p.min_annulus_pixels,
            p.smoothing_width,
            p.geometry_correction,
            tuple(experiment.beam.get_s0()),
        )
        cache = cls._profiles
        if key in cache:
            cache.move_to_end(key)
            return cache[key]
        raw = iset.get_raw_data(0)[0].as_numpy_array()
        data = iset.get_corrected_data(0)[0].as_numpy_array()
        trusted = experiment.detector[0].get_trusted_range()
        valid = iset.get_mask(0)[0].as_numpy_array().astype(bool)
        valid &= (raw >= trusted[0]) & (raw <= trusted[1])
        centre = experiment.detector[0].get_beam_centre_px(experiment.beam.get_s0())
        correction = (
            geometry_correction(experiment) if p.geometry_correction else None
        )
        profile = RadialProfile(
            data,
            valid,
            centre,
            clip_sigma=p.clip_sigma,
            min_annulus_pixels=p.min_annulus_pixels,
            smoothing_width=p.smoothing_width,
            correction=correction,
        )
        cache[key] = profile
        while len(cache) > cls._cache_size:
            cache.popitem(last=False)
        return profile

    def compute_background(self, reflections, image_volume=None):
        """Compute the background.

        :param reflections: The list of reflections
        """
        from dials.array_family import flex

        if image_volume is not None:
            raise RuntimeError(
                "The radial background does not support image volumes (it is for "
                "stills, with shoeboxes)"
            )
        shoeboxes = reflections["shoebox"]
        success, mse, dispersion = self._calculator(shoeboxes)
        reflections["background.mse"] = mse
        reflections["background.dispersion"] = dispersion
        reflections["background.mean"] = shoeboxes.mean_background()
        reflections.set_flags(~success, reflections.flags.dont_integrate)
        return success
