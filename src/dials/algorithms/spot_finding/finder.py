"""
Contains implementation interface for finding spots on one or many images
"""

from __future__ import annotations

import logging
import math
import os
import pickle
from collections import defaultdict
from copy import deepcopy

import numpy as np

import libtbx
from dxtbx import flumpy
from dxtbx.format.image import ImageBool
from dxtbx.imageset import ImageSequence, ImageSet
from dxtbx.model import ExperimentList
from dxtbx.model.tof_helpers import wavelength_from_tof

from dials.array_family import flex
from dials.model.data import PixelList, PixelListLabeller
from dials.util import Sorry, log
from dials.util.log import rehandle_cached_records
from dials.util.mp import batch_multi_node_parallel_map
from dials.util.system import CPU_COUNT

logger = logging.getLogger(__name__)


class ExtractPixelsFromImage:
    """
    A class to extract pixels from a single image
    """

    def __init__(
        self,
        imageset,
        threshold_function,
        mask,
        region_of_interest,
        max_strong_pixel_fraction,
        compute_mean_background,
    ):
        """
        Initialise the class

        :param imageset: The imageset to extract from
        :param threshold_function: The function to threshold with
        :param mask: The image mask
        :param region_of_interest: A region of interest to process
        :param max_strong_pixel_fraction: The maximum fraction of pixels allowed
        """
        self.threshold_function = threshold_function
        self.imageset = imageset
        self.mask = mask
        self.region_of_interest = region_of_interest
        self.max_strong_pixel_fraction = max_strong_pixel_fraction
        self.compute_mean_background = compute_mean_background
        if self.mask is not None:
            detector = self.imageset.get_detector()
            assert len(self.mask) == len(detector)

    def _raw_data_gains(self):
        """
        Whether the threshold function can work on the raw image data in place
        of the corrected data, and if so the per-panel gains the corrected data
        would be divided by (None if not; all 1.0 when no gain applies).

        The threshold must accept integer images, and the imageset must apply
        no pedestal and no gain map, only constant per-panel gains (as decided
        in ImageSet::get_corrected_data). With a gain other than 1 the threshold
        is given the gain (see compute_threshold's image_gain): the test is the
        same, but made on the integer counts, so it is exact. On the corrected
        values raw / gain, ties (a pixel equal to its bound, common for integer
        counts with gains like 1.5) were decided by rounding.
        """
        gains = getattr(self, "_raw_gains", False)
        if gains is not False:
            return gains
        gains = None
        if getattr(
            self.threshold_function, "accepts_integer_images", False
        ) and not os.environ.get("EXP48_NO_RAW_SPOTFINDING"):
            try:
                lookup = self.imageset.external_lookup
                no_maps = (
                    lookup.gain.data is None or lookup.gain.data.empty()
                ) and (lookup.pedestal.data is None or lookup.pedestal.data.empty())
                detector = self.imageset.get_detector()
                panel_gains = [p.get_gain() for p in detector]
                use_gain = all(g > 0 for g in panel_gains) and any(
                    abs(g - 1.0) > 1e-7 for g in panel_gains
                )
                use_pedestal = any(abs(p.get_pedestal()) > 1e-7 for p in detector)
                if no_maps and not use_pedestal:
                    if not use_gain:
                        gains = tuple(1.0 for _ in panel_gains)
                    elif getattr(
                        self.threshold_function, "accepts_image_gain", False
                    ):
                        gains = tuple(panel_gains)
            except Exception:
                gains = None
        self._raw_gains = gains
        return gains

    def __call__(self, index):
        """
        Extract strong pixels from an image

        :param index: The index of the image
        """
        # Get the frame number
        if isinstance(self.imageset, ImageSequence):
            frame = self.imageset.get_array_range()[0] + index
        else:
            ind = self.imageset.indices()
            if len(ind) > 1:
                assert all(i1 + 1 == i2 for i1, i2 in zip(ind[0:-1], ind[1:-1]))
            frame = ind[index]

        # Create the list of pixel lists
        pixel_list = []

        # Get the image and mask. exp48: a threshold that accepts integer
        # images gets the raw data when it equals the corrected data (no gain
        # or pedestal), skipping the conversion of every pixel to double.
        raw_gains = self._raw_data_gains()
        if raw_gains is not None:
            image = self.imageset.get_raw_data(index)
        else:
            image = self.imageset.get_corrected_data(index)
        mask = self.imageset.get_mask(index)

        # Set the mask
        if self.mask is not None:
            assert len(self.mask) == len(mask)
            # exp48: get_mask returns new arrays, so clear the pixels this mask
            # excludes in place (their indices are computed once)
            if getattr(self, "_mask_off", None) is None:
                self._mask_off = tuple((~m).as_1d().iselection() for m in self.mask)
            for m1, off in zip(mask, self._mask_off):
                m1.as_1d().set_selected(off, False)

        if logger.isEnabledFor(logging.DEBUG):
            logger.debug(
                f"Number of masked pixels for image {index}: {sum(m.count(False) for m in mask)}",
            )

        # Add the images to the pixel lists
        num_strong = 0
        average_background = 0
        for i_panel, (im, mk) in enumerate(zip(image, mask)):
            # raw counts with a gain: the threshold is given the gain, and the
            # spots get the corrected values, raw / gain as in get_corrected_data
            gain_kwargs = {}
            if raw_gains is not None and raw_gains[i_panel] != 1.0:
                gain_kwargs = {"image_gain": raw_gains[i_panel]}
            if self.imageset.is_marked_for_rejection(index):
                threshold_mask = flex.bool(im.accessor(), False)
            elif self.region_of_interest is not None:
                x0, x1, y0, y1 = self.region_of_interest
                height, width = im.all()
                assert x0 < x1, "x0 < x1"
                assert y0 < y1, "y0 < y1"
                assert x0 >= 0, "x0 >= 0"
                assert y0 >= 0, "y0 >= 0"
                assert x1 <= width, "x1 <= width"
                assert y1 <= height, "y1 <= height"
                im_roi = im[y0:y1, x0:x1]
                mk_roi = mk[y0:y1, x0:x1]
                tm_roi = self.threshold_function.compute_threshold(
                    im_roi,
                    mk_roi,
                    imageset=self.imageset,
                    i_panel=i_panel,
                    region_of_interest=self.region_of_interest,
                    **gain_kwargs,
                )
                threshold_mask = flex.bool(im.accessor(), False)
                threshold_mask[y0:y1, x0:x1] = tm_roi
            else:
                threshold_mask = self.threshold_function.compute_threshold(
                    im, mk, imageset=self.imageset, i_panel=i_panel, **gain_kwargs
                )
            if gain_kwargs:
                im = im.as_double() / gain_kwargs["image_gain"]

            # Add the pixel list
            plist = PixelList(frame, im, threshold_mask)
            pixel_list.append(plist)

            # Get average background
            if self.compute_mean_background:
                background = (
                    im.as_1d().select((mk & ~threshold_mask).as_1d()).as_double()
                )
                average_background += flex.mean(background)

            # Add to the spot count
            num_strong += len(plist)

        # Make average background
        average_background /= len(image)

        # Check total number of strong pixels
        if self.max_strong_pixel_fraction < 1:
            num_image = 0
            for im in image:
                num_image += len(im)
            max_strong = int(math.ceil(self.max_strong_pixel_fraction * num_image))
            if num_strong > max_strong:
                raise RuntimeError(
                    f"""
          The number of strong pixels found ({num_strong}) is greater than the
          maximum allowed ({max_strong}). Try changing spot finding parameters
        """
                )

        # Print some info
        if self.compute_mean_background:
            logger.info(
                f"Found {num_strong} strong pixels on image {frame + 1} with average background {average_background}",
            )
        else:
            logger.info(f"Found {num_strong} strong pixels on image {frame + 1}")

        # Return the result
        return pixel_list


class ExtractPixelsFromImage2DNoShoeboxes(ExtractPixelsFromImage):
    """
    A class to extract pixels from a single image
    """

    def __init__(
        self,
        imageset,
        threshold_function,
        mask,
        region_of_interest,
        max_strong_pixel_fraction,
        compute_mean_background,
        min_spot_size,
        max_spot_size,
        filter_spots,
    ):
        """
        Initialise the class

        :param imageset: The imageset to extract from
        :param threshold_function: The function to threshold with
        :param mask: The image mask
        :param region_of_interest: A region of interest to process
        :param max_strong_pixel_fraction: The maximum fraction of pixels allowed
        """
        super().__init__(
            imageset,
            threshold_function,
            mask,
            region_of_interest,
            max_strong_pixel_fraction,
            compute_mean_background,
        )

        # Save some stuff
        self.min_spot_size = min_spot_size
        self.max_spot_size = max_spot_size
        self.filter_spots = filter_spots

    def __call__(self, index):
        """
        Extract strong pixels from an image

        :param index: The index of the image
        """
        # Initialise the pixel labeller
        num_panels = len(self.imageset.get_detector())
        pixel_labeller = [PixelListLabeller() for p in range(num_panels)]

        # Call the super function
        result = super().__call__(index)

        # Add pixel lists to the labeller
        assert len(pixel_labeller) == len(result), "Inconsistent size"
        for plabeller, plist in zip(pixel_labeller, result):
            plabeller.add(plist)

        # Create shoeboxes from pixel list
        reflections, _ = pixel_list_to_reflection_table(
            self.imageset,
            pixel_labeller,
            filter_spots=self.filter_spots,
            min_spot_size=self.min_spot_size,
            max_spot_size=self.max_spot_size,
            write_hot_pixel_mask=False,
        )

        # Delete the shoeboxes
        del reflections["shoeboxes"]

        # Return the reflections
        return [reflections]


class ExtractSpotsParallelTask:
    """
    Execute the spot finder task in parallel

    We need this external class so that we can pickle it for cluster jobs
    """

    def __init__(self, function):
        """
        Initialise with the function to call
        """
        self.function = function

    def __call__(self, task):
        """
        Call the function with th task and save the IO
        """
        log.config_simple_cached()
        result = self.function(task)
        handlers = logging.getLogger("dials").handlers
        assert len(handlers) == 1, "Invalid number of logging handlers"
        return result, handlers[0].records


def pixel_list_to_shoeboxes(
    imageset: ImageSet,
    pixel_labeller: list[PixelListLabeller],
    min_spot_size: int,
    max_spot_size: int,
    write_hot_pixel_mask: bool,
) -> tuple[flex.shoebox, tuple[flex.size_t, ...]]:
    """Convert a pixel list to shoeboxes

    To save memory, each labeller is removed from the pixel_labeller list as
    soon as its shoeboxes have been made. The list is left holding None.
    """
    # Extract the pixel lists into a list of reflections
    shoeboxes = None
    spotsizes = flex.size_t()
    hotpixels = tuple(flex.size_t() for i in range(len(imageset.get_detector())))
    if isinstance(imageset, ImageSequence):
        twod = imageset.get_scan().is_still()
    else:
        twod = True
    for i, hp in enumerate(hotpixels):
        p = pixel_labeller[i]
        pixel_labeller[i] = None
        if p.num_pixels() > 0:
            creator = flex.PixelListShoeboxCreator(
                p,
                i,  # panel
                0,  # zrange
                twod,  # twod
                min_spot_size,  # min_pixels
                max_spot_size,  # max_pixels
                write_hot_pixel_mask,
            )
            # Avoid a copy of every shoebox in the common case of one panel
            if shoeboxes is None:
                shoeboxes = creator.result()
            else:
                shoeboxes.extend(creator.result())
            spotsizes.extend(creator.spot_size())
            hp.extend(creator.hot_pixels())
            del creator
        del p
    if shoeboxes is None:
        shoeboxes = flex.shoebox()
    logger.info(f"\nExtracted {len(shoeboxes)} spots")

    # Get the unallocated spots and print some info
    selection = shoeboxes.is_data_allocated() & shoeboxes.is_background_allocated()
    shoeboxes = shoeboxes.select(selection)
    ntoosmall = (spotsizes < min_spot_size).count(True)
    ntoolarge = (spotsizes > max_spot_size).count(True)
    assert ntoosmall + ntoolarge == selection.count(False)
    logger.info(f"Removed {ntoosmall} spots with size < {min_spot_size} pixels")
    logger.info(f"Removed {ntoolarge} spots with size > {max_spot_size} pixels")

    # Return the shoeboxes
    return shoeboxes, hotpixels


def shoeboxes_to_reflection_table(
    imageset: ImageSet, shoeboxes: flex.shoebox, filter_spots
) -> flex.reflection_table:
    """Filter shoeboxes and create reflection table"""
    # Calculate the spot centroids
    centroid = shoeboxes.centroid_valid()
    logger.info(f"Calculated {len(shoeboxes)} spot centroids")

    # Calculate the spot intensities
    intensity = shoeboxes.summed_intensity()
    logger.info(f"Calculated {len(shoeboxes)} spot intensities")

    # Create the observations
    observed = flex.observation(shoeboxes.panels(), centroid, intensity)

    # Filter the reflections and select only the desired spots
    flags = filter_spots(
        None, sweep=imageset, observations=observed, shoeboxes=shoeboxes
    )
    observed = observed.select(flags)
    shoeboxes = shoeboxes.select(flags)

    # Return as a reflection list
    return flex.reflection_table(observed, shoeboxes)


def pixel_list_to_reflection_table(
    imageset: ImageSet,
    pixel_labeller: list[PixelListLabeller],
    filter_spots,
    min_spot_size: int,
    max_spot_size: int,
    write_hot_pixel_mask: bool,
) -> tuple[flex.shoebox, tuple[flex.size_t, ...]]:
    """Convert pixel list to reflection table"""
    shoeboxes, hot_pixels = pixel_list_to_shoeboxes(
        imageset,
        pixel_labeller,
        min_spot_size=min_spot_size,
        max_spot_size=max_spot_size,
        write_hot_pixel_mask=write_hot_pixel_mask,
    )
    # Setup the reflection table converter
    return (
        shoeboxes_to_reflection_table(imageset, shoeboxes, filter_spots=filter_spots),
        hot_pixels,
    )


class ExtractSpots:
    """
    Class to find spots in an image and extract them into shoeboxes.
    """

    def __init__(
        self,
        threshold_function=None,
        mask=None,
        region_of_interest=None,
        max_strong_pixel_fraction=0.1,
        compute_mean_background=False,
        mp_method=None,
        mp_nproc=1,
        mp_njobs=1,
        mp_chunksize=1,
        mp_persistent_workers=False,
        min_spot_size=1,
        max_spot_size=20,
        filter_spots=None,
        no_shoeboxes_2d=False,
        min_chunksize=50,
        write_hot_pixel_mask=False,
    ):
        """
        Initialise the class with the strategy

        :param threshold_function: The image thresholding strategy
        :param mask: The mask to use
        :param mp_method: The multi processing method
        :param nproc: The number of processors
        :param max_strong_pixel_fraction: The maximum number of strong pixels
        """
        # Set the required strategies
        self.threshold_function = threshold_function
        self.mask = mask
        self.mp_method = mp_method
        self.mp_chunksize = mp_chunksize
        self.mp_persistent_workers = mp_persistent_workers
        self.mp_nproc = mp_nproc
        self.mp_njobs = mp_njobs
        self.max_strong_pixel_fraction = max_strong_pixel_fraction
        self.compute_mean_background = compute_mean_background
        self.region_of_interest = region_of_interest
        self.min_spot_size = min_spot_size
        self.max_spot_size = max_spot_size
        self.filter_spots = filter_spots
        self.no_shoeboxes_2d = no_shoeboxes_2d
        self.min_chunksize = min_chunksize
        self.write_hot_pixel_mask = write_hot_pixel_mask

    def __call__(self, imageset):
        """
        Find the spots in the imageset

        :param imageset: The imageset to process
        :return: The list of spot shoeboxes
        """
        if not self.no_shoeboxes_2d:
            return self._find_spots(imageset)
        else:
            return self._find_spots_2d_no_shoeboxes(imageset)

    def _compute_chunksize(self, nimg, nproc, min_chunksize):
        """
        Compute the chunk size for a given number of images and processes
        """
        if nproc * min_chunksize >= nimg:
            return min_chunksize
        chunksize = int(math.ceil(nimg / nproc))
        remainder = nimg % (chunksize * nproc)
        test_chunksize = chunksize - 1
        while test_chunksize >= min_chunksize:
            test_remainder = nimg % (test_chunksize * nproc)
            if test_remainder <= remainder:
                chunksize = test_chunksize
                remainder = test_remainder
            test_chunksize -= 1
        remainder = nimg % (chunksize * nproc)
        if remainder == 0:
            return chunksize
        else:
            # work out the remainder at the chunksize to avoid a small amount leftover
            # how many full batches we will have after correction
            n_batches = nimg // (chunksize * nproc)
            extra = int(math.ceil(remainder / (chunksize * n_batches)))
            return chunksize + extra

    def _find_spots(self, imageset):
        """
        Find the spots in the imageset

        :param imageset: The imageset to process
        :return: The list of spot shoeboxes
        """
        # Change the number of processors if necessary
        mp_nproc = self.mp_nproc
        mp_njobs = self.mp_njobs
        if mp_nproc is libtbx.Auto:
            mp_nproc = CPU_COUNT
            logger.info(f"Setting nproc={mp_nproc}")
        if mp_nproc * mp_njobs > len(imageset):
            mp_nproc = min(mp_nproc, len(imageset))
            mp_njobs = int(math.ceil(len(imageset) / mp_nproc))

        mp_method = self.mp_method
        mp_chunksize = self.mp_chunksize

        if mp_chunksize is libtbx.Auto:
            mp_chunksize = self._compute_chunksize(
                len(imageset), mp_njobs * mp_nproc, self.min_chunksize
            )
            logger.info(f"Setting chunksize={mp_chunksize}")

        len_by_nproc = int(math.floor(len(imageset) / (mp_njobs * mp_nproc)))
        if mp_chunksize > len_by_nproc:
            mp_chunksize = len_by_nproc
        if mp_chunksize == 0:
            mp_chunksize = 1
        assert mp_nproc > 0, "Invalid number of processors"
        assert mp_njobs > 0, "Invalid number of jobs"
        assert mp_njobs == 1 or mp_method is not None, "Invalid cluster method"
        assert mp_chunksize > 0, "Invalid chunk size"

        # The extract pixels function
        function = ExtractPixelsFromImage(
            imageset=imageset,
            threshold_function=self.threshold_function,
            mask=self.mask,
            max_strong_pixel_fraction=self.max_strong_pixel_fraction,
            compute_mean_background=self.compute_mean_background,
            region_of_interest=self.region_of_interest,
        )

        # The indices to iterate over
        indices = list(range(len(imageset)))

        # Initialise the pixel labeller
        num_panels = len(imageset.get_detector())
        pixel_labeller = [PixelListLabeller() for p in range(num_panels)]

        # Do the processing
        logger.info("Extracting strong pixels from images")
        if mp_njobs > 1:
            logger.info(
                f" Using {mp_method} with {mp_njobs} parallel job(s) and {mp_nproc} processes per node\n"
            )
        else:
            logger.info(f" Using multiprocessing with {mp_nproc} parallel job(s)\n")
        if mp_nproc > 1 or mp_njobs > 1:

            def process_output(result):
                rehandle_cached_records(result[1])
                assert len(pixel_labeller) == len(result[0]), "Inconsistent size"
                for plabeller, plist in zip(pixel_labeller, result[0]):
                    plabeller.add(plist)

            batch_multi_node_parallel_map(
                func=ExtractSpotsParallelTask(function),
                iterable=indices,
                nproc=mp_nproc,
                njobs=mp_njobs,
                cluster_method=mp_method,
                chunksize=mp_chunksize,
                callback=process_output,
                persistent_workers=self.mp_persistent_workers,
            )
        else:
            for task in indices:
                result = function(task)
                assert len(pixel_labeller) == len(result), "Inconsistent size"
                for plabeller, plist in zip(pixel_labeller, result):
                    plabeller.add(plist)
                result.clear()

        # Create shoeboxes from pixel list
        return pixel_list_to_reflection_table(
            imageset,
            pixel_labeller,
            filter_spots=self.filter_spots,
            min_spot_size=self.min_spot_size,
            max_spot_size=self.max_spot_size,
            write_hot_pixel_mask=self.write_hot_pixel_mask,
        )

    def _find_spots_2d_no_shoeboxes(self, imageset):
        """
        Find the spots in the imageset

        :param imageset: The imageset to process
        :return: The list of spot shoeboxes
        """
        # Change the number of processors if necessary
        mp_nproc = self.mp_nproc
        mp_njobs = self.mp_njobs
        if mp_nproc * mp_njobs > len(imageset):
            mp_nproc = min(mp_nproc, len(imageset))
            mp_njobs = int(math.ceil(len(imageset) / mp_nproc))

        mp_method = self.mp_method
        mp_chunksize = self.mp_chunksize

        if mp_chunksize == libtbx.Auto:
            mp_chunksize = self._compute_chunksize(
                len(imageset), mp_njobs * mp_nproc, self.min_chunksize
            )
            logger.info(f"Setting chunksize={mp_chunksize}")

        len_by_nproc = int(math.floor(len(imageset) / (mp_njobs * mp_nproc)))
        if mp_chunksize > len_by_nproc:
            mp_chunksize = len_by_nproc
        assert mp_nproc > 0, "Invalid number of processors"
        assert mp_njobs > 0, "Invalid number of jobs"
        assert mp_njobs == 1 or mp_method is not None, "Invalid cluster method"
        assert mp_chunksize > 0, "Invalid chunk size"

        # The extract pixels function
        function = ExtractPixelsFromImage2DNoShoeboxes(
            imageset=imageset,
            threshold_function=self.threshold_function,
            mask=self.mask,
            max_strong_pixel_fraction=self.max_strong_pixel_fraction,
            compute_mean_background=self.compute_mean_background,
            region_of_interest=self.region_of_interest,
            min_spot_size=self.min_spot_size,
            max_spot_size=self.max_spot_size,
            filter_spots=self.filter_spots,
        )

        # The indices to iterate over
        indices = list(range(len(imageset)))

        # The resulting reflections
        reflections = flex.reflection_table()

        # Do the processing
        logger.info("Extracting strong spots from images")
        if mp_njobs > 1:
            logger.info(
                f" Using {mp_method} with {mp_njobs} parallel job(s) and {mp_nproc} processes per node\n"
            )
        else:
            logger.info(f" Using multiprocessing with {mp_nproc} parallel job(s)\n")
        if mp_nproc > 1 or mp_njobs > 1:

            def process_output(result):
                for message in result[1]:
                    logger.log(message.levelno, message.msg)
                reflections.extend(result[0][0])
                result[0][0] = None

            batch_multi_node_parallel_map(
                func=ExtractSpotsParallelTask(function),
                iterable=indices,
                nproc=mp_nproc,
                njobs=mp_njobs,
                cluster_method=mp_method,
                chunksize=mp_chunksize,
                callback=process_output,
                persistent_workers=self.mp_persistent_workers,
            )
        else:
            for task in indices:
                reflections.extend(function(task)[0])

        # Return the reflections
        return reflections, None


class SpotFinder:
    """
    A class to do spot finding and filtering.
    """

    def __init__(
        self,
        threshold_function=None,
        mask=None,
        region_of_interest=None,
        max_strong_pixel_fraction=0.1,
        compute_mean_background=False,
        mp_method=None,
        mp_nproc=1,
        mp_njobs=1,
        mp_chunksize=1,
        mp_persistent_workers=False,
        mask_generator=None,
        filter_spots=None,
        scan_range=None,
        write_hot_mask=True,
        hot_mask_prefix="hot_mask",
        min_spot_size=1,
        max_spot_size=20,
        no_shoeboxes_2d=False,
        min_chunksize=50,
        is_stills=False,
    ):
        """
        Initialise the class.

        :param find_spots: The spot finding algorithm
        :param filter_spots: The spot filtering algorithm
        :param scan_range: The scan range to find spots over
        :param is_stills:   [ADVANCED] Force still-handling of experiment
                            ID remapping for dials.stills_process.
        """

        # Set the filter and some other stuff
        self.threshold_function = threshold_function
        self.mask = mask
        self.region_of_interest = region_of_interest
        self.max_strong_pixel_fraction = max_strong_pixel_fraction
        self.compute_mean_background = compute_mean_background
        self.mask_generator = mask_generator
        self.filter_spots = filter_spots
        self.scan_range = scan_range
        self.write_hot_mask = write_hot_mask
        self.hot_mask_prefix = hot_mask_prefix
        self.min_spot_size = min_spot_size
        self.max_spot_size = max_spot_size
        self.mp_method = mp_method
        self.mp_chunksize = mp_chunksize
        self.mp_persistent_workers = mp_persistent_workers
        self.mp_nproc = mp_nproc
        self.mp_njobs = mp_njobs
        self.no_shoeboxes_2d = no_shoeboxes_2d
        self.min_chunksize = min_chunksize
        self.is_stills = is_stills

    def find_spots(self, experiments: ExperimentList) -> flex.reflection_table:
        """
        Do spotfinding for a set of experiments.

        Args:
            experiments: The experiment list to process

        Returns:
            A new reflection table of found reflections
        """
        # Loop through all the experiments and get the unique imagesets
        imagesets = []
        for experiment in experiments:
            if experiment.imageset not in imagesets:
                imagesets.append(experiment.imageset)

        # Loop through all the imagesets and find the strong spots
        reflections = flex.reflection_table()

        # exp48: several imagesets are processed at once in forked children
        # that share the processes, instead of one after another (each one
        # ends with a tail of idle workers and serial labelling)
        forked = self._find_spots_in_imagesets_forked(imagesets)

        for j, imageset in enumerate(imagesets):
            # Find the strong spots in the sequence
            if forked is not None:
                table, hot_mask, records = forked[j]
                rehandle_cached_records(records)
            else:
                logger.info(
                    "-" * 80 + f"\nFinding strong spots in imageset {j}\n" + "-" * 80
                )
                table, hot_mask = self._find_spots_in_imageset(imageset)

            # Fix up the experiment ID's now
            table["id"] = flex.int(table.nrows(), -1)
            for i, experiment in enumerate(experiments):
                if experiment.imageset is not imageset:
                    continue
                if not self.is_stills and experiment.scan:
                    z0, z1 = experiment.scan.get_array_range()
                    z = table["xyzobs.px.value"].parts()[2]
                    table["id"].set_selected((z > z0) & (z < z1), i)
                    if experiment.identifier:
                        table.experiment_identifiers()[i] = experiment.identifier
                else:
                    table["id"] = flex.int(table.nrows(), j)
                    if experiment.identifier:
                        table.experiment_identifiers()[j] = experiment.identifier
            missed = table["id"] == -1
            assert missed.count(True) == 0, (
                f"Failed to remap {missed.count(True)} experiment IDs"
            )

            reflections.extend(table)
            # Write a hot pixel mask
            if self.write_hot_mask:
                if not imageset.external_lookup.mask.data.empty():
                    for m1, m2 in zip(hot_mask, imageset.external_lookup.mask.data):
                        m1 &= m2.data()
                    imageset.external_lookup.mask.data = ImageBool(hot_mask)
                else:
                    imageset.external_lookup.mask.data = ImageBool(hot_mask)
                imageset.external_lookup.mask.filename = "%s_%d.pickle" % (
                    self.hot_mask_prefix,
                    i,
                )

                # Write the hot mask
                with open(imageset.external_lookup.mask.filename, "wb") as outfile:
                    pickle.dump(hot_mask, outfile, protocol=pickle.HIGHEST_PROTOCOL)

        # Set the strong spot flag
        reflections.set_flags(
            flex.size_t_range(len(reflections)), reflections.flags.strong
        )

        reflections.is_overloaded(experiments)

        reflections = self._post_process(reflections)

        return reflections

    def _find_spots_in_imagesets_forked(self, imagesets):
        """exp48: find the spots in each imageset in a forked child, all at
        once, with the processes divided between them. Returns a list of
        (table, hot_mask, log records) in imageset order, or None to process
        the imagesets in turn (one imageset, one process, a method other than
        multiprocessing, no fork, or EXP48_SERIAL_IMAGESETS set)."""
        import os

        from dials.util.mp import fork_map_capturing_logs

        nproc = self.mp_nproc
        if nproc is libtbx.Auto:
            nproc = CPU_COUNT
        if (
            len(imagesets) < 2
            or nproc < 2
            or self.mp_njobs != 1
            or self.mp_method not in (None, "multiprocessing")
            or not hasattr(os, "fork")
            or os.environ.get("EXP48_SERIAL_IMAGESETS")
        ):
            return None
        n = min(len(imagesets), nproc)
        # Processes per imageset in proportion to its number of images,
        # largest remainders first, at least one each
        sizes = [len(imageset) for imageset in imagesets]
        quotas = [nproc * size / sum(sizes) for size in sizes]
        shares = [max(1, int(q)) for q in quotas]
        by_remainder = sorted(
            range(len(sizes)), key=lambda j: quotas[j] - int(quotas[j]), reverse=True
        )
        for j in by_remainder[: max(0, nproc - sum(shares))]:
            shares[j] += 1

        def share(j):
            return shares[j]

        def run(j):
            self.mp_nproc = share(j)
            logger.info(
                "-" * 80 + f"\nFinding strong spots in imageset {j}\n" + "-" * 80
            )
            return self._find_spots_in_imageset(imagesets[j])

        return [
            (table, hot_mask, records)
            for (table, hot_mask), records in fork_map_capturing_logs(
                run, range(len(imagesets)), n
            )
        ]

    def _find_spots_in_imageset(self, imageset):
        """
        Do the spot finding.

        :param imageset: The imageset to process
        :return: The observed spots
        """
        # The input mask
        mask = self.mask_generator(imageset)
        if self.mask is not None:
            mask = tuple(m1 & m2 for m1, m2 in zip(mask, self.mask))

        # Set the spot finding algorithm
        extract_spots = ExtractSpots(
            threshold_function=self.threshold_function,
            mask=mask,
            region_of_interest=self.region_of_interest,
            max_strong_pixel_fraction=self.max_strong_pixel_fraction,
            compute_mean_background=self.compute_mean_background,
            mp_method=self.mp_method,
            mp_nproc=self.mp_nproc,
            mp_njobs=self.mp_njobs,
            mp_chunksize=self.mp_chunksize,
            mp_persistent_workers=self.mp_persistent_workers,
            min_spot_size=self.min_spot_size,
            max_spot_size=self.max_spot_size,
            filter_spots=self.filter_spots,
            no_shoeboxes_2d=self.no_shoeboxes_2d,
            min_chunksize=self.min_chunksize,
            write_hot_pixel_mask=self.write_hot_mask,
        )

        # Get the max scan range
        if isinstance(imageset, ImageSequence):
            max_scan_range = imageset.get_array_range()
        else:
            max_scan_range = (0, len(imageset))

        # Get list of scan ranges
        if not self.scan_range or self.scan_range[0] is None:
            scan_range = [(max_scan_range[0] + 1, max_scan_range[1])]
        else:
            scan_range = self.scan_range

        # Get spots from bits of scan
        hot_pixels = tuple(flex.size_t() for i in range(len(imageset.get_detector())))
        reflections = flex.reflection_table()
        for j0, j1 in scan_range:
            # Make sure we were asked to do something sensible
            if j1 < j0:
                raise Sorry("Scan range must be in ascending order")
            elif j0 < max_scan_range[0] or j1 > max_scan_range[1]:
                raise Sorry(
                    f"Scan range must be within image range {max_scan_range[0] + 1}..{max_scan_range[1]}"
                )

            logger.info(f"\nFinding spots in image {j0} to {j1}...")
            j0 -= 1
            if isinstance(imageset, ImageSequence):
                j0 -= imageset.get_array_range()[0]
                j1 -= imageset.get_array_range()[0]
            if len(imageset) == 1:
                r, h = extract_spots(imageset)
            else:
                r, h = extract_spots(imageset[j0:j1])
            reflections.extend(r)
            if h is not None:
                for h1, h2 in zip(hot_pixels, h):
                    h1.extend(h2)

        # Find hot pixels
        hot_mask = self._create_hot_mask(imageset, hot_pixels)

        # Return as a reflection list
        return reflections, hot_mask

    def _create_hot_mask(self, imageset, hot_pixels):
        """
        Find hot pixels in images
        """
        # Write the hot mask
        if self.write_hot_mask:
            # Create the hot pixel mask
            hot_mask = tuple(
                flex.bool(flex.grid(p.get_image_size()[::-1]), True)
                for p in imageset.get_detector()
            )
            num_hot = 0
            if hot_pixels:
                for hp, hm in zip(hot_pixels, hot_mask):
                    for i in range(len(hp)):
                        hm[hp[i]] = False
                    num_hot += len(hp)
            logger.info(f"Found {num_hot} possible hot pixel(s)")

        else:
            hot_mask = None

        # Return the hot mask
        return hot_mask

    def _post_process(self, reflections):
        return reflections


class TOFSpotFinder(SpotFinder):
    """
    Class to do spot finding tailored to time of flight experiments
    """

    def __init__(
        self,
        experiments,
        threshold_function=None,
        mask=None,
        region_of_interest=None,
        max_strong_pixel_fraction=0.1,
        compute_mean_background=False,
        mp_method=None,
        mp_nproc=1,
        mp_njobs=1,
        mp_chunksize=1,
        mp_persistent_workers=False,
        mask_generator=None,
        filter_spots=None,
        scan_range=None,
        write_hot_mask=True,
        hot_mask_prefix="hot_mask",
        min_spot_size=1,
        max_spot_size=20,
        min_chunksize=50,
        rs_proximity_threshold_multiplier=None,
    ):
        super().__init__(
            threshold_function=threshold_function,
            mask=mask,
            region_of_interest=region_of_interest,
            max_strong_pixel_fraction=max_strong_pixel_fraction,
            compute_mean_background=compute_mean_background,
            mp_method=mp_method,
            mp_nproc=mp_nproc,
            mp_njobs=mp_njobs,
            mp_chunksize=mp_chunksize,
            mp_persistent_workers=mp_persistent_workers,
            mask_generator=mask_generator,
            filter_spots=filter_spots,
            scan_range=scan_range,
            write_hot_mask=write_hot_mask,
            hot_mask_prefix=hot_mask_prefix,
            min_spot_size=min_spot_size,
            max_spot_size=max_spot_size,
            no_shoeboxes_2d=False,
            min_chunksize=min_chunksize,
            is_stills=False,
        )

        self.experiments = experiments
        self.rs_proximity_threshold_multiplier = rs_proximity_threshold_multiplier

    def _correct_centroid_tof(self, reflections):
        """
        Sets the centroid of the spot to the peak position along the
        time of flight, as this tends to more accurately represent the true
        centroid for spallation sources.
        """

        x, y, _ = reflections["xyzobs.px.value"].parts()
        _, _, peak_tof = reflections["shoebox"].peak_coordinates().parts()
        reflections["xyzobs.px.value"] = flex.vec3_double(x, y, peak_tof)

        return reflections

    def _filter_reflections_by_rs_proximity(
        self, reflections, threshold_multiplier=0.5
    ):
        """
        Calculates distances between reflections in reciprocal space.
        A histogram of these distances is used to estimate erroneous reflections.
        For reflections in closer proximity than the distance to
        the first peak * threshold_multiplier, only the reflection with the
        largest bounding box is retained.
        """

        from scipy.spatial import cKDTree

        def find(parent, i):
            if parent[i] != i:
                parent[i] = find(parent, parent[i])
            return parent[i]

        def union(parent, i, j):
            pi, pj = find(parent, i), find(parent, j)
            if pi != pj:
                parent[pi] = pj

        def calculate_threshold(points, threshold_multiplier):
            """
            Threshold is based on a histogram of distances in reciprocal space
            and taking the distance to the first peak * threshold_multiplier
            """

            from scipy.signal import find_peaks

            # Sample points for efficiency
            sample_size = min(1000, len(points))
            sample_indices = np.random.choice(
                len(points), size=sample_size, replace=False
            )
            sample_points = points[sample_indices]
            sample_tree = cKDTree(sample_points)
            sample_pairs = sample_tree.query_pairs(r=5)
            pair_dists = np.array(
                [
                    np.linalg.norm(sample_points[i] - sample_points[j])
                    for i, j in sample_pairs
                ]
            )

            hist, bin_edges = np.histogram(pair_dists, bins=1000)
            bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2

            peaks, _ = find_peaks(hist, prominence=0.05 * np.max(hist))

            threshold = bin_centers[peaks[0]] * threshold_multiplier
            return threshold

        filtered_reflections = deepcopy(reflections)
        filtered_reflections.map_centroids_to_reciprocal_space(self.experiments)
        filter_mask = flex.bool(len(filtered_reflections))

        for i, _ in enumerate(self.experiments):
            if "imageset_id" in filtered_reflections:
                sel_expt = filtered_reflections["imageset_id"] == i
            else:
                sel_expt = filtered_reflections["id"] == i

            expt_reflections = filtered_reflections.select(sel_expt)
            expt_filter_mask = filter_mask.select(sel_expt)

            ## Extract required data
            points = flumpy.to_numpy(expt_reflections["rlp"])
            x0, x1, y0, y1, z0, z1 = expt_reflections["bbox"].parts()
            bbox_volumes = flumpy.to_numpy((x1 - x0) * (y1 - y0) * (z1 - z0))

            distance_threshold = calculate_threshold(points, threshold_multiplier)

            ## Cluster points
            tree = cKDTree(points)
            pairs = tree.query_pairs(r=distance_threshold)

            N = len(points)
            parent = list(range(N))
            for i, j in pairs:
                union(parent, i, j)

            # Build clusters
            clusters = defaultdict(list)
            for i in range(N):
                root = find(parent, i)
                clusters[root].append(i)

            for group_indices in clusters.values():
                if len(group_indices) == 1:
                    # Unique point
                    expt_filter_mask[group_indices[0]] = True
                else:
                    # Select largest reflection
                    group_bbox_volumes = bbox_volumes[group_indices]
                    best_idx = group_indices[np.argmax(group_bbox_volumes)]
                    expt_filter_mask[best_idx] = True

            filter_mask.set_selected(sel_expt, expt_filter_mask)

        filtered_reflections = reflections.select(filter_mask)
        logger.info(
            f"Filtered {len(filtered_reflections)} of {len(reflections)} by reciprocal space proximity"
        )
        return filtered_reflections

    def _post_process(self, reflections):
        reflections = self._correct_centroid_tof(reflections)

        # Filter any reflections outside of the tof range
        for i, expt in enumerate(self.experiments):
            _, _, frame = reflections["xyzobs.px.value"].parts()
            tof_frame_range = (0, len(expt.scan.get_property("time_of_flight")) - 1)
            if "imageset_id" in reflections:
                sel_expt = reflections["imageset_id"] == i
            else:
                sel_expt = reflections["id"] == i

            sel = sel_expt & (
                (frame > tof_frame_range[1]) | (frame < tof_frame_range[0])
            )
            reflections = reflections.select(~sel)

        n_rows = reflections.nrows()
        panel_numbers = flex.size_t(reflections["panel"])
        reflections["L1"] = flex.double(n_rows)
        reflections["wavelength"] = flex.double(n_rows)
        reflections["s0"] = flex.vec3_double(n_rows)
        reflections.centroid_px_to_mm(self.experiments)

        for i, expt in enumerate(self.experiments):
            if "imageset_id" in reflections:
                sel_expt = reflections["imageset_id"] == i
            else:
                sel_expt = reflections["id"] == i

            L0 = expt.beam.get_sample_to_source_distance() * 10**-3  # (m)
            unit_s0 = expt.beam.get_unit_s0()

            for i_panel in range(len(expt.detector)):
                sel = sel_expt & (panel_numbers == i_panel)
                x, y, tof = reflections["xyzobs.mm.value"].select(sel).parts()
                px, py, frame = reflections["xyzobs.px.value"].select(sel).parts()
                s1 = expt.detector[i_panel].get_lab_coord(flex.vec2_double(x, y))
                L1 = s1.norms()
                wavelengths = wavelength_from_tof(L0 + L1 * 10**-3, tof * 10**-6)
                s0s = flex.vec3_double(
                    unit_s0[0] / wavelengths,
                    unit_s0[1] / wavelengths,
                    unit_s0[2] / wavelengths,
                )

                reflections["wavelength"].set_selected(sel, wavelengths)
                reflections["s0"].set_selected(sel, s0s)
                reflections["L1"].set_selected(sel, L1)

        if self.rs_proximity_threshold_multiplier is not None:
            reflections = self._filter_reflections_by_rs_proximity(
                reflections=reflections,
                threshold_multiplier=self.rs_proximity_threshold_multiplier,
            )

        return reflections


class LaueSpotFinder(SpotFinder):
    """
    Class to do spot finding tailored to Laue experiments
    """

    def __init__(
        self,
        experiments,
        threshold_function=None,
        mask=None,
        region_of_interest=None,
        max_strong_pixel_fraction=0.1,
        compute_mean_background=False,
        mp_method=None,
        mp_nproc=1,
        mp_njobs=1,
        mp_chunksize=1,
        mp_persistent_workers=False,
        mask_generator=None,
        filter_spots=None,
        scan_range=None,
        write_hot_mask=True,
        hot_mask_prefix="hot_mask",
        min_spot_size=1,
        max_spot_size=20,
        min_chunksize=50,
        initial_wavelength=None,
    ):
        super().__init__(
            threshold_function=threshold_function,
            mask=mask,
            region_of_interest=region_of_interest,
            max_strong_pixel_fraction=max_strong_pixel_fraction,
            compute_mean_background=compute_mean_background,
            mp_method=mp_method,
            mp_nproc=mp_nproc,
            mp_njobs=mp_njobs,
            mp_chunksize=mp_chunksize,
            mp_persistent_workers=mp_persistent_workers,
            mask_generator=mask_generator,
            filter_spots=filter_spots,
            scan_range=scan_range,
            write_hot_mask=write_hot_mask,
            hot_mask_prefix=hot_mask_prefix,
            min_spot_size=min_spot_size,
            max_spot_size=max_spot_size,
            no_shoeboxes_2d=False,
            min_chunksize=min_chunksize,
            is_stills=False,
        )

        self.experiments = experiments
        self.initial_wavelength = initial_wavelength

    def _post_process(self, reflections):
        n_rows = len(reflections)
        if self.initial_wavelength is not None:
            initial_wavelength = self.initial_wavelength
        else:
            wavelength_range = self.experiments[0].beam.get_wavelength_range()
            initial_wavelength = (wavelength_range[0] + wavelength_range[1]) / 2
        assert initial_wavelength > 0.0
        reflections["wavelength"] = flex.double(n_rows, initial_wavelength)
        unit_s0 = self.experiments[0].beam.get_unit_s0()
        s0 = (
            unit_s0[0] / initial_wavelength,
            unit_s0[1] / initial_wavelength,
            unit_s0[2] / initial_wavelength,
        )
        reflections["s0"] = flex.vec3_double(n_rows, s0)
        return reflections
