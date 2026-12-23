from __future__ import annotations

import logging
from math import floor, sqrt

import numpy as np

from cctbx import crystal, miller
from dxtbx import flumpy

from dials.array_family import flex

logger = logging.getLogger("dials.command_line.compute_delta_cchalf")


class ResolutionBinner:
    """
    A class to bin the data by resolution
    """

    def __init__(self, unit_cell, dmin, dmax, nbins, output=True):
        """
        Initialise the binner

        :param unit_cell: A unit cell object
        :param dmin: The maximum resolution
        :param dmax: The minimum resolution
        :param nbins: The number of bins
        """
        if output:
            logger.info("Resolution bins")
        assert dmin < dmax
        dmin_inv_sq = 1.0 / dmin**2
        dmax_inv_sq = 1.0 / dmax**2
        self._unit_cell = unit_cell
        self._nbins = nbins
        self._xmin = dmax_inv_sq
        self._xmax = dmin_inv_sq
        assert self._xmin < self._xmax
        self._bin_range = self._xmax - self._xmin
        self._bin_size = self._bin_range / self._nbins
        self._bins = []
        for i in range(self._nbins):
            b0, b1 = (
                self._xmin + i * self._bin_size,
                self._xmin + (i + 1) * self._bin_size,
            )
            if output:
                logger.info("%d: %.3f, %.3f", i, sqrt(1 / b0), sqrt(1 / b1))
            self._bins.append((b0, b1))

    def nbins(self):
        """
        :returns: The number of bins
        """
        return self._nbins

    def index(self, h):
        """
        Get the bin index from the miller index

        :param h: The miller index
        :returns: The bin index
        """
        d = self._unit_cell.d(h)
        d2 = 1 / d**2
        bin_index = int(floor((d2 - self._xmin) / self._bin_size))
        if bin_index >= self._nbins:
            bin_index = self._nbins - 1
        if bin_index < 0:
            bin_index = 0
        return bin_index


def compute_cchalf(mean, var):
    """
    Compute the CC 1/2 using the formular from Assmann, Brehm and Diederichs 2016

    :param mean: The array of mean intensities
    :param var: The array of variances on the half set of mean intensities
    :returns: The CC 1/2
    """
    assert len(mean) == len(var)
    n = len(mean)
    sigma_e = float(var.sum()) / n
    sigma_y = float(((mean - mean.sum() / n) ** 2).sum()) / (n - 1)
    return (sigma_y - sigma_e) / (sigma_y + sigma_e)


def compute_cchalf_from_reflection_sums(sum_x, sum_x2, n, bin_index, nbins):
    """
    Compute the CC 1/2 by computing the CC 1/2 in resolution bins and then
    computing the weighted mean of the binned CC 1/2 values

    :param sum_x: The sum of intensities for each unique reflection
    :param sum_x2: The sum of squared intensities for each unique reflection
    :param n: The number of observations of each unique reflection
    :param bin_index: The resolution bin of each unique reflection
    :param nbins: The number of resolution bins
    """
    sel = n > 1
    n, sum_x, sum_x2, bin_index = n[sel], sum_x[sel], sum_x2[sel], bin_index[sel]
    mean = sum_x / n
    var = (sum_x2 - sum_x**2 / n) / (n - 1) / n

    # Compute the mean cchalf in resolution bins
    mean_cchalf = 0
    count = 0
    for i in range(nbins):
        in_bin = bin_index == i
        n_bin = np.count_nonzero(in_bin)
        if n_bin > 1:
            mean_cchalf += n_bin * compute_cchalf(mean[in_bin], var[in_bin])
            count += n_bin
    if count:
        mean_cchalf /= count
    return mean_cchalf


class PerGroupCChalfStatistics:
    def __init__(
        self,
        reflection_table,
        mean_unit_cell,
        space_group,
        d_min=None,
        d_max=None,
        n_bins=10,
    ):
        # here dataset is the sweep number, group is the group number for doing
        # the cc half analysis. May be the same as dataset if doing per dataset
        # stats, but can also be different if doing image groups.

        self.mean_unit_cell = mean_unit_cell
        self.space_group = space_group
        self.d_min = d_min
        self.d_max = d_max
        self._num_bins = n_bins
        self.reflection_table = reflection_table
        self._cchalf_mean = None
        self._cchalf = None

        required = ["miller_index", "intensity", "variance", "dataset", "group"]

        for r in required:
            if r not in reflection_table:
                raise KeyError(f"Column {r} not present in reflection table")
        # now do a prefiltering
        self.map_to_asu()
        self.d_filter()

        # Create the resolution bins
        if self.d_min is None:
            self.d_min = flex.min(self.reflection_table["d"])
        if self.d_max is None:
            self.d_max = flex.max(self.reflection_table["d"])
        self.binner = ResolutionBinner(mean_unit_cell, self.d_min, self.d_max, n_bins)

        self.compute_overall_stats()

    def compute_overall_stats(self):
        # Index every observation by its unique miller index
        hkl = flumpy.to_numpy(self.reflection_table["miller_index"])
        unique_key, first, self._unique_index = np.unique(
            hkl @ np.array([2**42, 2**21, 1]), return_index=True, return_inverse=True
        )
        self._num_unique = len(unique_key)
        self._intensity = flumpy.to_numpy(self.reflection_table["intensity"])
        unique_hkl = self.reflection_table["miller_index"].select(flex.size_t(first))
        self._bin_index = np.array([self.binner.index(h) for h in unique_hkl])

        # Compute the Overall Sum(X) and Sum(X^2) for each unique reflection
        self._sums = self._sums_per_unique(slice(None))

        # Compute some numbers
        self._num_datasets = len(set(self.reflection_table["dataset"]))
        self._num_groups = len(set(self.reflection_table["group"]))
        self._num_reflections = self.reflection_table.size()

        logger.info(
            """
Summary of input data:
# Datasets: %s
# Groups: %s
# Reflections: %s
# Unique reflections: %s""",
            self._num_datasets,
            self._num_groups,
            self._num_reflections,
            self._num_unique,
        )

    def _sums_per_unique(self, rows):
        """Sum(X), Sum(X^2) and the count of the selected observations, per unique reflection"""
        index = self._unique_index[rows]
        x = self._intensity[rows]
        return (
            np.bincount(index, x, self._num_unique),
            np.bincount(index, x * x, self._num_unique),
            np.bincount(index, minlength=self._num_unique),
        )

    def map_to_asu(self):
        """Map the miller indices to the ASU"""
        # d = flex.double([self.mean_unit_cell.d(h) for h in reflection_table["miller_index"]])
        cs = crystal.symmetry(self.mean_unit_cell, space_group=self.space_group)
        ms = miller.set(cs, self.reflection_table["miller_index"], anomalous_flag=False)
        ms_asu = ms.map_to_asu()
        self.reflection_table["miller_index"] = ms_asu.indices()
        self.reflection_table["d"] = ms_asu.d_spacings().data()

    def d_filter(self):
        """Filter on d_min, d_max"""
        if (not self.d_min) and (not self.d_max):
            return
        if self.d_min is not None:
            sel = self.reflection_table["d"] > self.d_min
            if self.d_max is not None:
                sel &= self.reflection_table["d"] < self.d_max
        else:
            sel = self.reflection_table["d"] < self.d_max
        self.reflection_table.select(sel)

    def run(self):
        """Compute the ΔCC½ for all the data"""
        self._cchalf_mean = compute_cchalf_from_reflection_sums(
            *self._sums, self._bin_index, self.binner.nbins()
        )
        logger.info("CC 1/2 mean: %.3f", (100 * self._cchalf_mean))
        self._cchalf = self._compute_cchalf_excluding_each_group()

    def _compute_cchalf_excluding_each_group(self):
        """
        Compute the CC 1/2 with an image excluded.

        For each image, update the sums by removing the contribution from the image
        and then compute the CC 1/2 of the remaining data
        """

        group_id, first, group_index = np.unique(
            self.reflection_table["group"].as_numpy_array(),
            return_index=True,
            return_inverse=True,
        )
        # rows sorted by group: rows[bounds[g] : bounds[g + 1]] are the rows of group g
        rows = np.argsort(group_index, kind="stable")
        bounds = np.searchsorted(group_index[rows], np.arange(len(first) + 1))

        # Compute CC1/2 minus each group, in order of first appearance
        cchalf_i = {}
        for g in np.argsort(first):
            # Remove the contribution of the observations from the current group
            sum_x, sum_x2, n = (
                total - part
                for total, part in zip(
                    self._sums, self._sums_per_unique(rows[bounds[g] : bounds[g + 1]])
                )
            )
            cchalf = compute_cchalf_from_reflection_sums(
                sum_x, sum_x2, n, self._bin_index, self.binner.nbins()
            )
            cchalf_i[int(group_id[g])] = cchalf
            logger.info("CC 1/2 excluding group %d: %.3f", group_id[g], 100 * cchalf)

        return cchalf_i

    def num_datasets(self):
        """
        Return the number of datasets
        """
        return len(self._cchalf)

    def num_reflections(self):
        """
        Return the number of reflections
        """
        return self._num_reflections

    def num_unique(self):
        """
        Return the number of unique reflections
        """
        return self._num_unique

    def mean_cchalf(self):
        """
        Return the mean CC 1/2
        """
        return self._cchalf_mean

    def cchalf_i(self):
        """
        Return the CC 1/2 for each image excluded
        """
        return self._cchalf

    def delta_cchalf_i(self):
        """
        Return the ΔCC½ for each image excluded
        """
        return {k: self._cchalf_mean - v for k, v in self._cchalf.items()}
