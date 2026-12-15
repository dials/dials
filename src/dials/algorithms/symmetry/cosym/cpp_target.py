"""Cosym target with the rij / wij matrices built by an inverted-index sort in C++."""

from __future__ import annotations

import logging

import numpy as np

from cctbx import miller, sgtbx
from cctbx.array_family import flex

from dials.algorithms.symmetry.cosym.target import Target
from dials_cosym_ext import cc_reference

logger = logging.getLogger(__name__)


class _Packer:
    """Map (h, k, l) to unique key u"""

    def __init__(self, hkl):
        self.min = hkl.min(axis=0)
        self.n = hkl.max(axis=0) - self.min + 1
        assert int(np.prod(self.n, dtype=np.int64)) < 2**31, (
            "Miller index range too large."
        )  # use assert for extreme case and handle this sensibly in the calling code

    def __call__(self, hkl):
        h = hkl - self.min
        return (h[:, 0] * self.n[1] + h[:, 1]) * self.n[2] + h[:, 2]


class TargetInvSort(Target):
    """Cosym target CC matrix is computed using a counting sort algorithm

    Counting sort is used to invert the (observation -> reflection) mapping to obtain
    a mapping from reflections to matching observations. This entirely avoids the construction
    of hash maps for matching. For a crystal i, all its corresponding r_ij values are constructed
    simultaneously rather than one at a time, and we avoid constructing arrays of matching observations
    at all by summing the components of the CC instead.

    This algorithm is compiler friendly but not Python friendly and needs C++ helpers to reach its potential.
    It may be unfeasible for datasets with very large hkl space. TODO assess this and fallback gracefully
    """

    def __init__(
        self,
        intensities,
        lattice_ids,
        weights=None,
        min_pairs=3,
        lattice_group=None,
        dimensions=None,
        nproc=1,
        cc_weights=None,
        block=250,
    ):
        self._block = block
        super().__init__(
            intensities,
            lattice_ids,
            weights=weights,
            min_pairs=min_pairs,
            lattice_group=lattice_group,
            dimensions=dimensions,
            nproc=nproc,
            cc_weights=cc_weights,
        )
        """Initialise a Target object.
        Args:
            block: used for parallelisation
        """

    def _setup(self):
        """Initial passes through the data finds the hkl limits, counts the number of unique reflections
        and maps hkl to unique integer ids, and discards observations with epsilon > 1.
        """
        space_group_type = self._data.space_group().type()

        # expand hkl using symmetry operators
        hkl_k = []
        for sym_op in self.sym_ops:
            hkl = sgtbx.change_of_basis_op(sym_op).apply(self._data.indices())
            miller.map_to_asu(space_group_type, False, hkl)
            hkl_k.append(hkl)

        # discard reflections with epsilon > 1, consistent with matcher in base algorithm
        # epsilon is invariant under symmetry operators
        keep = self._patterson_group.epsilon(hkl_k[0]) == 1
        intensities = self._data.data().select(keep)
        sigmas = self._data.sigmas().select(keep)
        # NOTE consider avoiding these messy numpy conversions and just just stick with flex arrays?
        idx_k = [
            h.select(keep).as_vec3_double().as_numpy_array().astype(np.int32)
            for h in hkl_k
        ]
        del hkl_k

        # assume lattices ids are sorted and contiguous (NOTE why does Target.__init__ not assume this?)
        assert np.all(self._lattice_ids[:-1] <= self._lattice_ids[1:]), "verify sorting"
        self._lattice_ids = np.concatenate(
            ([0], np.cumsum(self._lattice_ids[1:] != self._lattice_ids[:-1]))
        )  # TODO clean up this mess / Target.__init__ mess
        # assert self._lattice_ids[-1] == n_datasets - 1, "lattice ids must be 0..N-1"
        n_datasets = len(self._lattices)
        print(f"n_datasets = {n_datasets}, n_obs = {len(intensities)}")

        bins = np.zeros(
            n_datasets + 1, np.uint64
        )  # observation bins, i.e. counting observations per dataset
        bins[1:] = np.cumsum(
            np.bincount(self._lattice_ids[keep.as_numpy_array()], minlength=n_datasets)
        )

        # Construct (hkl -> interger id) map
        pack = _Packer(
            np.vstack([np.vstack((a.min(axis=0), a.max(axis=0))) for a in idx_k])
        )

        # check size of hkl space (TODO warn or divert to another algorithm if needed)
        max_size = 1024**3 / 8  # TODO sensible max size?
        hkl_space = int(np.prod(pack.n, dtype=np.int64))
        if hkl_space > max_size:
            raise ValueError(
                f"Invert sort implementation of cosym may not work well for large hkl space ( >{max_size})"
            )

        # Convert hkl to unique index u
        keys_k = [pack(a) for a in idx_k]
        del idx_k
        seen = np.zeros(hkl_space, bool)
        for keys in keys_k:
            seen[keys] = True
        n_reflections = int(seen.sum())
        lut = np.full(seen.size, -1, np.int32)
        lut[seen] = np.arange(n_reflections, dtype=np.int32)
        ids_k = [flex.int(lut[keys]) for keys in keys_k]

        return (
            ids_k,
            intensities,
            sigmas,
            flex.size_t(bins),
            n_reflections,
        )

    def _compute_rij_wij(
        self, use_cache: bool = False, cc_weights: bool = False, nproc: int = 1
    ):
        # NOTE use_cache is a historical parameter retained for compatibility with cctbx.xfel code.
        # TODO why is that a thing??

        ids_k, intensities, sigmas, bins, n_reflections = self._setup()
        s, N = len(self.sym_ops), len(self._lattices)
        cb_ops = [sgtbx.change_of_basis_op(op) for op in self.sym_ops]

        logger.info(
            f"Calculating rij matrix for {N} datasets x {s} operators "
            f"({n_reflections} distinct reflections)"
            f"({len(intensities)} observations)"
        )
        rij = np.zeros((N * s, N * s), np.float64)
        wij = np.zeros((N * s, N * s), np.float64)
        cache = {}  # handles the role of rij_cache in Target._compute_rij_matrix_one_row_block but we compute whole NxN blocks
        for k in range(s):
            for kk in range(k, s):
                rows, cols = slice(k * N, (k + 1) * N), slice(kk * N, (kk + 1) * N)
                key = str((cb_ops[k].inverse() * cb_ops[kk]).as_xyz())
                inv_key = str((cb_ops[kk].inverse() * cb_ops[k]).as_xyz())
                # ^ Target does not need inv_key because loops over j>=i and makes symmetric later (TODO we also should do it)
                if key in cache:
                    r0, c0 = cache[key]
                    rij[rows, cols] = rij[r0, c0]
                    wij[rows, cols] = wij[r0, c0]
                elif inv_key in cache:
                    r0, c0 = cache[inv_key]
                    rij[rows, cols] = rij[r0, c0].T
                    wij[rows, cols] = wij[r0, c0].T
                else:
                    rij_block, wij_block = cc_reference(
                        ids=ids_k[k],
                        ref_ids=ids_k[kk],
                        data=intensities,
                        sigmas=sigmas,
                        bins=bins,
                        n_reflections=n_reflections,
                        reference=flex.size_t_range(N),  # reference[c] = c
                        sigma_weighted=cc_weights,
                        min_pairs=self._min_pairs,
                        # TODO delete when we don't need backwards compatibility with current implementation. i.e. discuss whether current implementation should exclude all diagonal elements?
                        exclude_self=(k == kk),
                        block=self._block,
                        nproc=nproc,
                    )
                    # NOTE consider avoiding copy?
                    rij[rows, cols] = rij_block.as_numpy_array()
                    wij[rows, cols] = wij_block.as_numpy_array()
                    cache[key] = (rows, cols)
                if kk != k:
                    rij[cols, rows] = rij[rows, cols].T
                    wij[cols, rows] = wij[rows, cols].T

        return self._finalise_rij_wij(rij, wij)
