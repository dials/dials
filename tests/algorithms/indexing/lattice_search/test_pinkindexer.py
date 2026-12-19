from __future__ import annotations

import numpy as np
from scipy.spatial.transform import Rotation

from dials.algorithms.indexing.lattice_search.pinkindexer import rotogram_voxels


def random_unit_vectors(rng, n):
    v = rng.normal(size=(n, 3))
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def reference_voxels(hhat, qhat, phi, bins):
    """The voxel grid from the rotograms composed with SciPy and binned with np.digitize"""
    mhat = hhat + qhat
    mhat /= np.linalg.norm(mhat, axis=-1, keepdims=True)
    Rm = Rotation.from_rotvec(np.pi * np.repeat(mhat, len(phi), axis=0))
    Rq = Rotation.from_rotvec((qhat[:, None, :] * phi[None, :, None]).reshape(-1, 3))
    rotvec = (Rq * Rm).as_rotvec()
    theta = np.linalg.norm(rotvec, axis=-1)
    scaled_rotvec = rotvec * (np.arctan(theta / 4.0) / theta)[:, None]
    idx = np.digitize(scaled_rotvec, bins)
    n = len(bins) + 1
    voxels = np.zeros((n, n, n), dtype=int)
    np.add.at(voxels, tuple(idx.T), 1)
    return voxels


def test_rotogram_voxels_matches_reference():
    rng = np.random.default_rng(0)
    hhat = random_unit_vectors(rng, 50)
    qhat = random_unit_vectors(rng, 50)
    # Offset phi from 0, where the rotation by pi about mhat has two equivalent rotvecs
    phi = np.linspace(-np.pi, np.pi, 37)[:-1] + 0.01
    scale_max = np.arctan(np.pi / 4.0)
    bins = np.linspace(-scale_max, scale_max, 40)

    expected = reference_voxels(hhat, qhat, phi, bins)
    voxels = rotogram_voxels(hhat, qhat, phi, bins)
    assert voxels.shape == (41, 41, 41)
    assert voxels.sum() == 50 * 36
    np.testing.assert_array_equal(voxels, expected)

    # The result does not depend on the batch size
    np.testing.assert_array_equal(
        rotogram_voxels(hhat, qhat, phi, bins, max_rotations_per_batch=100), expected
    )


def test_rotogram_voxels_antiparallel_pair():
    # An antiparallel pair has no bisector, so its points are NaN, which
    # np.digitize puts in the last bin
    hhat = np.array([[0.0, 0.0, 1.0]])
    qhat = -hhat
    phi = np.linspace(-np.pi, np.pi, 11)[:-1]
    bins = np.linspace(-1.0, 1.0, 20)
    with np.errstate(invalid="ignore"):
        voxels = rotogram_voxels(hhat, qhat, phi, bins)
    assert voxels[-1, -1, -1] == len(phi)
    assert voxels.sum() == len(phi)
