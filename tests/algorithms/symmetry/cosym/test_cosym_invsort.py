from __future__ import annotations

import numpy as np

from cctbx import sgtbx
from scitbx.array_family import flex

from dials.algorithms.symmetry.cosym import cpp_target
from dials.algorithms.symmetry.cosym._generate_test_data import generate_test_data


def test_cosym_lattice_ids():
    sample_size = 20
    datasets, expected_reindexing_ops = generate_test_data(
        space_group=sgtbx.space_group_info(symbol="P2").group(),
        sample_size=sample_size,
        d_min=2.0,
    )

    intensities = datasets[0]
    dataset_ids = np.zeros(intensities.size() * len(datasets))
    for i, d in enumerate(datasets[1:]):
        i += 1
        intensities = intensities.concatenate(d, assert_is_similar_symmetry=False)
        dataset_ids[i * d.size() : (i + 1) * d.size()] = np.full(d.size(), i, dtype=int)

    # delete one dataset
    keep = dataset_ids != sample_size // 2
    dataset_ids = dataset_ids[keep]
    intensities = intensities.select(flex.bool(keep))

    t = cpp_target.TargetInvSort(intensities, dataset_ids)
    assert np.all(t._lattice_ids[:-1] <= t._lattice_ids[1:]), "verify sorting"
    assert t._lattice_ids[-1] == len(t._lattices) - 1, "lattice ids must be 0..N-1"
