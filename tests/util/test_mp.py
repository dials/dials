from __future__ import annotations

import os

import pytest

from dials.util.mp import batch_multi_node_parallel_map, persistent_parallel_map
from dials.util.system import CPU_COUNT


def test_available_cpus():
    # We can't make any assumptions about the testing environment,
    # but we know there will be at least one available core, and
    # the function must return a positive integer in any case.
    assert CPU_COUNT >= 1


def _square_after_delay(x):
    import time

    # Early tasks finish last, so results arrive out of order
    time.sleep(0.05 * (4 - x))
    return x * x


def test_multi_node_parallel_map_single_node():
    from dials.util.mp import multi_node_parallel_map

    seen = []
    results = multi_node_parallel_map(
        _square_after_delay,
        iterable=range(5),
        njobs=1,
        nproc=2,
        cluster_method="multiprocessing",
        callback=seen.append,
    )
    assert results == [0, 1, 4, 9, 16]
    assert seen == [0, 1, 4, 9, 16]


def _square(x):
    return x * x


@pytest.mark.parametrize("persistent_workers", [False, True])
def test_batch_multi_node_parallel_map(persistent_workers):
    results = []
    batch_multi_node_parallel_map(
        func=_square,
        iterable=list(range(23)),
        nproc=3,
        chunksize=4,
        callback=results.append,
        persistent_workers=persistent_workers,
    )
    assert results == [x * x for x in range(23)]


def _pid(x):
    return os.getpid()


def test_persistent_parallel_map_reuses_workers():
    pids = []
    persistent_parallel_map(
        func=_pid, iterable=range(40), nproc=2, callback=pids.append
    )
    assert len(pids) == 40
    assert len(set(pids)) <= 2
