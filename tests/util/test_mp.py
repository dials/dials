from __future__ import annotations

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
