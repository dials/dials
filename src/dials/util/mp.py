from __future__ import annotations

import itertools
import logging
import multiprocessing

import libtbx.easy_mp

logger = logging.getLogger(__name__)


class __cluster_function_wrapper:
    """
    A function called by the multi node parallel map. On each cluster node, a
    nested parallel map using the multi processing method will be used.
    """

    def __init__(
        self,
        func,
        nproc=1,
        asynchronous=True,
        preserve_order=True,
    ):
        self.func = func
        self.nproc = nproc
        self.asynchronous = asynchronous
        self.preserve_order = (preserve_order,)

    def __call__(self, iterable):
        return libtbx.easy_mp.parallel_map(
            func=self.func,
            iterable=iterable,
            processes=self.nproc,
            method="multiprocessing",
            asynchronous=self.asynchronous,
            preserve_order=self.preserve_order,
            preserve_exception_message=True,
        )


def _iterable_grouper(iterable, chunk_size):
    """
    Group the iterable into chunks of up to chunk_size items
    """
    args = [iter(iterable)] * chunk_size
    for group in itertools.zip_longest(*args):
        group = tuple(item for item in group if item is not None)
        yield group


class _iterable_wrapper:
    def __init__(self, function):
        self.__function = function

    def __call__(self, iterable):
        return [self.__function(item) for item in iterable]


def multi_node_parallel_map(
    func,
    iterable,
    njobs=1,
    nproc=1,
    cluster_method=None,
    asynchronous=True,
    callback=None,
    preserve_order=True,
):
    """
    A wrapper function to call a function using multiple cluster nodes and with
    multiple processors on each node
    """

    # On a single node, run every task through one scheduler with nproc slots, so
    # that a new task starts as soon as any task finishes. Grouping the tasks
    # into chunks of nproc (as below) makes each chunk wait for its slowest task.
    if njobs == 1 and cluster_method == "multiprocessing":
        return libtbx.easy_mp.parallel_map(
            func=func,
            iterable=iterable,
            processes=nproc,
            method="multiprocessing",
            asynchronous=asynchronous,
            callback=callback,
            preserve_order=preserve_order,
            preserve_exception_message=True,
        )

    # The function to all on the cluster
    cluster_func = __cluster_function_wrapper(
        func=func,
        nproc=nproc,
        asynchronous=asynchronous,
        preserve_order=preserve_order,
    )

    # Create the cluster iterable
    cluster_iterable = _iterable_grouper(iterable, nproc)

    # Create the cluster callback
    if callback is not None:
        cluster_callback = _iterable_wrapper(callback)
    else:
        cluster_callback = None

    # Do the parallel map on the cluster
    # Call either drmaa or easy_mp to do a parallel map calculation.
    # This function is set up so that in each case we can select
    # the number of cores on a machine
    if cluster_method == "drmaa":
        from dials.util.cluster_map import cluster_map as drmaa_parallel_map

        result = drmaa_parallel_map(
            func=cluster_func,
            iterable=cluster_iterable,
            callback=cluster_callback,
            nslots=nproc,
            njobs=njobs,
            job_category="low",
        )
    else:
        result = libtbx.easy_mp.parallel_map(
            func=cluster_func,
            iterable=cluster_iterable,
            callback=cluster_callback,
            method=cluster_method,
            processes=njobs,
            qsub_command=f"qsub -pe smp {nproc}",
            asynchronous=asynchronous,
            preserve_order=preserve_order,
            preserve_exception_message=True,
        )

    # return result
    return [item for rlist in result for item in rlist]


_persistent_worker_func = None


def _persistent_worker_init(func):
    global _persistent_worker_func
    _persistent_worker_func = func


def _persistent_worker_call(item):
    return _persistent_worker_func(item)


def persistent_parallel_map(func, iterable, nproc, callback=None):
    """
    Map func over iterable with one pool of nproc worker processes that live
    for the whole map, calling callback on each result in input order. A new
    task starts as soon as a worker is free, and per-process state that a
    worker builds up (caches, device contexts) is reused by its later tasks.

    func is handed to each worker once, when it starts, so only the items
    travel with the tasks: func may hold a large object such as an imageset,
    and pickling it for every task would serialise dispatch.
    """
    with multiprocessing.Pool(
        processes=nproc,
        initializer=_persistent_worker_init,
        initargs=(func,),
    ) as pool:
        for result in pool.imap(_persistent_worker_call, iterable):
            if callback is not None:
                callback(result)


def batch_multi_node_parallel_map(
    func=None,
    iterable=None,
    nproc=1,
    njobs=1,
    callback=None,
    cluster_method=None,
    chunksize=1,
    persistent_workers=False,
):
    """
    A function to run jobs in batches in each process

    With persistent_workers on a single node, the batches run in one pool of
    long-lived processes instead of a new process per batch, with no barrier
    between groups of nproc batches.
    """
    single_node = njobs == 1 and cluster_method in (None, "multiprocessing")
    if persistent_workers and single_node:
        return persistent_parallel_map(
            func=_iterable_wrapper(func),
            iterable=_iterable_grouper(iterable, chunksize),
            nproc=nproc,
            callback=_iterable_wrapper(callback) if callback is not None else None,
        )
    # Call the batches in parallel
    return multi_node_parallel_map(
        func=_iterable_wrapper(func),
        iterable=_iterable_grouper(iterable, chunksize),
        nproc=nproc,
        njobs=njobs,
        cluster_method=cluster_method,
        callback=_iterable_wrapper(callback),
        preserve_order=True,
    )


if __name__ == "__main__":

    def func(x):
        return x

    iterable = list(range(100))

    multi_node_parallel_map(
        func,
        iterable,
        nproc=4,
        njobs=10,
        cluster_method="multiprocessing",
        callback=print,
    )


class ForkFuture:
    """exp48: run fn() in a forked child and collect its (picklable) result
    later; the child inherits the parent's data, so nothing is sent to it.
    The child does not log. Falls back to running fn() at result() time if
    forking is not possible."""

    def __init__(self, fn):
        import os
        import pickle

        self._fn = fn
        self._pid = None
        try:
            r, w = os.pipe()
            pid = os.fork()
        except OSError:
            return
        if pid == 0:  # child
            try:
                os.close(r)
                logging.disable(logging.CRITICAL)
                try:
                    out = ("ok", fn())
                except BaseException as e:  # report, parent re-runs fn
                    out = ("err", repr(e))
                with os.fdopen(w, "wb") as f:
                    f.write(pickle.dumps(out, protocol=pickle.HIGHEST_PROTOCOL))
            finally:
                os._exit(0)
        os.close(w)
        self._pid, self._r = pid, r
        _pending_fork_futures.append(self)

    def wait(self):
        """Wait for the child without using its result (no fallback)."""
        import os

        if self._pid is None:
            return
        with os.fdopen(self._r, "rb") as f:
            f.read()
        os.waitpid(self._pid, 0)
        self._pid = None

    def result(self):
        import os
        import pickle

        if self._pid is None:
            return self._fn()
        with os.fdopen(self._r, "rb") as f:
            data = f.read()
        os.waitpid(self._pid, 0)
        self._pid = None
        try:
            status, value = pickle.loads(data)
        except Exception:
            status, value = "err", "no result"
        if status != "ok":
            logger.debug("ForkFuture child failed (%s); running in process", value)
            return self._fn()
        return value


_pending_fork_futures: list = []


def wait_for_fork_futures():
    """Wait for any ForkFuture children whose results were not collected (e.g.
    reports written by the child), so that their output files are complete."""
    while _pending_fork_futures:
        _pending_fork_futures.pop().wait()


import atexit  # noqa: E402

atexit.register(wait_for_fork_futures)
