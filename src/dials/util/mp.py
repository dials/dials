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


_IN_FORKED_CHILD = False


def in_forked_child():
    """exp48: True in a worker that dials forked from the process that set up
    the work (fork_parallel_map, the integrate persistent pool), so it may
    send results that refer to objects the parent holds."""
    return _IN_FORKED_CHILD


def mark_forked_child():
    global _IN_FORKED_CHILD
    _IN_FORKED_CHILD = True


def fork_parallel_map(func, iterable, nproc, callback=None, preserve_order=True):
    """exp48: map func over iterable with a fresh forked process per item and
    up to nproc items in flight; results are passed to callback (in item order
    if preserve_order). Like libtbx easy_mp's multiprocessing method, but each
    child pickles its result to a file (in /dev/shm if available) and exits at
    once, and the parent starts the next child before it loads a result: the
    easy_mp scheduler loads every pending result before starting any new
    process, so when many items finish together most cores sit idle.
    Returns the list of results (None for items passed to a callback)."""
    import os
    import pickle
    import selectors
    import tempfile
    import traceback

    items = list(iterable)
    nproc = max(1, min(nproc, len(items)))
    tmpdir = "/dev/shm" if os.path.isdir("/dev/shm") else tempfile.gettempdir()
    tmpdir = tempfile.mkdtemp(prefix="dials_mp_", dir=tmpdir)
    selector = selectors.DefaultSelector()
    running = {}  # read fd -> (index, pid)
    results = [None] * len(items)
    done = {}
    next_out = 0
    next_item = 0

    def path(i):
        return os.path.join(tmpdir, f"{i}.pickle")

    def start(i):
        r, w = os.pipe()
        pid = os.fork()
        if pid == 0:  # child
            status = 0
            try:
                mark_forked_child()
                os.close(r)
                try:
                    out = ("ok", func(items[i]))
                except BaseException as e:
                    out = ("err", f"{e!r}\n{traceback.format_exc()}")
                with open(path(i), "wb") as f:
                    pickle.dump(out, f, protocol=pickle.HIGHEST_PROTOCOL)
                os.write(w, b"1")
            except BaseException:
                status = 1
            finally:
                os._exit(status)
        os.close(w)
        running[r] = (i, pid)
        selector.register(r, selectors.EVENT_READ)

    try:
        while next_item < len(items) and len(running) < nproc:
            start(next_item)
            next_item += 1
        while running:
            for key, _ in selector.select():
                r = key.fd
                i, pid = running.pop(r)
                selector.unregister(r)
                ok = os.read(r, 1) == b"1"
                os.close(r)
                _, status = os.waitpid(pid, 0)
                # start the next item before loading this result
                if next_item < len(items):
                    start(next_item)
                    next_item += 1
                if not ok:
                    raise RuntimeError(
                        f"Worker process for item {i} died (wait status {status})"
                    )
                with open(path(i), "rb") as f:
                    kind, value = pickle.load(f)
                os.unlink(path(i))
                if kind == "err":
                    raise RuntimeError(value)
                if not preserve_order:
                    if callback:
                        callback(value)
                    else:
                        results[i] = value
                    continue
                done[i] = value
                while next_out in done:
                    value = done.pop(next_out)
                    if callback:
                        callback(value)
                    else:
                        results[next_out] = value
                    next_out += 1
    finally:
        for r, (i, pid) in running.items():
            try:
                os.kill(pid, 9)
                os.waitpid(pid, 0)
            except OSError:
                pass
            os.close(r)
        selector.close()
        for name in os.listdir(tmpdir):
            os.unlink(os.path.join(tmpdir, name))
        os.rmdir(tmpdir)
    return results


class _ResolvedFuture:
    """A ForkFuture's result after it was pickled (see ForkFuture.__reduce__)."""

    def __init__(self, value):
        self._value = value

    def forked(self) -> bool:
        return False

    def wait(self):
        pass

    def result(self):
        return self._value


def _resolved_future(value):
    return _ResolvedFuture(value)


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
        self._done = False
        self._value = None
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

    def forked(self) -> bool:
        """True if fn() is running in a child (False: it will run in this
        process when result() is called)."""
        return self._pid is not None

    def __reduce__(self):
        # A future sent to another process (e.g. inside a forked worker's
        # result) is resolved first: its pipe and child belong to this one.
        return (_resolved_future, (self.result(),))

    def wait(self):
        """Wait for the child without using its result (no fallback)."""
        import os

        if self._pid is None:
            return
        with os.fdopen(self._r, "rb") as f:
            f.read()
        try:
            os.waitpid(self._pid, 0)
        except ChildProcessError:
            pass
        self._pid = None

    def result(self):
        """The result, collected once and then kept (so a later fork of this
        process, which cannot wait for our child, sees it too)."""
        import os
        import pickle

        if self._done:
            return self._value
        if self._pid is None:
            value = self._fn()
        else:
            with os.fdopen(self._r, "rb") as f:
                data = f.read()
            try:
                os.waitpid(self._pid, 0)
            except ChildProcessError:
                # a fork of the process that started the child (e.g. a report
                # child reading its sibling's result); the starter reaps it
                pass
            self._pid = None
            try:
                status, value = pickle.loads(data)
            except Exception:
                status, value = "err", "no result"
            if status != "ok":
                logger.debug("ForkFuture child failed (%s); running in process", value)
                value = self._fn()
        self._done, self._value = True, value
        return value


_pending_fork_futures: list = []


def wait_for_fork_futures():
    """Wait for any ForkFuture children whose results were not collected (e.g.
    reports written by the child), so that their output files are complete."""
    while _pending_fork_futures:
        _pending_fork_futures.pop().wait()


import atexit  # noqa: E402

atexit.register(wait_for_fork_futures)


def fork_map_capturing_logs(func, iterable, nproc, omp_threads=None):
    """exp48: fork_parallel_map with each child's log records captured
    (formatted, for pickling) instead of written, so the caller can re-handle
    them in item order with dials.util.log.rehandle_cached_records. Returns a
    list of (result, records). omp_threads, if given, caps each child's OpenMP
    thread count (a child that owns OpenMP would otherwise start one thread per
    CPU, as would its siblings)."""
    import logging

    from dials.util.log import CacheHandler

    def run(item):
        cache = CacheHandler()
        for name in ("dials", "dxtbx", "xfel", "py.warnings"):
            named = logging.getLogger(name)
            for handler in list(named.handlers):
                named.removeHandler(handler)
            named.addHandler(cache)
        if omp_threads:
            _set_omp_threads(omp_threads)
        value = func(item)
        records = []
        for record in cache.records:
            record.msg = record.getMessage()
            record.args = None
            record.exc_info = None
            records.append(record)
        return value, records

    return fork_parallel_map(run, iterable, nproc)


def _set_omp_threads(n):
    """Set the OpenMP thread count of this process, if libgomp is loaded."""
    import ctypes

    try:
        ctypes.CDLL("libgomp.so.1").omp_set_num_threads(int(n))
    except (OSError, AttributeError):
        pass
