from __future__ import annotations

import collections
import copy
import itertools
import logging
import math
import os
import pickle
import threading
from time import time

import numpy as np
import psutil

import boost_adaptbx.boost.python
import libtbx
from dxtbx import flumpy
from dxtbx.imageset import ImageSequence
from dxtbx.util.array_pool import ArrayPool

import dials.algorithms.integration
import dials.util
import dials.util.log
import dials.util.mp
from dials.array_family import flex
from dials.model.data import make_image
from dials.util import tabulate
from dials.util.log import rehandle_cached_records
from dials.util.mp import fork_parallel_map, multi_node_parallel_map
from dials.util.system import CPU_COUNT, MEMORY_LIMIT
from dials_algorithms_integration_integrator_ext import (
    Executor,
    Group,
    GroupList,
    Job,
    JobList,
    ReflectionManager,
    ReflectionManagerPerImage,
    ShoeboxProcessor,
    release_shoeboxes,
    sequence_mask_nogil,
)

__all__ = [
    "Block",
    "build_processor",
    "Debug",
    "Executor",
    "Group",
    "GroupList",
    "Job",
    "job",
    "JobList",
    "Lookup",
    "MultiProcessing",
    "NullTask",
    "Parameters",
    "Processor2D",
    "Processor3D",
    "ProcessorFlat3D",
    "ProcessorSingle2D",
    "ProcessorStills",
    "ReflectionManager",
    "ReflectionManagerPerImage",
    "Shoebox",
    "ShoeboxProcessor",
    "Task",
]

logger = logging.getLogger(__name__)


def _average_bbox_size(reflections):
    """Calculate the average bbox size for debugging"""

    bbox = reflections["bbox"]
    sel = flex.random_selection(len(bbox), min(len(bbox), 1000))
    subset_bbox = bbox.select(sel)
    xmin, xmax, ymin, ymax, zmin, zmax = subset_bbox.parts()
    xsize = flex.mean((xmax - xmin).as_double())
    ysize = flex.mean((ymax - ymin).as_double())
    zsize = flex.mean((zmax - zmin).as_double())
    return xsize, ysize, zsize


@boost_adaptbx.boost.python.inject_into(Executor)
class _:
    @staticmethod
    def __getinitargs__():
        return ()


class _Job:
    def __init__(self):
        self.index = 0
        self.nthreads = 1


job = _Job()


class MultiProcessing:
    """
    Multi processing parameters
    """

    def __init__(self):
        self.method = "multiprocessing"
        self.nproc = 1
        self.njobs = 1
        self.nthreads = 1
        self.n_subset_split = None
        self.threads = False

    def update(self, other):
        self.method = other.method
        self.nproc = other.nproc
        self.njobs = other.njobs
        self.nthreads = other.nthreads
        self.n_subset_split = other.n_subset_split
        self.threads = getattr(other, "threads", False)


class Lookup:
    """
    Lookup parameters
    """

    def __init__(self):
        self.mask = None

    def update(self, other):
        self.mask = other.mask


class Block:
    """
    Block parameters
    """

    def __init__(self):
        self.size = libtbx.Auto
        self.units = "degrees"
        self.threshold = 0.99
        self.force = False
        self.max_memory_usage = 0.90

    def update(self, other):
        self.size = other.size
        self.units = other.units
        self.threshold = other.threshold
        self.force = other.force
        self.max_memory_usage = other.max_memory_usage


class Shoebox:
    """
    Shoebox parameters
    """

    def __init__(self):
        self.flatten = False
        self.partials = False
        self.compress = False

    def update(self, other):
        self.flatten = other.flatten
        self.partials = other.partials
        self.compress = other.compress


class Debug:
    """
    Debug parameters
    """

    def __init__(self):
        self.output = False
        self.select = None
        self.split_experiments = True
        self.separate_files = True

    def update(self, other):
        self.output = other.output
        self.select = other.select
        self.split_experiments = other.split_experiments
        self.separate_files = other.separate_files


class Parameters:
    """
    Class to handle parameters for the processor
    """

    def __init__(self):
        """
        Initialize the parameters
        """
        self.mp = MultiProcessing()
        self.lookup = Lookup()
        self.block = Block()
        self.shoebox = Shoebox()
        self.debug = Debug()

    def update(self, other):
        """
        Update the parameters
        """
        self.mp.update(other.mp)
        self.lookup.update(other.lookup)
        self.block.update(other.block)
        self.shoebox.update(other.shoebox)
        self.debug.update(other.debug)


# exp48: tasks for persistent pool workers; set in the parent before the pool
# forks, so workers inherit them and receive only an index.
_POOL_TASKS = None


_POOL_EXECUTOR = None


def _pristine_executor(executor):
    """Capture the parent's executor before the pool forks: a shallow copy, plus
    its attributes other than the (read-only, shared) experiments pickled."""
    proto = copy.copy(executor)
    state = {k: v for k, v in vars(executor).items() if k != "experiments"}
    return proto, pickle.dumps(state, protocol=pickle.HIGHEST_PROTOCOL)


def _execute_pool_task(index):
    # Tasks share one executor object, which a task mutates (e.g. the profile
    # modeller accumulates). A forked-per-task worker always started from the
    # parent's copy; give each task here a fresh copy of the parent's executor.
    dials.util.mp.mark_forked_child()
    task = _POOL_TASKS[index]
    if _POOL_EXECUTOR is not None and getattr(task, "executor", None) is not None:
        proto, state = _POOL_EXECUTOR
        executor = copy.copy(proto)
        vars(executor).update(pickle.loads(state))
        task.executor = executor
    return execute_parallel_task(task)


def execute_parallel_task(task):
    """
    Helper function to run things on cluster
    """

    dials.retain_freed_memory_in_worker()
    dials.util.log.config_simple_cached()
    result = task()
    handlers = logging.getLogger("dials").handlers
    assert len(handlers) == 1, "Invalid number of logging handlers"
    return result, handlers[0].records


class _Processor:
    """Processor interface class."""

    def __init__(self, manager):
        """
        Initialise the processor.

        The processor requires a manager class implementing the _Manager interface.
        This class executes all the workers in separate threads and accumulates the
        results to expose to the user.

        :param manager: The processing manager
        :param params: The phil parameters
        """
        self.manager = manager

    @property
    def executor(self):
        """
        Get the executor

        :return: The executor
        """
        return self.manager.executor

    @executor.setter
    def executor(self, function):
        """
        Set the executor

        :param function: The executor
        """
        self.manager.executor = function

    def process(self):
        """
        Do all the processing tasks.

        :return: The processing results
        """
        start_time = time()
        self.manager.initialize()
        mp_method = self.manager.params.mp.method
        mp_njobs = self.manager.params.mp.njobs
        mp_nproc = self.manager.params.mp.nproc

        assert mp_nproc > 0, "Invalid number of processors"
        if mp_nproc * mp_njobs > len(self.manager):
            mp_nproc = min(mp_nproc, len(self.manager))
            mp_njobs = int(math.ceil(len(self.manager) / mp_nproc))
        logger.info(self.manager.summary())
        if self.manager.params.mp.threads:
            # each task (a whole sweep) runs here, with mp.nproc threads
            logger.info(
                " Using %d threads in one process\n", self.manager.params.mp.nproc
            )
            for task in self.manager.tasks():
                self.manager.accumulate(task())
            self.manager.finalize()
            self.manager.time.user_time = time() - start_time
            result1, result2 = self.manager.result()
            return result1, result2, self.manager.time
        if mp_njobs > 1:
            assert mp_method != "none" and mp_method is not None
            logger.info(
                " Using %s with %d parallel job(s) and %d processes per node\n",
                mp_method,
                mp_njobs,
                mp_nproc,
            )
        else:
            logger.info(" Using multiprocessing with %d parallel job(s)\n", mp_nproc)

        if mp_njobs * mp_nproc > 1:

            def process_output(result):
                rehandle_cached_records(result[1])
                self.manager.accumulate(result[0])

            # exp48: when tasks need a lot of memory, run them on persistent
            # forked workers instead of forking a fresh process per task. A
            # worker reuses memory it has already faulted in; a fresh process
            # faults in all of it again (6NKQ, 10.5 GB per task: 242M page
            # faults, wall -17%). For smaller tasks fresh processes are as fast
            # or faster (their new memory gets huge pages; a reused heap is
            # fragmented), so keep those. EXP48_POOL_GB sets the threshold.
            pool_gb = float(os.environ.get("EXP48_POOL_GB", "8"))
            per_task = getattr(self.manager, "memory_required_per_process", 0)
            if (
                pool_gb >= 0
                and per_task > pool_gb * 1e9
                and mp_njobs == 1
                and mp_method == "multiprocessing"
            ):
                global _POOL_TASKS, _POOL_EXECUTOR
                import multiprocessing

                logger.info(" Using persistent worker processes\n")
                _POOL_TASKS = list(self.manager.tasks())
                _POOL_EXECUTOR = _pristine_executor(self.manager.executor)
                try:
                    ctx = multiprocessing.get_context("fork")
                    with ctx.Pool(mp_nproc) as pool:
                        for result in pool.imap(
                            _execute_pool_task, range(len(_POOL_TASKS)), chunksize=1
                        ):
                            process_output(result)
                finally:
                    _POOL_TASKS = None
                    _POOL_EXECUTOR = None
            elif (
                mp_njobs == 1
                and mp_method == "multiprocessing"
                and not os.environ.get("EXP48_EASY_MP")
            ):
                # exp48: start the next task before loading each result
                fork_parallel_map(
                    execute_parallel_task,
                    list(self.manager.tasks()),
                    nproc=mp_nproc,
                    callback=process_output,
                )
            else:
                multi_node_parallel_map(
                    func=execute_parallel_task,
                    iterable=list(self.manager.tasks()),
                    njobs=mp_njobs,
                    nproc=mp_nproc,
                    callback=process_output,
                    cluster_method=mp_method,
                    preserve_order=True,
                )
        else:
            for task in self.manager.tasks():
                self.manager.accumulate(task())
        self.manager.finalize()
        end_time = time()
        self.manager.time.user_time = end_time - start_time
        result1, result2 = self.manager.result()
        return result1, result2, self.manager.time


class _ProcessorRot(_Processor):
    """Processor interface class for rotation data only."""

    def __init__(self, experiments, manager):
        """
        Initialise the processor.

        The processor requires a manager class implementing the _Manager interface.
        This class executes all the workers in separate threads and accumulates the
        results to expose to the user.

        :param manager: The processing manager
        """
        # Ensure we have the correct type of data
        if not experiments.all_sequences():
            raise RuntimeError(
                """
        An inappropriate processing algorithm may have been selected!
         Trying to perform rotation processing when not all experiments
         are indicated as rotation experiments.
      """
            )

        super().__init__(manager)


class NullTask:
    """
    A class to perform a null task.
    """

    def __init__(self, index, reflections):
        """
        Initialise the task

        :param index: The index of the processing job
        :param experiments: The list of experiments
        :param reflections: The list of reflections
        """
        self.index = index
        self.reflections = reflections

    def __call__(self):
        """
        Do the processing.

        :return: The processed data
        """
        return dials.algorithms.integration.Result(
            index=self.index,
            reflections=self.reflections,
            data=None,
            read_time=0,
            extract_time=0,
            process_time=0,
            total_time=0,
        )


def _panel_gain_pedestal(detector):
    """exp48: the per-panel (gain, pedestal) that ImageSet.get_corrected_data
    applies when there are no external maps, as flex.double arrays (gain 1 or
    pedestal 0 where it would not apply one), or None if neither applies."""
    gains = [panel.get_gain() for panel in detector]
    pedestals = [panel.get_pedestal() for panel in detector]
    use_gain = all(g > 0 for g in gains) and any(abs(g - 1.0) > 1e-7 for g in gains)
    use_pedestal = any(abs(p) > 1e-7 for p in pedestals)
    if not use_gain and not use_pedestal:
        return None
    return (
        flex.double(gains if use_gain else [1.0] * len(gains)),
        flex.double(pedestals if use_pedestal else [0.0] * len(pedestals)),
    )


class _FrameReader:
    """
    The image and mask of a frame, as Task reads them. Picklable, so that the
    frames can be read in other processes.
    """

    def __init__(self, imageset, raw, lazy_trusted, static_mask, lookup_mask):
        self.imageset = imageset
        self.raw = raw
        self.lazy_trusted = lazy_trusted
        self.static_mask = static_mask
        self.lookup_mask = lookup_mask
        self._local = threading.local()
        self._mask_pool = ArrayPool()

    def __getstate__(self):
        state = self.__dict__.copy()
        del state["_local"]
        del state["_mask_pool"]
        return state

    def __setstate__(self, state):
        self.__dict__.update(state)
        self._local = threading.local()
        self._mask_pool = ArrayPool()

    def _mask_without_trusted_range(self, i):
        """imageset.get_mask_without_trusted_range(i), without holding the GIL
        while the mask is made (from this thread's own copies of the models)"""
        imageset = self.imageset
        if not isinstance(imageset, ImageSequence):
            return imageset.get_mask_without_trusted_range(i)
        local = self._local
        models = getattr(local, "models", None)
        if models is None:
            models = local.models = pickle.loads(
                pickle.dumps(
                    (
                        imageset.masker(),
                        imageset.get_detector(),
                        imageset.get_scan(),
                        imageset.get_static_mask(),
                    )
                )
            )
        # (reused arrays: a new mask costs page faults; see ArrayPool)
        mask = tuple(
            flumpy.from_numpy(self._mask_pool.empty(m.all(), bool)) for m in models[3]
        )
        sequence_mask_nogil(*models[:3], i, models[3], mask)
        return mask

    def __call__(self, i):
        imageset = self.imageset
        image = imageset.get_raw_data(i) if self.raw else imageset.get_corrected_data(i)
        if imageset.is_marked_for_rejection(i):
            mask = tuple(flex.bool(im.accessor(), False) for im in image)
        elif self.static_mask is not None:
            mask = self.static_mask
        else:
            if self.lazy_trusted:
                mask = self._mask_without_trusted_range(i)
            else:
                mask = imageset.get_mask(i)
            if self.lookup_mask is not None:
                assert len(mask) == len(self.lookup_mask), (
                    "Mask/Image are incorrect size %d %d"
                    % (
                        len(mask),
                        len(self.lookup_mask),
                    )
                )
                mask = tuple(m1 & m2 for m1, m2 in zip(self.lookup_mask, mask))
        return image, mask


_EXTRACT_THREADS = int(os.environ.get("EXP48_THR_EXTRACT_THREADS", "0"))
_NOWORK = bool(os.environ.get("EXP48_THR_NOWORK"))
_THR_BATCH = int(os.environ.get("EXP48_THR_BATCH", "2000"))


class _ThreadCopies:
    """
    Copies of one object, one for each thread using it at a time, kept for
    later use: pickles that refer to the object load with a free copy instead
    of a new one. Only the copies of the most recent object are kept.
    """

    _current = None

    @classmethod
    def of(cls, obj):
        if cls._current is None or cls._current.obj is not obj:
            cls._current = cls(obj)
        return cls._current

    def __init__(self, obj):
        import threading

        self.obj = obj
        self.state = None
        if obj is not None:
            self.state = pickle.dumps(obj, protocol=pickle.HIGHEST_PROTOCOL)
        self.free = []
        self.used = []
        self.lock = threading.Lock()

    def dumps(self, obj):
        import io

        buf = io.BytesIO()
        pickler = pickle.Pickler(buf, protocol=pickle.HIGHEST_PROTOCOL)
        if self.obj is not None:
            pickler.persistent_id = lambda o: "shared" if o is self.obj else None
        pickler.dump(obj)
        return buf.getvalue()

    def loads(self, data):
        import io

        copies = []

        def persistent_load(pid):
            assert pid == "shared"
            if not copies:
                with self.lock:
                    copy_ = self.free.pop() if self.free else None
                if copy_ is None:
                    copy_ = pickle.loads(self.state)
                with self.lock:
                    self.used.append(copy_)
                copies.append(copy_)
            return copies[0]

        unpickler = pickle.Unpickler(io.BytesIO(data))
        unpickler.persistent_load = persistent_load
        return unpickler.load()

    def release(self):
        """Make the copies in use free again; when no thread uses them"""
        with self.lock:
            self.free.extend(self.used)
            self.used = []


def _thread_time():
    import time as _t

    return _t.thread_time()


def _process_threaded(processor, executor, read, nframes, nthreads, group=8):
    """
    exp48: the frame loop of Task, with threads (integration.mp.threads).

    The images are read ahead on reader threads. The main thread copies each
    image's pixels into the shoeboxes (without the GIL), then hands the
    reflections completed on that frame, in batches, to worker threads; a
    worker processes its batch with its own copy of the executor, whose
    algorithms release the GIL. Each batch owns its shoeboxes while it is
    processed. Batches are put back, and for profile modelling added to the
    reference profiles, in the order the serial loop processes them, so the
    results do not depend on the number of threads.

    :returns: The time spent waiting for images
    """
    import threading
    from concurrent.futures import ThreadPoolExecutor

    ordered = getattr(executor, "process_ordered", None)
    method = "process_independent" if ordered is not None else "process"

    # a copy of the executor for each worker thread: the algorithms share no
    # models (whose arrays have non-thread-safe reference counts) across threads.
    # The experiment list is the same in every pass (and costs most to copy), so
    # each thread's copy of it is kept for later passes
    shared = _ThreadCopies.of(getattr(executor, "experiments", None))
    state = shared.dumps(executor)
    local = threading.local()

    release = not processor.save()

    wprof = collections.Counter() if os.environ.get("EXP48_THR_PROF") else None

    def work(frame, batch):
        if wprof is not None:
            w0, c0 = time(), _thread_time()
        if not hasattr(local, "executor"):
            local.executor = shared.loads(state)
            if wprof is not None:
                wprof["loads"] += time() - w0
        result = None
        if not _NOWORK:
            result = getattr(local.executor, method)(frame, batch)
        if release and ordered is None:
            release_shoeboxes(batch)
        if wprof is not None:
            wprof["wall"] += time() - w0
            wprof["cpu"] += _thread_time() - c0
            wprof["n"] += 1
        return result

    if os.environ.get("EXP48_THR_SWITCH"):
        import sys

        sys.setswitchinterval(float(os.environ["EXP48_THR_SWITCH"]))
    group = max(1, int(os.environ.get("EXP48_THR_GROUP", group)))
    extract_threads = _EXTRACT_THREADS or min(8, nthreads)
    nreaders = int(os.environ.get("EXP48_THR_READERS", max(1, min(4, nthreads // 4))))
    lookahead = 2 * nreaders + group
    nworkers = max(1, int(os.environ.get("EXP48_THR_WORKERS", nthreads)))
    # The shoeboxes in flight are at most about (nworkers + 4) batches
    max_pending = nworkers + 4
    batch_bytes = int(float(os.environ.get("EXP48_THR_BATCH_MB", 256)) * 2**20)
    read_time = 0.0
    pending = collections.deque()

    tm = collections.Counter()
    loop_start = time()

    # An executor's ordered step may keep batches back (returning a list
    # rather than None): it later returns them, each with a task to run on a
    # worker thread before the batch is put back
    deferred = {}
    followups = collections.deque()

    def finish(wait_all):
        """Put back the batches at the head of the queue that are done (or
        all of them), in order, with one call"""
        done = []
        while pending and (
            wait_all or pending[0][3].done() or len(pending) > max_pending
        ):
            frame, ind, batch, future = pending.popleft()
            t0 = time()
            result = future.result()
            t1 = time()
            follow = None
            if ordered is not None and not _NOWORK:
                follow = ordered(frame, batch, result)
            del result
            if follow is None:
                done.append((ind, batch))
            else:
                deferred[id(batch)] = (ind, batch)
                for item, task in follow:
                    followups.append((*deferred.pop(id(item)), workers.submit(task)))
            tm["wait"] += t1 - t0
            tm["ordered"] += time() - t1
        while followups and (wait_all or followups[0][2].done()):
            ind, batch, future = followups.popleft()
            t0 = time()
            future.result()
            tm["wait"] += time() - t0
            done.append((ind, batch))
        if done:
            t0 = time()
            processor.put_many(done)
            tm["put"] += time() - t0

    # Reader processes, forked before any threads are started; reader
    # threads if the images cannot be passed through shared memory
    stream = None
    nprocs = int(os.environ.get("EXP48_THR_READER_PROCS", 0))
    if nprocs > 0 and nframes > 1:
        from dials.algorithms.integration.image_stream import ForkedImageStream

        try:
            stream = ForkedImageStream(read, nframes, nprocs)
        except (KeyError, AssertionError, pickle.PicklingError) as e:
            logger.debug("Not reading images in processes: %s", e)
    if stream is not None:
        nreaders = 0
        lookahead = 0
        logger.debug("Reading images with %d processes", nprocs)

    with (
        ThreadPoolExecutor(max(1, nreaders), thread_name_prefix="read") as readers,
        ThreadPoolExecutor(nworkers, thread_name_prefix="integrate") as workers,
    ):
        images = collections.deque(
            readers.submit(read, i) for i in range(min(lookahead, nframes))
        )
        try:

            def read_group(i, g):
                """The images of frames i to i + g - 1"""
                group_images = []
                for j in range(i, i + g):
                    st = time()
                    if stream is not None:
                        image, mask = stream.get(j)
                    else:
                        image, mask = images.popleft().result()
                    tm["read"] += time() - st
                    if stream is None and j + lookahead < nframes:
                        images.append(readers.submit(read, j + lookahead))
                    group_images.append(make_image(image, mask))
                return group_images

            # A pipeline: while the pixels of a group of frames are copied
            # into the shoeboxes (in C++, on the pool), the reflections
            # completed by the previous group are handed to the workers and
            # the processed batches put back
            g = min(group, nframes)
            current = read_group(0, g)
            frame = processor.frame() + g - 1
            processor.next_start(current, extract_threads, _THR_BATCH, batch_bytes)
            i = g
            while current is not None:
                t0 = time()
                batches = processor.next_wait_take()
                tm["extract+take wait"] += time() - t0
                batch_frame = frame
                current = None
                if i < nframes:
                    g = min(group, nframes - i)
                    current = read_group(i, g)
                    frame += g
                    processor.next_start(
                        current, extract_threads, _THR_BATCH, batch_bytes
                    )
                    i += g
                t0 = time()
                for ind, batch in batches:
                    pending.append(
                        (
                            batch_frame,
                            ind,
                            batch,
                            workers.submit(work, batch_frame, batch),
                        )
                    )
                tm["submit"] += time() - t0
                del batches
                finish(False)
            finish(True)
            assert not deferred, "batches kept back by the executor"
        finally:
            for future in images:
                future.cancel()
            for item in pending:
                item[3].cancel()
            for item in followups:
                item[2].cancel()
            if stream is not None:
                stream.close()
    # the workers have finished: their copies can be used by the next pass
    shared.release()
    try:
        from dxtbx.format._bslz4_direct import release_pool
    except ImportError:
        pass
    else:
        release_pool()
    read_time = tm.pop("read", 0.0)
    logger.info(
        " Threaded loop %.2f s wall (main thread): read wait %.2f s, %s",
        time() - loop_start,
        read_time,
        ", ".join(f"{k} {v:.2f} s" for k, v in sorted(tm.items())),
    )
    logger.info(
        " C++ wall: extract %.2f s, take %.2f s, put %.2f s",
        processor.wall_extract,
        processor.wall_take,
        processor.wall_put,
    )
    logger.info(
        " C++ parts: take prep %.2f copy %.2f dealloc %.2f; put prep %.2f copy %.2f",
        *processor.wall_parts()[:5],
    )
    if wprof:
        logger.info(
            " workers: %d batches, wall %.1f s, thread cpu %.1f s, loads %.1f s",
            wprof["n"],
            wprof["wall"],
            wprof["cpu"],
            wprof["loads"],
        )
    if os.environ.get("EXP48_THR_MI"):
        _log_malloc("end of threaded loop")
    return read_time


def _log_malloc(what):
    """exp48 diagnostic: heap use, then the same after malloc_trim"""
    import ctypes

    class _MI(ctypes.Structure):
        _fields_ = [
            (n, ctypes.c_size_t)
            for n in (
                "arena ordblks smblks hblks hblkhd usmblks fsmblks uordblks"
                " fordblks keepcost"
            ).split()
        ]

    libc = ctypes.CDLL("libc.so.6")
    libc.mallinfo2.restype = _MI

    def rss():
        with open("/proc/self/status") as f:
            return int(f.read().split("VmRSS:")[1].split()[0]) / 1e6

    mi = libc.mallinfo2()
    r0 = rss()
    libc.malloc_trim(0)
    logger.info(
        " %s: rss %.2f GB (%.2f after trim), arena %.2f GB used %.2f free %.2f"
        " mmap %.2f",
        what,
        r0,
        rss(),
        mi.arena / 1e9,
        mi.uordblks / 1e9,
        mi.fordblks / 1e9,
        mi.hblkhd / 1e9,
    )


class Task:
    """
    A class to perform a processing task.
    """

    def __init__(self, index, job, experiments, reflections, params, executor=None):
        """
        Initialise the task.

        :param index: The index of the processing job
        :param experiments: The list of experiments
        :param reflections: The list of reflections
        :param params: The processing parameters
        :param job: The frames to integrate
        :param flatten: Flatten the shoeboxes
        :param executor: The executor class
        """
        assert executor is not None, "No executor given"
        assert len(reflections) > 0, "Zero reflections given"
        self.index = index
        self.job = job
        self.experiments = experiments
        self.reflections = reflections
        self.params = params
        self.executor = executor

    def __call__(self):
        """
        Do the processing.

        :return: The processed data
        """
        # Get the start time
        start_time = time()

        # Set the global process ID
        job.index = self.index

        # Check all reflections have same imageset and get it
        exp_id = list(set(self.reflections["id"]))
        imageset = self.experiments[exp_id[0]].imageset
        for i in exp_id[1:]:
            assert self.experiments[i].imageset == imageset, (
                "Task can only handle 1 imageset"
            )

        # Get the sub imageset
        frame0, frame1 = self.job

        try:
            allowed_range = imageset.get_array_range()
        except Exception:
            allowed_range = 0, len(imageset)

        try:
            # range increasing
            assert frame0 < frame1

            # within an increasing range
            assert allowed_range[1] > allowed_range[0]

            # we are processing data which is within range
            assert frame0 >= allowed_range[0]
            assert frame1 <= allowed_range[1]

            # I am 99% sure this is implied by all the code above
            assert (frame1 - frame0) <= len(imageset)
            if len(imageset) > 1:
                # Slice imageset as a 0-based array
                index0 = frame0 - allowed_range[0]
                index1 = frame1 - allowed_range[0]
                imageset = imageset[index0:index1]
        except Exception as e:
            raise RuntimeError(f"Programmer Error: bad array range: {e}")

        try:
            frame0, frame1 = imageset.get_array_range()
        except Exception:
            frame0, frame1 = (0, len(imageset))

        self.executor.initialize(frame0, frame1, self.reflections)

        # Set the shoeboxes (don't allocate)
        self.reflections["shoebox"] = flex.shoebox(
            self.reflections["panel"],
            self.reflections["bbox"],
            allocate=False,
            flatten=self.params.shoebox.flatten,
        )

        # Create the processor. With threads, the shoeboxes being filled are
        # those of one block, so they are not compressed.
        threaded = self.params.mp.threads and getattr(
            self.executor, "threadable", False
        )
        processor = ShoeboxProcessor(
            self.reflections,
            len(imageset.get_detector()),
            frame0,
            frame1,
            self.params.debug.output,
            self.params.shoebox.compress and not threaded,
        )

        # Skip converting int data to double if not necessary
        raw = (
            not imageset.get_gain(0)
            and not imageset.get_pedestal(0)
            and isinstance(imageset.get_raw_data(0)[0], flex.int)
        )
        # exp48: per-panel constant gain/pedestal (no external maps, as for
        # CCDs with a panel gain) is applied to the shoebox pixels as they are
        # copied, the same arithmetic as get_corrected_data on whole images
        gain_pedestal = None
        if (
            not raw
            and not os.environ.get("EXP48_NO_RAW_GAIN")
            and isinstance(imageset, ImageSequence)
            and imageset.external_lookup.gain.data.empty()
            and imageset.external_lookup.pedestal.data.empty()
            and isinstance(imageset.get_raw_data(0)[0], flex.int)
        ):
            gain_pedestal = _panel_gain_pedestal(imageset.get_detector())
            raw = gain_pedestal is not None

        # exp48: with raw data the trusted range is applied to the shoebox
        # pixels as they are copied, instead of to every pixel of the image.
        # Without a per-image masker the mask is then the static mask, built
        # once; with one, the mask is computed per image without the range.
        static_mask = None
        lazy_trusted = raw and isinstance(imageset, ImageSequence)
        if lazy_trusted:
            if not imageset.has_dynamic_mask():
                static_mask = imageset.get_static_mask()
                if self.params.lookup.mask is not None:
                    assert len(static_mask) == len(self.params.lookup.mask)
                    static_mask = tuple(
                        m1 & m2 for m1, m2 in zip(self.params.lookup.mask, static_mask)
                    )
            trusted = [p.get_trusted_range() for p in imageset.get_detector()]
            processor.set_trusted_range(
                flex.double(t[0] for t in trusted), flex.double(t[1] for t in trusted)
            )
        if gain_pedestal is not None:
            processor.set_gain_pedestal(*gain_pedestal)

        read = _FrameReader(
            imageset, raw, lazy_trusted, static_mask, self.params.lookup.mask
        )

        # Loop through the imageset, extract pixels and process reflections
        if threaded:
            read_time = _process_threaded(
                processor,
                self.executor,
                read,
                len(imageset),
                self.params.mp.nproc,
                group=1 if self.params.shoebox.flatten else 8,
            )
        else:
            read_time = 0.0
            for i in range(len(imageset)):
                st = time()
                image, mask = read(i)
                read_time += time() - st
                processor.next(make_image(image, mask), self.executor)
                del image
                del mask
        assert processor.finished(), "Data processor is not finished"
        if processor.compressed():
            logger.debug(
                "Peak memory for compressed shoeboxes: %.1f MB",
                processor.max_compressed_bytes() / 1e6,
            )

        # Optionally save the shoeboxes
        if self.params.debug.output and self.params.debug.separate_files:
            output = self.reflections
            if self.params.debug.select is not None:
                output = output.select(self.params.debug.select(output))
            if self.params.debug.split_experiments:
                output = output.split_by_experiment_id()
                for table in output:
                    i = table["id"][0]
                    table.as_file("shoeboxes_%d_%d.refl" % (self.index, i))
            else:
                output.as_file("shoeboxes_%d.refl" % self.index)

        # Delete the shoeboxes
        if self.params.debug.separate_files or not self.params.debug.output:
            del self.reflections["shoebox"]

        # Finalize the executor
        self.executor.finalize()

        # Return the result
        return dials.algorithms.integration.Result(
            index=self.index,
            reflections=self.reflections,
            data=self.executor.data(),
            read_time=read_time,
            extract_time=processor.extract_time(),
            process_time=processor.process_time(),
            total_time=time() - start_time,
        )


class _Manager:
    """
    A class to manage processing book-keeping
    """

    def __init__(self, experiments, reflections, params):
        """
        Initialise the manager.

        :param experiments: The list of experiments
        :param reflections: The list of reflections
        :param params: The phil parameters
        """

        # Initialise the callbacks
        self.executor = None

        # Save some data
        self.experiments = experiments
        self.reflections = reflections

        # Other data
        self.data = {}

        # Save some parameters
        self.params = params

        # Set the finalized flag to False
        self.finalized = False

        # Initialise the timing information
        self.time = dials.algorithms.integration.TimingInfo()

    def initialize(self):
        """
        Initialise the processing
        """
        # Get the start time
        start_time = time()

        # Ensure the reflections contain bounding boxes
        assert "bbox" in self.reflections, "Reflections have no bbox"

        if self.params.mp.nproc is libtbx.Auto:
            self.params.mp.nproc = CPU_COUNT
            logger.info(f"Setting nproc={self.params.mp.nproc}")

        # Compute the block size and processors
        self.compute_jobs()
        self.split_reflections()
        self.compute_processors()

        # Create the reflection manager
        self.manager = ReflectionManager(self.jobs, self.reflections)

        # Set the initialization time
        self.time.initialize = time() - start_time

    def task(self, index):
        """
        Get a task.
        """
        job = self.manager.job(index)
        frames = job.frames()
        expr_id = job.expr()
        assert expr_id[1] > expr_id[0], "Invalid experiment id"
        assert expr_id[0] >= 0, "Invalid experiment id"
        assert expr_id[1] <= len(self.experiments), "Invalid experiment id"
        experiments = self.experiments  # [expr_id[0]:expr_id[1]]
        reflections = self.manager.split(index)
        if len(reflections) == 0:
            logger.warning("No reflections in job %d ***", index)
            task = NullTask(index=index, reflections=reflections)
        else:
            task = Task(
                index=index,
                job=frames,
                experiments=experiments,
                reflections=reflections,
                params=self.params,
                executor=self.executor,
            )
        return task

    def tasks(self):
        """
        Iterate through the tasks.
        """
        for i in range(len(self)):
            yield self.task(i)

    def accumulate(self, result):
        """Accumulate the results."""
        self.data[result.index] = result.data
        self.manager.accumulate(result.index, result.reflections)
        self.time.read += result.read_time
        self.time.extract += result.extract_time
        self.time.process += result.process_time
        self.time.total += result.total_time

    def finalize(self):
        """
        Finalize the processing and finish.
        """
        # Get the start time
        start_time = time()

        # Check manager is finished
        assert self.manager.finished(), "Manager is not finished"

        # Update the time and finalized flag
        self.time.finalize = time() - start_time
        self.finalized = True

    def result(self):
        """
        Return the result.

        :return: The result
        """
        assert self.finalized, "Manager is not finalized"
        return self.manager.data(), self.data

    def finished(self):
        """
        Return if all tasks have finished.

        :return: True/False all tasks have finished
        """
        return self.finalized and self.manager.finished()

    def __len__(self):
        """
        Return the number of tasks.

        :return: the number of tasks
        """
        return len(self.manager)

    def compute_jobs(self):
        """
        Sets up a JobList() object in self.jobs
        """

        if self.params.mp.threads:
            # one job per sweep: the threads share its images
            self.params.block.size = None
        if self.params.block.size == libtbx.Auto:
            if (
                self.params.mp.nproc * self.params.mp.njobs == 1
                and not self.params.debug.output
                and not self.params.block.force
            ):
                self.params.block.size = None

        # calculate the block overlap based on the size of bboxes in the data
        # calculate once here rather than repeated in the loop below
        block_overlap = 0
        if self.params.block.size is not None:
            assert self.params.block.threshold > 0, "Threshold must be > 0"
            assert self.params.block.threshold <= 1.0, "Threshold must be < 1"
            # exp48: numpy instead of a Python list of every bbox
            bbox = self.reflections["bbox"].as_int().as_numpy_array().reshape(-1, 6)
            frames_per_refl = np.sort(bbox[:, 5] - bbox[:, 4])
            cutoff = int(self.params.block.threshold * len(frames_per_refl))
            block_overlap = int(frames_per_refl[cutoff])

        groups = itertools.groupby(
            range(len(self.experiments)),
            lambda x: (id(self.experiments[x].imageset), id(self.experiments[x].scan)),
        )
        self.jobs = JobList()
        for key, indices in groups:
            indices = list(indices)
            i0 = indices[0]
            i1 = indices[-1] + 1
            expr = self.experiments[i0]
            scan = expr.scan
            imgs = expr.imageset
            array_range = (0, len(imgs))
            if scan is not None:
                assert len(imgs) >= len(scan), "Invalid scan range"
                array_range = scan.get_array_range()

            if self.params.block.size is None:
                block_size_frames = array_range[1] - array_range[0]
            elif self.params.block.size == libtbx.Auto:
                # auto determine based on nframes and overlap
                nframes = array_range[1] - array_range[0]
                nblocks = self.params.mp.nproc * self.params.mp.njobs
                # want data to be split into n blocks with overlaps
                # i.e. [x, overlap, y, overlap, y, overlap, ....,y,  overlap, x]
                # blocks are x + overlap, or overlap + y + overlap.
                x = (nframes - block_overlap) / nblocks
                block_size = int(math.ceil(x + block_overlap))
                # increase the block size to be at least twice the overlap, in
                # case the overlap is large e.g. if high mosaicity.
                block_size_frames = max(block_size, 2 * block_overlap)
            elif self.params.block.units == "radians":
                _, dphi = scan.get_oscillation(deg=False)
                block_size_frames = int(math.ceil(self.params.block.size / dphi))
                # if the specified block size is lower than the overlap,
                # reduce the overlap to be half of the block size.
                block_overlap = min(block_overlap, int(block_size_frames // 2))
            elif self.params.block.units == "degrees":
                _, dphi = scan.get_oscillation()
                block_size_frames = int(math.ceil(self.params.block.size / dphi))
                # if the specified block size is lower than the overlap,
                # reduce the overlap to be half of the block size.
                block_overlap = min(block_overlap, int(block_size_frames // 2))
            elif self.params.block.units == "frames":
                block_size_frames = int(math.ceil(self.params.block.size))
                block_overlap = min(block_overlap, int(block_size_frames // 2))
            else:
                raise RuntimeError(
                    f"Unknown block_size units {self.params.block.units!r}"
                )
            self.jobs.add(
                (i0, i1),
                array_range,
                block_size_frames,
                block_overlap,
            )
        assert len(self.jobs) > 0, "Invalid number of jobs"

    def split_reflections(self):
        """
        Split the reflections into partials or over job boundaries
        """

        # Optionally split the reflection table into partials, otherwise,
        # split over job boundaries
        if self.params.shoebox.partials:
            num_full = len(self.reflections)
            self.reflections.split_partials()
            num_partial = len(self.reflections)
            assert num_partial >= num_full, "Invalid number of partials"
            if num_partial > num_full:
                logger.info(
                    " Split %d reflections into %d partial reflections\n",
                    num_full,
                    num_partial,
                )
        else:
            num_full = len(self.reflections)
            self.jobs.split(self.reflections)
            num_partial = len(self.reflections)
            assert num_partial >= num_full, "Invalid number of partials"
            if num_partial > num_full:
                num_split = num_partial - num_full
                logger.info(
                    " Split %d reflections overlapping job boundaries\n", num_split
                )

        # Compute the partiality
        self.reflections.compute_partiality(self.experiments)

    def compute_processors(self):
        """
        Compute the number of processors
        """

        # Obtain information about system memory
        available_memory = MEMORY_LIMIT
        available_limit = available_memory
        if self.params.block.max_memory_usage is not None:
            available_limit *= self.params.block.max_memory_usage

        # Get the maximum shoebox memory to estimate memory use for one process,
        # including any columns the executor adds to the reflection table
        required_shoebox_memory = flex.max(
            self.jobs.shoebox_memory(
                self.reflections,
                self.params.shoebox.flatten,
                getattr(self.executor, "bytes_per_reflection", 0),
                self.params.shoebox.compress,
            )
        )

        # The imageset caches the last raw frame (4-byte int) and a double copy
        # of it, and each frame comes with a bool mask
        detector_pixels = max(
            (
                sum(p.get_image_size()[0] * p.get_image_size()[1] for p in detector)
                for detector in self.experiments.detectors()
            ),
            default=0,
        )
        required_image_memory = detector_pixels * (4 + 8 + 1)

        # Get the current memory usage
        current_memory_usage = psutil.Process(os.getpid()).memory_info().rss

        memory_required_per_process = (
            required_shoebox_memory + required_image_memory + current_memory_usage
        )
        self.memory_required_per_process = memory_required_per_process

        # Compile a memory report
        report = ["Memory situation report:"]

        def _report(description, numbytes):
            report.append(f"  {description:<50}: {numbytes / 1e6:5.1f} MB")

        _report("Available system memory", available_memory)
        _report("Maximum memory for processing", available_limit)
        _report("Current memory usage", current_memory_usage)
        _report("Memory required for shoeboxes", required_shoebox_memory)
        _report("Memory required for images", required_image_memory)
        _report("Memory required per process", memory_required_per_process)

        output_level = logging.INFO

        # Limit the number of parallel processes by amount of available memory
        if (
            self.params.mp.method == "multiprocessing"
            and self.params.mp.nproc > 1
            and not self.params.mp.threads
            and self.params.block.max_memory_usage is not None
        ):
            # Compute expected memory usage and warn if not enough
            njobs = available_limit / memory_required_per_process
            if njobs >= self.params.mp.nproc:
                # There is enough memory. Take no action
                pass
            elif njobs >= 1:
                # There is enough memory to run, but not as many processes as requested
                output_level = logging.WARNING
                report.append(
                    f"Reducing number of processes from {self.params.mp.nproc} to "
                    f"{int(njobs)} due to memory constraints."
                )
                self.params.mp.nproc = int(njobs)
            else:
                # There is not enough memory to run
                output_level = logging.ERROR

        report.append("")
        logger.log(output_level, "\n".join(report))

        if output_level >= logging.ERROR:
            raise MemoryError(
                """
          Not enough memory to run integration jobs.  This could be caused by a
          highly mosaic crystal model.  Possible solutions include increasing the
          percentage of memory allowed for shoeboxes or decreasing the block size.
          The average shoebox size is %d x %d pixels x %d images - is your crystal
          really this mosaic?
          """
                % _average_bbox_size(self.reflections)
            )

    def summary(self):
        """
        Get a summary of the processing
        """
        # Compute the task table
        if self.experiments.all_stills():
            rows = [["#", "Group", "Frame From", "Frame To", "# Reflections"]]
            for i in range(len(self)):
                job = self.manager.job(i)
                group = job.index()
                f0, f1 = job.frames()
                n = self.manager.num_reflections(i)
                rows.append([str(i), str(group), str(f0), str(f1), str(n)])
        elif self.experiments.all_sequences():
            rows = [
                [
                    "#",
                    "Group",
                    "Frame From",
                    "Frame To",
                    "Angle From",
                    "Angle To",
                    "# Reflections",
                ]
            ]
            for i in range(len(self)):
                job = self.manager.job(i)
                group = job.index()
                expr = job.expr()
                f0, f1 = job.frames()
                scan = self.experiments[expr[0]].scan
                p0 = scan.get_angle_from_array_index(f0)
                p1 = scan.get_angle_from_array_index(f1)
                n = self.manager.num_reflections(i)
                rows.append(
                    [str(i), str(group), str(f0 + 1), str(f1), str(p0), str(p1), str(n)]
                )
        else:
            raise RuntimeError("Experiments must be all sequences or all stills")

        # The job table
        task_table = tabulate(rows, headers="firstrow")

        # The format string
        if self.params.block.size is None:
            block_size = "auto"
        else:
            block_size = str(self.params.block.size)
        return (
            "Processing reflections in the following blocks of images:\n\n"
            " block_size: {} {}\n\n{}\n"
        ).format(
            block_size,
            "" if block_size in ("auto", "Auto") else self.params.block.units,
            task_table,
        )


class Processor3D(_ProcessorRot):
    """Top level processor for 3D processing."""

    def __init__(self, experiments, reflections, params):
        """Initialise the manager and the processor."""

        # Set some parameters
        params.shoebox.partials = False
        params.shoebox.flatten = False

        # Create the processing manager
        manager = _Manager(experiments, reflections, params)

        # Initialise the processor
        super().__init__(experiments, manager)


class ProcessorFlat3D(_ProcessorRot):
    """Top level processor for flat 3D processing."""

    def __init__(self, experiments, reflections, params):
        """Initialise the manager and the processor."""

        # Set some parameters
        params.shoebox.flatten = True
        params.shoebox.partials = False

        # Create the processing manager
        manager = _Manager(experiments, reflections, params)

        # Initialise the processor
        super().__init__(experiments, manager)


class Processor2D(_ProcessorRot):
    """Top level processor for 2D processing."""

    def __init__(self, experiments, reflections, params):
        """Initialise the manager and the processor."""

        # Set some parameters
        params.shoebox.partials = True

        # Create the processing manager
        manager = _Manager(experiments, reflections, params)

        # Initialise the processor
        super().__init__(experiments, manager)


class ProcessorSingle2D(_ProcessorRot):
    """Top level processor for still image processing."""

    def __init__(self, experiments, reflections, params):
        """Initialise the manager and the processor."""

        # Set some of the parameters
        params.block.size = 1
        params.block.units = "frames"
        params.shoebox.partials = True
        params.shoebox.flatten = False

        # Create the processing manager
        manager = _Manager(experiments, reflections, params)

        # Initialise the processor
        super().__init__(experiments, manager)


class ProcessorStills(_Processor):
    """Top level processor for still image processing."""

    def __init__(self, experiments, reflections, params):
        """Initialise the manager and the processor."""

        # Set some parameters
        params.block.size = 1
        params.block.units = "frames"
        params.shoebox.partials = False
        params.shoebox.flatten = False
        # the threaded rotation path is not for stills
        params.mp.threads = False

        # Ensure we have the correct type of data
        if not experiments.all_stills():
            raise RuntimeError(
                """
        An inappropriate processing algorithm may have been selected!
         Trying to perform stills processing when not all experiments
         are indicated as stills experiments.
      """
            )

        # Create the processing manager
        manager = _Manager(experiments, reflections, params)

        # Initialise the processor
        super().__init__(manager)


def build_processor(Class, experiments, reflections, params=None):
    """
    A function to simplify building the processor

    :param Class: The input class
    :param experiments: The input experiments
    :param reflections: The reflections
    :param params: Optional input parameters
    """
    _params = Parameters()
    if params is not None:
        _params.update(params)

    return Class(experiments, reflections, _params)
