from __future__ import annotations

import logging
import os as _os


def _tune_process_runtime():
    """exp48: process-wide runtime settings, applied before any extension
    module starts OpenMP or makes big allocations. DIALS_NO_RUNTIME_TUNING=1
    turns them off.

    OMP_WAIT_POLICY=PASSIVE: idle OpenMP workers sleep instead of spinning
    between parallel regions. Most steps are Python-bound between short
    parallel regions, so the spinning only burned CPU (8BXT merge: half of
    all cycles in gomp barrier waits; user time -45% to -75%, same wall).

    malloc: never use mmap for large blocks, and keep freed memory in the
    heap. Every large flex array otherwise is a fresh mmap that the kernel
    zero-fills page by page and unmaps on free; on a busy, fragmented host
    that page-fault work dominated (8BXT integrate sys 470-700 s -> 20 s,
    wall 39-51 s -> 22 s). Costs some peak RSS (+7% to +25%)."""
    if _os.environ.get("DIALS_NO_RUNTIME_TUNING"):
        return
    _os.environ.setdefault("OMP_WAIT_POLICY", "PASSIVE")
    # numpy madvise(MADV_HUGEPAGE)s every large array. On a host with
    # fragmented memory each fault then stalls in direct compaction (8BXT
    # scale 51 -> 28 s, 36GK scale 125 -> 97 s with this off).
    _os.environ.setdefault("NUMPY_MADVISE_HUGEPAGE", "0")
    try:
        import numpy._core.multiarray as _ma
    except ImportError:
        _ma = None
    if _ma is not None and hasattr(_ma, "_set_madvise_hugepage"):
        _ma._set_madvise_hugepage(_os.environ["NUMPY_MADVISE_HUGEPAGE"] != "0")
    if not _os.sys.platform.startswith("linux"):
        return
    try:
        import ctypes

        libc = ctypes.CDLL(None)
        # (mallopt parameter, value, glibc env var that overrides it). The
        # values are C ints. Trim threshold 0: give freed heap top back at
        # once, so forked workers do not copy-on-write a retained parent heap
        # (6NKQ integrate: 127M minor faults vs 296M with no trimming).
        for param, value, env in (
            (-4, 0, "MALLOC_MMAP_MAX_"),
            (-1, 0, "MALLOC_TRIM_THRESHOLD_"),
            (-2, 64 << 20, "MALLOC_TOP_PAD_"),
        ):
            if env not in _os.environ:
                libc.mallopt(param, value)
    except (OSError, AttributeError):
        pass


_tune_process_runtime()


_WORKER_TUNED = False


def retain_freed_memory_in_worker():
    """exp48: call in a forked worker process. The parent gives freed heap
    back at once (trim threshold 0, above) so that workers do not copy a
    retained parent heap; but a worker that then gives back each freed
    block faults it in again for the next one (6NKQ integrate: 97M minor
    faults, 340 s sys). Let workers keep up to EXP48_WORKER_TRIM_MB (default
    1024) of free heap top."""
    global _WORKER_TUNED
    if _WORKER_TUNED:
        return
    _WORKER_TUNED = True
    if _os.environ.get("DIALS_NO_RUNTIME_TUNING"):
        return
    if "MALLOC_TRIM_THRESHOLD_" in _os.environ:
        return
    if not _os.sys.platform.startswith("linux"):
        return
    mb = int(_os.environ.get("EXP48_WORKER_TRIM_MB", "1024"))
    try:
        import ctypes

        ctypes.CDLL(None).mallopt(-1, min(mb, 2047) << 20)
    except (OSError, AttributeError):
        pass


def release_freed_memory():
    """exp48: collect reference cycles and return free heap pages to the
    system (glibc malloc_trim). With mmap off (above), the heap keeps the
    pages of freed arrays, and a later allocation larger than any one hole
    grows the heap instead: after a big object goes, call this before making
    another (6NKQ dials.scale, scaler then joint table: peak 14.0 -> 10.5 GB)."""
    import gc

    gc.collect()
    if _os.environ.get("DIALS_NO_RUNTIME_TUNING"):
        return
    if not _os.sys.platform.startswith("linux"):
        return
    try:
        import ctypes

        ctypes.CDLL(None).malloc_trim(0)
    except (OSError, AttributeError):
        pass

# Intercept easy_mp exceptions to extract stack traces before they are lost at
# the libtbx process boundary/the easy_mp API. In the case of a subprocess
# crash we print the subprocess stack trace, which will be most useful for
# debugging parallelized sections of DIALS code.
import libtbx.scheduling.stacktrace as _lss

logging.getLogger("dials").addHandler(logging.NullHandler())


def _stacktrace_tracer(error, trace, intercepted_call=_lss.set_last_exception):
    """Intercepts and prints ephemeral stacktraces."""
    if error and trace:
        logging.getLogger("dials").error(
            "\n\neasy_mp crash detected; subprocess trace: ----\n%s%s\n%s\n\n",
            "".join(trace),
            error,
            "-" * 46,
        )
    return intercepted_call(error, trace)


if _lss.set_last_exception.__doc__ != _stacktrace_tracer.__doc__:
    # ensure function is only redirected once
    _lss.set_last_exception = _stacktrace_tracer


def _claim_openmp_before_fork():
    """exp48: a forked child never starts an OpenMP thread pool.

    scitbx::omp_fork_safe() lets the first process to ask own OpenMP and makes
    forks of it run serially. If the parent had not asked yet, each forked
    worker became an owner and started a full thread team: N workers x N
    threads. The parent now claims ownership just before any fork."""
    import os

    os.environ.setdefault("SCITBX_OMP_OWNER_PID", str(os.getpid()))


if hasattr(__import__("os"), "register_at_fork"):
    __import__("os").register_at_fork(before=_claim_openmp_before_fork)
