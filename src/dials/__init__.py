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
    if not _os.sys.platform.startswith("linux"):
        return
    try:
        import ctypes

        libc = ctypes.CDLL(None)
        m_trim_threshold, m_top_pad, m_mmap_max = -1, -2, -4
        libc.mallopt(m_mmap_max, 0)
        libc.mallopt(m_trim_threshold, 1 << 30)
        libc.mallopt(m_top_pad, 64 << 20)
    except (OSError, AttributeError):
        pass


_tune_process_runtime()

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
