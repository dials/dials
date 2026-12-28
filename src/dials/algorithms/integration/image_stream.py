"""
exp48: images read ahead by other processes, for the threaded integrator.

Reading an image takes the GIL for much of its time (h5py, format code), so
reader threads do not scale while worker threads also need the GIL. Here
reader processes read every nproc-th frame into a ring of slots in shared
memory; in this process one thread per reader copies each frame out (without
the GIL) into new flex arrays. The readers are started from a small fork
server, not forked from this process: a fork of a large process makes every
later write to its memory copy a page, and keeps the old pages alive in the
children.
"""

from __future__ import annotations

import multiprocessing
import queue
import struct
import threading
import traceback
from multiprocessing import shared_memory

import numpy as np

from dials.array_family import flex
from dials_algorithms_integration_integrator_ext import (
    flex_bool_from_buffer,
    flex_double_from_buffer,
    flex_int_from_buffer,
)

_MSG = struct.Struct("<qB")
_TYPES = {
    flex.int: (np.int32, flex_int_from_buffer),
    flex.double: (np.float64, flex_double_from_buffer),
    flex.bool: (np.bool_, flex_bool_from_buffer),
}
_CONTEXT = None


def _context():
    """The fork server context, its server preloaded with this module"""
    global _CONTEXT
    if _CONTEXT is None:
        _CONTEXT = multiprocessing.get_context("forkserver")
        _CONTEXT.set_forkserver_preload([__name__])
    return _CONTEXT


def start_server():
    """Start the fork server ahead of use (it takes a second or two)"""
    _context()
    from multiprocessing import forkserver

    forkserver.ensure_running()


def _frames(k, nframes, nproc):
    return range(k, nframes, nproc)


def _reader_main(
    k, nproc, nframes, read, shm_name, layout, frame_bytes, nslots, ready, free
):
    """Read frames k, k + nproc, ... into slots of the shared memory"""
    shm = shared_memory.SharedMemory(name=shm_name)
    # the creator unlinks it; Python 3.11 registers it here too
    from multiprocessing import resource_tracker

    resource_tracker.unregister(shm._name, "shared_memory")
    buf = np.frombuffer(shm.buf, dtype=np.uint8)
    static_mask = getattr(read, "static_mask", None)
    for n, i in enumerate(_frames(k, nframes, nproc)):
        slot = n % nslots
        if n >= nslots:
            free.recv_bytes()
        try:
            image, mask = read(i)
        except BaseException:
            ready.send_bytes(_MSG.pack(-1, 0) + traceback.format_exc().encode())
            return
        static = static_mask is not None and mask is static_mask
        base = (k * nslots + slot) * frame_bytes
        arrays = list(image) + ([] if static else list(mask))
        for (offset, nbytes, shape, dtype), a in zip(layout, arrays):
            if tuple(a.all()) != shape:
                ready.send_bytes(_MSG.pack(-1, 0) + b"Image size changed")
                return
            dst = buf[base + offset : base + offset + nbytes].view(dtype)
            dst[:] = a.as_numpy_array().reshape(-1)
        ready.send_bytes(_MSG.pack(i, static))
    # the process exits without closing shm (buf still refers to it)


class ForkedImageStream:
    """
    Frames 0..nframes-1 of read(i) -> (image, mask), each a tuple of per-panel
    flex arrays, read by nproc processes; get() them in order. read must be
    picklable. A mask that is read.static_mask is not copied: get() returns
    read.static_mask itself.
    """

    def __init__(self, read, nframes, nproc, nslots=2, depth=2):
        self._nframes = nframes
        self._nproc = nproc = max(1, min(nproc, nframes))
        self._static_mask = getattr(read, "static_mask", None)
        self._nslots = nslots

        # The layout of a frame in a slot, from the first image
        image, mask = read(0)
        layout = []  # (offset, nbytes, shape, dtype, is_mask)
        self._from_buffer = []
        offset = 0
        for arrays, is_mask in ((image, False), (mask, True)):
            for a in arrays:
                dtype, from_buffer = _TYPES[type(a)]
                shape = tuple(a.all())
                assert len(shape) == 2, "Only 2D images are supported"
                nbytes = int(np.prod(shape)) * np.dtype(dtype).itemsize
                layout.append((offset, nbytes, shape, np.dtype(dtype).str, is_mask))
                self._from_buffer.append(from_buffer)
                offset += nbytes
        del image, mask
        self._layout = layout
        self._frame_bytes = offset

        ctx = _context()
        self._shm = shared_memory.SharedMemory(
            create=True, size=max(1, nproc * nslots * offset)
        )
        self._procs = []
        self._ready = []
        self._free = []
        try:
            for k in range(nproc):
                ready_r, ready_w = ctx.Pipe(duplex=False)
                free_r, free_w = ctx.Pipe(duplex=False)
                p = ctx.Process(
                    target=_reader_main,
                    args=(
                        k,
                        nproc,
                        nframes,
                        read,
                        self._shm.name,
                        [(o, n, s, d) for o, n, s, d, _ in layout],
                        offset,
                        nslots,
                        ready_w,
                        free_r,
                    ),
                    daemon=True,
                )
                p.start()
                ready_w.close()
                free_r.close()
                self._procs.append(p)
                self._ready.append(ready_r)
                self._free.append(free_w)
        except BaseException:
            self.close()
            raise

        # One thread per reader copies its frames out, in its order
        self._queues = [queue.Queue(maxsize=depth) for _ in range(nproc)]
        self._stop = False
        self._threads = [
            threading.Thread(target=self._receive, args=(k,), daemon=True)
            for k in range(nproc)
        ]
        for t in self._threads:
            t.start()

    def _receive(self, k):
        q = self._queues[k]
        frames = _frames(k, self._nframes, self._nproc)
        try:
            for n, i in enumerate(frames):
                msg = self._ready[k].recv_bytes()
                index, static = _MSG.unpack(msg[: _MSG.size])
                if index != i:
                    raise RuntimeError(
                        f"Reading image {i} failed: {msg[_MSG.size :].decode()}"
                    )
                base = (k * self._nslots + n % self._nslots) * self._frame_bytes
                view = self._shm.buf
                image, mask = [], []
                for (offset, nbytes, shape, _, is_mask), from_buffer in zip(
                    self._layout, self._from_buffer
                ):
                    if is_mask and static:
                        continue
                    a = from_buffer(
                        view[base + offset : base + offset + nbytes], *shape
                    )
                    (mask if is_mask else image).append(a)
                del view
                # the reader waits for a slot before each frame from nslots on
                if n + self._nslots < len(frames):
                    self._free[k].send_bytes(b"1")
                mask = self._static_mask if static else tuple(mask)
                q.put((tuple(image), mask))
                if self._stop:
                    return
        except BaseException as e:
            q.put(e)

    def get(self, i):
        """The image and mask of frame i; call for i = 0, 1, ... in order"""
        item = self._queues[i % self._nproc].get()
        if isinstance(item, BaseException):
            raise item
        return item

    def close(self):
        self._stop = True
        for q in getattr(self, "_queues", []):  # unblock the receiving threads
            try:
                while True:
                    q.get_nowait()
            except queue.Empty:
                pass
        for p in self._procs:
            if p.is_alive():
                p.terminate()
            p.join()
        for c in self._ready + self._free:
            c.close()
        for t in getattr(self, "_threads", []):
            t.join(timeout=1)
        self._procs = []
        try:
            self._shm.close()
            self._shm.unlink()
        except (BufferError, FileNotFoundError):
            pass
