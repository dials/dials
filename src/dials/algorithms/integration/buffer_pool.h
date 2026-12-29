/*
 * buffer_pool.h
 *
 *  This code is distributed under the BSD license, a copy of which is
 *  included in the root directory of this package.
 */

#ifndef DIALS_ALGORITHMS_INTEGRATION_BUFFER_POOL_H
#define DIALS_ALGORITHMS_INTEGRATION_BUFFER_POOL_H

#include <cstring>
#include <memory>
#include <mutex>
#include <vector>
#include <scitbx/array_family/memory.h>
#include <scitbx/array_family/shared_plain.h>
#include <scitbx/array_family/versa.h>
#include <scitbx/array_family/accessors/c_grid.h>
#include <dials/error.h>

namespace dials { namespace algorithms {

  /**
   * exp48: a thread-safe pool of array buffers, by size class (four classes
   * per power of two), for arrays allocated and released many times on
   * different threads. Integrating a sweep with threads allocates and frees
   * shoebox arrays of a few hundred kB for every reflection, terabytes in
   * all; malloc's arenas fragment under that pattern and hold many times the
   * memory in use. Reusing the buffers keeps the memory near the most in use
   * at once.
   *
   * Buffers come from scitbx::af::aligned_malloc, as those of ordinary
   * arrays, so a buffer that moves to an ordinary array (by a resize) is
   * freed correctly. The pool is shared by its arrays' handles, so it lives
   * as long as any of its buffers is in use.
   */
  class BufferPool : public std::enable_shared_from_this<BufferPool> {
  public:
    BufferPool() : lists_(nclasses), mutexes_(nclasses) {}

    ~BufferPool() {
      for (std::size_t c = 0; c < lists_.size(); ++c) {
        for (std::size_t i = 0; i < lists_[c].size(); ++i) {
          scitbx::af::aligned_free(lists_[c][i]);
        }
      }
    }

    /**
     * A versa of n elements whose buffer comes from the pool, uninitialised
     * (the element types used here are trivial)
     */
    template <typename T>
    scitbx::af::versa<T, scitbx::af::c_grid<3> > versa(
      const scitbx::af::c_grid<3>& accessor) {
      std::size_t bytes = accessor.size_1d() * sizeof(T);
      Handle* handle = new Handle(shared_from_this(), bytes);
      scitbx::af::versa<T, scitbx::af::c_grid<3> > result(handle, accessor);
      // The versa holds the handle's one use
      handle->use_count--;
      return result;
    }

    /** @returns The bytes of the buffers held for reuse */
    std::size_t bytes_cached() const {
      std::size_t total = 0;
      for (std::size_t c = 0; c < lists_.size(); ++c) {
        std::lock_guard<std::mutex> lock(mutexes_[c]);
        total += lists_[c].size() * class_bytes(c);
      }
      return total;
    }

  private:
    /** The handle of an array whose buffer goes back to the pool */
    class Handle : public scitbx::af::sharing_handle {
    public:
      Handle(std::shared_ptr<BufferPool> pool_, std::size_t bytes) : pool(pool_) {
        std::size_t c = pool->class_above(bytes);
        data = pool->acquire(c);
        capacity = class_bytes(c);
        size = bytes;
      }

      ~Handle() {
        release();
      }

      void deallocate() {
        release();
      }

    private:
      void release() {
        if (data != NULL) {
          pool->give(data, capacity);
          data = NULL;
        }
        capacity = 0;
        size = 0;
      }

      std::shared_ptr<BufferPool> pool;
    };

    static const std::size_t nclasses = 160;
    static const std::size_t min_shift = 6;  // classes from 64 bytes

    /** @returns The bytes of size class c */
    static std::size_t class_bytes(std::size_t c) {
      std::size_t octave = c / 4, step = c % 4;
      std::size_t base = (std::size_t)1 << (octave + min_shift);
      return base + step * (base / 4);
    }

    /** @returns The smallest class holding at least bytes */
    std::size_t class_above(std::size_t bytes) const {
      std::size_t c = 0;
      while (c < nclasses && class_bytes(c) < bytes) {
        ++c;
      }
      DIALS_ASSERT(c < nclasses);
      return c;
    }

    /** @returns The largest class no bigger than bytes, or nclasses */
    std::size_t class_below(std::size_t bytes) const {
      std::size_t c = nclasses;
      while (c > 0 && class_bytes(c - 1) > bytes) {
        --c;
      }
      return c == 0 ? nclasses : c - 1;
    }

    char* acquire(std::size_t c) {
      {
        std::lock_guard<std::mutex> lock(mutexes_[c]);
        if (!lists_[c].empty()) {
          char* p = lists_[c].back();
          lists_[c].pop_back();
          return p;
        }
      }
      char* p = reinterpret_cast<char*>(scitbx::af::aligned_malloc(class_bytes(c)));
      DIALS_ASSERT(p != NULL);
      return p;
    }

    void give(char* p, std::size_t capacity) {
      // A buffer that came in by a resize may not be a class size
      std::size_t c = class_below(capacity);
      if (c == nclasses) {
        scitbx::af::aligned_free(p);
        return;
      }
      std::lock_guard<std::mutex> lock(mutexes_[c]);
      lists_[c].push_back(p);
    }

    std::vector<std::vector<char*> > lists_;
    mutable std::vector<std::mutex> mutexes_;
  };

}}  // namespace dials::algorithms

#endif  // DIALS_ALGORITHMS_INTEGRATION_BUFFER_POOL_H
