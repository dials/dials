/*
 * gil.h
 *
 *  Copyright (C) 2026 Diamond Light Source
 *
 *  This code is distributed under the BSD license, a copy of which is
 *  included in the root directory of this package.
 */
#ifndef DIALS_UTIL_GIL_H
#define DIALS_UTIL_GIL_H

#include <Python.h>

namespace dials { namespace util {

  /**
   * Release the GIL for the lifetime of the object, so other Python threads
   * can run. The GIL is taken back on destruction, including when an exception
   * unwinds the stack. Code run meanwhile must not touch Python objects, nor
   * copy or destroy array handles (af::shared etc., whose reference counts
   * are not atomic) that another thread may use at the same time.
   */
  class ScopedGILRelease {
  public:
    ScopedGILRelease() : state_(PyEval_SaveThread()) {}
    ~ScopedGILRelease() {
      PyEval_RestoreThread(state_);
    }

  private:
    ScopedGILRelease(const ScopedGILRelease&);
    ScopedGILRelease& operator=(const ScopedGILRelease&);
    PyThreadState* state_;
  };

}}  // namespace dials::util

#endif  // DIALS_UTIL_GIL_H
