/*
 * overload_checker.cc
 *
 *  Copyright (C) 2013 Diamond Light Source
 *
 *  Author: James Parkhurst
 *
 *  This code is distributed under the BSD license, a copy of which is
 *  included in the root directory of this package.
 */
#include <boost/python.hpp>
#include <boost/python/def.hpp>
#include <boost/python/iterator.hpp>
#include <dials/algorithms/shoebox/overload_checker.h>
#include <dials/util/gil.h>

namespace dials { namespace algorithms { namespace shoebox { namespace boost_python {

  using namespace boost::python;

  // exp48: without the GIL, so threads can check at once
  af::shared<bool> overload_checker_call(const OverloadChecker& self,
                                         af::const_ref<int> id,
                                         af::ref<Shoebox<> > shoebox) {
    dials::util::ScopedGILRelease nogil;
    return self(id, shoebox);
  }

  void export_overload_checker() {
    class_<OverloadChecker>("OverloadChecker")
      .def("add", &OverloadChecker::add)
      .def("__call__", &overload_checker_call);
  }

}}}}  // namespace dials::algorithms::shoebox::boost_python
