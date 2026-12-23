/*
 * convolve.cc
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
#include <dials/algorithms/image/filter/convolve.h>

namespace dials { namespace algorithms { namespace boost_python {

  using namespace boost::python;

  template <typename FloatType>
  void convolve_suite() {
    def("convolve", &convolve<FloatType>, (arg("image"), arg("kernel")));

    af::versa<FloatType, af::c_grid<2> > (*separable)(
      const af::const_ref<FloatType, af::c_grid<2> >&,
      const af::const_ref<FloatType>&) = &convolve_separable<FloatType>;
    void (*separable_into)(const af::const_ref<FloatType, af::c_grid<2> >&,
                           const af::const_ref<FloatType>&,
                           af::ref<FloatType, af::c_grid<2> >) =
      &convolve_separable<FloatType>;
    def("convolve_separable", separable, (arg("image"), arg("kernel")));
    def("convolve_separable",
        separable_into,
        (arg("image"), arg("kernel"), arg("result")));

    def("convolve_row", &convolve_row<FloatType>, (arg("image"), arg("kernel")));

    def("convolve_col", &convolve_col<FloatType>, (arg("image"), arg("kernel")));
  }

  void export_convolve() {
    convolve_suite<float>();
    convolve_suite<double>();
  }

}}}  // namespace dials::algorithms::boost_python
