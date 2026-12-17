#include <boost/python.hpp>
#include "../parameterisation/xyphi_gradients.h"

using namespace boost::python;

namespace dials { namespace refinement { namespace boost_python {

  // Unpack a list with, for each parameter, a list of (state derivative,
  // iselection) pairs
  template <typename T>
  std::vector<std::vector<XYPhiGradients::Pair<T> > > unpack_pairs(
    object const& entry) {
    std::size_t nparam = len(entry);
    std::vector<std::vector<XYPhiGradients::Pair<T> > > pairs(nparam);
    for (std::size_t p = 0; p < nparam; ++p) {
      object p_data = entry[p];
      std::size_t n = len(p_data);
      pairs[p].reserve(n);
      for (std::size_t q = 0; q < n; ++q) {
        object pair = p_data[q];
        XYPhiGradients::Pair<T> elt = {extract<T>(pair[0]),
                                       extract<af::shared<std::size_t> >(pair[1])};
        pairs[p].push_back(elt);
      }
    }
    return pairs;
  }

  // Unpack a sequence of state derivatives
  template <typename T>
  std::vector<T> unpack_derivatives(object const& ders) {
    std::size_t n = len(ders);
    std::vector<T> result;
    result.reserve(n);
    for (std::size_t p = 0; p < n; ++p) {
      result.push_back(extract<T>(ders[p]));
    }
    return result;
  }

  boost::python::list beam(XYPhiGradients const& self,
                           object const& ders,
                           af::const_ref<std::size_t> const& rows) {
    return self.beam(unpack_derivatives<vec3<double> >(ders), rows);
  }

  boost::python::list beam_sv(XYPhiGradients const& self,
                              object const& entry,
                              af::const_ref<std::size_t> const& row_map) {
    return self.beam_sv(unpack_pairs<vec3<double> >(entry), row_map);
  }

  void export_xyphi_gradients() {
    class_<XYPhiGradients>("XYPhiGradients", no_init)
      .def(init<af::shared<mat3<double> >,
                af::shared<vec3<double> >,
                af::shared<vec3<double> >,
                af::shared<vec3<double> >,
                af::shared<double> >(
        (arg("D"), arg("s1"), arg("r"), arg("e_X_r"), arg("e_r_s0"))))
      .def("beam", &beam, (arg("ders"), arg("rows")))
      .def("beam_sv", &beam_sv, (arg("pairs"), arg("row_map")));
  }

}}}  // namespace dials::refinement::boost_python
