#include <boost/python.hpp>
#include <boost/python/def.hpp>
#include <cctbx/miller.h>
#include <dials/array_family/scitbx_shared_and_versa.h>
#include <dials/algorithms/symmetry/cosym/cosym_helper.h>
#include <cctbx/sgtbx/space_group.h>
#include <boost_adaptbx/std_pair_conversion.h>

namespace cosym { namespace boost_python {
  using namespace boost::python;
  namespace inv_sort = dials::algorithms::inv_sort;

  void export_match_indices() {
    class_<matcher>("matcher", no_init)
      .def(init<scitbx::af::const_ref<cctbx::miller::index<> > const&,
                cctbx::sgtbx::space_group const&>(
        (arg("miller_index"), arg("patterson_group"))))
      .def("match", &matcher::match);
  }

  void export_inv_sort() {
    boost_adaptbx::std_pair_conversions::to_tuple<inv_sort::matrix_type,
                                                  inv_sort::matrix_type>();
    def("cc_reference",
        &inv_sort::cc_reference,
        (arg("ids"),
         arg("ref_ids"),
         arg("data"),
         arg("sigmas"),
         arg("bins"),
         arg("n_reflections"),
         arg("reference"),
         arg("sigma_weighted"),
         arg("min_pairs"),
         arg("exclude_self"),
         arg("block") = 250,
         arg("nproc") = 1));
  }
}}  // namespace cosym::boost_python