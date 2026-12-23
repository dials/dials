
#include <boost/python.hpp>
#include <boost/python/def.hpp>
#include <boost/shared_ptr.hpp>
#include "../outlier_detection/mahalanobis.h"
#include "../outlier_detection/fast_mcd.h"

using namespace boost::python;

namespace dials { namespace refinement { namespace boost_python {

  // Construct from a sequence of equal length flex.double columns, using the
  // random number generator of scitbx.array_family.flex
  boost::shared_ptr<FastMCD> make_fast_mcd(const object& data,
                                           double alpha,
                                           std::size_t max_n_groups,
                                           std::size_t min_group_size,
                                           std::size_t n_trials,
                                           std::size_t k1,
                                           std::size_t k2,
                                           std::size_t k3) {
    std::size_t p = len(data);
    std::size_t n = extract<af::const_ref<double> >(data[0])().size();
    FastMCD::matrix obs(af::c_grid<2>(n, p));
    for (std::size_t j = 0; j < p; j++) {
      af::const_ref<double> col = extract<af::const_ref<double> >(data[j]);
      DIALS_ASSERT(col.size() == n);
      for (std::size_t i = 0; i < n; i++)
        obs[i * p + j] = col[i];
    }
    scitbx::random::mersenne_twister& rng = extract<scitbx::random::mersenne_twister&>(
      import("scitbx.array_family.flex").attr("random_generator"));
    return boost::shared_ptr<FastMCD>(
      new FastMCD(obs, rng, alpha, max_n_groups, min_group_size, n_trials, k1, k2, k3));
  }

  // location as a flex.double and scatter as a flex.double with a 2D grid
  tuple to_tuple(const FastMCD::estimate& e) {
    std::size_t p = e.T.size();
    af::versa<double, af::flex_grid<> > S(af::flex_grid<>(p, p));
    std::copy(e.S.begin(), e.S.end(), S.begin());
    return make_tuple(e.T, S);
  }

  tuple get_raw_T_and_S(const FastMCD& mcd) {
    return to_tuple(mcd.get_raw_T_and_S());
  }

  tuple get_corrected_T_and_S(const FastMCD& mcd) {
    return to_tuple(mcd.get_corrected_T_and_S());
  }

  void export_mahalanobis() {
    def("maha_dist_sq", &maha_dist_sq, (arg("obs"), arg("center"), arg("cov")));

    class_<FastMCD, boost::shared_ptr<FastMCD> >("FastMCD", no_init)
      .def("__init__",
           make_constructor(&make_fast_mcd,
                            default_call_policies(),
                            (arg("data"),
                             arg("alpha") = 0.5,
                             arg("max_n_groups") = 5,
                             arg("min_group_size") = 300,
                             arg("n_trials") = 500,
                             arg("k1") = 2,
                             arg("k2") = 2,
                             arg("k3") = 100)))
      .def("get_raw_T_and_S", &get_raw_T_and_S)
      .def("get_corrected_T_and_S", &get_corrected_T_and_S);
  }

}}}  // namespace dials::refinement::boost_python
