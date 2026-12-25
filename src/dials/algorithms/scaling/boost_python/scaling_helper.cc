#include <boost/python.hpp>
#include <boost/python/def.hpp>
#include <dials/algorithms/scaling/scaling_helper.h>
#include <cctbx/miller.h>
#include <dials/array_family/scitbx_shared_and_versa.h>
#include <dials/algorithms/scaling/match_bijvoet_mates_adapted.h>

namespace dials_scaling { namespace boost_python {

  using namespace boost::python;
  using namespace cctbx::miller;

  using scitbx::sparse::matrix;

  void export_determine_outlier_indices() {
    def("determine_outlier_indices",
        &determine_outlier_indices,
        (arg("h_index_matrix"), arg("z_scores"), arg("zmax")));
  }

  void export_normdev_outlier_rejection() {
    def("normdev_outlier_rejection",
        &normdev_outlier_rejection,
        (arg("group"), arg("intensity"), arg("g"), arg("w"), arg("zmax")));
  }

  void export_elementwise_square() {
    def("elementwise_square", &elementwise_square, (arg("m")));
  }

  void export_calc_dIh_by_dpi() {
    def("calc_dIh_by_dpi",
        &calculate_dIh_by_dpi,
        (arg("a"), arg("sumgsq"), arg("h_index_mat"), arg("derivatives")));
  }

  void export_calc_jacobian() {
    def("calc_jacobian",
        &calc_jacobian,
        (arg("derivatives"),
         arg("h_index_mat"),
         arg("Ih"),
         arg("g"),
         arg("dIh"),
         arg("sumgsq")));
    def("calc_jacobian_by_param",
        &calc_jacobian_by_param,
        (arg("derivatives"),
         arg("h_index_mat"),
         arg("Ih"),
         arg("g"),
         arg("dIh"),
         arg("sumgsq")));
  }

  void export_sph_harm_table() {
    def("create_sph_harm_table",
        &create_sph_harm_table,
        (arg("s0_theta_phi"), arg("s1_theta_phi"), arg("lmax")));
  }

  void export_rotate_vectors_about_axis() {
    def("rotate_vectors_about_axis",
        &rotate_vectors_about_axis,
        (arg("rot_axis"), arg("vectors"), arg("angles")));
  }

  void export_calc_theta_phi() {
    def("calc_theta_phi", &calc_theta_phi, (arg("xyz")));
  }

  void export_calc_sigmasq() {
    def("calc_sigmasq",
        &calc_sigmasq,
        (arg("derivatives"), arg("scales"), arg("n_params"), arg("var_cov")));
  }

  void export_row_multiply() {
    def("row_multiply", &row_multiply, (arg("m"), arg("v")));
    def("calculate_chained_derivatives",
        &calculate_chained_derivatives,
        (arg("derivatives"), arg("scales"), arg("constant_g")));
  }

  void export_limit_outlier_weights() {
    def("limit_outlier_weights",
        &limit_outlier_weights,
        (arg("weights"), arg("h_index_mat")));
    def("limit_outlier_weights_csc",
        &limit_outlier_weights_csc,
        (arg("weights"), arg("indptr"), arg("indices")));
  }

  void export_calc_lookup_index() {
    def("calc_lookup_index",
        &calc_lookup_index,
        (arg("thetaphi"), arg("points_per_degree")));
  }

  void export_create_sph_harm_lookup_table() {
    def("create_sph_harm_lookup_table",
        &create_sph_harm_lookup_table,
        (arg("lmax"), arg("points_per_degree")));
  }

  void export_calculate_harmonic_tables_from_selections() {
    def("calculate_harmonic_tables_from_selections",
        &calculate_harmonic_tables_from_selections,
        (arg("s0_selection"), arg("s1_selection"), arg("coefficients_list")));
  }

  void export_mean_sample_variance() {
    def("mean_sample_variance",
        &mean_sample_variance,
        (arg("unmerged_indices"), arg("unmerged_data"), arg("unmerged_sigmas")));
  }

  void export_average_intensity_variance() {
    def("average_intensity_variance",
        &average_intensity_variance,
        (arg("unmerged_indices"), arg("unmerged_data"), arg("unmerged_sigmas")));
  }

  void export_mean_sample_variance_unweighted() {
    def("mean_sample_variance_unweighted",
        &mean_sample_variance_unweighted,
        (arg("unmerged_indices"), arg("unmerged_data")));
  }

  void export_average_intensity_variance_unweighted() {
    def("average_intensity_variance_unweighted",
        &average_intensity_variance_unweighted,
        (arg("unmerged_indices"), arg("unmerged_data")));
  }

  void export_gaussian_smoother_first_fixed() {
    class_<GaussianSmootherFirstFixed>("GaussianSmootherFirstFixed", no_init)
      .def(init<vec2<double>, std::size_t>((arg("x_range"), arg("num_intervals"))))
      .def("set_smoothing", &GaussianSmootherFirstFixed::set_smoothing)
      .def("num_values", &GaussianSmootherFirstFixed::num_values)
      .def("num_samples", &GaussianSmootherFirstFixed::num_samples)
      .def("num_average", &GaussianSmootherFirstFixed::num_average)
      .def("sigma", &GaussianSmootherFirstFixed::sigma)
      .def("spacing", &GaussianSmootherFirstFixed::spacing)
      .def("positions", &GaussianSmootherFirstFixed::positions)
      .def("value_weight", &GaussianSmootherFirstFixed::value_weight)
      .def("value_weight_first_fixed",
           &GaussianSmootherFirstFixed::value_weight_first_fixed)
      .def("multi_value_weight", &GaussianSmootherFirstFixed::multi_value_weight)
      .def("multi_value_weight_first_fixed",
           &GaussianSmootherFirstFixed::multi_value_weight_first_fixed);
  }

  void export_split_unmerged() {
    class_<split_unmerged>("split_unmerged", no_init)
      .def(init<scitbx::af::const_ref<cctbx::miller::index<> > const&,
                scitbx::af::const_ref<double> const&,
                scitbx::af::const_ref<double> const&,
                bool,
                unsigned>((arg("unmerged_indices"),
                           arg("unmerged_data"),
                           arg("unmerged_sigmas"),
                           arg("weighted") = true,
                           arg("seed") = 0)))
      .def("data1", &split_unmerged::data1)
      .def("data2", &split_unmerged::data2)
      .def("sigma1", &split_unmerged::sigma1)
      .def("sigma2", &split_unmerged::sigma2)
      .def("n1", &split_unmerged::n1)
      .def("n2", &split_unmerged::n2)
      .def("indices", &split_unmerged::indices);
  }

  void export_split_into_hemispheres() {
    def("split_into_hemispheres",
        &split_into_hemispheres_wrapper,
        (arg("sg_type"), arg("miller_indices")));
  }

}}  // namespace dials_scaling::boost_python
