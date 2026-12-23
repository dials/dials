/*
 * exp48: C++ versions of the per-shoebox loops in calculator.py used to
 * estimate sigma_b (beam divergence) and sigma_m (mosaicity).
 */
#ifndef DIALS_ALGORITHMS_PROFILE_MODEL_GAUSSIAN_RS_SIGMA_ESTIMATION_H
#define DIALS_ALGORITHMS_PROFILE_MODEL_GAUSSIAN_RS_SIGMA_ESTIMATION_H

#include <exception>
#include <vector>
#include <scitbx/vec3.h>
#include <scitbx/array_family/shared.h>
#include <scitbx/array_family/ref.h>
#include <dxtbx/model/detector.h>
#include <dxtbx/model/scan.h>
#include <dials/model/data/shoebox.h>
#include <dials/algorithms/shoebox/mask_code.h>
#include <dials/error.h>
#include <scitbx/omp_fork_guard.h>

namespace dials { namespace algorithms { namespace profile_model {
  namespace gaussian_rs {

  using dials::model::Shoebox;
  using dxtbx::model::Detector;
  using dxtbx::model::Scan;
  using scitbx::vec2;
  using scitbx::vec3;

  /**
   * Per-reflection variance of the angle between each valid shoebox pixel's
   * beam vector and the reflection's s1, weighted by pixel value
   * (_beam_direction_variance_list with centroid_definition="s1"). Reflections
   * whose pixel sum is not above 1 are skipped, as in the Python.
   */
  inline af::shared<double> beam_direction_variances(
    af::const_ref<Shoebox<float> > const& shoebox,
    af::const_ref<vec3<double> > const& s1_centroid,
    Detector const& detector) {
    DIALS_ASSERT(shoebox.size() == s1_centroid.size());
    std::size_t n = shoebox.size();
    std::vector<double> var(n, 0);
    std::vector<char> keep(n, 0);
    std::exception_ptr error;
#pragma omp parallel for schedule(dynamic, 64) if(scitbx::omp_fork_safe())
    for (long r = 0; r < (long)n; ++r) {
      try {
      Shoebox<float> const& sb = shoebox[r];
      DIALS_ASSERT(sb.is_consistent());
      const dxtbx::model::Panel& panel = detector[sb.panel];
      std::size_t xs = sb.xsize(), ys = sb.ysize(), zs = sb.zsize();
      // beam vector of each (x, y) pixel, shared by all planes
      std::vector<double> ang2(xs * ys);
      for (std::size_t j = 0; j < ys; ++j) {
        for (std::size_t i = 0; i < xs; ++i) {
          vec2<double> c(i + sb.xoffset() + 0.5, j + sb.yoffset() + 0.5);
          boost::optional<double> a =
            panel.get_pixel_lab_coord(c).angle_rad(s1_centroid[r]);
          double av = a ? *a : 0.0;
          ang2[j * xs + i] = av * av;
        }
      }
      double sv = 0, sva = 0;
      for (std::size_t k = 0; k < zs; ++k) {
        for (std::size_t j = 0; j < ys; ++j) {
          for (std::size_t i = 0; i < xs; ++i) {
            if (sb.mask(k, j, i) != 0) {
              double v = sb.data(k, j, i);
              sv += v;
              sva += v * ang2[j * xs + i];
            }
          }
        }
      }
      if (sv > 1) {
        var[r] = sva / (sv - 1);
        keep[r] = 1;
      }
      } catch (...) {
#pragma omp critical(beam_direction_variances_error)
        if (!error) error = std::current_exception();
      }
    }
    if (error) std::rethrow_exception(error);
    af::shared<double> result;
    for (std::size_t r = 0; r < n; ++r) {
      if (keep[r]) result.push_back(var[r]);
    }
    return result;
  }

  /**
   * _calculate_tau_and_zeta: for every image plane of every shoebox with a
   * positive sum over Valid|Foreground pixels, the angle of the plane centre
   * relative to the reflection, its zeta and that sum. indices[k] marks where
   * the k-th contributing reflection starts.
   */
  inline boost::python::tuple tau_and_zeta(
    af::const_ref<Shoebox<float> > const& shoebox,
    af::const_ref<double> const& phi,
    af::const_ref<double> const& zeta,
    Scan const& scan) {
    DIALS_ASSERT(shoebox.size() == phi.size());
    DIALS_ASSERT(shoebox.size() == zeta.size());
    int code = shoebox::Valid | shoebox::Foreground;
    std::size_t n = shoebox.size();
    std::vector<std::vector<double> > t(n), d(n);
    // Scan::get_oscillation copies a reference-counted array, which is not
    // safe from several threads (see mask_neighbouring)
    vec2<double> osc = scan.get_oscillation();
    double image0 = scan.get_image_range()[0];
    std::exception_ptr error;
#pragma omp parallel for schedule(dynamic, 64) if(scitbx::omp_fork_safe())
    for (long r = 0; r < (long)n; ++r) {
      try {
      Shoebox<float> const& sb = shoebox[r];
      DIALS_ASSERT(sb.is_consistent());
      std::size_t xs = sb.xsize(), ys = sb.ysize();
      for (int f = sb.bbox[4]; f < sb.bbox[5]; ++f) {
        std::size_t k = f - sb.bbox[4];
        double sum = 0;
        for (std::size_t j = 0; j < ys; ++j) {
          for (std::size_t i = 0; i < xs; ++i) {
            if (sb.mask(k, j, i) == code) sum += sb.data(k, j, i);
          }
        }
        if (sum > 0) {
          double phi0 = osc[0] + ((double(f) + 1) - image0) * osc[1];
          double phi1 = osc[0] + ((double(f + 1) + 1) - image0) * osc[1];
          t[r].push_back((phi1 + phi0) / 2.0 - phi[r]);
          d[r].push_back(sum);
        }
      }
      } catch (...) {
#pragma omp critical(tau_and_zeta_error)
        if (!error) error = std::current_exception();
      }
    }
    if (error) std::rethrow_exception(error);
    af::shared<double> tau, zeta2, num;
    af::shared<std::size_t> indices;
    indices.push_back(0);
    for (std::size_t r = 0; r < n; ++r) {
      for (std::size_t k = 0; k < t[r].size(); ++k) {
        tau.push_back(t[r][k]);
        zeta2.push_back(zeta[r]);
        num.push_back(d[r][k]);
      }
      if (zeta2.size() > indices.back()) indices.push_back(zeta2.size());
    }
    return boost::python::make_tuple(tau, zeta2, num, indices);
  }

}}}}  // namespace dials::algorithms::profile_model::gaussian_rs

#endif
