
#ifndef DIALS_REFINEMENT_MAHALANOBIS_H
#define DIALS_REFINEMENT_MAHALANOBIS_H

#include <boost/python/tuple.hpp>
#include <dials/array_family/scitbx_shared_and_versa.h>
#include <scitbx/array_family/versa_matrix.h>
#include <scitbx/matrix/multiply.h>
#include <dials/error.h>
#include <algorithm>
#include <utility>
#include <vector>

namespace dials { namespace refinement {

  af::shared<double> maha_dist_sq(const af::const_ref<double, af::c_grid<2> >& obs,
                                  const af::const_ref<double>& center,
                                  const af::const_ref<double, af::c_grid<2> >& cov) {
    std::size_t nobs = obs.accessor()[0];
    std::size_t nparam = obs.accessor()[1];

    // check input
    DIALS_ASSERT(nobs > nparam);
    DIALS_ASSERT(center.size() == nparam);
    DIALS_ASSERT(cov.accessor()[0] == nparam);
    DIALS_ASSERT(cov.accessor().is_square());

    // invert covariance matrix
    af::versa<double, af::c_grid<2> > covinv(cov.accessor());
    std::copy(cov.begin(), cov.end(), covinv.begin());
    af::matrix_inversion_in_place(covinv.ref());

    // create output array
    af::shared<double> d2(nobs);

    // loop over observations
    std::vector<double> row(nparam);
    std::vector<double> prod(nparam);
    std::size_t k = 0;
    for (std::size_t i = 0; i < nobs; i++) {
      // copy row from obs and shift by means
      for (std::size_t j = 0; j < nparam; j++) {
        row[j] = obs[k] - center[j];
        k++;
      }

      // Mahalanobis distance squared is defined by the matrix product
      //
      // (x - mu)^T [S]^-1 (x - mu)
      //
      // (x - mu) is in 'row' and [S]^-1 is 'covinv'. Perform the right
      // hand part of the product first and the second step is just a dot
      // product.
      scitbx::matrix::multiply(covinv.begin(), &row[0], nparam, nparam, 1, &prod[0]);
      double s = 0.0;
      for (std::size_t j = 0; j < nparam; j++) {
        s += row[j] * prod[j];
      }
      d2[i] = s;
    }
    return d2;
  }

  /**
   * Column means and sample covariance matrix of the rows of obs listed in
   * rows, accumulated in that order, and the determinant of the covariance
   * matrix. Returns the tuple (center, cov, det).
   */
  inline boost::python::tuple mcd_means_and_covariance(
    const af::const_ref<double, af::c_grid<2> >& obs,
    const af::const_ref<std::size_t>& rows) {
    std::size_t nobs = obs.accessor()[0];
    std::size_t nparam = obs.accessor()[1];
    std::size_t n = rows.size();
    DIALS_ASSERT(n > 1);
    for (std::size_t i = 0; i < n; i++) {
      DIALS_ASSERT(rows[i] < nobs);
    }

    af::shared<double> center(nparam);
    for (std::size_t j = 0; j < nparam; j++) {
      double s = obs[rows[0] * nparam + j];
      for (std::size_t i = 1; i < n; i++) {
        s += obs[rows[i] * nparam + j];
      }
      center[j] = s * (1. / n);
    }

    af::versa<double, af::flex_grid<> > cov(af::flex_grid<>(nparam, nparam));
    for (std::size_t j = 0; j < nparam; j++) {
      for (std::size_t l = j; l < nparam; l++) {
        double s = 0.0;
        for (std::size_t i = 0; i < n; i++) {
          const double* x = &obs[rows[i] * nparam];
          s += (x[j] - center[j]) * (x[l] - center[l]);
        }
        cov[j * nparam + l] = s / static_cast<double>(n - 1);
        cov[l * nparam + j] = cov[j * nparam + l];
      }
    }

    double det = af::matrix_determinant_via_lu(af::const_ref<double, af::c_grid<2> >(
      cov.begin(), af::c_grid<2>(nparam, nparam)));
    return boost::python::make_tuple(center, cov, det);
  }

  /**
   * A concentration step of the FAST-MCD algorithm: the h rows of obs with the
   * smallest Mahalanobis distances from center with respect to cov, in
   * ascending order of distance with ties in row order, followed by their
   * means, covariance and its determinant as for mcd_means_and_covariance.
   */
  inline boost::python::tuple mcd_concentration_step(
    const af::const_ref<double, af::c_grid<2> >& obs,
    std::size_t h,
    const af::const_ref<double>& center,
    const af::const_ref<double, af::c_grid<2> >& cov) {
    std::size_t nobs = obs.accessor()[0];
    DIALS_ASSERT(h <= nobs);
    af::shared<double> d2 = maha_dist_sq(obs, center, cov);

    std::vector<std::pair<double, std::size_t> > order(nobs);
    for (std::size_t i = 0; i < nobs; i++) {
      order[i] = std::make_pair(d2[i], i);
    }
    if (h < nobs) {
      std::nth_element(order.begin(), order.begin() + h, order.end());
    }
    std::sort(order.begin(), order.begin() + h);
    af::shared<std::size_t> rows(h);
    for (std::size_t i = 0; i < h; i++) {
      rows[i] = order[i].second;
    }
    return mcd_means_and_covariance(obs, rows.const_ref());
  }

}}  // namespace dials::refinement

#endif  // DIALS_REFINEMENT_MAHALANOBIS_H
