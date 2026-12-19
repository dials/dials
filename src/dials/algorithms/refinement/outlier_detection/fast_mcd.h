#ifndef DIALS_REFINEMENT_FAST_MCD_H
#define DIALS_REFINEMENT_FAST_MCD_H

#include <algorithm>
#include <cmath>
#include <numeric>
#include <vector>
#include <dials/array_family/scitbx_shared_and_versa.h>
#include <scitbx/array_family/versa_matrix.h>
#include <scitbx/random.h>
#include <dials/error.h>
#include "mahalanobis.h"
#include "outlier_helpers.h"

namespace dials { namespace refinement {

  /**
   * The FAST-MCD algorithm of Rousseeuw and van Driessen. A port of
   * FastMCD_deprecated in dials/algorithms/statistics/fast_mcd.py, with the same
   * steps in the same order, so that a seeded random number generator is
   * consumed identically. Datasets are matrices with one row per observation.
   */
  class FastMCD {
  public:
    typedef af::versa<double, af::c_grid<2> > matrix;

    // Location, scatter and determinant of the scatter
    struct estimate {
      af::shared<double> T;
      matrix S;
      double det;
    };

    /**
     * The generator rng is that of scitbx.array_family.flex, as used by
     * flex.random_permutation in the Python version.
     */
    FastMCD(const matrix& data,
            scitbx::random::mersenne_twister& rng,
            double alpha,
            std::size_t max_n_groups,
            std::size_t min_group_size,
            std::size_t n_trials,
            std::size_t k1,
            std::size_t k2,
            std::size_t k3)
        : data_(data),
          rng_(rng),
          alpha_(alpha),
          max_n_groups_(max_n_groups),
          min_group_size_(min_group_size),
          n_trials_(n_trials),
          k1_(k1),
          k2_(k2),
          k3_(k3) {
      n_ = data_.accessor()[0];
      p_ = data_.accessor()[1];
      DIALS_ASSERT(p_ > 1);
      DIALS_ASSERT(n_ > p_);

      // default initial subset size
      std::size_t n2 = (n_ + p_ + 1) / 2;
      h_ =
        static_cast<std::size_t>(std::floor(2.0 * n2 - n_ + 2.0 * (n_ - n2) * alpha_));
      DIALS_ASSERT(h_ < n_);

      // correction factors
      consistency_fac_ = mcd_consistency(p_, static_cast<double>(h_) / n_);
      finite_samp_fac_ = mcd_finite_sample(p_, n_, alpha_);

      // algorithm for a small number of observations (up to twice the minimum
      // group size) or a larger number of observations
      raw_ =
        n_ < 2 * min_group_size_ ? small_dataset_estimate() : large_dataset_estimate();
    }

    estimate get_raw_T_and_S() const {
      return raw_;
    }

    estimate get_corrected_T_and_S() const {
      double fac = consistency_fac_ * finite_samp_fac_;
      estimate corrected = raw_;
      corrected.S = matrix(raw_.S.accessor());
      for (std::size_t i = 0; i < corrected.S.size(); i++) {
        corrected.S[i] = raw_.S[i] * fac;
      }
      return corrected;
    }

  private:
    /**
     * Finite sample correction factor for the MCD estimate. Described in
     * Pison et al. Metrika (2002). doi.org/10.1007/s001840200191. Implementation
     * based on 'rawcorfactor' in fastmcd.m from Continuous Sound and Vibration
     * Analysis by Edward Zechmann
     */
    static double mcd_finite_sample(std::size_t p, std::size_t n, double alpha) {
      double u500, v500, u875, v875;  // fp_n = 1 - exp(u) / n^v
      if (p > 2) {
        solve_coefficients(p,
                           -1.42764571687802,
                           1.26263336932151,
                           2,
                           -1.06141115981725,
                           1.28907991440387,
                           3,
                           u500,
                           v500);
        solve_coefficients(p,
                           -0.455179464070565,
                           1.11192541278794,
                           2,
                           -0.294241208320834,
                           1.09649329149811,
                           3,
                           u875,
                           v875);
      } else {  // p == 2
        u500 = 0.673292623522027;
        v500 = 0.691365864961895;
        u875 = 0.446537815635445;
        v875 = 1.06690782995919;
      }
      double fp_500_n = 1 - std::exp(u500) / std::pow(n, v500);
      double fp_875_n = 1 - std::exp(u875) / std::pow(n, v875);

      double fp_alpha_n;
      if (alpha <= 0.875) {
        fp_alpha_n = fp_500_n + (fp_875_n - fp_500_n) / 0.375 * (alpha - 0.5);
      } else {
        fp_alpha_n = fp_875_n + (1 - fp_875_n) / 0.125 * (alpha - 0.875);
      }
      return 1 / fp_alpha_n;
    }

    // Solve y_i = u - v * log(k_i * p^2), where y_i = log(-a_i / p^b_i), for i = 1, 2
    static void solve_coefficients(std::size_t p,
                                   double a1,
                                   double b1,
                                   double k1,
                                   double a2,
                                   double b2,
                                   double k2,
                                   double& u,
                                   double& v) {
      double y1 = std::log(-a1 / std::pow(p, b1));
      double y2 = std::log(-a2 / std::pow(p, b2));
      double x1 = std::log(k1 * p * p);
      double x2 = std::log(k2 * p * p);
      v = (y1 - y2) / (x2 - x1);
      u = y1 + v * x1;
    }

    // The rows of data listed in rows, in that order
    static matrix select_rows(const matrix& data,
                              const af::const_ref<std::size_t>& rows) {
      std::size_t p = data.accessor()[1];
      matrix result(af::c_grid<2>(rows.size(), p));
      for (std::size_t i = 0; i < rows.size(); i++) {
        std::copy(&data[rows[i] * p], &data[rows[i] * p] + p, &result[i * p]);
      }
      return result;
    }

    /**
     * Location, sample covariance matrix and its determinant of the rows of vecs
     */
    static estimate means_and_covariance(const matrix& vecs) {
      std::size_t n = vecs.accessor()[0];
      std::size_t p = vecs.accessor()[1];

      estimate e;
      e.T = af::shared<double>(p);
      for (std::size_t j = 0; j < p; j++) {
        double s = vecs[j];
        for (std::size_t i = 1; i < n; i++)
          s += vecs[i * p + j];
        e.T[j] = s * (1. / n);
      }
      e.S = matrix(af::c_grid<2>(p, p));
      for (std::size_t j = 0; j < p; j++) {
        for (std::size_t k = j; k < p; k++) {
          double s = 0.0;
          for (std::size_t i = 0; i < n; i++) {
            s += (vecs[i * p + j] - e.T[j]) * (vecs[i * p + k] - e.T[k]);
          }
          e.S[j * p + k] = e.S[k * p + j] = s / static_cast<double>(n - 1);
        }
      }
      e.det = af::matrix_determinant_via_lu(e.S.const_ref());
      return e;
    }

    // sample (without replacement) the data to select the same sample_size rows
    matrix sample_data(const matrix& data, std::size_t sample_size) {
      af::shared<std::size_t> rows =
        rng_.random_selection(data.accessor()[0], sample_size);
      return select_rows(data, rows.const_ref());
    }

    // Split the data sample into groups of approximately equal size
    std::vector<matrix> split_into_groups(const matrix& sample, std::size_t ngroups) {
      std::size_t sample_size = sample.accessor()[0];

      // random permutation
      af::shared<std::size_t> p = rng_.random_permutation(sample_size);

      // the first ngroups - rem groups have blocksize rows, the others one more
      std::size_t blocksize = sample_size / ngroups;
      std::size_t rem = sample_size % ngroups;
      std::vector<matrix> groups;
      std::size_t start = 0;
      for (std::size_t g = 0; g < ngroups; g++) {
        std::size_t size = g < ngroups - rem ? blocksize : blocksize + 1;
        groups.push_back(
          select_rows(sample, af::const_ref<std::size_t>(&p[start], size)));
        start += size;
      }
      return groups;
    }

    // Method 2 of subsection 3.1 of R&vD
    matrix form_initial_subset(std::size_t h, const matrix& data) {
      // permutation of input data for sampling
      af::shared<std::size_t> p = rng_.random_permutation(data.accessor()[0]);

      // draw random p+1 subset J (or larger if required)
      estimate e0;
      e0.det = 0.0;
      for (std::size_t subset_size = p_ + 1; !(e0.det > 0.0); subset_size++) {
        DIALS_ASSERT(subset_size <= p.size());
        e0 = means_and_covariance(
          select_rows(data, af::const_ref<std::size_t>(&p[0], subset_size)));
      }

      return concentration_step(h, data, e0);
    }

    /**
     * Practical application of Theorem 1 of R&vD: the h rows of data closest to
     * e. Sorting (distance, row) pairs puts rows of equal distance in row order, as
     * a stable sort would.
     */
    static matrix concentration_step(std::size_t h,
                                     const matrix& data,
                                     const estimate& e) {
      af::shared<double> d2s =
        maha_dist_sq(data.const_ref(), e.T.const_ref(), e.S.const_ref());
      std::vector<std::pair<double, std::size_t> > order(d2s.size());
      for (std::size_t i = 0; i < d2s.size(); i++) {
        order[i] = std::make_pair(d2s[i], i);
      }
      std::nth_element(order.begin(), order.begin() + h, order.end());
      std::sort(order.begin(), order.begin() + h);
      std::vector<std::size_t> rows(h);
      for (std::size_t i = 0; i < h; i++)
        rows[i] = order[i].second;
      return select_rows(data, af::const_ref<std::size_t>(&rows[0], h));
    }

    // An initial subset followed by k1 concentration steps
    estimate initial_trial(std::size_t h, const matrix& data) {
      estimate curr = means_and_covariance(form_initial_subset(h, data));
      for (std::size_t j = 0; j < k1_; j++) {  // take k1 steps
        estimate next = means_and_covariance(concentration_step(h, data, curr));

        // detS3 < detS2 < detS1 by Theorem 1. In practice (rounding errors?)
        // this is not always the case here. Ensure that curr.det is no smaller than
        // one billionth the value of next.det less than next.det
        DIALS_ASSERT(curr.det > (next.det - next.det / 1.0e9));
        curr = next;
      }
      return curr;
    }

    // Up to kmax concentration steps, stopping at convergence
    static estimate converge(std::size_t h,
                             const matrix& data,
                             estimate curr,
                             std::size_t kmax) {
      estimate next;
      for (std::size_t j = 0; j < kmax; j++) {
        next = means_and_covariance(concentration_step(h, data, curr));
        if (next.det == curr.det) break;
        curr = next;
      }
      return next;
    }

    // Sort trials by determinant (stable, like Python's sort)
    static void sort_by_det(std::vector<estimate>& trials) {
      std::stable_sort(
        trials.begin(), trials.end(), [](const estimate& a, const estimate& b) {
          return a.det < b.det;
        });
    }

    /**
     * When a dataset is small, perform the initial trials directly on the
     * whole dataset
     */
    estimate small_dataset_estimate() {
      std::vector<estimate> trials;
      for (std::size_t i = 0; i < n_trials_; i++)
        trials.push_back(initial_trial(h_, data_));

      // choose 10 trials with the lowest detS3
      sort_by_det(trials);
      std::vector<estimate> best_trials;
      for (std::size_t i = 0; i < 10; i++) {
        best_trials.push_back(converge(h_, data_, trials.at(i), k3_));
      }

      // Find the minimum covariance determinant from that set of 10
      sort_by_det(best_trials);
      return best_trials[0];
    }

    /**
     * When a dataset is large, construct disjoint subsets of the full data
     * and perform initial trials within each of these, then merge
     */
    estimate large_dataset_estimate() {
      std::size_t ngroups = n_ / min_group_size_;
      std::size_t sample_size = n_;
      if (ngroups >= max_n_groups_) {
        // sample the data and split into the maximum number of groups
        ngroups = max_n_groups_;
        sample_size = min_group_size_ * max_n_groups_;
      }

      // sample the data and split into groups
      matrix sampled = sample_data(data_, sample_size);
      std::vector<matrix> groups = split_into_groups(sampled, ngroups);

      // work within the groups now
      std::size_t n_trials = n_trials_ / ngroups;
      std::vector<estimate> trials;
      double h_frac = static_cast<double>(h_) / n_;
      for (std::size_t g = 0; g < groups.size(); g++) {
        std::size_t h_sub = static_cast<std::size_t>(groups[g].accessor()[0] * h_frac);
        std::vector<estimate> gp_trials;
        for (std::size_t i = 0; i < n_trials; i++) {
          gp_trials.push_back(initial_trial(h_sub, groups[g]));
        }

        // choose 10 trials with the lowest determinant
        sort_by_det(gp_trials);
        trials.insert(trials.end(),
                      gp_trials.begin(),
                      gp_trials.begin() + std::min<std::size_t>(10, gp_trials.size()));
      }

      // now have 10 best trials from each group. Work with the merged (==sampled)
      // set
      std::vector<estimate> mrgd_trials;
      std::size_t h_mrgd = static_cast<std::size_t>(sample_size * h_frac);
      for (std::size_t i = 0; i < trials.size(); i++) {
        estimate curr = trials[i];
        for (std::size_t j = 0; j < k2_; j++) {  // take k2 steps
          curr = means_and_covariance(concentration_step(h_mrgd, sampled, curr));
        }
        mrgd_trials.push_back(curr);
      }

      // sort trials by the lowest detS3 and work with the whole dataset now
      sort_by_det(mrgd_trials);

      // choose number of steps to iterate based on dataset size (ugly): k3 up to
      // n * p = 100000, then 10 falling by one per further 100000, then 1 from
      // 1000000
      std::size_t size = n_ * p_;
      std::size_t k4 = size <= 100000   ? k3_
                       : size > 1000000 ? 1
                                        : 11 - (size - 1) / 100000;

      // choose number of trials to look at based on number of obs (ugly)
      std::size_t n_reps = n_ > 5000 ? 1 : 10;

      std::vector<estimate> best_trials;
      for (std::size_t i = 0; i < n_reps; i++) {
        best_trials.push_back(converge(h_, data_, mrgd_trials.at(i), k4));
      }

      // Find the minimum covariance determinant from that set
      sort_by_det(best_trials);
      return best_trials[0];
    }

    matrix data_;
    scitbx::random::mersenne_twister& rng_;
    double alpha_;
    std::size_t max_n_groups_, min_group_size_, n_trials_, k1_, k2_, k3_;
    std::size_t n_, p_, h_;
    double consistency_fac_, finite_samp_fac_;
    estimate raw_;
  };

}}  // namespace dials::refinement

#endif  // DIALS_REFINEMENT_FAST_MCD_H
