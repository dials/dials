#ifndef DIALS_SCALING_SCALING_HELPER_H
#define DIALS_SCALING_SCALING_HELPER_H

#include <dials/array_family/scitbx_shared_and_versa.h>
#include <scitbx/sparse/matrix.h>
#include <scitbx/math/zernike.h>
#include <scitbx/math/basic_statistics.h>
#include <dials/error.h>
#include <scitbx/omp_fork_guard.h>
#include <math.h>
#include <dials/algorithms/refinement/gaussian_smoother.h>
#include <scitbx/random.h>
#include <cctbx/miller.h>
#include <cctbx/sgtbx/reciprocal_space_asu.h>
#include <scitbx/array_family/shared.h>
#include <algorithm>
#if defined(_OPENMP)
#include <omp.h>
#endif
#include <map>
#include <set>
#include <vector>

typedef scitbx::sparse::matrix<double>::column_type col_type;

namespace dials_scaling {

using namespace boost::python;
using namespace dials::refinement;

class GaussianSmootherFirstFixed : public dials::refinement::GaussianSmoother {
public:
  GaussianSmootherFirstFixed(vec2<double> x_range, std::size_t num_intervals)
      : GaussianSmoother(x_range, num_intervals) {}

  dials::refinement::SingleValueWeights value_weight_first_fixed(
    double x,
    const scitbx::af::const_ref<double> values) {
    // use sparse storage as only naverage (default 3) values are non-zero
    vector<double> weight(nvalues - 1);

    // normalised coordinate
    double z = (x - x0) / spacing_;
    double sumwv = 0.0;
    double sumweight = 0.0;

    vec2<int> irange = idx_range(z);

    for (int i = irange[0]; i < irange[1]; ++i) {
      double ds = (z - positions_[i]) / sigma_;
      double w = exp(-ds * ds);
      if (i > 0) {
        weight[i - 1] = w;
      }
      weight[i] = w;
      sumwv += w * values[i];
      sumweight += w;
    }

    double value;
    if (sumweight > 0.0) {
      value = sumwv / sumweight;
    } else {
      value = 0.0;
    }

    return SingleValueWeights(value, weight, sumweight);
  }

  dials::refinement::MultiValueWeights multi_value_weight_first_fixed(
    const scitbx::af::const_ref<double> x,
    const scitbx::af::const_ref<double> values) {
    // Use sparse storage as only naverage (default 3) values per row are
    // non-zero
    std::size_t npoints = x.size();  // # data
    DIALS_ASSERT(npoints > 1);
    matrix<double> weight(npoints, nvalues - 1);

    // Allocate space for the interpolated values and sumweights, with raw
    // refs for fastest access (See Michael Hohn's notes)
    scitbx::af::shared<double> value(npoints, scitbx::af::init_functor_null<double>());
    scitbx::af::ref<double> value_ref = value.ref();
    scitbx::af::shared<double> sumweight(npoints,
                                         scitbx::af::init_functor_null<double>());
    scitbx::af::ref<double> sumweight_ref = sumweight.ref();

    for (std::size_t irow = 0; irow < npoints; ++irow) {
      // normalised coordinate
      double z = (x[irow] - x0) / spacing_;
      double sumw = 0.0;
      double sumwv = 0.0;

      vec2<int> irange = idx_range(z);

      for (int icol = irange[0]; icol < irange[1]; ++icol) {
        double ds = (z - positions_[icol]) / sigma_;
        double w = exp(-ds * ds);
        if (icol > 0) {
          weight(irow, icol - 1) = w;
        }
        sumw += w;
        sumwv += w * values[icol];
      }
      sumweight_ref[irow] = sumw;

      if (sumw > 0.0) {
        value_ref[irow] = sumwv / sumw;
      } else {
        value_ref[irow] = 0.0;
      }
    }

    return MultiValueWeights(value, weight, sumweight);
  }
};

/**
 * Elementwise squaring of a matrix
 */
scitbx::sparse::matrix<double> elementwise_square(scitbx::sparse::matrix<double> m) {
  scitbx::sparse::matrix<double> result(m.n_rows(), m.n_cols());

  // outer loop iterate over the columns
  for (std::size_t j = 0; j < m.n_cols(); j++) {
    // inner loop iterate over the non-zero elements of the column
    for (scitbx::sparse::matrix<double>::row_iterator p = m.col(j).begin();
         p != m.col(j).end();
         ++p) {
      std::size_t i = p.index();
      result(i, j) = *p * *p;
    }
  }
  return result;
}

/**
 * exp48: cap each group's weights at ten times the group median, the groups
 * given in CSR form (members[offsets[i]:offsets[i+1]] are group i). Each
 * group's median is exact (the same value as median_functor) and the groups
 * are done in parallel; each reflection belongs to one group, so groups write
 * disjoint weights.
 */
inline void limit_outlier_weights_groups(double* w,
                                         std::size_t n_weights,
                                         const std::size_t* offsets,
                                         const std::size_t* members,
                                         long n_groups) {
#if defined(_OPENMP)
  bool par = n_groups > 1000 && scitbx::omp_fork_safe();
#pragma omp parallel if (par)
#endif
  {
    std::vector<double> these;
#if defined(_OPENMP)
#pragma omp for schedule(dynamic, 256)
#endif
    for (long i = 0; i < n_groups; ++i) {
      std::size_t b = offsets[i], e = offsets[i + 1], n = e - b;
      if (n == 0) continue;  // median_functor asserts; not reached in practice
      these.resize(n);
      for (std::size_t k = 0; k < n; ++k) these[k] = w[members[b + k]];
      double median;
      if (n == 1) {
        median = these[0];
      } else if (n == 2) {
        median = (these[0] + these[1]) / 2;
      } else {
        std::nth_element(these.begin(), these.begin() + n / 2, these.end());
        double k = these[n / 2];
        if (n % 2) {
          median = k;
        } else {
          median = (k + *std::max_element(these.begin(), these.begin() + n / 2)) / 2;
        }
      }
      double ceil = 10.0 * median;
      for (std::size_t k = b; k < e; ++k) {
        if (w[members[k]] > ceil) w[members[k]] = ceil;
      }
    }
  }
}

scitbx::af::shared<double> limit_outlier_weights(
  scitbx::af::shared<double> weights,
  scitbx::sparse::matrix<double> h_index_mat) {
  // exp48: groups gathered serially into CSR form, then capped in parallel
  long n_groups = h_index_mat.n_cols();
  std::vector<std::size_t> offsets(n_groups + 1, 0);
  std::vector<std::size_t> members;
  members.reserve(weights.size());
  for (long i = 0; i < n_groups; ++i) {
    const col_type column = h_index_mat.col(i);
    for (col_type::const_iterator it = column.begin(); it != column.end(); ++it) {
      std::size_t r = it.index();
      DIALS_ASSERT(r < weights.size());
      members.push_back(r);
    }
    offsets[i + 1] = members.size();
  }
  limit_outlier_weights_groups(
    weights.begin(), weights.size(), &offsets[0], members.data(), n_groups);
  return weights;
}

/**
 * exp48: limit_outlier_weights with the groups given as the column pointers
 * and row indices of the CSC n_refl x n_groups h_index matrix, so that no
 * scitbx sparse matrix has to be built (or copied) for it.
 */
scitbx::af::shared<double> limit_outlier_weights_csc(
  scitbx::af::shared<double> weights,
  scitbx::af::const_ref<std::size_t> indptr,
  scitbx::af::const_ref<std::size_t> indices) {
  DIALS_ASSERT(indptr.size() >= 1);
  long n_groups = (long)indptr.size() - 1;
  DIALS_ASSERT(indptr[n_groups] == indices.size());
  for (std::size_t k = 0; k < indices.size(); ++k) {
    DIALS_ASSERT(indices[k] < weights.size());
  }
  limit_outlier_weights_groups(
    weights.begin(), weights.size(), indptr.begin(), indices.begin(), n_groups);
  return weights;
}

scitbx::sparse::matrix<double> calculate_dIh_by_dpi(
  scitbx::af::shared<double> dIh,
  scitbx::af::shared<double> sumgsq,
  scitbx::sparse::matrix<double> h_index_mat,
  scitbx::sparse::matrix<double> derivatives) {
  // derivatives is a matrix where rows are params and cols are reflections
  int n_params = derivatives.n_rows();
  int n_groups = h_index_mat.n_cols();
  scitbx::sparse::matrix<double> dIh_by_dpi(n_groups, n_params);

  for (int i = 0; i < h_index_mat.n_cols(); ++i) {
    const col_type column = h_index_mat.col(i);
    // loop over reflection groups
    column.compact();
    for (col_type::const_iterator it = column.begin(); it != column.end(); ++it) {
      // so it.index gives index of a refl from group i
      int refl_idx = it.index();
      const col_type dgidx_by_dpi = derivatives.col(refl_idx);
      // deriv of one refl wrt all params
      for (col_type::const_iterator dgit = dgidx_by_dpi.begin();
           dgit != dgidx_by_dpi.end();
           ++dgit) {
        // dgit.index indicates which params have nonzero derivs
        dIh_by_dpi(i, dgit.index()) += (dIh[refl_idx] * *dgit / sumgsq[i]);
      }
    }
  }
  dIh_by_dpi.compact();
  return dIh_by_dpi;
}

scitbx::sparse::matrix<double> calculate_dIh_by_dpi_transpose(
  scitbx::af::shared<double> dIh,
  scitbx::af::shared<double> sumgsq,
  scitbx::sparse::matrix<double> h_index_mat,
  scitbx::sparse::matrix<double> derivatives) {
  // derivatives is a matrix where rows are params and cols are reflections
  int n_params = derivatives.n_rows();
  int n_groups = h_index_mat.n_cols();
  scitbx::sparse::matrix<double> dIh_by_dpi(n_params, n_groups);

  for (int i = 0; i < h_index_mat.n_cols(); ++i) {
    const col_type column = h_index_mat.col(i);
    // first loop over h_idx to get indices for a reflection group
    column.compact();
    scitbx::sparse::vector<double> deriv_of_group_by_params(n_params);
    for (col_type::const_iterator it = column.begin(); it != column.end(); ++it) {
      // it.index gives index of a refl from group i
      int refl_idx = it.index();
      const col_type dgidx_by_dpi = derivatives.col(refl_idx);
      // deriv of one refl wrt all params
      for (col_type::const_iterator dgit = dgidx_by_dpi.begin();
           dgit != dgidx_by_dpi.end();
           ++dgit) {
        // dgit.index indicates which params have nonzero derivs
        dIh_by_dpi(dgit.index(), i) += (dIh[refl_idx] * *dgit / sumgsq[i]);
      }
    }
  }
  dIh_by_dpi.compact();
  return dIh_by_dpi;
}

scitbx::sparse::matrix<double> calc_jacobian(scitbx::sparse::matrix<double> derivatives,
                                             scitbx::sparse::matrix<double> h_index_mat,
                                             scitbx::af::shared<double> Ih,
                                             scitbx::af::shared<double> g,
                                             scitbx::af::shared<double> dIh,
                                             scitbx::af::shared<double> sumgsq) {
  // derivatives is a matrix where rows are params and cols are reflections
  int n_params = derivatives.n_rows();
  int n_refl = derivatives.n_cols();

  scitbx::sparse::matrix<double> dIhbydpiT =
    calculate_dIh_by_dpi_transpose(dIh, sumgsq, h_index_mat, derivatives);
  scitbx::sparse::matrix<double> Jacobian(n_refl, n_params);

  for (int i = 0; i < h_index_mat.n_cols(); ++i) {
    const col_type column = h_index_mat.col(i);
    // first loop over h_idx to get indices for a reflection group
    column.compact();
    for (col_type::const_iterator it = column.begin(); it != column.end(); ++it) {
      // it.index gives index of a refl from group i
      int refl_idx = it.index();
      const col_type dgidx_by_dpi = derivatives.col(refl_idx);
      // deriv of one refl wrt all params
      dgidx_by_dpi.compact();
      // loop over nonzero elements of dgidx by dpi
      for (col_type::const_iterator dgit = dgidx_by_dpi.begin();
           dgit != dgidx_by_dpi.end();
           ++dgit) {
        // dgit.index indicates which params have nonzero derivs
        Jacobian(refl_idx, dgit.index()) -= *dgit * Ih[refl_idx];
      }
      // now loop over nonzero elements of dIhbydpi
      // get col corresponding to group
      const col_type dIh_col = dIhbydpiT.col(i);
      // now loop over nonzero params
      for (col_type::const_iterator dIit = dIh_col.begin(); dIit != dIh_col.end();
           ++dIit) {
        Jacobian(refl_idx, dIit.index()) -= g[refl_idx] * *dIit;
      }
    }
  }
  Jacobian.compact();
  return Jacobian;
}

/**
 * exp48: the same Jacobian as calc_jacobian, built one parameter column at a
 * time in parallel. derivatives is n_refl x n_params (columns are params, as
 * Ih_table.derivatives); h_index_mat is n_refl x n_groups. Each element gets
 * the same terms in the same order as calc_jacobian.
 */
scitbx::sparse::matrix<double> calc_jacobian_by_param(
  scitbx::sparse::matrix<double> derivatives,
  scitbx::sparse::matrix<double> h_index_mat,
  scitbx::af::shared<double> Ih,
  scitbx::af::shared<double> g,
  scitbx::af::shared<double> dIh,
  scitbx::af::shared<double> sumgsq) {
  long n_refl = derivatives.n_rows();
  long n_params = derivatives.n_cols();
  long n_groups = h_index_mat.n_cols();
  DIALS_ASSERT(h_index_mat.n_rows() == n_refl);
  DIALS_ASSERT(Ih.size() == n_refl && g.size() == n_refl && dIh.size() == n_refl);
  DIALS_ASSERT(sumgsq.size() == n_groups);
  // compact shared inputs before any thread reads them
  std::vector<int> group(n_refl, -1);
  for (long i = 0; i < n_groups; ++i) {
    const col_type column = h_index_mat.col(i);
    column.compact();
    for (col_type::const_iterator it = column.begin(); it != column.end(); ++it) {
      group[it.index()] = (int)i;
    }
  }
  for (long p = 0; p < n_params; ++p) derivatives.col(p).compact();
  for (long r = 0; r < n_refl; ++r) DIALS_ASSERT(group[r] >= 0);

  scitbx::sparse::matrix<double> Jacobian(n_refl, n_params);
#if defined(_OPENMP)
  bool par = n_params > 1 && n_refl > 20000 && scitbx::omp_fork_safe();
#pragma omp parallel if (par)
#endif
  {
    std::vector<double> dIh_by_group(n_groups, 0.0);
    std::vector<char> touched_flag(n_groups, 0);
    std::vector<int> touched;
#if defined(_OPENMP)
#pragma omp for schedule(dynamic, 1)
#endif
    for (long p = 0; p < n_params; ++p) {
      const col_type dcol = derivatives.col(p);
      col_type& jcol = Jacobian.col(p);
      touched.clear();
      for (col_type::const_iterator it = dcol.begin(); it != dcol.end(); ++it) {
        int r = it.index();
        int gi = group[r];
        if (!touched_flag[gi]) {
          touched_flag[gi] = 1;
          touched.push_back(gi);
        }
        dIh_by_group[gi] += (dIh[r] * *it / sumgsq[gi]);
        jcol[r] -= *it * Ih[r];
      }
      for (std::size_t k = 0; k < touched.size(); ++k) {
        int gi = touched[k];
        double v = dIh_by_group[gi];
        const col_type members = h_index_mat.col(gi);
        for (col_type::const_iterator it = members.begin(); it != members.end();
             ++it) {
          int r = it.index();
          jcol[r] -= g[r] * v;
        }
        dIh_by_group[gi] = 0.0;
        touched_flag[gi] = 0;
      }
      jcol.compact();
    }
  }
  return Jacobian;
}

/**
 * exp48: the chain-rule derivatives of a product of scale components, as
 * basis_functions._calculate_derivatives assembles them: block i (the columns
 * of derivatives[i]) is derivatives[i] with each row r multiplied by the
 * product of scales[j][r] (j != i, in order) and constant_g[r] (if given).
 * Built in one pass, each column written in order, so no compaction is
 * needed; the values are the same products as row_multiply's.
 */
scitbx::sparse::matrix<double> calculate_chained_derivatives(
  boost::python::list derivatives,
  boost::python::list scales,
  scitbx::af::const_ref<double> constant_g) {
  typedef scitbx::sparse::matrix<double> matrix_t;
  int n = boost::python::len(derivatives);
  DIALS_ASSERT(n == boost::python::len(scales) && n > 0);
  std::vector<matrix_t> d;
  std::vector<scitbx::af::shared<double> > s;
  std::size_t n_cols = 0;
  for (int i = 0; i < n; i++) {
    d.push_back(boost::python::extract<matrix_t>(derivatives[i])());
    s.push_back(boost::python::extract<scitbx::af::shared<double> >(scales[i])());
    n_cols += d.back().n_cols();
  }
  std::size_t n_obs = d[0].n_rows();
  for (int i = 0; i < n; i++) {
    DIALS_ASSERT(d[i].n_rows() == n_obs && s[i].size() == n_obs);
  }
  bool has_g = constant_g.size() > 0;
  if (has_g) DIALS_ASSERT(constant_g.size() == n_obs);
  matrix_t result(n_obs, n_cols);
  std::vector<double> mult(n_obs);
  std::size_t col0 = 0;
  for (int i = 0; i < n; i++) {
    for (std::size_t r = 0; r < n_obs; r++) mult[r] = 1.0;
    for (int j = 0; j < n; j++) {
      if (j == i) continue;
      const double* sj = s[j].begin();
      for (std::size_t r = 0; r < n_obs; r++) mult[r] *= sj[r];
    }
    if (has_g) {
      for (std::size_t r = 0; r < n_obs; r++) mult[r] *= constant_g[r];
    }
    matrix_t& m = d[i];
    m.compact();
    long nc = (long)m.n_cols();
    // (an OpenMP loop over the columns gave no gain on 6NKQ)
    for (long c = 0; c < nc; c++) {
      const matrix_t::column_type& in = m.col(c);
      matrix_t::column_type& out = result.col(col0 + c);
      for (matrix_t::const_row_iterator p = in.begin(); p != in.end(); ++p) {
        std::size_t r = p.index();
        out[r] = *p * mult[r];
      }
      out.set_compact(true);
    }
    col0 += m.n_cols();
  }
  return result;
}

scitbx::sparse::matrix<double> row_multiply(scitbx::sparse::matrix<double> m,
                                            scitbx::af::const_ref<double> v) {
  DIALS_ASSERT(m.n_rows() == v.size());

  // call compact to ensure that each elt of the matrix is only defined once
  m.compact();

  scitbx::sparse::matrix<double> result(m.n_rows(), m.n_cols());

  // outer loop iterate over the columns
  for (std::size_t j = 0; j < m.n_cols(); j++) {
    // inner loop iterate over the non-zero elements of the column
    for (scitbx::sparse::matrix<double>::row_iterator p = m.col(j).begin();
         p != m.col(j).end();
         ++p) {
      std::size_t i = p.index();
      result(i, j) = *p * v[i];
    }
  }
  return result;
}

scitbx::af::shared<scitbx::vec2<double> > calc_theta_phi(
  scitbx::af::shared<scitbx::vec3<double> > xyz) {
  // physics conventions, phi from 0 to 2pi (xy plane, 0 along x axis), theta from 0 to
  // pi (angle from z)
  int n_obs = xyz.size();
  scitbx::af::shared<scitbx::vec2<double> > theta_phi(n_obs);
  for (int i = 0; i < n_obs; i++) {
    theta_phi[i] = scitbx::vec2<double>(
      std::atan2(pow(pow(xyz[i][1], 2) + pow(xyz[i][0], 2), 0.5), xyz[i][2]),
      fmod(std::atan2(xyz[i][1], xyz[i][0]) + (2.0 * scitbx::constants::pi),
           2.0 * scitbx::constants::pi));
    // atan2 returns in -pi to pi range, with 0 along x. We want to make it go from 0 to
    // 2pi
  }
  return theta_phi;
}

scitbx::af::shared<std::size_t> calc_lookup_index(
  scitbx::af::shared<scitbx::vec2<double> > theta_phi,
  double points_per_degree) {
  // theta index 0 to 2pi (shift by pi from input theta),
  scitbx::af::shared<std::size_t> lookup_index(theta_phi.size());
  for (int i = 0; i < theta_phi.size(); ++i) {
    lookup_index[i] =
      int(360.0 * points_per_degree
            * floor(theta_phi[i][0] * points_per_degree * 180.0 / scitbx::constants::pi)
          + floor(theta_phi[i][1] * 180.0 * points_per_degree / scitbx::constants::pi));
  }
  return lookup_index;
}

/**
 * The whole iterative normalised-deviation outlier rejection in one pass.
 * Each symmetry group is independent: repeatedly compute each member's
 * deviation from the weighted mean of the other members, and reject the
 * worst while it exceeds zmax and the group has more than two members.
 * Same rule as NormDevOutlierRejection, without rebuilding the table between
 * rounds. Returns the rejected row indices.
 */
inline scitbx::af::shared<std::size_t> normdev_outlier_rejection(
  scitbx::af::const_ref<std::size_t> const& group,
  scitbx::af::const_ref<double> const& intensity,
  scitbx::af::const_ref<double> const& g,
  scitbx::af::const_ref<double> const& w,
  double zmax) {
  std::size_t n = group.size();
  DIALS_ASSERT(intensity.size() == n && g.size() == n && w.size() == n);
  std::size_t n_groups = 0;
  for (std::size_t i = 0; i < n; ++i) n_groups = std::max(n_groups, group[i] + 1);
  // rows of each group, in row order (counting sort)
  std::vector<std::size_t> start(n_groups + 1, 0), rows(n);
  for (std::size_t i = 0; i < n; ++i) start[group[i] + 1]++;
  for (std::size_t k = 0; k < n_groups; ++k) start[k + 1] += start[k];
  {
    std::vector<std::size_t> fill(start.begin(), start.end() - 1);
    for (std::size_t i = 0; i < n; ++i) rows[fill[group[i]]++] = i;
  }
  // (round, row) of each rejection, to report in the order the
  // round-by-round implementation found them
  std::vector<std::pair<std::size_t, std::size_t> > found;
  std::vector<std::size_t> members;
  for (std::size_t k = 0; k < n_groups; ++k) {
    members.assign(rows.begin() + start[k], rows.begin() + start[k + 1]);
    for (std::size_t round = 0; members.size() > 2; ++round) {
      double s1 = 0, s2 = 0;
      for (std::size_t m = 0; m < members.size(); ++m) {
        std::size_t i = members[m];
        s1 += w[i] * g[i] * intensity[i];
        s2 += w[i] * g[i] * g[i];
      }
      double max_z = zmax;
      std::size_t worst = members.size();
      for (std::size_t m = 0; m < members.size(); ++m) {
        std::size_t i = members[m];
        double o1 = s1 - w[i] * g[i] * intensity[i];
        double o2 = s2 - w[i] * g[i] * g[i];
        DIALS_ASSERT(w[i] > 0);
        double z;
        if (o2 == 0.0) {
          z = 1000;  // as in the Python: force rejection
        } else {
          z = std::abs((intensity[i] - g[i] * o1 / o2)
                       / std::sqrt(1.0 / w[i] + g[i] * g[i] / o2));
        }
        if (z > max_z) {
          max_z = z;
          worst = m;
        }
      }
      if (worst == members.size()) break;
      found.push_back(std::make_pair(round, members[worst]));
      members.erase(members.begin() + worst);
    }
  }
  std::sort(found.begin(), found.end());
  scitbx::af::shared<std::size_t> outliers(found.size());
  for (std::size_t m = 0; m < found.size(); ++m) outliers[m] = found[m].second;
  return outliers;
}

boost::python::tuple determine_outlier_indices(
  scitbx::sparse::matrix<double> h_index_mat,
  scitbx::af::shared<double> z_scores,
  double zmax) {
  scitbx::af::shared<std::size_t> outlier_indices;
  scitbx::af::shared<std::size_t> other_potential_outlier_indices;
  for (int i = 0; i < h_index_mat.n_cols(); ++i) {
    const col_type column = h_index_mat.col(i);
    column.compact();
    double max_z = zmax;  // copy value//
    int n_elem = 0;
    int index_of_max = 0;
    for (col_type::const_iterator it = column.begin(); it != column.end(); ++it) {
      double val = z_scores[it.index()];
      if (val > max_z) {
        max_z = val;
        index_of_max = it.index();
      }
      ++n_elem;
    }
    if (n_elem > 2 && max_z > zmax) {
      // want to get indices of other potential outliers too
      outlier_indices.push_back(index_of_max);
      for (col_type::const_iterator it = column.begin(); it != column.end(); ++it) {
        if (it.index() != index_of_max) {
          other_potential_outlier_indices.push_back(it.index());
        }
      }
    }
  }
  return boost::python::make_tuple(outlier_indices, other_potential_outlier_indices);
}

/**
 * Variance of each reflection's inverse scale by error propagation,
 * sigmasq[i] = J_i * var_cov * J_i^T, where J_i holds the derivatives of the
 * scale of reflection i with respect to all model parameters.
 *
 * The scale is the product of the component scales, so its derivative with
 * respect to a parameter of one component is that component's derivative
 * times the scales of the other components. Parameters are ordered by
 * component, as in var_cov. A component with a fixed parameter has fewer
 * derivative columns than n_params.
 */
scitbx::af::shared<double> calc_sigmasq(boost::python::list derivatives,
                                        boost::python::list scales,
                                        boost::python::list n_params,
                                        scitbx::sparse::matrix<double> var_cov_matrix) {
  typedef scitbx::sparse::matrix<double> matrix_type;
  std::size_t n_param = var_cov_matrix.n_cols();
  var_cov_matrix.compact();
  std::vector<double> var_cov(n_param * n_param);  // dense, column k at k * n_param
  for (std::size_t k = 0; k < n_param; k++) {
    const col_type& column = var_cov_matrix.col(k);
    for (col_type::const_iterator p = column.begin(); p != column.end(); ++p) {
      var_cov[k * n_param + p.index()] = *p;
    }
  }

  int n_components = boost::python::len(derivatives);
  std::vector<const matrix_type*> d;
  std::vector<scitbx::af::const_ref<double> > s;
  for (int c = 0; c < n_components; c++) {
    d.push_back(&boost::python::extract<const matrix_type&>(derivatives[c])());
    DIALS_ASSERT(d[c]->n_cols() <= boost::python::extract<std::size_t>(n_params[c])());
    d[c]->compact();
    s.push_back(boost::python::extract<scitbx::af::const_ref<double> >(scales[c]));
  }

  // Build the jacobian in compressed row storage: row i is at start[i] to start[i+1].
  // exp48: built in parallel over the columns (atomic counts and slots), then
  // each row sorted by column index, which is the order the serial build
  // gave (columns in increasing global index), so the sums are unchanged.
  std::size_t n_refl = d[0]->n_rows();
  std::vector<int> col_component, col_global;
  std::vector<std::size_t> col_local;
  {
    std::size_t block_start = 0;
    for (int c = 0; c < n_components; c++) {
      for (std::size_t j = 0; j < d[c]->n_cols(); j++) {
        col_component.push_back(c);
        col_local.push_back(j);
        col_global.push_back((int)(block_start + j));
      }
      block_start += boost::python::extract<int>(n_params[c]);
    }
    DIALS_ASSERT(block_start == n_param);
  }
  long n_cols_all = (long)col_component.size();
  // exp48: built over chunks of rows in parallel: each chunk finds its rows
  // in every column by binary search (the columns are sorted by row) and
  // fills them visiting the columns in increasing global index, so each row
  // is in column order (as the serial build gave) with no atomics or sort.
  bool par_build = false;
  int n_chunks = 1;
#if defined(_OPENMP)
  par_build = n_refl > 20000 && scitbx::omp_fork_safe();
  if (par_build) n_chunks = 4 * omp_get_max_threads();
#endif
  if ((std::size_t)n_chunks > n_refl) n_chunks = (int)std::max<std::size_t>(n_refl, 1);
  std::vector<std::size_t> chunk_row(n_chunks + 1);
  for (int t = 0; t <= n_chunks; t++) {
    chunk_row[t] = (std::size_t)((double)n_refl * t / n_chunks);
  }
  chunk_row[n_chunks] = n_refl;
  // offsets[t * (n_cols_all + 1) + cc]: within column cc, the first element of
  // row >= chunk_row[t]; one extra row of offsets for the end
  std::vector<int> offsets((std::size_t)(n_chunks + 1) * n_cols_all);
#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 1) if (par_build)
#endif
  for (long cc = 0; cc < n_cols_all; cc++) {
    const col_type& column = d[col_component[cc]]->col(col_local[cc]);
    col_type::const_iterator first = column.begin();
    const int n = column.end() - first;
    int lo = 0;
    for (int t = 0; t <= n_chunks; t++) {
      // first element with row >= chunk_row[t], searching from lo
      std::size_t r = chunk_row[t];
      int l = lo, h = n;
      while (l < h) {
        int m = l + (h - l) / 2;
        col_type::const_iterator q = first;
        q += m;
        if (q.index() < r) l = m + 1; else h = m;
      }
      offsets[(std::size_t)t * n_cols_all + cc] = l;
      lo = l;
    }
  }
  std::vector<std::size_t> start(n_refl + 1, 0);
#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 1) if (par_build)
#endif
  for (int t = 0; t < n_chunks; t++) {
    for (long cc = 0; cc < n_cols_all; cc++) {
      const col_type& column = d[col_component[cc]]->col(col_local[cc]);
      col_type::const_iterator p = column.begin();
      p += offsets[(std::size_t)t * n_cols_all + cc];
      col_type::const_iterator e = column.begin();
      e += offsets[(std::size_t)(t + 1) * n_cols_all + cc];
      for (; p != e; ++p) start[p.index() + 1]++;
    }
  }
  for (std::size_t i = 0; i < n_refl; i++) {
    start[i + 1] += start[i];
  }
  std::vector<int> index(start[n_refl]);
  std::vector<double> value(start[n_refl]);
  std::vector<std::size_t> next(start.begin(), start.end() - 1);
#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic, 1) if (par_build)
#endif
  for (int t = 0; t < n_chunks; t++) {
    for (long cc = 0; cc < n_cols_all; cc++) {
      const int c = col_component[cc];
      const col_type& column = d[c]->col(col_local[cc]);
      col_type::const_iterator p = column.begin();
      p += offsets[(std::size_t)t * n_cols_all + cc];
      col_type::const_iterator e = column.begin();
      e += offsets[(std::size_t)(t + 1) * n_cols_all + cc];
      for (; p != e; ++p) {
        std::size_t i = p.index();
        double v = *p;
        for (int c2 = 0; c2 < n_components; c2++) {
          if (c2 != c) v *= s[c2][i];
        }
        std::size_t slot = next[i]++;
        index[slot] = col_global[cc];
        value[slot] = v;
      }
    }
  }

  scitbx::af::shared<double> sigmasq(n_refl);
  // exp48: reflections are independent
  long n_refl_l = (long)n_refl;
#if defined(_OPENMP)
  bool par = n_refl > 20000 && scitbx::omp_fork_safe();
#pragma omp parallel for schedule(static) if (par)
#endif
  for (long ii = 0; ii < n_refl_l; ii++) {
    std::size_t i = (std::size_t)ii;
    for (std::size_t p = start[i]; p < start[i + 1]; p++) {
      const double* var_cov_col = &var_cov[index[p] * n_param];
      double result = 0;
      for (std::size_t q = start[i]; q < start[i + 1]; q++) {
        // separate statements so that clang does not fuse the multiply and add,
        // which keeps the result identical to the sparse dot product used before
        double term = value[q] * var_cov_col[index[q]];
        result += term;
      }
      sigmasq[i] += value[p] * result;
    }
  }
  return sigmasq;
}

scitbx::af::shared<scitbx::vec3<double> > rotate_vectors_about_axis(
  scitbx::af::shared<scitbx::vec3<double> > const rot_axis,
  scitbx::af::shared<scitbx::vec3<double> > const vectors,
  scitbx::af::shared<double> const angles) {
  // first normalise rotation axis
  double modulus = pow(
    (pow(rot_axis[0][0], 2) + pow(rot_axis[0][1], 2) + pow(rot_axis[0][2], 2)), 0.5);
  double ux = rot_axis[0][0] / modulus;
  double uy = rot_axis[0][1] / modulus;
  double uz = rot_axis[0][2] / modulus;
  int n_obs = angles.size();
  scitbx::af::shared<scitbx::vec3<double> > rotated_vectors(n_obs);

  for (int i = 0; i < n_obs; i++) {
    double cos_angle = std::cos(angles[i]);
    double sin_angle = std::sin(angles[i]);
    rotated_vectors[i] = scitbx::vec3<double>(
      (((cos_angle + ((pow(ux, 2)) * (1.0 - cos_angle))) * vectors[i][0])
       + (((ux * uy * (1.0 - cos_angle)) - (uz * sin_angle)) * vectors[i][1])
       + (((uz * ux * (1.0 - cos_angle)) + (uy * sin_angle)) * vectors[i][2])),
      ((((ux * uy * (1.0 - cos_angle)) + (uz * sin_angle)) * vectors[i][0])
       + ((cos_angle + ((pow(uy, 2)) * (1.0 - cos_angle))) * vectors[i][1])
       + (((uz * uy * (1.0 - cos_angle)) - (ux * sin_angle)) * vectors[i][2])),
      ((((ux * uz * (1.0 - cos_angle)) - (uy * sin_angle)) * vectors[i][0])
       + (((uy * uz * (1.0 - cos_angle)) + (ux * sin_angle)) * vectors[i][1])
       + ((cos_angle + ((pow(uz, 2)) * (1.0 - cos_angle))) * vectors[i][2])));
  }
  return rotated_vectors;
}

/**
 * Spherical harmonic table
 */

using scitbx::math::zernike::log_factorial_generator;
using scitbx::math::zernike::nss_spherical_harmonics;
using scitbx::sparse::matrix;
using scitbx::sparse::vector;

boost::python::tuple calculate_harmonic_tables_from_selections(
  scitbx::af::shared<std::size_t> s0_selection,
  scitbx::af::shared<std::size_t> s1_selection,
  boost::python::list coefficients_list) {
  int n_refl = s0_selection.size();
  int n_param = boost::python::len(coefficients_list);
  boost::python::list output_coefficients_list;
  matrix<double> coefficients_matrix(n_refl, n_param);
  // loop though each param first, then loop over selection
  for (int i = 0; i < n_param; ++i) {
    scitbx::af::shared<double> coefs =
      boost::python::extract<scitbx::af::shared<double> >(coefficients_list[i]);
    scitbx::af::shared<double> coef_for_output(n_refl);
    // loop though each reflection
    for (int j = 0; j < n_refl; ++j) {
      double val0 = coefs[s0_selection[j]];
      double val1 = coefs[s1_selection[j]];
      double value = (val0 + val1) / 2.0;
      coefficients_matrix(j, i) = value;
      coef_for_output[j] = value;
    }
    output_coefficients_list.append(coef_for_output);
  }
  return boost::python::make_tuple(output_coefficients_list, coefficients_matrix);
}

matrix<double> create_sph_harm_table(
  scitbx::af::shared<scitbx::vec2<double> > const s0_theta_phi,
  scitbx::af::shared<scitbx::vec2<double> > const s1_theta_phi,
  int lmax) {
  nss_spherical_harmonics<double> nsssphe(
    lmax, 50000, log_factorial_generator<double>((2 * lmax) + 1));
  int n_abs_param = (2 * lmax) + (pow(double(lmax), 2));
  int n_obs = s1_theta_phi.size();
  matrix<double> sph_harm_terms_(n_abs_param, n_obs);
  double sqrt2 = 1.414213562;
  int counter = 0;
  for (int l = 1; l < lmax + 1; l++) {
    for (int m = -1 * l; m < l + 1; m++) {
      if (m < 0) {
        double prefactor = sqrt2 * pow(-1.0, m) / 2.0;
        for (int i = 0; i < n_obs; i++) {
          sph_harm_terms_(counter, i) =
            prefactor
            * (nsssphe
                 .spherical_harmonic_direct(
                   l, -1 * m, s0_theta_phi[i][0], s0_theta_phi[i][1])
                 .imag()
               + nsssphe
                   .spherical_harmonic_direct(
                     l, -1 * m, s1_theta_phi[i][0], s1_theta_phi[i][1])
                   .imag());
        }
      } else if (m == 0) {
        for (int i = 0; i < n_obs; i++) {
          sph_harm_terms_(counter, i) =
            (0.5
             * (nsssphe
                  .spherical_harmonic_direct(
                    l, 0, s0_theta_phi[i][0], s0_theta_phi[i][1])
                  .real()
                + nsssphe
                    .spherical_harmonic_direct(
                      l, 0, s1_theta_phi[i][0], s1_theta_phi[i][1])
                    .real()));
        }
      } else {
        double prefactor = sqrt2 * pow(-1.0, m) / 2.0;
        for (int i = 0; i < n_obs; i++) {
          double val = prefactor
                       * (nsssphe
                            .spherical_harmonic_direct(
                              l, m, s0_theta_phi[i][0], s0_theta_phi[i][1])
                            .real()
                          + nsssphe
                              .spherical_harmonic_direct(
                                l, m, s1_theta_phi[i][0], s1_theta_phi[i][1])
                              .real());
          sph_harm_terms_(counter, i) = val;
        }
      }
      counter += 1;
    }
  }
  return sph_harm_terms_;
}

boost::python::list create_sph_harm_lookup_table(int lmax, int points_per_degree) {
  // exp48: every (l, m) table is filled in parallel over grid points
  // (boost::math::spherical_harmonic is a pure function); tables are
  // allocated serially and appended to the Python list afterwards.
  nss_spherical_harmonics<double> nsssphe(
    lmax, 50000, log_factorial_generator<double>((2 * lmax) + 1));
  boost::python::list coefficients_list;
  double sqrt2 = 1.414213562;
  int n_items = 360 * 180 * points_per_degree * points_per_degree;
  std::vector<scitbx::af::shared<double> > tables;
  std::vector<int> ls, ms;
  for (int l = 1; l < lmax + 1; l++) {
    for (int m = -1 * l; m < l + 1; m++) {
      tables.push_back(scitbx::af::shared<double>(
        n_items, scitbx::af::init_functor_null<double>()));
      ls.push_back(l);
      ms.push_back(m);
    }
  }
  std::vector<double*> out(tables.size());
  for (std::size_t t = 0; t < tables.size(); ++t) out[t] = tables[t].begin();
  long n_tables = static_cast<long>(tables.size());
  long n_total = n_tables * n_items;
  bool par = scitbx::omp_fork_safe();
#pragma omp parallel for schedule(static) if (par)
  for (long k = 0; k < n_total; ++k) {
    long t = k / n_items;
    int i = static_cast<int>(k % n_items);
    int l = ls[t];
    int m = ms[t];
    double theta = (floor(i / (360.0 * points_per_degree)) * scitbx::constants::pi
                    / (180.0 * points_per_degree));
    double phi = ((i % (360 * points_per_degree)) * scitbx::constants::pi
                  / (180.0 * points_per_degree));
    double v;
    if (m < 0) {
      double prefactor = sqrt2 * pow(-1.0, m);
      v = prefactor * (nsssphe.spherical_harmonic_direct(l, -1 * m, theta, phi).imag());
    } else if (m == 0) {
      v = nsssphe.spherical_harmonic_direct(l, 0, theta, phi).real();
    } else {
      double prefactor = sqrt2 * pow(-1.0, m);
      v = prefactor * (nsssphe.spherical_harmonic_direct(l, m, theta, phi).real());
    }
    out[t][i] = v;
  }
  for (std::size_t t = 0; t < tables.size(); ++t) coefficients_list.append(tables[t]);
  return coefficients_list;
}

double average_intensity_variance_unweighted(
  scitbx::af::const_ref<cctbx::miller::index<> > const& unmerged_indices,
  scitbx::af::const_ref<double> const& unmerged_data) {
  // Formula based on https://wiki.uni-konstanz.de/xds/index.php?title=CC1/2
  // referred to there as s^2_{y}
  if (unmerged_indices.size() == 0) {
    return 0;
  }
  double N = 0.0;
  std::size_t group_begin = 0;
  std::size_t group_end = 1;
  double sumx = 0.0;
  double sumx2 = 0.0;

  auto process_group = [&](std::size_t begin, std::size_t end) {
    std::size_t n = end - begin;
    // We are calculating the variance of all reflections across the dataset,
    // which we can include individuals - this is important in the case of
    // merged data like dano.
    // if (n < 2) {
    //  group_begin = group_end;
    //  continue;
    //}
    double group_sumx = 0.0;
    for (std::size_t i = begin; i < end; ++i) {
      group_sumx += unmerged_data[i];
    }
    double xbar = group_sumx / n;
    sumx += xbar;
    sumx2 += xbar * xbar;
    N += 1;
  };
  // Processes groups, except final, due to detecting on miller index change
  for (; group_end < unmerged_indices.size(); group_end++) {
    if (unmerged_indices[group_end] != unmerged_indices[group_begin]) {
      process_group(group_begin, group_end);
      group_begin = group_end;
    }
  }
  // process the final group
  process_group(group_begin, unmerged_indices.size());
  if (N < 2) {
    return 0;
  }
  return (sumx2 - ((sumx * sumx) / N)) / (N - 1);
}

double average_intensity_variance(
  scitbx::af::const_ref<cctbx::miller::index<> > const& unmerged_indices,
  scitbx::af::const_ref<double> const& unmerged_data,
  scitbx::af::const_ref<double> const& unmerged_sigmas) {
  // Formula based on https://wiki.uni-konstanz.de/xds/index.php?title=CC1/2
  // referred to there as s^2_{y_w}
  double N = 0.0;
  CCTBX_ASSERT(unmerged_sigmas.all_gt(0.0));
  if (unmerged_indices.size() == 0) {
    return 0;
  }
  std::size_t group_begin = 0;
  std::size_t group_end = 1;
  double sumx = 0.0;
  double sumx2 = 0.0;

  auto process_group = [&](std::size_t begin, std::size_t end) {
    std::size_t n = end - begin;
    double sumw = 0.;
    double sumwx = 0.;
    for (std::size_t index = begin; index < end; index++) {
      double invw = 1.0 / std::pow(unmerged_sigmas[index], 2);
      sumw += invw;
      sumwx += invw * unmerged_data[index];
    }
    double xbar = sumwx / sumw;
    sumx += xbar;
    sumx2 += (xbar * xbar);
    N += 1;
  };

  // Processes groups, except final, due to detecting on miller index change
  for (; group_end < unmerged_indices.size(); group_end++) {
    if (unmerged_indices[group_end] != unmerged_indices[group_begin]) {
      process_group(group_begin, group_end);
      group_begin = group_end;
    }
  }
  // process the final group
  process_group(group_begin, unmerged_indices.size());
  if (N < 2) {
    return 0;
  }
  return (sumx2 - ((sumx * sumx) / N)) / (N - 1);
}

tuple mean_sample_variance_unweighted(
  scitbx::af::const_ref<cctbx::miller::index<> > const& unmerged_indices,
  scitbx::af::const_ref<double> const& unmerged_data) {
  double sample_variances_sum = 0.0;
  double N = 0.;
  if (unmerged_indices.size() == 0) {
    return make_tuple(0, 0);
  }

  auto process_group = [&](std::size_t begin, std::size_t end) {
    std::size_t n = end - begin;
    if (n < 2) {
      return;
    }
    double sumx2 = 0.;
    double sumx = 0.;
    for (std::size_t index = begin; index < end; index++) {
      sumx2 += unmerged_data[index] * unmerged_data[index];
      sumx += unmerged_data[index];
    }
    double a = sumx2;
    double b = std::pow(sumx, 2) / n;
    double s_eiw2 = 2.0 * (a - b) / (n * (n - 1));
    sample_variances_sum += s_eiw2;
    N += 1;
  };

  std::size_t group_begin = 0;
  std::size_t group_end = 1;
  // Formula based on https://wiki.uni-konstanz.de/xds/index.php?title=CC1/2
  // referred to there as s^2_{ei}
  for (; group_end < unmerged_indices.size(); group_end++) {
    if (unmerged_indices[group_end] != unmerged_indices[group_begin]) {
      process_group(group_begin, group_end);
      group_begin = group_end;
    }
  }
  // process the final group
  process_group(group_begin, unmerged_indices.size());
  if (N == 0) {
    return make_tuple(0, 0);
  }
  return make_tuple(sample_variances_sum / N, N);
}

tuple mean_sample_variance(
  scitbx::af::const_ref<cctbx::miller::index<> > const& unmerged_indices,
  scitbx::af::const_ref<double> const& unmerged_data,
  scitbx::af::const_ref<double> const& unmerged_sigmas) {
  // Formula based on  https://doi.org/10.1107/S2059798320006348,
  // which is an updated version of the definition in
  // https://wiki.uni-konstanz.de/xds/index.php?title=CC1/2 referred to there as
  // s^2_{ei_w}
  double weighted_sample_variances_sum = 0.0;
  double N = 0.;
  CCTBX_ASSERT(unmerged_sigmas.all_gt(0.0));
  if (unmerged_indices.size() == 0) {
    return make_tuple(0, 0);
  }

  auto process_group = [&](std::size_t begin, std::size_t end) {
    std::size_t n = end - begin;
    if (n < 2) {
      return;
    }
    double sumw = 0.;
    double sumw2 = 0.;
    double sumwx2 = 0.;
    double sumwx = 0.;
    for (std::size_t index = begin; index < end; index++) {
      double invw = 1.0 / std::pow(unmerged_sigmas[index], 2);
      sumw += invw;
      sumw2 += invw * invw;
      sumwx2 += invw * unmerged_data[index] * unmerged_data[index];
      sumwx += invw * unmerged_data[index];
    }
    if (sumw <= 0.0) {
      return;
    }
    double a = sumwx2 / sumw;
    double b = std::pow(sumwx / sumw, 2);
    double c = ((sumw * sumw) / sumw2) - 1;
    if (c <= 0.0) {
      return;
    }
    double prefactor = 2.0 / c;
    double s_eiw2 = prefactor * (a - b);
    weighted_sample_variances_sum += s_eiw2;
    N += 1;
  };

  std::size_t group_begin = 0;
  std::size_t group_end = 1;
  // Processes groups, except final, due to detecting on miller index change
  for (; group_end < unmerged_indices.size(); group_end++) {
    if (unmerged_indices[group_end] != unmerged_indices[group_begin]) {
      process_group(group_begin, group_end);
      group_begin = group_end;
    }
  }
  // process the final group
  process_group(group_begin, unmerged_indices.size());
  if (N == 0) {
    return make_tuple(0, 0);
  }
  return make_tuple(weighted_sample_variances_sum / N, N);
}

// adaptation of cctbx/miller/merge_equivalents.h
class split_unmerged {
public:
  split_unmerged(scitbx::af::const_ref<cctbx::miller::index<> > const& unmerged_indices,
                 scitbx::af::const_ref<double> const& unmerged_data,
                 scitbx::af::const_ref<double> const& unmerged_sigmas,
                 bool weighted = true,
                 unsigned seed = 0) {
    if (unmerged_indices.size() == 0) return;
    if (seed != 0) gen.seed(seed);
    CCTBX_ASSERT(unmerged_sigmas.all_gt(0.0));
    std::size_t group_begin = 0;
    std::size_t group_end = 1;
    for (; group_end < unmerged_indices.size(); group_end++) {
      if (unmerged_indices[group_end] != unmerged_indices[group_begin]) {
        process_group(group_begin,
                      group_end,
                      unmerged_indices[group_begin],
                      unmerged_data,
                      unmerged_sigmas,
                      weighted);
        group_begin = group_end;
      }
    }
    process_group(group_begin,
                  group_end,
                  unmerged_indices[group_begin],
                  unmerged_data,
                  unmerged_sigmas,
                  weighted);
  }

  scitbx::af::shared<double> data1() const {
    return data_1;
  }

  scitbx::af::shared<double> data2() const {
    return data_2;
  }

  scitbx::af::shared<double> sigma1() const {
    return sigma_1;
  }

  scitbx::af::shared<double> sigma2() const {
    return sigma_2;
  }

  scitbx::af::shared<int> n1() const {
    return n_1;
  }

  scitbx::af::shared<int> n2() const {
    return n_2;
  }

  scitbx::af::shared<cctbx::miller::index<> > indices() const {
    return indices_;
  }

protected:
  scitbx::af::shared<double> data_1;
  scitbx::af::shared<double> data_2;
  scitbx::af::shared<double> sigma_1;
  scitbx::af::shared<double> sigma_2;
  scitbx::af::shared<int> n_1;
  scitbx::af::shared<int> n_2;
  scitbx::af::shared<cctbx::miller::index<> > indices_;
  void process_group(std::size_t group_begin,
                     std::size_t group_end,
                     cctbx::miller::index<> const& current_index,
                     scitbx::af::const_ref<double> const& unmerged_data,
                     scitbx::af::const_ref<double> const& unmerged_sigmas,
                     bool weighted) {
    const std::size_t n = group_end - group_begin;
    if (n < 2) {
      return;
    } else {
      // temp is a copy of the array of intensites of each observation
      std::vector<double> temp(n), temp_w(n);
      for (std::size_t i = 0; i < n; i++) {
        temp[i] = unmerged_data[group_begin + i];
        if (weighted) {
          temp_w[i] =
            1.0 / (unmerged_sigmas[group_begin + i] * unmerged_sigmas[group_begin + i]);
        } else {
          temp_w[i] = 1.0;
        }
      }
      std::size_t nsum = n / 2;
      // actually I (Kay) don't think it matters, and we
      // don't do it in picknofm, but it's like that in the Science paper:
      if (2 * nsum != n && gen.random_double() < 0.5) nsum += 1;
      std::vector<double> i_obs(2, 0.), sum_w(2, 0.), sum_wx2(2, 0.), v2(2, 0);
      std::vector<int> n_obs(2, 0);
      n_obs[0] = nsum;
      n_obs[1] = n - nsum;
      for (std::size_t i = 0; i < nsum; i++) {
        // choose a random index ind from 0 to n-i-1
        const std::size_t ind =
          i + std::min(n - i - 1, std::size_t(gen.random_double() * (n - i)));
        i_obs[0] += temp[ind] * temp_w[ind];
        sum_w[0] += temp_w[ind];
        temp[ind] = temp[i];
        temp_w[ind] = temp_w[i];
      }
      for (std::size_t i = nsum; i < n; i++) {
        i_obs[1] += temp[i] * temp_w[i];
        sum_w[1] += temp_w[i];
      }
      float mu_0 = i_obs[0] / sum_w[0];
      float mu_1 = i_obs[1] / sum_w[1];
      data_1.push_back(mu_0);
      data_2.push_back(mu_1);
      sigma_1.push_back(std::sqrt(1.0 / sum_w[0]));
      sigma_2.push_back(std::sqrt(1.0 / sum_w[1]));
      n_1.push_back(n_obs[0]);
      n_2.push_back(n_obs[1]);
      indices_.push_back(current_index);
    }
  }

  scitbx::random::mersenne_twister gen;
};

using namespace cctbx::miller;
using scitbx::af::shared;

/// Result struct
struct hemisphere_selections {
  shared<std::size_t> plus;
  shared<std::size_t> minus;
};

hemisphere_selections split_into_hemispheres(
  cctbx::sgtbx::space_group_type const& sg_type,
  shared<cctbx::miller::index<> > const& miller_indices) {
  typedef std::vector<std::size_t> group_type;
  typedef std::map<cctbx::miller::index<>, group_type, fast_less_than<> > lookup_type;

  lookup_type lookup;

  // 1. Group observations by index
  for (std::size_t i = 0; i < miller_indices.size(); i++) {
    lookup[miller_indices[i]].push_back(i);
  }

  cctbx::sgtbx::reciprocal_space::asu asu(sg_type);

  hemisphere_selections result;

  std::set<cctbx::miller::index<> > processed;

  // 2. Process unique h / -h pairs
  for (auto const& kv : lookup) {
    cctbx::miller::index<> h = kv.first;

    if (processed.count(h) || processed.count(-h)) {
      continue;
    }

    auto it_plus = lookup.find(h);
    auto it_minus = lookup.find(-h);

    // Determine hemisphere using ASU
    int which = asu.which(h);
    CCTBX_ASSERT(which != 0);

    if (it_minus != lookup.end()) {
      // Case: both h and -h exist

      if (which > 0) {
        // h → positive
        for (auto i : it_plus->second)
          result.plus.push_back(i);
        for (auto i : it_minus->second)
          result.minus.push_back(i);
      } else {
        // h → negative
        for (auto i : it_plus->second)
          result.minus.push_back(i);
        for (auto i : it_minus->second)
          result.plus.push_back(i);
      }
    } /* else {
       // Case: no Friedel mate (singleton group)

       if (which > 0) {
         for (auto i : it_plus->second)
           result.plus.push_back(i);
       } else {
         for (auto i : it_plus->second)
           result.minus.push_back(i);
       }
     }*/

    processed.insert(h);
    processed.insert(-h);
  }

  return result;
};

tuple split_into_hemispheres_wrapper(
  cctbx::sgtbx::space_group_type const& sg_type,
  scitbx::af::shared<cctbx::miller::index<> > const& miller_indices) {
  hemisphere_selections res = split_into_hemispheres(sg_type, miller_indices);

  return make_tuple(res.plus, res.minus);
}

}  // namespace dials_scaling

#endif  // DIALS_SCALING_SCALING_HELPER_H
