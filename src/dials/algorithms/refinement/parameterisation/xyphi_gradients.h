#ifndef DIALS_REFINEMENT_XYPHI_GRADIENTS_H
#define DIALS_REFINEMENT_XYPHI_GRADIENTS_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <utility>
#include <vector>
#include <boost/python/list.hpp>
#include <boost/python/tuple.hpp>
#include <scitbx/vec3.h>
#include <scitbx/mat3.h>
#include <scitbx/array_family/shared.h>
#include <scitbx/array_family/ref.h>
#include <dials/error.h>
#include <scitbx/omp_fork_guard.h>
#if defined(_OPENMP)
#include <omp.h>
#endif

namespace dials { namespace refinement {

  using scitbx::mat3;
  using scitbx::vec3;
  namespace af = scitbx::af;

  /**
   * Gradients of the predicted X, Y and phi of rotation-scan reflections with
   * respect to beam, crystal, detector and goniometer parameters. For a
   * parameter p, each reflection gets dr/dp from the derivative of the model
   * state (r = S R(phi) F U B h, the reciprocal lattice vector in the lab
   * frame), dphi/dp from (e x r).s0 dphi/dp = -dr/dp.s1, dpv/dp for
   * pv = D s1, and dX/dp, dY/dp from pv by the quotient rule.
   *
   * Gradients are computed either for a list of state derivatives applied to
   * the same rows, or, for a scan-varying model, for all the parameters of a
   * parameterisation from the cached state derivatives. Each parameter then has
   * a list of (state derivative, rows) pairs, where the rows are rows of the
   * table that was used to compose the model; row_map translates them into rows
   * of these arrays, and values outside the arrays mark composed rows that are
   * not wanted. Pairs are grouped by rows array, and two pairs share a rows
   * array only when they hold the same array object. Different rows arrays
   * must not share a composed row, and a parameter may list each rows array
   * only once.
   */
  class XYPhiGradients {
  public:
    template <typename T>
    struct Pair {
      T derivative;
      af::shared<std::size_t> rows;
    };

    XYPhiGradients(af::shared<mat3<double> > D,
                   af::shared<mat3<double> > U,
                   af::shared<mat3<double> > B,
                   af::shared<vec3<double> > h,
                   af::shared<mat3<double> > fixed_rotation,
                   af::shared<mat3<double> > setting_rotation,
                   af::const_ref<vec3<double> > const& axis,
                   af::const_ref<double> const& phi_calc,
                   af::shared<vec3<double> > s1,
                   af::shared<vec3<double> > r,
                   af::shared<vec3<double> > r_gonio,
                   af::shared<vec3<double> > e_X_r,
                   af::shared<double> e_r_s0)
        : n_(D.size()),
          D_(D),
          pv_(n_),
          w_inv_(n_),
          u_w_inv_(n_),
          v_w_inv_(n_),
          U_(U),
          B_(B),
          h_(h),
          fixed_rotation_(fixed_rotation),
          setting_rotation_(setting_rotation),
          unit_axis_(n_),
          cos_phi_(n_),
          sin_phi_(n_),
          s1_(s1),
          r_(r),
          r_gonio_(r_gonio),
          e_X_r_(e_X_r),
          e_r_s0_(e_r_s0) {
      DIALS_ASSERT(U.size() == n_ && B.size() == n_ && h.size() == n_);
      DIALS_ASSERT(fixed_rotation.size() == n_ && setting_rotation.size() == n_);
      DIALS_ASSERT(axis.size() == n_ && phi_calc.size() == n_);
      DIALS_ASSERT(s1.size() == n_ && r.size() == n_ && r_gonio.size() == n_);
      DIALS_ASSERT(e_X_r.size() == n_ && e_r_s0.size() == n_);
      // Quantities that are the same for every parameter, as calculated in
      // PredictionParameterisation.get_gradients and _local_setup
      for (std::size_t i = 0; i < n_; ++i) {
        pv_[i] = D_[i] * s1_[i];
        w_inv_[i] = 1.0 / pv_[i][2];
        u_w_inv_[i] = pv_[i][0] * w_inv_[i];
        v_w_inv_[i] = pv_[i][1] * w_inv_[i];
        unit_axis_[i] = axis[i].normalize();
        // cos and sin of one local value, so that they are computed together
        // (sincos) as in vec3::unit_rotate_around_origin
        double phi = phi_calc[i];
        cos_phi_[i] = std::cos(phi);
        sin_phi_[i] = std::sin(phi);
      }
    }

    /// (dX/dp, dY/dp, dphi/dp) of the rows for each derivative of U (b_matrix
    /// true) or B
    boost::python::list crystal(std::vector<mat3<double> > const& ders,
                                bool b_matrix,
                                af::const_ref<std::size_t> const& rows) const {
      return b_matrix ? gradients(CrystalElement<true>(*this), ders, rows)
                      : gradients(CrystalElement<false>(*this), ders, rows);
    }

    /// Scan-varying crystal gradients, as a list of (rows, dX, dY, dphi)
    boost::python::list crystal_sv(
      std::vector<std::vector<Pair<mat3<double> > > > const& pairs,
      af::const_ref<std::size_t> const& row_map,
      bool b_matrix) const {
      return b_matrix ? sv_gradients(CrystalElement<true>(*this), pairs, row_map)
                      : sv_gradients(CrystalElement<false>(*this), pairs, row_map);
    }

    /// (dX/dp, dY/dp, dphi/dp) of the rows for each derivative of s0
    boost::python::list beam(std::vector<vec3<double> > const& ders,
                             af::const_ref<std::size_t> const& rows) const {
      return gradients(BeamElement(*this), ders, rows);
    }

    /// Scan-varying beam gradients, as a list of (rows, dX, dY, dphi)
    boost::python::list beam_sv(
      std::vector<std::vector<Pair<vec3<double> > > > const& pairs,
      af::const_ref<std::size_t> const& row_map) const {
      return sv_gradients(BeamElement(*this), pairs, row_map);
    }

    /// (dX/dp, dY/dp) of the rows for each derivative of the detector d matrix
    boost::python::list detector(std::vector<mat3<double> > const& ders,
                                 af::const_ref<std::size_t> const& rows) const {
      return gradients(DetectorElement(*this), ders, rows);
    }

    /// Scan-varying detector gradients, as a list of (rows, dX, dY)
    boost::python::list detector_sv(
      std::vector<std::vector<Pair<mat3<double> > > > const& pairs,
      af::const_ref<std::size_t> const& row_map) const {
      return sv_gradients(DetectorElement(*this), pairs, row_map);
    }

    /// (dX/dp, dY/dp, dphi/dp) of the rows for each derivative of the
    /// goniometer setting rotation
    boost::python::list goniometer(std::vector<mat3<double> > const& ders,
                                   af::const_ref<std::size_t> const& rows) const {
      return gradients(GoniometerElement(*this), ders, rows);
    }

    /// Scan-varying goniometer gradients, as a list of (rows, dX, dY, dphi)
    boost::python::list goniometer_sv(
      std::vector<std::vector<Pair<mat3<double> > > > const& pairs,
      af::const_ref<std::size_t> const& row_map) const {
      return sv_gradients(GoniometerElement(*this), pairs, row_map);
    }

  private:
    static bool same_bits(mat3<double> const& a, mat3<double> const& b) {
      for (std::size_t k = 0; k < 9; ++k) {
        std::uint64_t x, y;
        std::memcpy(&x, &a[k], sizeof(x));
        std::memcpy(&y, &b[k], sizeof(y));
        if (x != y) return false;
      }
      return true;
    }

    // dX and dY of row i from dpv by the quotient rule
    static inline void position_gradients(double w_inv,
                                          double u_w_inv,
                                          double v_w_inv,
                                          vec3<double> const& dpv,
                                          double* grad) {
      grad[0] = w_inv * (dpv[0] - dpv[2] * u_w_inv);
      grad[1] = w_inv * (dpv[1] - dpv[2] * v_w_inv);
    }

    // q rotated by phi about the unit axis, as vec3::unit_rotate_around_origin
    static inline vec3<double> rotate(vec3<double> const& q,
                                      vec3<double> const& unit,
                                      double cos_phi,
                                      double sin_phi) {
      return q * cos_phi + unit * (unit * q) * (1.0 - cos_phi)
             + (unit.cross(q)) * sin_phi;
    }

    // dX, dY and dphi of row i from dr/dp
    static inline void gradients_from_dr(vec3<double> const& dr,
                                         vec3<double> const& s1,
                                         vec3<double> const& e_X_r,
                                         double e_r_s0,
                                         mat3<double> const& D,
                                         double w_inv,
                                         double u_w_inv,
                                         double v_w_inv,
                                         double* grad) {
      // dphi/dp
      double dphi = -1.0 * (dr * s1) / e_r_s0;
      // dpv/dp, with ds1/dp = dr/dp + (e x r) dphi/dp
      vec3<double> dpv = D * (dr + e_X_r * dphi);
      position_gradients(w_inv, u_w_inv, v_w_inv, dpv, grad);
      grad[2] = dphi;
    }

    // The gradients of one row for the state derivative last set. Each holds
    // plain pointers to the arrays so that the compiler can keep them in
    // registers. A product of the derivative with a matrix that is the same for
    // many rows is reused while that matrix is bitwise unchanged.
    template <bool BMatrix>
    struct CrystalElement {
      typedef mat3<double> derivative_type;
      static const std::size_t ngrad = 3;

      CrystalElement(XYPhiGradients const& g)
          : D(g.D_.begin()),
            w_inv(g.w_inv_.begin()),
            u_w_inv(g.u_w_inv_.begin()),
            v_w_inv(g.v_w_inv_.begin()),
            B_or_U(BMatrix ? g.B_.begin() : g.U_.begin()),
            h(g.h_.begin()),
            F(g.fixed_rotation_.begin()),
            S(g.setting_rotation_.begin()),
            unit_axis(g.unit_axis_.begin()),
            cos_phi(g.cos_phi_.begin()),
            sin_phi(g.sin_phi_.begin()),
            s1(g.s1_.begin()),
            e_X_r(g.e_X_r_.begin()),
            e_r_s0(g.e_r_s0_.begin()),
            der(0.0),
            state(0.0),
            product(0.0),
            valid(false) {}

      void set_derivative(mat3<double> const& d) {
        der = d;
        valid = false;
      }

      void operator()(std::size_t i, double* grad) {
        if (!valid || !same_bits(B_or_U[i], state)) {
          state = B_or_U[i];
          product = BMatrix ? der * state : state * der;
          valid = true;
        }
        // F dU/dp B h or F U dB/dp h
        vec3<double> q = F[i] * (product * h[i]);
        // dr/dp
        vec3<double> dr = S[i] * rotate(q, unit_axis[i], cos_phi[i], sin_phi[i]);
        gradients_from_dr(
          dr, s1[i], e_X_r[i], e_r_s0[i], D[i], w_inv[i], u_w_inv[i], v_w_inv[i], grad);
      }

      const mat3<double>* D;
      const double* w_inv;
      const double* u_w_inv;
      const double* v_w_inv;
      const mat3<double>* B_or_U;
      const vec3<double>* h;
      const mat3<double>* F;
      const mat3<double>* S;
      const vec3<double>* unit_axis;
      const double* cos_phi;
      const double* sin_phi;
      const vec3<double>* s1;
      const vec3<double>* e_X_r;
      const double* e_r_s0;
      mat3<double> der;
      mat3<double> state;
      mat3<double> product;
      bool valid;
    };

    struct BeamElement {
      typedef vec3<double> derivative_type;
      static const std::size_t ngrad = 3;

      BeamElement(XYPhiGradients const& g)
          : D(g.D_.begin()),
            w_inv(g.w_inv_.begin()),
            u_w_inv(g.u_w_inv_.begin()),
            v_w_inv(g.v_w_inv_.begin()),
            r(g.r_.begin()),
            e_X_r(g.e_X_r_.begin()),
            e_r_s0(g.e_r_s0_.begin()),
            der(0.0) {}

      void set_derivative(vec3<double> const& d) {
        der = d;
      }

      void operator()(std::size_t i, double* grad) const {
        // dphi/dp, from ds0/dp
        double dphi = ((der * r[i]) / e_r_s0[i]) * -1.0;
        // dpv/dp, with ds1/dp = (e x r) dphi/dp + ds0/dp
        vec3<double> dpv = D[i] * (e_X_r[i] * dphi + der);
        position_gradients(w_inv[i], u_w_inv[i], v_w_inv[i], dpv, grad);
        grad[2] = dphi;
      }

      const mat3<double>* D;
      const double* w_inv;
      const double* u_w_inv;
      const double* v_w_inv;
      const vec3<double>* r;
      const vec3<double>* e_X_r;
      const double* e_r_s0;
      vec3<double> der;
    };

    struct DetectorElement {
      typedef mat3<double> derivative_type;
      static const std::size_t ngrad = 2;

      DetectorElement(XYPhiGradients const& g)
          : D(g.D_.begin()),
            pv(g.pv_.begin()),
            w_inv(g.w_inv_.begin()),
            u_w_inv(g.u_w_inv_.begin()),
            v_w_inv(g.v_w_inv_.begin()),
            minus_der(0.0),
            state(0.0),
            product(0.0),
            valid(false) {}

      void set_derivative(mat3<double> const& d) {
        minus_der = d * -1.0;
        valid = false;
      }

      void operator()(std::size_t i, double* grad) {
        if (!valid || !same_bits(D[i], state)) {
          state = D[i];
          product = state * minus_der;
          valid = true;
        }
        // dpv/dp = -D dd/dp pv, with product = D (-dd/dp)
        vec3<double> dpv = product * pv[i];
        position_gradients(w_inv[i], u_w_inv[i], v_w_inv[i], dpv, grad);
      }

      const mat3<double>* D;
      const vec3<double>* pv;
      const double* w_inv;
      const double* u_w_inv;
      const double* v_w_inv;
      mat3<double> minus_der;
      mat3<double> state;
      mat3<double> product;
      bool valid;
    };

    struct GoniometerElement {
      typedef mat3<double> derivative_type;
      static const std::size_t ngrad = 3;

      GoniometerElement(XYPhiGradients const& g)
          : D(g.D_.begin()),
            w_inv(g.w_inv_.begin()),
            u_w_inv(g.u_w_inv_.begin()),
            v_w_inv(g.v_w_inv_.begin()),
            r_gonio(g.r_gonio_.begin()),
            s1(g.s1_.begin()),
            e_X_r(g.e_X_r_.begin()),
            e_r_s0(g.e_r_s0_.begin()),
            der(0.0) {}

      void set_derivative(mat3<double> const& d) {
        der = d;
      }

      void operator()(std::size_t i, double* grad) const {
        // dr/dp = dS/dp R(phi) F U B h
        vec3<double> dr = der * r_gonio[i];
        gradients_from_dr(
          dr, s1[i], e_X_r[i], e_r_s0[i], D[i], w_inv[i], u_w_inv[i], v_w_inv[i], grad);
      }

      const mat3<double>* D;
      const double* w_inv;
      const double* u_w_inv;
      const double* v_w_inv;
      const vec3<double>* r_gonio;
      const vec3<double>* s1;
      const vec3<double>* e_X_r;
      const double* e_r_s0;
      mat3<double> der;
    };

    static boost::python::tuple as_tuple(af::shared<double> const (&g)[2]) {
      return boost::python::make_tuple(g[0], g[1]);
    }

    static boost::python::tuple as_tuple(af::shared<double> const (&g)[3]) {
      return boost::python::make_tuple(g[0], g[1], g[2]);
    }

    // Gradients of the given rows for each state derivative, evaluated over
    // tiles of rows so that the data of a tile stays in cache
    template <typename Element>
    boost::python::list gradients(
      Element const& element,
      std::vector<typename Element::derivative_type> const& ders,
      af::const_ref<std::size_t> const& rows) const {
      const std::size_t ngrad = Element::ngrad;
      const std::size_t tile = 1024;
      std::size_t n = rows.size();
      std::size_t nder = ders.size();
      for (std::size_t k = 0; k < n; ++k) {
        DIALS_ASSERT(rows[k] < n_);
      }
      std::vector<af::shared<double> > out(nder * ngrad);
      for (std::size_t c = 0; c < out.size(); ++c) {
        out[c] = af::shared<double>(n);
      }
      Element e(element);
      double grad[ngrad];
      for (std::size_t start = 0; start < n; start += tile) {
        std::size_t end = std::min(start + tile, n);
        for (std::size_t p = 0; p < nder; ++p) {
          e.set_derivative(ders[p]);
          double* g[ngrad];
          for (std::size_t c = 0; c < ngrad; ++c) {
            g[c] = out[p * ngrad + c].begin();
          }
          for (std::size_t k = start; k < end; ++k) {
            e(rows[k], grad);
            for (std::size_t c = 0; c < ngrad; ++c) {
              g[c][k] = grad[c];
            }
          }
        }
      }
      boost::python::list result;
      for (std::size_t p = 0; p < nder; ++p) {
        af::shared<double> g[ngrad];
        for (std::size_t c = 0; c < ngrad; ++c) {
          g[c] = out[p * ngrad + c];
        }
        result.append(as_tuple(g));
      }
      return result;
    }

    // Scan-varying gradients for every parameter of a parameterisation. The
    // pairs of all parameters that share the same rows array are evaluated
    // together, so that the data of those rows stays in cache.
    template <typename Element>
    boost::python::list sv_gradients(
      Element const& element,
      std::vector<std::vector<Pair<typename Element::derivative_type> > > const& pairs,
      af::const_ref<std::size_t> const& row_map) const {
      typedef typename Element::derivative_type derivative_type;
      typedef std::vector<std::pair<std::size_t, derivative_type> > member_list;
      const std::size_t ngrad = Element::ngrad;
      std::size_t nparam = pairs.size();

      // Group the pairs by rows array, in order of first appearance
      std::map<const std::size_t*, std::size_t> group_of;
      std::vector<af::const_ref<std::size_t> > group_rows;
      std::vector<member_list> members;
      for (std::size_t p = 0; p < nparam; ++p) {
        for (std::size_t q = 0; q < pairs[p].size(); ++q) {
          af::const_ref<std::size_t> rows = pairs[p][q].rows.const_ref();
          std::map<const std::size_t*, std::size_t>::const_iterator it =
            group_of.find(rows.begin());
          std::size_t grp;
          if (it != group_of.end() && group_rows[it->second].size() == rows.size()) {
            grp = it->second;
          } else {
            grp = group_rows.size();
            group_of[rows.begin()] = grp;
            group_rows.push_back(rows);
            members.push_back(member_list());
          }
          DIALS_ASSERT(members[grp].empty() || members[grp].back().first != p);
          members[grp].push_back(std::make_pair(p, pairs[p][q].derivative));
        }
      }

      // Rows of these arrays for the wanted rows of each group. Group grp has
      // mapped[first[grp]] to mapped[first[grp + 1]]. Rows arrays of different
      // groups must not overlap.
      std::vector<std::size_t> mapped;
      std::vector<std::size_t> first(group_rows.size() + 1, 0);
      {
        std::vector<bool> used(row_map.size(), false);
        for (std::size_t grp = 0; grp < group_rows.size(); ++grp) {
          af::const_ref<std::size_t> const& rows = group_rows[grp];
          for (std::size_t k = 0; k < rows.size(); ++k) {
            std::size_t j = rows[k];
            if (j >= row_map.size()) continue;
            DIALS_ASSERT(!used[j]);
            used[j] = true;
            std::size_t i = row_map[j];
            if (i >= n_) continue;
            mapped.push_back(i);
          }
          first[grp + 1] = mapped.size();
        }
      }

      // Outputs, with one element for each wanted row of the parameter
      std::vector<std::size_t> size(nparam, 0);
      for (std::size_t grp = 0; grp < group_rows.size(); ++grp) {
        for (std::size_t a = 0; a < members[grp].size(); ++a) {
          size[members[grp][a].first] += first[grp + 1] - first[grp];
        }
      }
      std::vector<af::shared<std::size_t> > out_rows(nparam);
      std::vector<af::shared<double> > out(nparam * ngrad);
      std::vector<std::size_t*> rows_ptr(nparam);
      std::vector<double*> out_ptr(nparam * ngrad);
      std::vector<std::size_t> count(nparam, 0);
      for (std::size_t p = 0; p < nparam; ++p) {
        out_rows[p] = af::shared<std::size_t>(size[p]);
        rows_ptr[p] = out_rows[p].begin();
        for (std::size_t c = 0; c < ngrad; ++c) {
          out[p * ngrad + c] = af::shared<double>(size[p]);
          out_ptr[p * ngrad + c] = out[p * ngrad + c].begin();
        }
      }

      // exp48: one work item per (group, member), each writing its own range
      // of its parameter's outputs; the items run in parallel, each thread with
      // its own element (the element's product cache reuses only bitwise
      // identical products, so the results do not depend on the threads).
      std::vector<std::size_t> item_grp, item_a, item_off;
      for (std::size_t grp = 0; grp < group_rows.size(); ++grp) {
        member_list const& m = members[grp];
        for (std::size_t a = 0; a < m.size(); ++a) {
          std::size_t p = m[a].first;
          item_grp.push_back(grp);
          item_a.push_back(a);
          item_off.push_back(count[p]);
          count[p] += first[grp + 1] - first[grp];
        }
      }
      const long nitems = (long)item_grp.size();
      std::size_t nwork = 0;
      for (std::size_t grp = 0; grp < group_rows.size(); ++grp) {
        nwork += (first[grp + 1] - first[grp]) * members[grp].size();
      }
      bool parallel = nitems > 1 && nwork > 20000 && scitbx::omp_fork_safe();
      (void)parallel;
#if defined(_OPENMP)
#pragma omp parallel if (parallel)
#endif
      {
        Element e(element);
        double grad[ngrad];
#if defined(_OPENMP)
#pragma omp for schedule(dynamic)
#endif
        for (long it = 0; it < nitems; ++it) {
          std::size_t grp = item_grp[it];
          std::pair<std::size_t, derivative_type> const& ma =
            members[grp][item_a[it]];
          std::size_t p = ma.first;
          e.set_derivative(ma.second);
          std::size_t* rows_out = rows_ptr[p];
          double* g[ngrad];
          for (std::size_t c = 0; c < ngrad; ++c) {
            g[c] = out_ptr[p * ngrad + c];
          }
          std::size_t n = item_off[it];
          for (std::size_t k = first[grp]; k < first[grp + 1]; ++k) {
            std::size_t i = mapped[k];
            e(i, grad);
            rows_out[n] = i;
            for (std::size_t c = 0; c < ngrad; ++c) {
              g[c][n] = grad[c];
            }
            ++n;
          }
        }
      }

      boost::python::list result;
      for (std::size_t p = 0; p < nparam; ++p) {
        af::shared<double> g[ngrad];
        for (std::size_t c = 0; c < ngrad; ++c) {
          g[c] = out[p * ngrad + c];
        }
        result.append(boost::python::make_tuple(out_rows[p]) + as_tuple(g));
      }
      return result;
    }

    std::size_t n_;
    af::shared<mat3<double> > D_;
    af::shared<vec3<double> > pv_;
    af::shared<double> w_inv_;
    af::shared<double> u_w_inv_;
    af::shared<double> v_w_inv_;
    af::shared<mat3<double> > U_;
    af::shared<mat3<double> > B_;
    af::shared<vec3<double> > h_;
    af::shared<mat3<double> > fixed_rotation_;
    af::shared<mat3<double> > setting_rotation_;
    af::shared<vec3<double> > unit_axis_;
    af::shared<double> cos_phi_;
    af::shared<double> sin_phi_;
    af::shared<vec3<double> > s1_;
    af::shared<vec3<double> > r_;
    // R(phi) F U B h
    af::shared<vec3<double> > r_gonio_;
    af::shared<vec3<double> > e_X_r_;
    af::shared<double> e_r_s0_;
  };

}}  // namespace dials::refinement

#endif  // DIALS_REFINEMENT_XYPHI_GRADIENTS_H
