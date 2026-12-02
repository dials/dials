#include <dials/array_family/scitbx_shared_and_versa.h>
#include <cctbx/miller.h>
#include <unordered_map>
#include <tuple>
#include <scitbx/array_family/shared.h>
#include <cctbx/import_scitbx_af.h>
#include <cctbx/sgtbx/space_group.h>
#include <functional>
#include <cstddef>
#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <vector>
#include <scitbx/array_family/accessors/c_grid.h>
#include <scitbx/array_family/ref.h>
#include <scitbx/array_family/versa.h>
#include <dials/error.h>

inline void hash_combine(std::size_t& seed, int value) {
  seed ^= std::hash<int>{}(value) + 0x9e3779b97f4a7c15ULL + (seed << 6) + (seed >> 2);
}

struct MillerIndexHash {
  std::size_t operator()(const cctbx::miller::index<>& idx) const noexcept {
    std::size_t seed = 0;
    hash_combine(seed, idx[0]);
    hash_combine(seed, idx[1]);
    hash_combine(seed, idx[2]);
    return seed;
  }
};

class matcher {
public:
  matcher(scitbx::af::const_ref<cctbx::miller::index<> > const& miller_indices,
          cctbx::sgtbx::space_group const& patterson_group) {
    // Create the lookup map for the miller indices of a dataset on initialisation,
    // then future calls can just match against this.
    lookup_map_.reserve(miller_indices.size());
    for (std::size_t i = 0; i < miller_indices.size(); i++) {
      cctbx::miller::index<> index = miller_indices[i];
      if (patterson_group.epsilon(index) == 1) {
        lookup_map_.emplace(index, i);
      }
    }
  }
  boost::python::tuple match(
    scitbx::af::const_ref<cctbx::miller::index<> > const& miller_indices) {
    // Return the two arrays of matching indices (in order) for a dataset
    // against the original dataset used in initialisation.
    scitbx::af::shared<std::size_t> indices_0{};
    scitbx::af::shared<std::size_t> indices_1{};

    indices_0.reserve(miller_indices.size());
    indices_1.reserve(miller_indices.size());

    for (std::size_t i = 0; i < miller_indices.size(); ++i) {
      auto it = lookup_map_.find(miller_indices[i]);
      if (it != lookup_map_.end()) {
        indices_0.push_back(it->second);
        indices_1.push_back(i);
      }
    }
    return boost::python::make_tuple(indices_0, indices_1);
  }

private:
  std::unordered_map<cctbx::miller::index<>, std::size_t, MillerIndexHash>
    lookup_map_{};
};

/*
 * counting-sort implementation of the correlation coefficient matrix calculation
 */

namespace dials { namespace algorithms { namespace inv_sort {

  namespace af = scitbx::af;

  typedef af::versa<double, af::c_grid<2> > matrix_type;

  inline bool excluded(double cc, double n_pairs, std::size_t min_pairs) {
    return n_pairs < static_cast<double>(min_pairs) || std::isnan(cc);
  }

  // For reference crystals [c0, c1)
  struct RefIndex {
    std::vector<std::size_t> bins;  // bucket offsets for inv_uid
    std::vector<std::size_t>
      inv_uid;  // map reflection u to its observations in [c0, c1)
    std::vector<double> inv_val;
    std::vector<double> inv_var;
  };

  inline RefIndex ref_index(af::const_ref<int> const& ref_ids,
                            af::const_ref<double> const& data,
                            std::vector<double> const& vars,
                            af::const_ref<std::size_t> const& bins,
                            af::const_ref<std::size_t> const& reference,
                            std::size_t c0,
                            std::size_t c1,
                            std::size_t n_reflections,
                            bool with_var) {
    RefIndex index;
    // count observations of each reflection to prepare the output bins
    index.bins.assign(n_reflections + 1, 0);
    for (std::size_t c = c0; c < c1; ++c) {
      for (std::size_t t = bins[reference[c]]; t < bins[reference[c] + 1]; ++t) {
        index.bins[ref_ids[t] + 1]++;
      }
    }
    for (std::size_t u = 0; u < n_reflections; ++u) {
      index.bins[u + 1] += index.bins[u];
    }
    const std::size_t nb = index.bins[n_reflections];
    index.inv_uid.resize(nb);
    index.inv_val.resize(nb);
    if (with_var) index.inv_var.resize(nb);
    // visiting observations in order keeps preserves the order of the
    // crystals/observations in each bucket
    std::vector<std::size_t> cur(index.bins.begin(), index.bins.end() - 1);
    for (std::size_t c = c0; c < c1; ++c) {
      for (std::size_t t = bins[reference[c]]; t < bins[reference[c] + 1]; ++t) {
        const std::size_t e = cur[ref_ids[t]]++;
        index.inv_uid[e] = c;
        index.inv_val[e] = data[t];
        if (with_var) {
          index.inv_var[e] = vars[t];
        }
      }
    }
    return index;
  }

  /// Running sums for one (row, ref crystal)
  struct Sums {
    double n, sw, sww, sx, sy, sxx, syy, sxy;
  };

  /**
   * Compute rij(i, c), wij(i, c) for rows [i0, i1) and reference crystal [c0, c1).
   */
  template <bool cc_weight_sigma>  // fix weighted/unweighted at compile time
  void cc_rows(af::const_ref<int> const& ids,
               af::const_ref<double> const& data,
               std::vector<double> const& vars,
               af::const_ref<std::size_t> const& bins,
               RefIndex const& index,
               std::size_t c0,
               std::size_t c1,
               std::size_t min_pairs,
               std::size_t i0,
               std::size_t i1,
               af::ref<double, af::c_grid<2> > rij,
               af::ref<double, af::c_grid<2> > wij) {
    const std::size_t B = c1 - c0;
    std::vector<Sums> acc(B);  // zero initialisation
    for (std::size_t i = i0; i < i1; ++i) {
      std::fill(acc.begin(), acc.end(), Sums());  // zeros again
      for (std::size_t t = bins[i]; t < bins[i + 1]; ++t) {
        // observation t of dataset i has relection id u and value x
        const int u = ids[t];
        const double x = data[t];
        for (std::size_t e = index.bins[u]; e < index.bins[u + 1]; ++e) {
          // matching bucket with observations index.inv_uid[e] and values
          // index.inv_val[e]
          Sums& s = acc[index.inv_uid[e] - c0];
          const double y = index.inv_val[e];
          const double wt = cc_weight_sigma ? 1.0 / (vars[t] + index.inv_var[e]) : 1.0;
          s.n += 1.0;
          s.sw += wt;
          s.sww += wt * wt;
          s.sx += wt * x;
          s.sy += wt * y;
          s.sxx += wt * x * x;
          s.syy += wt * y * y;
          s.sxy += wt * x * y;
        }
      }
      for (std::size_t jj = 0; jj < B; ++jj) {
        // compute CC or weighted CC from component sums
        const Sums& s = acc[jj];
        const double d = (s.sw * s.sxx - s.sx * s.sx) * (s.sw * s.syy - s.sy * s.sy);
        const double cc = d > 0 ? (s.sw * s.sxy - s.sx * s.sy) / std::sqrt(d) : 0.0;
        double n;
        if (cc_weight_sigma) {
          n = s.sww > 0 ? s.sw * s.sw / s.sww : 0.0;
        } else {
          n = s.n;
        }
        if (excluded(cc, s.n, min_pairs)) {
          rij(i, c0 + jj) = 0.0;
          wij(i, c0 + jj) = 0.0;
        } else {
          rij(i, c0 + jj) = cc;
          wij(i, c0 + jj) = n;
        }
      }
    }
  }

  /**
   * N x w matrices rij and wij
   * Full matrix when reference = 0..N-1
   *
   * @param ids Reflection id (0..n_reflections-1) of each observation of the whole
   * dataset
   * @param ref_ids Reflection id of each observation of the reference dataset
   * @param data Intensities
   * @param sigmas Intensity sigmas (only read when sigma_weighted)
   * @param bins Dataset i is observations [bins[i], bins[i+1])
   * @param n_reflections Number of distinct reflection ids
   * @param reference Reference dataset of each column
   * @param sigma_weighted cc_weights=sigma
   * @param min_pairs  e.g. minimum 3 pairs for useful CC
   * @param exclude_self If compatible with base cosym implementation, this is True when
   * comparing same data, same operator (the diagonal symmetry blocks)
   * @param block Split reference crystals into chunks for performance and memory
   * reasons if needed
   * @param nproc Number of threads
   */
  inline std::pair<matrix_type, matrix_type> cc_reference(
    af::const_ref<int> const& ids,
    af::const_ref<int> const& ref_ids,
    af::const_ref<double> const& data,
    af::const_ref<double> const&
      sigmas,  // NOTE only sigma^2 used and only when sigma_weighted
    af::const_ref<std::size_t> const& bins,
    std::size_t n_reflections,
    af::const_ref<std::size_t> const& reference,
    bool sigma_weighted,
    std::size_t min_pairs,
    bool exclude_self,
    std::size_t block,
    std::size_t nproc) {
    DIALS_ASSERT(bins.size() >= 1);
    const std::size_t N = bins.size() - 1;
    const std::size_t w = reference.size();
    const std::size_t n_obs = ids.size();
    DIALS_ASSERT(ref_ids.size() == n_obs);
    DIALS_ASSERT(data.size() == n_obs);
    DIALS_ASSERT(sigmas.size() == n_obs);

    std::vector<double> vars;
    if (sigma_weighted) {
      vars.resize(n_obs);
      for (std::size_t t = 0; t < n_obs; ++t) {
        vars[t] = sigmas[t] * sigmas[t];
      }
    }

    matrix_type rij(af::c_grid<2>(N, w), 0.0);
    matrix_type wij(af::c_grid<2>(N, w), 0.0);
    for (std::size_t c0 = 0; c0 < w; c0 += block) {
      const std::size_t c1 = std::min(w, c0 + block);
      const RefIndex index = ref_index(
        ref_ids, data, vars, bins, reference, c0, c1, n_reflections, sigma_weighted);
      // TODO threaded parallelisation
      if (sigma_weighted) {
        cc_rows<true>(
          ids, data, vars, bins, index, c0, c1, min_pairs, 0, N, rij.ref(), wij.ref());
      } else {
        cc_rows<false>(
          ids, data, vars, bins, index, c0, c1, min_pairs, 0, N, rij.ref(), wij.ref());
      }
    }

    if (exclude_self) {
      for (std::size_t c = 0; c < w; ++c) {
        rij(reference[c], c) = 0.0;
        wij(reference[c], c) = 0.0;
      }
    }
    return std::make_pair(rij, wij);
  }

}}}  // namespace dials::algorithms::inv_sort
