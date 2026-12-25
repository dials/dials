#include <boost/python.hpp>
#include <scitbx/array_family/ref.h>
#include <scitbx/sparse/matrix.h>
#include <dials/error.h>
#include <scitbx/omp_fork_guard.h>
#include <vector>

using namespace boost::python;

namespace dials { namespace refinement { namespace boost_python {

  namespace af = scitbx::af;

  /**
   * Build the sparse Jacobian of the residuals directly from located gradients.
   *
   * The Jacobian has ndim blocks of nref rows, one block for each type of
   * residual (e.g. X, Y and phi), and a column for each parameter. located has
   * an entry for each parameter: a list of chunks, each of which is a sequence
   * with an entry for each type of residual (it may be shorter than ndim), that
   * is either None or an (indices, values) pair giving the gradients of the
   * reflections with those indices. This is the form produced by
   * PredictionParameterisation._located_gradients.
   *
   * As each column is filled, its entry in located is released and the column
   * is compacted so the returned matrix has sorted, deduplicated row indices.
   */
  scitbx::sparse::matrix<double> build_sparse_jacobian(std::size_t nref,
                                                       std::size_t ndim,
                                                       list located) {
    typedef scitbx::sparse::matrix<double> matrix_t;
    std::size_t nparam = len(located);
    matrix_t jacobian(ndim * nref, nparam);

    // exp48: take the arrays out of the Python objects first (with the GIL),
    // then fill and compact the columns in parallel: each column is its own
    // sparse vector. The objects are kept alive until the columns are done.
    struct Piece {
      std::size_t column, offset;
      af::const_ref<std::size_t> indices;
      af::const_ref<double> values;
    };
    std::vector<object> keep;
    std::vector<Piece> pieces;
    std::vector<std::size_t> first(nparam + 1, 0);
    std::size_t nvalues = 0;
    for (std::size_t p = 0; p < nparam; ++p) {
      object chunks = located[p];
      std::size_t nchunk = len(chunks);
      // Residual blocks in order; column.compact() then sorts the row indices
      // and deduplicates (last assignment wins, matching set_selected)
      for (std::size_t d = 0; d < ndim; ++d) {
        for (std::size_t c = 0; c < nchunk; ++c) {
          object grads = chunks[c];
          if (grads.is_none() || len(grads) <= d) continue;
          object g = grads[d];
          if (g.is_none()) continue;
          object gi = g[0], gv = g[1];
          Piece piece;
          piece.column = p;
          piece.offset = d * nref;
          piece.indices = extract<af::const_ref<std::size_t> >(gi);
          piece.values = extract<af::const_ref<double> >(gv);
          DIALS_ASSERT(piece.indices.size() == piece.values.size());
          for (std::size_t k = 0; k < piece.indices.size(); ++k) {
            DIALS_ASSERT(piece.indices[k] < nref);
          }
          nvalues += piece.indices.size();
          keep.push_back(gi);
          keep.push_back(gv);
          pieces.push_back(piece);
        }
      }
      first[p + 1] = pieces.size();
    }

    bool parallel = nparam > 1 && nvalues > 50000 && scitbx::omp_fork_safe();
    (void)parallel;
    const long np = (long)nparam;
#if defined(_OPENMP)
#pragma omp parallel for schedule(dynamic) if (parallel)
#endif
    for (long p = 0; p < np; ++p) {
      matrix_t::column_type& column = jacobian.col(p);
      for (std::size_t q = first[p]; q < first[p + 1]; ++q) {
        Piece const& piece = pieces[q];
        for (std::size_t k = 0; k < piece.indices.size(); ++k) {
          column[piece.indices[k] + piece.offset] = piece.values[k];
        }
      }
      column.compact();
    }
    keep.clear();
    for (std::size_t p = 0; p < nparam; ++p) located[p] = object();
    return jacobian;
  }

  void export_sparse_jacobian() {
    def("build_sparse_jacobian",
        &build_sparse_jacobian,
        (arg("nref"), arg("ndim"), arg("located")));
  }

}}}  // namespace dials::refinement::boost_python
