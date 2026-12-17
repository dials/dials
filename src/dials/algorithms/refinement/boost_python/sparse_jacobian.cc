#include <boost/python.hpp>
#include <scitbx/array_family/shared.h>
#include <scitbx/sparse/matrix.h>
#include <dials/error.h>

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
   * reflections with those indices. This is the form passed to
   * PredictionParameterisation._set_gradients.
   *
   * The elements of each column are appended in the order given, so a column
   * is compacted (sorted) when first used, as when the Jacobian is assembled
   * from sparse gradient vectors.
   */
  scitbx::sparse::matrix<double> build_sparse_jacobian(std::size_t nref,
                                                       std::size_t ndim,
                                                       list const& located) {
    typedef scitbx::sparse::matrix<double> matrix_t;
    std::size_t nparam = len(located);
    matrix_t jacobian(ndim * nref, nparam);
    for (std::size_t p = 0; p < nparam; ++p) {
      object chunks = located[p];
      std::size_t nchunk = len(chunks);
      matrix_t::column_type& column = jacobian.col(p);
      // Fill the block for each type of residual in turn, so that elements
      // are appended in order of row when each chunk's indices are sorted
      for (std::size_t d = 0; d < ndim; ++d) {
        std::size_t offset = d * nref;
        for (std::size_t c = 0; c < nchunk; ++c) {
          object grads = chunks[c];
          if (grads.is_none() || len(grads) <= d) continue;
          object g = grads[d];
          if (g.is_none()) continue;
          af::shared<std::size_t> indices = extract<af::shared<std::size_t> >(g[0]);
          af::shared<double> values = extract<af::shared<double> >(g[1]);
          DIALS_ASSERT(indices.size() == values.size());
          for (std::size_t k = 0; k < indices.size(); ++k) {
            DIALS_ASSERT(indices[k] < nref);
            column[indices[k] + offset] = values[k];
          }
        }
      }
    }
    return jacobian;
  }

  void export_sparse_jacobian() {
    def("build_sparse_jacobian",
        &build_sparse_jacobian,
        (arg("nref"), arg("ndim"), arg("located")));
  }

}}}  // namespace dials::refinement::boost_python
