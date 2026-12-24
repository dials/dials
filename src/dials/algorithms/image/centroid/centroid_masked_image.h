/*
 * centroid_masked_image.h
 *
 *  Copyright (C) 2013 Diamond Light Source
 *
 *  Author: James Parkhurst
 *
 *  This code is distributed under the BSD license, a copy of which is
 *  included in the root directory of this package.
 */
#ifndef DIALS_ALGORITHMS_IMAGE_CENTROID_CENTROID_MASKED_IMAGE_H
#define DIALS_ALGORITHMS_IMAGE_CENTROID_CENTROID_MASKED_IMAGE_H

#include <utility>
#include <scitbx/vec2.h>
#include <scitbx/vec3.h>
#include <scitbx/array_family/tiny_types.h>
#include <scitbx/array_family/ref_reductions.h>
#include <dials/error.h>
#include <dials/model/data/mask_code.h>
#include "centroid_points.h"

namespace dials { namespace algorithms {

  using scitbx::vec2;
  using scitbx::vec3;
  using scitbx::af::int2;
  using scitbx::af::int3;
  using scitbx::af::product;

  /**
   * A class to calculate the centroid of a 2D image.
   */
  template <typename FloatType = double, typename CoordType = vec2<double> >
  class CentroidMaskedImage2d : public CentroidPoints<FloatType, CoordType> {
  public:
    // Useful typedefs
    typedef FloatType pixel_type;
    typedef CentroidPoints<FloatType, CoordType> centroid_algorithm_type;
    typedef typename centroid_algorithm_type::value_type value_type;
    typedef typename centroid_algorithm_type::coord_type coord_type;
    typedef typename centroid_algorithm_type::matrix_type matrix_type;

    /**
     * Initialise the algorithm
     * @param image The image pixels
     */
    CentroidMaskedImage2d(const af::const_ref<FloatType, af::c_grid<2> >& image,
                          const af::const_ref<bool, af::c_grid<2> >& mask)
        : centroid_algorithm_type(select_pixels(image, mask).const_ref(),
                                  generate_coords(image, mask).const_ref()) {}

  private:
    /**
     * Get the mask indices.
     * @param size The size of the image
     */
    af::shared<FloatType> select_pixels(
      const af::const_ref<FloatType, af::c_grid<2> >& image,
      const af::const_ref<bool, af::c_grid<2> >& mask) {
      // Check the sizes
      DIALS_ASSERT(mask.accessor().all_eq(image.accessor()));
      DIALS_ASSERT(mask.accessor().all_gt(0));

      // Put all the image coordinates into the array
      af::shared<FloatType> pixels(image.size(), af::init_functor_null<FloatType>());
      std::size_t count = 0;
      for (std::size_t i = 0; i < mask.size(); ++i) {
        if (mask[i]) {
          pixels[count++] = image[i];
        }
      }
      pixels.resize(count);

      // Return the array
      return pixels;
    }

    /**
     * Generate coordinates.
     * @param size The size of the image
     */
    af::shared<coord_type> generate_coords(
      const af::const_ref<FloatType, af::c_grid<2> >& image,
      const af::const_ref<bool, af::c_grid<2> >& mask) {
      // Check the sizes
      DIALS_ASSERT(mask.accessor().all_eq(image.accessor()));
      DIALS_ASSERT(mask.accessor().all_gt(0));

      // Put all the image coordinates into the array
      af::shared<coord_type> coords(image.size(), af::init_functor_null<coord_type>());
      std::size_t count = 0;
      for (std::size_t j = 0; j < mask.accessor()[0]; ++j) {
        for (std::size_t i = 0; i < mask.accessor()[1]; ++i) {
          if (mask(j, i)) {
            coords[count++] = coord_type(i + 0.5, j + 0.5);
          }
        }
      }
      coords.resize(count);

      // Return the array
      return coords;
    }
  };

  /**
   * A class to calculate the centroid of a 3D image.
   */
  template <typename FloatType = double, typename CoordType = vec3<double> >
  class CentroidMaskedImage3d : public CentroidPoints<FloatType, CoordType> {
  public:
    // Useful typedefs
    typedef FloatType pixel_type;
    typedef CentroidPoints<FloatType, CoordType> centroid_algorithm_type;
    typedef typename centroid_algorithm_type::value_type value_type;
    typedef typename centroid_algorithm_type::coord_type coord_type;
    typedef typename centroid_algorithm_type::matrix_type matrix_type;

    /**
     * Initialise the algorithm
     * @param image The image pixels
     */
    CentroidMaskedImage3d(const af::const_ref<FloatType, af::c_grid<3> >& image,
                          const af::const_ref<bool, af::c_grid<3> >& mask)
        : centroid_algorithm_type(select_pixels(image, mask).const_ref(),
                                  generate_coords(image, mask).const_ref()) {}

    /**
     * Initialise from shoebox arrays, using the pixels that have all bits of
     * code set, are not overlapped and have data - background > 0. If there
     * are none, the object is empty().
     */
    CentroidMaskedImage3d(const af::const_ref<FloatType, af::c_grid<3> >& data,
                          const af::const_ref<FloatType, af::c_grid<3> >& background,
                          const af::const_ref<uint8_t, af::c_grid<3> >& mask,
                          uint8_t code)
        : centroid_algorithm_type(foreground_sums(data, background, mask, code)) {}

  private:
    /**
     * exp48: the sums of CentroidPoints over the selected pixels, computed
     * straight from the shoebox in two passes without copying the pixels and
     * coordinates out. Same pixel order and arithmetic as the copy.
     */
    static centroid_algorithm_type foreground_sums(
      const af::const_ref<FloatType, af::c_grid<3> >& data,
      const af::const_ref<FloatType, af::c_grid<3> >& background,
      const af::const_ref<uint8_t, af::c_grid<3> >& mask,
      uint8_t code) {
      // One branch-free pass: per row, the weight moments sum(w), sum(w x),
      // sum(w x^2) in double (x = i + 0.5); the first and second moments in
      // y and z follow from the row sums, and the central moments from the
      // raw ones (coordinates are shoebox-local, so cancellation is ~1e-13).
      DIALS_ASSERT(data.accessor().all_eq(background.accessor()));
      DIALS_ASSERT(data.accessor().all_eq(mask.accessor()));
      typedef typename centroid_algorithm_type::sums_tag sums_tag;
      const std::size_t nk = data.accessor()[0];
      const std::size_t nj = data.accessor()[1];
      const std::size_t ni = data.accessor()[2];
      const uint8_t bad = dials::model::Overlapped;
      FloatType sp = 0, spsq = 0;
      double S = 0, Sx = 0, Sy = 0, Sz = 0;
      double Sxx = 0, Syy = 0, Szz = 0, Sxy = 0, Sxz = 0, Syz = 0;
      std::size_t count = 0;
      const FloatType* d = data.begin();
      const FloatType* bg = background.begin();
      const uint8_t* m = mask.begin();
      for (std::size_t k = 0; k < nk; ++k) {
        double z = k + 0.5;
        for (std::size_t j = 0; j < nj; ++j) {
          // exp48: most rows of a shoebox have no selected pixel (the peak
          // is a small part of the box) and would add only zeros: test the
          // mask with a vectorisable OR first and skip them
          uint8_t any = 0;
          for (std::size_t i = 0; i < ni; ++i) {
            any |= (uint8_t)(((m[i] & code) == code) & ((m[i] & bad) == 0));
          }
          if (!any) {
            d += ni;
            bg += ni;
            m += ni;
            continue;
          }
          double y = j + 0.5;
          double A = 0, B = 0, C = 0;
          FloatType rsp = 0, rspsq = 0;
          std::size_t rcount = 0;
          for (std::size_t i = 0; i < ni; ++i) {
            FloatType value = d[i] - bg[i];
            bool sel = ((m[i] & code) == code) && ((m[i] & bad) == 0) && (value > 0);
            FloatType w = sel ? value : (FloatType)0;
            double x = i + 0.5;
            rsp += w;
            rspsq += w * w;
            A += (double)w;
            B += (double)w * x;
            C += (double)w * x * x;
            rcount += sel ? 1 : 0;
          }
          d += ni;
          bg += ni;
          m += ni;
          sp += rsp;
          spsq += rspsq;
          count += rcount;
          S += A;
          Sx += B;
          Sxx += C;
          Sy += A * y;
          Syy += A * y * y;
          Sz += A * z;
          Szz += A * z * z;
          Sxy += B * y;
          Sxz += B * z;
          Syz += A * y * z;
        }
      }
      coord_type zero(0.0);
      if (count == 0) {
        return centroid_algorithm_type(sums_tag(), 0, 0, zero, zero, zero);
      }
      value_type sum_pixels = (value_type)sp;
      DIALS_ASSERT(sum_pixels > 0);
      coord_type spc(Sx, Sy, Sz);
      coord_type mu = spc / sum_pixels;
      coord_type dsq(Sxx - 2 * mu[0] * Sx + mu[0] * mu[0] * S,
                     Syy - 2 * mu[1] * Sy + mu[1] * mu[1] * S,
                     Szz - 2 * mu[2] * Sz + mu[2] * mu[2] * S);
      coord_type dcross(Sxy - mu[0] * Sy - mu[1] * Sx + mu[0] * mu[1] * S,
                        Sxz - mu[0] * Sz - mu[2] * Sx + mu[0] * mu[2] * S,
                        Syz - mu[1] * Sz - mu[2] * Sy + mu[1] * mu[2] * S);
      return centroid_algorithm_type(
        sums_tag(), sum_pixels, (value_type)spsq, spc, dsq, dcross);
    }

    typedef std::pair<af::shared<FloatType>, af::shared<coord_type> > points_type;

    CentroidMaskedImage3d(const points_type& points)
        : centroid_algorithm_type(points.first.const_ref(),
                                  points.second.const_ref(),
                                  false) {}

    /**
     * Select the background-subtracted pixels and their coordinates in one
     * pass, in the order of select_pixels and generate_coords
     */
    static points_type select_foreground(
      const af::const_ref<FloatType, af::c_grid<3> >& data,
      const af::const_ref<FloatType, af::c_grid<3> >& background,
      const af::const_ref<uint8_t, af::c_grid<3> >& mask,
      uint8_t code) {
      DIALS_ASSERT(data.accessor().all_eq(background.accessor()));
      DIALS_ASSERT(data.accessor().all_eq(mask.accessor()));
      points_type points;
      std::size_t n = 0;
      for (std::size_t k = 0; k < data.accessor()[0]; ++k) {
        for (std::size_t j = 0; j < data.accessor()[1]; ++j) {
          for (std::size_t i = 0; i < data.accessor()[2]; ++i, ++n) {
            FloatType value = data[n] - background[n];
            if (((mask[n] & code) == code)
                && ((mask[n] & dials::model::Overlapped) == 0) && (value > 0)) {
              points.first.push_back(value);
              points.second.push_back(coord_type(i + 0.5, j + 0.5, k + 0.5));
            }
          }
        }
      }
      return points;
    }

    /**
     * Get the mask indices.
     * @param size The size of the image
     */
    af::shared<FloatType> select_pixels(
      const af::const_ref<FloatType, af::c_grid<3> >& image,
      const af::const_ref<bool, af::c_grid<3> >& mask) {
      // Check the sizes
      DIALS_ASSERT(image.accessor().all_eq(mask.accessor()));
      DIALS_ASSERT(image.accessor().all_gt(0));

      // Put all the image coordinates into the array
      af::shared<FloatType> pixels(image.size(), af::init_functor_null<FloatType>());
      std::size_t count = 0;
      for (std::size_t i = 0; i < mask.size(); ++i) {
        if (mask[i]) {
          pixels[count++] = image[i];
        }
      }
      pixels.resize(count);

      // Return the array
      return pixels;
    }

    /**
     * Generate coordinates.
     * @param size The size of the image
     */
    af::shared<coord_type> generate_coords(
      const af::const_ref<FloatType, af::c_grid<3> >& image,
      const af::const_ref<bool, af::c_grid<3> >& mask) {
      // Check the sizes
      DIALS_ASSERT(image.accessor().all_eq(mask.accessor()));
      DIALS_ASSERT(image.accessor().all_gt(0));

      // Put all the image coordinates into the array
      af::shared<coord_type> coords(image.size(), af::init_functor_null<coord_type>());
      std::size_t count = 0;
      for (std::size_t k = 0; k < image.accessor()[0]; ++k) {
        for (std::size_t j = 0; j < image.accessor()[1]; ++j) {
          for (std::size_t i = 0; i < image.accessor()[2]; ++i) {
            if (mask(k, j, i)) {
              coords[count++] = coord_type(i + 0.5, j + 0.5, k + 0.5);
            }
          }
        }
      }

      coords.resize(count);

      // Return the array
      return coords;
    }
  };

}}  // namespace dials::algorithms

#endif /* DIALS_ALGORITHMS_IMAGE_CENTROID_CENTROID_MASKED_IMAGE_H */
