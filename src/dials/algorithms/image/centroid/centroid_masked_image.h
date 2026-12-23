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
      DIALS_ASSERT(data.accessor().all_eq(background.accessor()));
      DIALS_ASSERT(data.accessor().all_eq(mask.accessor()));
      typedef typename centroid_algorithm_type::sums_tag sums_tag;
      const std::size_t nk = data.accessor()[0];
      const std::size_t nj = data.accessor()[1];
      const std::size_t ni = data.accessor()[2];
      FloatType sp = 0, spsq = 0;
      coord_type spc(0.0);
      std::size_t count = 0;
      for (std::size_t k = 0, n = 0; k < nk; ++k) {
        for (std::size_t j = 0; j < nj; ++j) {
          for (std::size_t i = 0; i < ni; ++i, ++n) {
            FloatType value = data[n] - background[n];
            if (((mask[n] & code) == code)
                && ((mask[n] & dials::model::Overlapped) == 0) && (value > 0)) {
              sp += value;
              spsq += value * value;
              spc += (value_type)value * coord_type(i + 0.5, j + 0.5, k + 0.5);
              ++count;
            }
          }
        }
      }
      coord_type zero(0.0);
      if (count == 0) {
        return centroid_algorithm_type(sums_tag(), 0, 0, zero, zero, zero);
      }
      value_type sum_pixels = (value_type)sp;
      DIALS_ASSERT(sum_pixels > 0);
      coord_type m = spc / sum_pixels;
      coord_type dsq(0.0), dcross(0.0);
      for (std::size_t k = 0, n = 0; k < nk; ++k) {
        for (std::size_t j = 0; j < nj; ++j) {
          for (std::size_t i = 0; i < ni; ++i, ++n) {
            FloatType value = data[n] - background[n];
            if (((mask[n] & code) == code)
                && ((mask[n] & dials::model::Overlapped) == 0) && (value > 0)) {
              coord_type c(i + 0.5, j + 0.5, k + 0.5);
              coord_type d = c - m;
              dsq += (value_type)value * coord_type(d[0] * d[0], d[1] * d[1], d[2] * d[2]);
              dcross[0] += (value_type)value * d[0] * d[1];
              dcross[1] += (value_type)value * d[0] * d[2];
              dcross[2] += (value_type)value * d[1] * d[2];
            }
          }
        }
      }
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
