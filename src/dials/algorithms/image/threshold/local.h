/*
 * local.h
 *
 *  Copyright (C) 2013 Diamond Light Source
 *
 *  Author: James Parkhurst
 *
 *  This code is distributed under the BSD license, a copy of which is
 *  included in the root directory of this package.
 */
#ifndef DIALS_ALGORITHMS_IMAGE_THRESHOLD_LOCAL_H
#define DIALS_ALGORITHMS_IMAGE_THRESHOLD_LOCAL_H

#include <algorithm>
#include <limits>
#include <cstring>
#include <cmath>
#include <vector>
#include <iostream>
#include <scitbx/array_family/tiny_types.h>
#include <scitbx/array_family/ref_reductions.h>
#include <dials/error.h>
#include <dials/algorithms/image/filter/mean_and_variance.h>
#include <dials/algorithms/image/filter/index_of_dispersion_filter.h>
#include <dials/algorithms/image/filter/distance.h>

namespace dials { namespace algorithms {

  /**
   * Threshold the image using the niblack method.
   *
   * pixel > mean + n_sigma * sdev ? object : background
   *
   * @param image The image to threshold
   * @param size The size of the local area
   * @param n_sigma The number of standard deviations
   * @returns The thresholded image
   */
  template <typename FloatType>
  af::versa<bool, af::c_grid<2> > niblack(
    const af::const_ref<FloatType, af::c_grid<2> >& image,
    int2 size,
    double n_sigma) {
    // Check the input
    DIALS_ASSERT(n_sigma >= 0);

    // Calculate the mean and variance filtered images
    MeanAndVarianceFilter<FloatType> filter(image, size);
    af::versa<FloatType, af::c_grid<2> > mean = filter.mean();
    af::versa<FloatType, af::c_grid<2> > var = filter.sample_variance();

    // Assign the pixels to object and background
    af::versa<bool, af::c_grid<2> > result(image.accessor(),
                                           af::init_functor_null<bool>());
    for (std::size_t i = 0; i < var.size(); ++i) {
      result[i] = image[i] > mean[i] + n_sigma * std::sqrt(var[i]) ? 1 : 0;
    }

    // Return the thresholded image
    return result;
  }

  /**
   * Threshold the image with one value per class of pixel.
   *
   * mask && pixel > threshold[lookup[pixel]] ? object : background
   *
   * @param image The image to threshold
   * @param mask The mask of valid pixels
   * @param lookup The threshold index of each pixel
   * @param threshold The threshold values
   * @returns The thresholded image
   */
  template <typename FloatType>
  af::versa<bool, af::c_grid<2> > lookup_threshold(
    const af::const_ref<FloatType, af::c_grid<2> >& image,
    const af::const_ref<bool, af::c_grid<2> >& mask,
    const af::const_ref<std::size_t>& lookup,
    const af::const_ref<double>& threshold) {
    DIALS_ASSERT(mask.accessor().all_eq(image.accessor()));
    DIALS_ASSERT(lookup.size() == image.size());
    af::versa<bool, af::c_grid<2> > result(image.accessor(),
                                           af::init_functor_null<bool>());
    const FloatType* im = image.begin();
    const bool* mk = mask.begin();
    const std::size_t* lk = lookup.begin();
    const double* th = threshold.begin();
    const std::size_t n_threshold = threshold.size();
    bool* out = result.begin();
    for (std::size_t i = 0; i < image.size(); ++i) {
      DIALS_ASSERT(lk[i] < n_threshold);
      out[i] = mk[i] && im[i] > th[lk[i]];
    }
    return result;
  }

  /**
   * Threshold the image using the sauvola method.
   *
   * pixel > mean * (1 + k * (sdev / (r - 1)))
   *
   * @param image The image to threshold
   * @param size The size of the local area
   * @param k A parameter
   * @param r A parameter
   * @returns The thresholded image
   */
  template <typename FloatType>
  af::versa<bool, af::c_grid<2> > sauvola(
    const af::const_ref<FloatType, af::c_grid<2> >& image,
    int2 size,
    double k,
    double r) {
    // Check the input
    DIALS_ASSERT(k >= 0 && r > 1);

    // Calculate the mean and variance filtered images
    MeanAndVarianceFilter<FloatType> filter(image, size);
    af::versa<FloatType, af::c_grid<2> > mean = filter.mean();
    af::versa<FloatType, af::c_grid<2> > var = filter.sample_variance();

    // Assign the pixels to object and background
    af::versa<bool, af::c_grid<2> > result(image.accessor(),
                                           af::init_functor_null<bool>());
    for (std::size_t i = 0; i < var.size(); ++i) {
      result[i] = image[i] > mean[i] * (1.0 + k * (std::sqrt(var[i]) / r - 1)) ? 1 : 0;
    }

    // Return the thresholded image
    return result;
  }

  /**
   * Threshold the image using a index_of_dispersion filter. Essentially a test for
   * objects within a poisson distribution.
   *
   * var/mean > 1.0 + n_sigma * sqrt(2 / (n - 1)) ? object : background
   *
   * @param image The image to threshold
   * @param size The size of the local window
   * @param n_sigma The number of standard deviations.
   */
  template <typename FloatType>
  af::versa<bool, af::c_grid<2> > index_of_dispersion(
    const af::const_ref<FloatType, af::c_grid<2> >& image,
    int2 size,
    double n_sigma) {
    // Check the input
    DIALS_ASSERT(n_sigma >= 0);

    // Calculate the index_of_dispersion filtered image
    IndexOfDispersionFilter<FloatType> filter(image, size);
    af::versa<FloatType, af::c_grid<2> > index_of_dispersion_image =
      filter.index_of_dispersion();

    // Calculate the bound
    std::size_t n = (2 * size[0] + 1) * (2 * size[1] + 1);
    DIALS_ASSERT(n > 1);
    FloatType bound = 1.0 + n_sigma * std::sqrt(2.0 / (n - 1));

    // Assign pixels to object or background
    af::versa<bool, af::c_grid<2> > result(image.accessor(),
                                           af::init_functor_null<bool>());
    for (std::size_t i = 0; i < image.size(); ++i) {
      result[i] = (index_of_dispersion_image[i] > bound) ? 1 : 0;
    }

    // Return thresholded image
    return result;
  }

  /**
   * Threshold the image using a index_of_dispersion filter. Essentially a test for
   * objects within a poisson distribution.
   *
   * var/mean > 1.0 + n_sigma * sqrt(2 / (n - 1)) ? object : background
   *
   * @param image The image to threshold
   * @param mask The mask to use
   * @param size The size of the local window
   * @param min_count The minimum counts for a point to be valid
   * @param n_sigma The number of standard deviations.
   */
  template <typename FloatType>
  af::versa<bool, af::c_grid<2> > index_of_dispersion_masked(
    const af::const_ref<FloatType, af::c_grid<2> >& image,
    const af::const_ref<bool, af::c_grid<2> >& mask,
    int2 size,
    int min_count,
    double n_sigma) {
    // Check the input
    DIALS_ASSERT(n_sigma >= 0);
    DIALS_ASSERT(min_count > 1);

    // Copy the mask into a temp variable
    af::versa<int, af::c_grid<2> > temp(mask.accessor());
    for (std::size_t i = 0; i < temp.size(); ++i) {
      temp[i] = mask[i] ? 1 : 0;
    }

    // Calculate the masked index_of_dispersion filtered image
    IndexOfDispersionFilterMasked<FloatType> filter(
      image, temp.const_ref(), size, min_count);
    af::versa<FloatType, af::c_grid<2> > index_of_dispersion_image =
      filter.index_of_dispersion();
    af::versa<int, af::c_grid<2> > count = filter.count();
    temp = filter.mask();

    // Assign pixels to object or background
    af::versa<bool, af::c_grid<2> > result(image.accessor(), false);
    for (std::size_t i = 0; i < image.size(); ++i) {
      if (temp[i]) {
        FloatType bound = 1.0 + n_sigma * std::sqrt(2.0 / (count[i] - 1));
        result[i] = (index_of_dispersion_image[i] > bound) ? 1 : 0;
      }
    }

    // Return thresholded image
    return result;
  }

  /**
   * Threshold the image using a gain filter. Same as the index_of_dispersion filter but
   * using a gain map for the calculation
   *
   * var/mean > g + n_sigma * g * sqrt(2 / (n - 1)) ? object : background
   *
   * @param image The image to threshold
   * @param mask The mask to use
   * @param gain The gain map
   * @param size The size of the local window
   * @param min_count The minimum counts for a point to be valid
   * @param n_sigma The number of standard deviations.
   */
  template <typename FloatType>
  af::versa<bool, af::c_grid<2> > gain(
    const af::const_ref<FloatType, af::c_grid<2> >& image,
    const af::const_ref<bool, af::c_grid<2> >& mask,
    const af::const_ref<FloatType, af::c_grid<2> >& gain,
    int2 size,
    int min_count,
    double n_sigma) {
    // Check the input
    DIALS_ASSERT(n_sigma >= 0);
    DIALS_ASSERT(min_count > 1);

    // Copy the mask into a temp variable
    af::versa<int, af::c_grid<2> > temp(mask.accessor());
    for (std::size_t i = 0; i < temp.size(); ++i) {
      temp[i] = mask[i] ? 1 : 0;
    }

    // Calculate the masked index_of_dispersion filtered image
    IndexOfDispersionFilterMasked<FloatType> filter(
      image, temp.const_ref(), size, min_count);
    af::versa<FloatType, af::c_grid<2> > index_of_dispersion_image =
      filter.index_of_dispersion();
    af::versa<int, af::c_grid<2> > count = filter.count();
    temp = filter.mask();

    // Assign pixels to object or background
    af::versa<bool, af::c_grid<2> > result(image.accessor(), false);
    for (std::size_t i = 0; i < image.size(); ++i) {
      if (temp[i]) {
        FloatType bound = gain[i] + n_sigma * gain[i] * std::sqrt(2.0 / (count[i] - 1));
        result[i] = (index_of_dispersion_image[i] > bound) ? 1 : 0;
      }
    }

    // Return thresholded image
    return result;
  }

  /**
   * Threshold the image as in xds. Same as the index_of_dispersion filter but
   * using a gain map for the calculation
   *
   * var/mean > g + n_sigma * g * sqrt(2 / (n - 1)) &&
   * pixel > mean + sqrt(mean) ? object : background
   *
   * @param image The image to threshold
   * @param mask The mask to use
   * @param size The size of the local window
   * @param nsig_b The background threshold.
   * @param nsig_s The strong pixel threshold
   * @param min_count The minimum number of pixels in the local area
   */
  template <typename FloatType>
  af::versa<bool, af::c_grid<2> > dispersion(
    const af::const_ref<FloatType, af::c_grid<2> >& image,
    const af::const_ref<bool, af::c_grid<2> >& mask,
    int2 size,
    double nsig_b,
    double nsig_s,
    int min_count) {
    // Check the input
    DIALS_ASSERT(nsig_b >= 0 && nsig_s >= 0);

    // Copy the mask into a temp variable
    af::versa<int, af::c_grid<2> > temp(mask.accessor());
    for (std::size_t i = 0; i < temp.size(); ++i) {
      temp[i] = mask[i] ? 1 : 0;
    }

    // Calculate the masked index_of_dispersion filtered image
    IndexOfDispersionFilterMasked<FloatType> filter(
      image, temp.const_ref(), size, min_count);
    af::versa<FloatType, af::c_grid<2> > index_of_dispersion_image =
      filter.index_of_dispersion();
    af::versa<FloatType, af::c_grid<2> > mean = filter.mean();
    af::versa<int, af::c_grid<2> > count = filter.count();
    temp = filter.mask();

    // Assign pixels to object or background
    af::versa<bool, af::c_grid<2> > result(image.accessor(), false);
    for (std::size_t i = 0; i < image.size(); ++i) {
      if (temp[i]) {
        FloatType bnd_b = 1.0 + nsig_b * std::sqrt(2.0 / (count[i] - 1));
        FloatType bnd_s = mean[i] + nsig_s * std::sqrt(mean[i]);
        result[i] = (index_of_dispersion_image[i] > bnd_b && image[i] > bnd_s) ? 1 : 0;
      }
    }

    // Return thresholded image
    return result;
  }

  /**
   * Threshold the image as in xds. Same as the index_of_dispersion filter but
   * using a gain map for the calculation
   *
   * var/mean > g + n_sigma * g * sqrt(2 / (n - 1)) &&
   * pixel > mean + sqrt(gain * mean) ? object : background
   *
   * @param image The image to threshold
   * @param mask The mask to use
   * @param gain The gain map
   * @param size The size of the local window
   * @param nsig_b The background threshold.
   * @param nsig_s The strong pixel threshold
   * @param min_count The minimum number of pixels in the local area
   */
  template <typename FloatType>
  af::versa<bool, af::c_grid<2> > dispersion_w_gain(
    const af::const_ref<FloatType, af::c_grid<2> >& image,
    const af::const_ref<bool, af::c_grid<2> >& mask,
    const af::const_ref<FloatType, af::c_grid<2> >& gain,
    int2 size,
    double nsig_b,
    double nsig_s,
    int min_count) {
    // Check the input
    DIALS_ASSERT(nsig_b >= 0 && nsig_s >= 0);

    // Copy the mask into a temp variable
    af::versa<int, af::c_grid<2> > temp(mask.accessor());
    for (std::size_t i = 0; i < temp.size(); ++i) {
      temp[i] = mask[i] ? 1 : 0;
    }

    // Calculate the masked index_of_dispersion filtered image
    IndexOfDispersionFilterMasked<FloatType> filter(
      image, temp.const_ref(), size, min_count);
    af::versa<FloatType, af::c_grid<2> > index_of_dispersion_image =
      filter.index_of_dispersion();
    af::versa<FloatType, af::c_grid<2> > mean = filter.mean();
    af::versa<int, af::c_grid<2> > count = filter.count();
    temp = filter.mask();

    // Assign pixels to object or background
    af::versa<bool, af::c_grid<2> > result(image.accessor(), false);
    for (std::size_t i = 0; i < image.size(); ++i) {
      if (temp[i]) {
        FloatType bnd_b = gain[i] + nsig_b * gain[i] * std::sqrt(2.0 / (count[i] - 1));
        FloatType bnd_s = mean[i] + nsig_s * std::sqrt(gain[i] * mean[i]);
        result[i] = (index_of_dispersion_image[i] > bnd_b && image[i] > bnd_s) ? 1 : 0;
      }
    }

    // Return thresholded image
    return result;
  }

  /**
   * A class to compute the threshold using index of dispersion
   */
  class DispersionThreshold {
  public:
    /**
     * Enable more efficient memory usage by putting components required for the
     * summed area table closer together in memory
     */
    template <typename T>
    struct Data {
      int m;
      T x;
      T y;
    };

    DispersionThreshold(int2 image_size,
                        int2 kernel_size,
                        double nsig_b,
                        double nsig_s,
                        double threshold,
                        int min_count)
        : image_size_(image_size),
          kernel_size_(kernel_size),
          nsig_b_(nsig_b),
          nsig_s_(nsig_s),
          threshold_(threshold),
          min_count_(min_count) {
      // Check the input
      DIALS_ASSERT(threshold_ >= 0);
      DIALS_ASSERT(nsig_b >= 0 && nsig_s >= 0);
      DIALS_ASSERT(image_size.all_gt(0));
      DIALS_ASSERT(kernel_size.all_gt(0));

      // Ensure the min counts are valid
      std::size_t num_kernel = (2 * kernel_size[0] + 1) * (2 * kernel_size[1] + 1);
      if (min_count_ <= 0) {
        min_count_ = num_kernel;
      } else {
        DIALS_ASSERT(min_count_ <= num_kernel && min_count_ > 1);
      }

      // Allocate the buffer
      std::size_t element_size = sizeof(Data<double>);
      buffer_.resize(element_size * image_size[0] * image_size[1]);
    }

    /**
     * Compute the summed area tables for the mask, src and src^2.
     * @param src The input array
     * @param mask The mask array
     */
    template <typename T>
    void compute_sat(af::ref<Data<T> > table,
                     const af::const_ref<T, af::c_grid<2> >& src,
                     const af::const_ref<bool, af::c_grid<2> >& mask) {
      // Largest value to consider
      const T BIG = (1 << 24);  // About 16m counts

      // Get the size of the image
      std::size_t ysize = src.accessor()[0];
      std::size_t xsize = src.accessor()[1];

      // Create the summed area table
      for (std::size_t j = 0, k = 0; j < ysize; ++j) {
        int m = 0;
        T x = 0;
        T y = 0;
        for (std::size_t i = 0; i < xsize; ++i, ++k) {
          int mm = (mask[k] && src[k] < BIG) ? 1 : 0;
          m += mm;
          x += mm * src[k];
          y += mm * src[k] * src[k];
          if (j == 0) {
            table[k].m = m;
            table[k].x = x;
            table[k].y = y;
          } else {
            table[k].m = table[k - xsize].m + m;
            table[k].x = table[k - xsize].x + x;
            table[k].y = table[k - xsize].y + y;
          }
        }
      }
    }

    /**
     * Compute the threshold
     * @param src - The input array
     * @param mask - The mask array
     * @param dst The output array
     */
    template <typename T>
    void compute_threshold(af::ref<Data<T> > table,
                           const af::const_ref<T, af::c_grid<2> >& src,
                           const af::const_ref<bool, af::c_grid<2> >& mask,
                           af::ref<bool, af::c_grid<2> > dst) {
      // Get the size of the image
      std::size_t ysize = src.accessor()[0];
      std::size_t xsize = src.accessor()[1];

      // The kernel size
      int kxsize = kernel_size_[1];
      int kysize = kernel_size_[0];

      // Calculate the local mean at every point
      for (std::size_t j = 0, k = 0; j < ysize; ++j) {
        for (std::size_t i = 0; i < xsize; ++i, ++k) {
          int i0 = i - kxsize - 1, i1 = i + kxsize;
          int j0 = j - kysize - 1, j1 = j + kysize;
          i1 = i1 < xsize ? i1 : xsize - 1;
          j1 = j1 < ysize ? j1 : ysize - 1;
          int k0 = j0 * xsize;
          int k1 = j1 * xsize;

          // Compute the number of points valid in the local area,
          // the sum of the pixel values and the sum of the squared pixel
          // values.
          double m = 0;
          double x = 0;
          double y = 0;
          if (i0 >= 0 && j0 >= 0) {
            const Data<T>& d00 = table[k0 + i0];
            const Data<T>& d10 = table[k1 + i0];
            const Data<T>& d01 = table[k0 + i1];
            m += d00.m - (d10.m + d01.m);
            x += d00.x - (d10.x + d01.x);
            y += d00.y - (d10.y + d01.y);
          } else if (i0 >= 0) {
            const Data<T>& d10 = table[k1 + i0];
            m -= d10.m;
            x -= d10.x;
            y -= d10.y;
          } else if (j0 >= 0) {
            const Data<T>& d01 = table[k0 + i1];
            m -= d01.m;
            x -= d01.x;
            y -= d01.y;
          }
          const Data<T>& d11 = table[k1 + i1];
          m += d11.m;
          x += d11.x;
          y += d11.y;

          // Compute the thresholds
          dst[k] = false;
          if (mask[k] && m >= min_count_ && x >= 0 && src[k] > threshold_) {
            double a = m * y - x * x - x * (m - 1);
            double b = m * src[k] - x;
            double c = x * nsig_b_ * std::sqrt(2 * (m - 1));
            double d = nsig_s_ * std::sqrt(x * m);
            dst[k] = a > c && b > d;
          }
        }
      }
    }

    /**
     * Compute the threshold
     * @param src - The input array
     * @param mask - The mask array
     * @param gain - The gain array
     * @param dst The output array
     */
    template <typename T>
    void compute_threshold(af::ref<Data<T> > table,
                           const af::const_ref<T, af::c_grid<2> >& src,
                           const af::const_ref<bool, af::c_grid<2> >& mask,
                           const af::const_ref<double, af::c_grid<2> >& gain,
                           af::ref<bool, af::c_grid<2> > dst) {
      // Get the size of the image
      std::size_t ysize = src.accessor()[0];
      std::size_t xsize = src.accessor()[1];

      // The kernel size
      int kxsize = kernel_size_[1];
      int kysize = kernel_size_[0];

      // Calculate the local mean at every point
      for (std::size_t j = 0, k = 0; j < ysize; ++j) {
        for (std::size_t i = 0; i < xsize; ++i, ++k) {
          int i0 = i - kxsize - 1, i1 = i + kxsize;
          int j0 = j - kysize - 1, j1 = j + kysize;
          i1 = i1 < xsize ? i1 : xsize - 1;
          j1 = j1 < ysize ? j1 : ysize - 1;
          int k0 = j0 * xsize;
          int k1 = j1 * xsize;

          // Compute the number of points valid in the local area,
          // the sum of the pixel values and the num of the squared pixel
          // values.
          double m = 0;
          double x = 0;
          double y = 0;
          if (i0 >= 0 && j0 >= 0) {
            const Data<T>& d00 = table[k0 + i0];
            const Data<T>& d10 = table[k1 + i0];
            const Data<T>& d01 = table[k0 + i1];
            m += d00.m - (d10.m + d01.m);
            x += d00.x - (d10.x + d01.x);
            y += d00.y - (d10.y + d01.y);
          } else if (i0 >= 0) {
            const Data<T>& d10 = table[k1 + i0];
            m -= d10.m;
            x -= d10.x;
            y -= d10.y;
          } else if (j0 >= 0) {
            const Data<T>& d01 = table[k0 + i1];
            m -= d01.m;
            x -= d01.x;
            y -= d01.y;
          }
          const Data<T>& d11 = table[k1 + i1];
          m += d11.m;
          x += d11.x;
          y += d11.y;

          // Compute the thresholds
          dst[k] = false;
          if (mask[k] && m >= min_count_ && x >= 0 && src[k] > threshold_) {
            double a = m * y - x * x;
            double b = m * src[k] - x;
            double c = gain[k] * x * (m - 1 + nsig_b_ * std::sqrt(2 * (m - 1)));
            double d = nsig_s_ * std::sqrt(gain[k] * x * m);
            dst[k] = a > c && b > d;
          }
        }
      }
    }

    /**
     * Compute the threshold for the given image and mask.
     * @param src - The input image array.
     * @param mask - The mask array.
     * @param dst - The destination array.
     */
    template <typename T>
    void threshold(const af::const_ref<T, af::c_grid<2> >& src,
                   const af::const_ref<bool, af::c_grid<2> >& mask,
                   af::ref<bool, af::c_grid<2> > dst) {
      // check the input
      DIALS_ASSERT(src.accessor().all_eq(image_size_));
      DIALS_ASSERT(src.accessor().all_eq(mask.accessor()));
      DIALS_ASSERT(src.accessor().all_eq(dst.accessor()));

      // Get the table
      DIALS_ASSERT(sizeof(T) <= sizeof(double));

      // Cast the buffer to the table type
      af::ref<Data<T> > table(reinterpret_cast<Data<T>*>(&buffer_[0]), buffer_.size());

      // compute the summed area table
      compute_sat(table, src, mask);

      // Compute the image threshold
      compute_threshold(table, src, mask, dst);
    }

    /**
     * Compute the threshold for the given image and mask.
     * @param src - The input image array.
     * @param mask - The mask array.
     * @param gain - The gain array
     * @param dst - The destination array.
     */
    template <typename T>
    void threshold_w_gain(const af::const_ref<T, af::c_grid<2> >& src,
                          const af::const_ref<bool, af::c_grid<2> >& mask,
                          const af::const_ref<double, af::c_grid<2> >& gain,
                          af::ref<bool, af::c_grid<2> > dst) {
      // check the input
      DIALS_ASSERT(src.accessor().all_eq(image_size_));
      DIALS_ASSERT(src.accessor().all_eq(mask.accessor()));
      DIALS_ASSERT(src.accessor().all_eq(gain.accessor()));
      DIALS_ASSERT(src.accessor().all_eq(dst.accessor()));

      // Get the table
      DIALS_ASSERT(sizeof(T) <= sizeof(double));

      // Cast the buffer to the table type
      af::ref<Data<T> > table((Data<T>*)&buffer_[0], buffer_.size());

      // compute the summed area table
      compute_sat(table, src, mask);

      // Compute the image threshold
      compute_threshold(table, src, mask, gain, dst);
    }

  private:
    int2 image_size_;
    int2 kernel_size_;
    double nsig_b_;
    double nsig_s_;
    double threshold_;
    int min_count_;
    std::vector<char> buffer_;
  };

  /**
   * A class to help debug spot finding by exposing the results of various bits
   * of processing.
   */
  class DispersionThresholdDebug {
  public:
    /**
     * Do the processing.
     * @param image The image array
     * @param mask The mask array
     * @param size The size of the local window
     * @param nsig_b The background threshold.
     * @param nsig_s The strong pixel threshold
     * @param threshold The global threshold value
     * @param min_count The minimum number of pixels in the local area
     */
    DispersionThresholdDebug(const af::const_ref<double, af::c_grid<2> >& image,
                             const af::const_ref<bool, af::c_grid<2> >& mask,
                             int2 size,
                             double nsig_b,
                             double nsig_s,
                             double threshold,
                             int min_count) {
      af::versa<double, af::c_grid<2> > gain(image.accessor(), 1.0);
      init(image, mask, gain.const_ref(), size, nsig_b, nsig_s, threshold, min_count);
    }

    /**
     * Do the processing.
     * @param image The image array
     * @param mask The mask array
     * @param size The size of the local window
     * @param nsig_b The background threshold.
     * @param nsig_s The strong pixel threshold
     * @param threshold The global threshold value
     * @param min_count The minimum number of pixels in the local area
     */
    DispersionThresholdDebug(const af::const_ref<double, af::c_grid<2> >& image,
                             const af::const_ref<bool, af::c_grid<2> >& mask,
                             const af::const_ref<double, af::c_grid<2> >& gain,
                             int2 size,
                             double nsig_b,
                             double nsig_s,
                             double threshold,
                             int min_count) {
      init(image, mask, gain, size, nsig_b, nsig_s, threshold, min_count);
    }

    /** @returns The mean map */
    af::versa<double, af::c_grid<2> > mean() const {
      return mean_;
    }

    /** @returns The variance map. */
    af::versa<double, af::c_grid<2> > variance() const {
      return variance_;
    }

    /** @returns The index of dispersion map */
    af::versa<double, af::c_grid<2> > index_of_dispersion() const {
      return cv_;
    }

    /** @returns The thresholded index of dispersion mask */
    af::versa<bool, af::c_grid<2> > cv_mask() const {
      return cv_mask_;
    }

    /** @returns The global mask */
    af::versa<bool, af::c_grid<2> > global_mask() const {
      return global_mask_;
    }

    /** @returns The thresholded value mask */
    af::versa<bool, af::c_grid<2> > value_mask() const {
      return value_mask_;
    }

    /** @returns The final mask of strong pixels. */
    af::versa<bool, af::c_grid<2> > final_mask() const {
      return final_mask_;
    }

  private:
    void init(const af::const_ref<double, af::c_grid<2> >& image,
              const af::const_ref<bool, af::c_grid<2> >& mask,
              const af::const_ref<double, af::c_grid<2> >& gain,
              int2 size,
              double nsig_b,
              double nsig_s,
              double threshold,
              int min_count) {
      // Check the input
      DIALS_ASSERT(threshold >= 0);
      DIALS_ASSERT(nsig_b >= 0 && nsig_s >= 0);
      DIALS_ASSERT(image.accessor().all_eq(mask.accessor()));
      DIALS_ASSERT(image.accessor().all_eq(gain.accessor()));

      // Copy the mask into a temp variable
      af::versa<int, af::c_grid<2> > temp(mask.accessor());
      for (std::size_t i = 0; i < temp.size(); ++i) {
        temp[i] = mask[i] ? 1 : 0;
      }

      // Calculate the masked index_of_dispersion filtered image
      IndexOfDispersionFilterMasked<double> filter(
        image, temp.const_ref(), size, min_count);
      mean_ = filter.mean();
      variance_ = filter.sample_variance();
      cv_ = filter.index_of_dispersion();
      af::versa<int, af::c_grid<2> > count = filter.count();
      temp = filter.mask();

      // Assign pixels to object or background
      cv_mask_ = af::versa<bool, af::c_grid<2> >(image.accessor(), false);
      value_mask_ = af::versa<bool, af::c_grid<2> >(image.accessor(), false);
      final_mask_ = af::versa<bool, af::c_grid<2> >(image.accessor(), false);
      global_mask_ = af::versa<bool, af::c_grid<2> >(image.accessor(), false);
      for (std::size_t i = 0; i < image.size(); ++i) {
        if (temp[i]) {
          double bnd_b = gain[i] + nsig_b * gain[i] * std::sqrt(2.0 / (count[i] - 1));
          double bnd_s = mean_[i] + nsig_s * std::sqrt(gain[i] * mean_[i]);
          cv_mask_[i] = cv_[i] > bnd_b;
          global_mask_[i] = image[i] > threshold;
          value_mask_[i] = image[i] > bnd_s;
          final_mask_[i] = cv_mask_[i] && value_mask_[i] & global_mask_[i];
        }
      }
    }

    af::versa<double, af::c_grid<2> > mean_;
    af::versa<double, af::c_grid<2> > variance_;
    af::versa<double, af::c_grid<2> > cv_;
    af::versa<bool, af::c_grid<2> > global_mask_;
    af::versa<bool, af::c_grid<2> > cv_mask_;
    af::versa<bool, af::c_grid<2> > value_mask_;
    af::versa<bool, af::c_grid<2> > final_mask_;
  };

  /**
   * A class to help debug spot finding by exposing the results of various bits
   * of processing.
   */
  class DispersionExtendedThresholdDebug {
  public:
    /**
     * Do the processing.
     * @param image The image array
     * @param mask The mask array
     * @param size The size of the local window
     * @param nsig_b The background threshold.
     * @param nsig_s The strong pixel threshold
     * @param threshold The global threshold value
     * @param min_count The minimum number of pixels in the local area
     */
    DispersionExtendedThresholdDebug(const af::const_ref<double, af::c_grid<2> >& image,
                                     const af::const_ref<bool, af::c_grid<2> >& mask,
                                     int2 size,
                                     double nsig_b,
                                     double nsig_s,
                                     double threshold,
                                     int min_count) {
      af::versa<double, af::c_grid<2> > gain(image.accessor(), 1.0);
      init(image, mask, gain.const_ref(), size, nsig_b, nsig_s, threshold, min_count);
    }

    /**
     * Do the processing.
     * @param image The image array
     * @param mask The mask array
     * @param size The size of the local window
     * @param nsig_b The background threshold.
     * @param nsig_s The strong pixel threshold
     * @param threshold The global threshold value
     * @param min_count The minimum number of pixels in the local area
     */
    DispersionExtendedThresholdDebug(const af::const_ref<double, af::c_grid<2> >& image,
                                     const af::const_ref<bool, af::c_grid<2> >& mask,
                                     const af::const_ref<double, af::c_grid<2> >& gain,
                                     int2 size,
                                     double nsig_b,
                                     double nsig_s,
                                     double threshold,
                                     int min_count) {
      init(image, mask, gain, size, nsig_b, nsig_s, threshold, min_count);
    }

    /** @returns The mean map */
    af::versa<double, af::c_grid<2> > mean() const {
      return mean_;
    }

    /** @returns The variance map. */
    af::versa<double, af::c_grid<2> > variance() const {
      return variance_;
    }

    /** @returns The index of dispersion map */
    af::versa<double, af::c_grid<2> > index_of_dispersion() const {
      return cv_;
    }

    /** @returns The thresholded index of dispersion mask */
    af::versa<bool, af::c_grid<2> > cv_mask() const {
      return cv_mask_;
    }

    /** @returns The global mask */
    af::versa<bool, af::c_grid<2> > global_mask() const {
      return global_mask_;
    }

    /** @returns The thresholded value mask */
    af::versa<bool, af::c_grid<2> > value_mask() const {
      return value_mask_;
    }

    /** @returns The final mask of strong pixels. */
    af::versa<bool, af::c_grid<2> > final_mask() const {
      return final_mask_;
    }

  private:
    void init(const af::const_ref<double, af::c_grid<2> >& image,
              const af::const_ref<bool, af::c_grid<2> >& mask,
              const af::const_ref<double, af::c_grid<2> >& gain,
              int2 size,
              double nsig_b,
              double nsig_s,
              double threshold,
              int min_count) {
      // Check the input
      DIALS_ASSERT(threshold >= 0);
      DIALS_ASSERT(nsig_b >= 0 && nsig_s >= 0);
      DIALS_ASSERT(image.accessor().all_eq(mask.accessor()));
      DIALS_ASSERT(image.accessor().all_eq(gain.accessor()));

      // Copy the mask into a temp variable
      af::versa<int, af::c_grid<2> > temp(mask.accessor());
      for (std::size_t i = 0; i < temp.size(); ++i) {
        temp[i] = mask[i] ? 1 : 0;
      }

      // Calculate the masked index_of_dispersion filtered image
      IndexOfDispersionFilterMasked<double> filter(
        image, temp.const_ref(), size, min_count);
      mean_ = filter.mean();
      variance_ = filter.sample_variance();
      cv_ = filter.index_of_dispersion();
      af::versa<int, af::c_grid<2> > count = filter.count();
      temp = filter.mask();

      // Assign pixels to object or background
      cv_mask_ = af::versa<bool, af::c_grid<2> >(image.accessor(), false);
      value_mask_ = af::versa<bool, af::c_grid<2> >(image.accessor(), false);
      final_mask_ = af::versa<bool, af::c_grid<2> >(image.accessor(), false);
      global_mask_ = af::versa<bool, af::c_grid<2> >(image.accessor(), false);
      for (std::size_t i = 0; i < image.size(); ++i) {
        if (!temp[i]) {
          /*
           * Masked pixels are set as non-background in order to
           * prevent them from affecting the erosion calculation.
           */
          cv_mask_[i] = true;
        } else {
          double bnd_b = gain[i] + nsig_b * gain[i] * std::sqrt(2.0 / (count[i] - 1));
          cv_mask_[i] = cv_[i] > bnd_b;
          global_mask_[i] = image[i] > threshold;
        }
      }

      // Compute the chebyshev distance to the background (for morphological erosion)
      af::versa<int, af::c_grid<2> > distance(image.accessor(), 0);
      chebyshev_distance(cv_mask_.const_ref(), false, distance.ref());

      // Erode the strong pixel mask and set a mask containing only strong pixels
      std::size_t erosion_distance = std::min(size[0], size[1]);
      af::versa<int, af::c_grid<2> > temp_mask(image.accessor(), 0);
      for (std::size_t i = 0; i < image.size(); ++i) {
        if (temp[i]) {
          value_mask_[i] = distance[i] >= erosion_distance;
          temp_mask[i] = !(cv_mask_[i] && value_mask_[i]);
        }
      }

      // Widen the kernel slightly and compute the mean image without strong pixels
      size[0] += 2;
      size[1] += 2;
      mean2_ = mean_filter_masked(image, temp_mask.ref(), size, 2, false);

      // Compute the final thresholds
      for (std::size_t i = 0; i < image.size(); ++i) {
        if (mask[i]) {
          double bnd_s = mean2_[i] + nsig_s * std::sqrt(gain[i] * mean2_[i]);
          value_mask_[i] = (distance[i] >= erosion_distance) && (image[i] >= bnd_s);
          final_mask_[i] = cv_mask_[i] && value_mask_[i] && global_mask_[i];
        }
        global_mask_[i] = temp_mask[i];
      }
    }

    af::versa<double, af::c_grid<2> > mean_;
    af::versa<double, af::c_grid<2> > mean2_;
    af::versa<double, af::c_grid<2> > variance_;
    af::versa<double, af::c_grid<2> > cv_;
    af::versa<bool, af::c_grid<2> > global_mask_;
    af::versa<bool, af::c_grid<2> > cv_mask_;
    af::versa<bool, af::c_grid<2> > value_mask_;
    af::versa<bool, af::c_grid<2> > final_mask_;
  };

  /**
   * A class to compute the threshold using index of dispersion
   */
  class DispersionExtendedThreshold {
  public:
    DispersionExtendedThreshold(int2 image_size,
                                int2 kernel_size,
                                double nsig_b,
                                double nsig_s,
                                double threshold,
                                int min_count)
        : image_size_(image_size),
          kernel_size_(kernel_size),
          nsig_b_(nsig_b),
          nsig_s_(nsig_s),
          threshold_(threshold),
          min_count_(min_count) {
      // Check the input
      DIALS_ASSERT(threshold_ >= 0);
      DIALS_ASSERT(nsig_b >= 0 && nsig_s >= 0);
      DIALS_ASSERT(image_size.all_gt(0));
      DIALS_ASSERT(kernel_size.all_gt(0));

      // Ensure the min counts are valid
      std::size_t num_kernel = (2 * kernel_size[0] + 1) * (2 * kernel_size[1] + 1);
      if (min_count_ <= 0) {
        min_count_ = num_kernel;
      } else {
        DIALS_ASSERT(min_count_ <= num_kernel && min_count_ > 1);
      }

      // exp48: the local sums are computed as separable box sums: running
      // column sums over the window rows (the entering row added, the leaving
      // row subtracted), then a horizontal sum of shifted column sums, zero
      // padded so the window is clipped at the image edges. For integer
      // images every sum is an exact integer, as with a summed area table.
      std::size_t xsize = image_size[1];
      std::size_t pad = kernel_size[1] + 2;
      std::size_t n = xsize + 2 * pad;
      col_m_.resize(n);
      col_x_.resize(n);
      col_y_.resize(n);
      sum_m_.resize(xsize);
      sum_x_.resize(xsize);
      sum_y_.resize(xsize);
      scratch_.resize(xsize);
      ring_rows_ = kernel_size[0] + 4;
      ring_.resize(ring_rows_ * xsize);
    }

    /**
     * Add (sign > 0) or subtract an image row's masked count, value and value
     * squared to the column sums.
     */
    template <typename T>
    void update_columns(const T* src,
                        const unsigned char* mask,
                        std::size_t xsize,
                        std::size_t pad,
                        bool add,
                        bool with_y) {
      const double BIG = (1 << 24);  // About 16m counts
      double* __restrict cm = &col_m_[pad];
      double* __restrict cx = &col_x_[pad];
      double* __restrict cy = &col_y_[pad];
      const T* __restrict s = src;
      const unsigned char* __restrict mk = mask;
      if (add) {
        for (std::size_t i = 0; i < xsize; ++i) {
          double v = s[i];
          double mm = (mk[i] & (v < BIG)) ? 1.0 : 0.0;
          cm[i] += mm;
          cx[i] += mm * v;
          if (with_y) cy[i] += mm * v * v;
        }
      } else {
        for (std::size_t i = 0; i < xsize; ++i) {
          double v = s[i];
          double mm = (mk[i] & (v < BIG)) ? 1.0 : 0.0;
          cm[i] -= mm;
          cx[i] -= mm * v;
          if (with_y) cy[i] -= mm * v * v;
        }
      }
    }

    /**
     * Add one image row and subtract another in a single pass over the
     * column sums.
     */
    template <typename T>
    void update_columns2(const T* src_in,
                         const unsigned char* mask_in,
                         const T* src_out,
                         const unsigned char* mask_out,
                         std::size_t xsize,
                         std::size_t pad,
                         bool with_y) {
      const double BIG = (1 << 24);  // About 16m counts
      double* __restrict cm = &col_m_[pad];
      double* __restrict cx = &col_x_[pad];
      double* __restrict cy = &col_y_[pad];
      const T* __restrict si = src_in;
      const T* __restrict so = src_out;
      const unsigned char* __restrict ki = mask_in;
      const unsigned char* __restrict ko = mask_out;
      if (with_y) {
        for (std::size_t i = 0; i < xsize; ++i) {
          double vi = si[i], vo = so[i];
          double mi = (ki[i] & (vi < BIG)) ? 1.0 : 0.0;
          double mo = (ko[i] & (vo < BIG)) ? 1.0 : 0.0;
          cm[i] = (cm[i] + mi) - mo;
          cx[i] = (cx[i] + mi * vi) - mo * vo;
          cy[i] = (cy[i] + mi * vi * vi) - mo * vo * vo;
        }
      } else {
        for (std::size_t i = 0; i < xsize; ++i) {
          double vi = si[i], vo = so[i];
          double mi = (ki[i] & (vi < BIG)) ? 1.0 : 0.0;
          double mo = (ko[i] & (vo < BIG)) ? 1.0 : 0.0;
          cm[i] = (cm[i] + mi) - mo;
          cx[i] = (cx[i] + mi * vi) - mo * vo;
        }
      }
    }

    /**
     * The horizontal window sums of one array, half-width K known at compile
     * time so the taps are unrolled and the loop over i vectorises.
     */
    template <int K>
    static void hsum_fixed(const double* c, double* __restrict h, std::size_t n) {
      for (std::size_t i = 0; i < n; ++i) {
        double s = c[i];
        for (int t = 1; t <= 2 * K; ++t) s += c[i + t];
        h[i] = s;
      }
    }

    static void hsum(const double* c, double* __restrict h, std::size_t n, int k) {
      switch (k) {
      case 1: hsum_fixed<1>(c, h, n); return;
      case 2: hsum_fixed<2>(c, h, n); return;
      case 3: hsum_fixed<3>(c, h, n); return;
      case 4: hsum_fixed<4>(c, h, n); return;
      case 5: hsum_fixed<5>(c, h, n); return;
      case 6: hsum_fixed<6>(c, h, n); return;
      case 7: hsum_fixed<7>(c, h, n); return;
      case 8: hsum_fixed<8>(c, h, n); return;
      case 9: hsum_fixed<9>(c, h, n); return;
      case 10: hsum_fixed<10>(c, h, n); return;
      case 11: hsum_fixed<11>(c, h, n); return;
      case 12: hsum_fixed<12>(c, h, n); return;
      default:
        for (std::size_t i = 0; i < n; ++i) h[i] = c[i];
        for (int t = 1; t <= 2 * k; ++t) {
          for (std::size_t i = 0; i < n; ++i) h[i] += c[i + t];
        }
      }
    }

    /**
     * The horizontal window sums of the column sums, half-width kx, into
     * sum_m_, sum_x_ (and sum_y_).
     */
    void horizontal_sums(std::size_t xsize, std::size_t pad, int kx, bool with_y) {
      hsum(&col_m_[pad - kx], &sum_m_[0], xsize, kx);
      hsum(&col_x_[pad - kx], &sum_x_[0], xsize, kx);
      if (with_y) hsum(&col_y_[pad - kx], &sum_y_[0], xsize, kx);
    }

    /** Zero the column sums */
    void clear_columns() {
      std::fill(col_m_.begin(), col_m_.end(), 0.0);
      std::fill(col_x_.begin(), col_x_.end(), 0.0);
      std::fill(col_y_.begin(), col_y_.end(), 0.0);
    }

    /**
     * Compute the dispersion threshold. gain may be null (unit gain).
     * @param src - The input array
     * @param mask - The mask array
     * @param dst The output array
     */
    template <typename T>
    void compute_dispersion_threshold(const af::const_ref<T, af::c_grid<2> >& src,
                                      const af::const_ref<bool, af::c_grid<2> >& mask,
                                      const double* gain,
                                      af::ref<bool, af::c_grid<2> > dst) {
      int ysize = src.accessor()[0];
      std::size_t xsize = src.accessor()[1];
      int kx = kernel_size_[1];
      int ky = kernel_size_[0];
      std::size_t pad = kernel_size_[1] + 2;
      const unsigned char* mk = reinterpret_cast<const unsigned char*>(&mask[0]);
      const double nsig_b = nsig_b_;
      const double min_count = min_count_;
      clear_columns();
      // Rows 0 .. ky - 1 enter before row 0 (row r enters at j = r - ky)
      for (int r = 0; r < std::min(ky, ysize); ++r) {
        update_columns(&src[r * xsize], mk + r * xsize, xsize, pad, true, true);
      }
      for (int j = 0; j < ysize; ++j) {
        int r_in = j + ky, r_out = j - ky - 1;
        if (!std::numeric_limits<T>::is_integer) {
          // Floating point values: running sums would carry rounding (a hot
          // pixel leaves a residue in the sum of squares), so the columns are
          // summed afresh from the window's rows for every row.
          clear_columns();
          for (int r = std::max(0, j - ky); r <= std::min(ysize - 1, j + ky); ++r) {
            update_columns(&src[r * xsize], mk + r * xsize, xsize, pad, true, true);
          }
        } else if (r_in < ysize && r_out >= 0) {
          update_columns2(&src[r_in * xsize],
                          mk + r_in * xsize,
                          &src[r_out * xsize],
                          mk + r_out * xsize,
                          xsize,
                          pad,
                          true);
        } else if (r_in < ysize) {
          update_columns(&src[r_in * xsize], mk + r_in * xsize, xsize, pad, true, true);
        } else if (r_out >= 0) {
          update_columns(
            &src[r_out * xsize], mk + r_out * xsize, xsize, pad, false, true);
        }
        horizontal_sums(xsize, pad, kx, true);
        const double* __restrict hm = &sum_m_[0];
        const double* __restrict hx = &sum_x_[0];
        const double* __restrict hy = &sum_y_[0];
        const unsigned char* __restrict mrow = mk + j * xsize;
        bool* __restrict drow = &dst[j * xsize];
        double* __restrict t = &scratch_[0];
        if (gain == NULL) {
          for (std::size_t i = 0; i < xsize; ++i) {
            double m = hm[i], x = hx[i], y = hy[i];
            double a = m * y - x * x - x * (m - 1);
            double c = x * nsig_b * std::sqrt(std::max(2 * (m - 1), 0.0));
            bool ok = (m >= min_count) & (x >= 0) & (a > c);
            t[i] = ok ? 1.0 : 0.0;
          }
        } else {
          const double* __restrict g = gain + j * xsize;
          for (std::size_t i = 0; i < xsize; ++i) {
            double m = hm[i], x = hx[i], y = hy[i];
            double a = m * y - x * x;
            double c =
              g[i] * x * (m - 1 + nsig_b * std::sqrt(std::max(2 * (m - 1), 0.0)));
            bool ok = (m >= min_count) & (x >= 0) & (a > c);
            t[i] = ok ? 1.0 : 0.0;
          }
        }
        // Masked pixels are set as non-background in order to prevent them
        // from affecting the erosion calculation.
        for (std::size_t i = 0; i < xsize; ++i) {
          drow[i] = (mrow[i] == 0) | (t[i] != 0.0);
        }
      }
    }

    /**
     * Erode the dispersion mask: N.B. this inverts the definition in flight -
     * the purpose of erosion is to extract those pixels which are at least
     * the kernel-width away from the nearest true background pixel.
     * The implementation in this context returns the pixels which are
     * valid for assessing an estimate of the background.
     *
     * @param dst The dispersion mask
     */
    void erode_dispersion_demo(const af::const_ref<bool, af::c_grid<2> >& mask,
                               af::ref<bool, af::c_grid<2> > dst) {
      // array size, slow then fast
      std::size_t ysize = dst.accessor()[0];
      std::size_t xsize = dst.accessor()[1];

      // search distance: N.B. that this is in practice one pixel smaller
      int d = std::min(kernel_size_[0], kernel_size_[1]) - 1;

      // scratch array to store the result, which is then inverted back
      // to the input array
      af::versa<bool, af::c_grid<2> > scr(dst.accessor());

      for (int j = 0, k = 0; j < ysize; ++j) {
        for (std::size_t i = 0; i < xsize; ++i, ++k) {
          // pixel has to be non-background (dst[k]) and valid (mask[k]) to continue
          if (!dst[k] || !mask[k]) {
            scr[k] = false;
            continue;
          }

          // take as a prior that this pixel is non-backgroundy
          bool tmp = true;

          // search over a (2 * d + 1) ** 2 pixel grid for any true background pixel
          for (int _j = -d; _j <= d; _j++) {
            if ((j + _j < 0) || (j + _j >= ysize)) continue;
            for (int _i = -d; _i <= d; _i++) {
              if ((i + _i < 0 || i + _i >= xsize)) continue;
              int _k = (j + _j) * xsize + i + _i;
              if (!dst[_k]) {
                tmp = false;
              }
            }
          }

          scr[k] = tmp;
        }
      }

      // copy mask back, inverting as we go
      for (int j = 0, k = 0; j < ysize; ++j) {
        for (std::size_t i = 0; i < xsize; ++i, ++k) {
          dst[k] = mask[k] && !scr[k];
        }
      }
    }

    /**
     * The erosion as a box AND of radius r (see erode_dispersion_mask)
     */
    void erode_dispersion_mask_box(const af::const_ref<bool, af::c_grid<2> >& mask,
                                   af::ref<bool, af::c_grid<2> > dst,
                                   int r) {
      int ysize = dst.accessor()[0];
      int xsize = dst.accessor()[1];
      erode_buffer_.resize((std::size_t)ysize * xsize);
      unsigned char* __restrict h = &erode_buffer_[0];
      const unsigned char* d = reinterpret_cast<const unsigned char*>(&dst[0]);

      // Horizontal: all true within [i - r, i + r], clipped to the image
      for (int j = 0; j < ysize; ++j) {
        const unsigned char* __restrict dr = d + (std::size_t)j * xsize;
        unsigned char* __restrict hr = h + (std::size_t)j * xsize;
        int lo = std::min(r, xsize), hi = std::max(xsize - r, lo);
        for (int i = 0; i < lo; ++i) {
          unsigned char a = 1;
          for (int ii = std::max(i - r, 0); ii <= std::min(i + r, xsize - 1); ++ii) {
            a &= dr[ii];
          }
          hr[i] = a;
        }
        // interior as whole-row ANDs of shifted copies (vectorises)
        for (int i = lo; i < hi; ++i) hr[i] = dr[i - r];
        for (int t = -r + 1; t <= r; ++t) {
          const unsigned char* __restrict ds = dr + t;
          for (int i = lo; i < hi; ++i) hr[i] &= ds[i];
        }
        for (int i = hi; i < xsize; ++i) {
          unsigned char a = 1;
          for (int ii = std::max(i - r, 0); ii <= std::min(i + r, xsize - 1); ++ii) {
            a &= dr[ii];
          }
          hr[i] = a;
        }
      }

      // Vertical, then dst = mask & !(all true in the box)
      const unsigned char* mk = reinterpret_cast<const unsigned char*>(&mask[0]);
      unsigned char* out = reinterpret_cast<unsigned char*>(&dst[0]);
      std::vector<unsigned char> acc(xsize);
      for (int j = 0; j < ysize; ++j) {
        unsigned char* __restrict a = &acc[0];
        const unsigned char* __restrict h0 =
          h + (std::size_t)std::max(j - r, 0) * xsize;
        for (int i = 0; i < xsize; ++i) a[i] = h0[i];
        for (int jj = std::max(j - r, 0) + 1; jj <= std::min(j + r, ysize - 1); ++jj) {
          const unsigned char* __restrict hj = h + (std::size_t)jj * xsize;
          for (int i = 0; i < xsize; ++i) a[i] &= hj[i];
        }
        const unsigned char* __restrict mr = mk + (std::size_t)j * xsize;
        unsigned char* __restrict o = out + (std::size_t)j * xsize;
        for (int i = 0; i < xsize; ++i) o[i] = mr[i] & (a[i] ^ 1);
      }
    }

    /**
     * Erode the dispersion mask: N.B. this inverts the definition in flight
     * @param dst The dispersion mask
     */
    void erode_dispersion_mask(const af::const_ref<bool, af::c_grid<2> >& mask,
                               af::ref<bool, af::c_grid<2> > dst) {
      // exp48: distance >= e (the Chebyshev distance to the nearest false
      // pixel, outside the image counting as true) is the same as every pixel
      // within radius e - 1 being true, which is a separable box AND that
      // vectorises; this gives the same mask as the distance transform.
      int r = (int)std::min(kernel_size_[0], kernel_size_[1]) - 1;
      if (r >= 0 && r <= 8) {
        erode_dispersion_mask_box(mask, dst, r);
        return;
      }

      // The distance array
      af::versa<int, af::c_grid<2> > distance(dst.accessor(), 0);

      // Compute the chebyshev distance to the nearest valid background pixel
      chebyshev_distance(dst, false, distance.ref());

      // The erosion distance
      std::size_t erosion_distance = std::min(kernel_size_[0], kernel_size_[1]);

      // Compute the eroded mask
      for (std::size_t k = 0; k < dst.size(); ++k) {
        dst[k] = mask[k] & !(dst[k] & (distance[k] >= erosion_distance));
      }
    }

    /**
     * Compute the final threshold. The local sums use the eroded dispersion
     * mask in dst; rows of dst are copied to a ring before being overwritten,
     * for when they leave the window. gain may be null (unit gain).
     */
    template <typename T>
    void compute_final_threshold(const af::const_ref<T, af::c_grid<2> >& src,
                                 const af::const_ref<bool, af::c_grid<2> >& mask,
                                 const double* gain,
                                 af::ref<bool, af::c_grid<2> > dst) {
      int ysize = src.accessor()[0];
      std::size_t xsize = src.accessor()[1];
      int kx = kernel_size_[1] + 2;
      int ky = kernel_size_[0] + 2;
      std::size_t pad = kernel_size_[1] + 2;
      const unsigned char* mk = reinterpret_cast<const unsigned char*>(&mask[0]);
      unsigned char* dm = reinterpret_cast<unsigned char*>(&dst[0]);
      const double thr = threshold_;
      const double nsig_s = nsig_s_;
      DIALS_ASSERT(ring_rows_ >= (std::size_t)ky + 2);
      clear_columns();
      for (int r = 0; r < std::min(ky, ysize); ++r) {
        update_columns(&src[r * xsize], dm + r * xsize, xsize, pad, true, false);
      }
      for (int j = 0; j < ysize; ++j) {
        int r_in = j + ky, r_out = j - ky - 1;
        const unsigned char* saved =
          r_out >= 0 ? &ring_[(r_out % ring_rows_) * xsize] : NULL;
        if (!std::numeric_limits<T>::is_integer) {
          // Floating point values: summed afresh (see the dispersion pass).
          // Rows above j are already overwritten; their masks are in the ring.
          clear_columns();
          for (int r = std::max(0, j - ky); r <= std::min(ysize - 1, j + ky); ++r) {
            const unsigned char* rm =
              r < j ? &ring_[(r % ring_rows_) * xsize] : dm + r * xsize;
            update_columns(&src[r * xsize], rm, xsize, pad, true, false);
          }
        } else if (r_in < ysize && r_out >= 0) {
          update_columns2(&src[r_in * xsize],
                          dm + r_in * xsize,
                          &src[r_out * xsize],
                          saved,
                          xsize,
                          pad,
                          false);
        } else if (r_in < ysize) {
          update_columns(
            &src[r_in * xsize], dm + r_in * xsize, xsize, pad, true, false);
        } else if (r_out >= 0) {
          update_columns(&src[r_out * xsize], saved, xsize, pad, false, false);
        }
        horizontal_sums(xsize, pad, kx, false);
        unsigned char* __restrict drow = dm + j * xsize;
        std::memcpy(&ring_[(j % ring_rows_) * xsize], drow, xsize);
        const double* __restrict hm = &sum_m_[0];
        const double* __restrict hx = &sum_x_[0];
        const unsigned char* __restrict mrow = mk + j * xsize;
        const T* __restrict srow = &src[j * xsize];
        const double* g = gain ? gain + j * xsize : NULL;
        double* __restrict t = &scratch_[0];
        // The pixel is marked True if:
        // 1. The pixel is valid
        // 2. It has 1 or more unmasked neighbours
        // 3. It is within the dispersion masked region
        // 4. It is greater than the global threshold
        // 5. It is greater than the local mean threshold
        for (std::size_t i = 0; i < xsize; ++i) {
          double m = hm[i], x = hx[i];
          double v = srow[i];
          double gg = g ? g[i] : 1.0;
          double mean = (m >= 2 ? (x / std::max(m, 2.0)) : 0);
          bool ok = (m >= 0) & (x >= 0) & (v > thr)
                    & (v >= (mean + nsig_s * std::sqrt(std::max(gg * mean, 0.0))));
          t[i] = ok ? 1.0 : 0.0;
        }
        for (std::size_t i = 0; i < xsize; ++i) {
          drow[i] = mrow[i] & (drow[i] ^ 1) & (unsigned char)(t[i] != 0.0);
        }
      }
    }

    /**
     * Compute the threshold for the given image and mask.
     * @param src - The input image array.
     * @param mask - The mask array.
     * @param dst - The destination array.
     */
    template <typename T>
    void threshold(const af::const_ref<T, af::c_grid<2> >& src,
                   const af::const_ref<bool, af::c_grid<2> >& mask,
                   af::ref<bool, af::c_grid<2> > dst) {
      // check the input
      DIALS_ASSERT(src.accessor().all_eq(image_size_));
      DIALS_ASSERT(src.accessor().all_eq(mask.accessor()));
      DIALS_ASSERT(src.accessor().all_eq(dst.accessor()));

      // Compute the dispersion threshold. This output is in dst which contains
      // a mask where 1 is valid background and 0 is invalid pixels and stuff
      // above the dispersion threshold
      compute_dispersion_threshold(src, mask, (const double*)NULL, dst);

      // Erode the dispersion mask: N.B. this changes in place the definition of
      // dst from "pixels that are not background" to "pixels that are background"
      erode_dispersion_mask(mask, dst);

      // Compute the final threshold, the local sums now excluding the
      // threshold pixels (which are set to false)
      compute_final_threshold(src, mask, (const double*)NULL, dst);
    }

    /**
     * Compute the threshold for the given image and mask.
     * @param src - The input image array.
     * @param mask - The mask array.
     * @param gain - The gain array
     * @param dst - The destination array.
     */
    template <typename T>
    void threshold_w_gain(const af::const_ref<T, af::c_grid<2> >& src,
                          const af::const_ref<bool, af::c_grid<2> >& mask,
                          const af::const_ref<double, af::c_grid<2> >& gain,
                          af::ref<bool, af::c_grid<2> > dst) {
      // check the input
      DIALS_ASSERT(src.accessor().all_eq(image_size_));
      DIALS_ASSERT(src.accessor().all_eq(mask.accessor()));
      DIALS_ASSERT(src.accessor().all_eq(gain.accessor()));
      DIALS_ASSERT(src.accessor().all_eq(dst.accessor()));
      compute_dispersion_threshold(src, mask, gain.begin(), dst);
      erode_dispersion_mask(mask, dst);
      compute_final_threshold(src, mask, gain.begin(), dst);
    }

  private:
    int2 image_size_;
    int2 kernel_size_;
    double nsig_b_;
    double nsig_s_;
    double threshold_;
    int min_count_;
    std::vector<double> col_m_, col_x_, col_y_;
    std::vector<double> sum_m_, sum_x_, sum_y_;
    std::vector<double> scratch_;
    std::size_t ring_rows_;
    std::vector<unsigned char> ring_;
    std::vector<unsigned char> erode_buffer_;
  };

}}  // namespace dials::algorithms

#endif /* DIALS_ALGORITHMS_IMAGE_THRESHOLD_LOCAL_H */
