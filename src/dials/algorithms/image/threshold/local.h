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

      // Allocate the summed area table as a ring of rows. For image row j a
      // pass reads the table rows j - ky - 1 and j + ky, where ky is the kernel
      // half-height (kernel_size[0] + 2 in the final pass). Each pass computes
      // table rows just ahead of the image row it is on, so it needs
      // 2 * (kernel_size[0] + 2) + 2 rows instead of the whole image.
      // exp48: the table is stored as separate arrays for the count, sum and
      // sum of squares (structure of arrays), so the row loops vectorise.
      table_rows_ = std::min<std::size_t>(2 * (kernel_size[0] + 2) + 2, image_size[0]);
      std::size_t n = table_rows_ * image_size[1];
      table_m_.resize(n);
      table_x_.resize(n);
      table_y_.resize(n);
      scratch_.resize(image_size[1]);
    }

    /**
     * Compute one row of the summed area tables for the mask, src and src^2.
     * The previous row must already be in the table.
     */
    template <typename T>
    void compute_sat_row(std::size_t row,
                         const af::const_ref<T, af::c_grid<2> >& src,
                         const af::const_ref<bool, af::c_grid<2> >& mask,
                         bool with_y = true) {
      // Largest value to consider
      const double BIG = (1 << 24);  // About 16m counts

      // Get the size of the image
      std::size_t xsize = src.accessor()[1];
      const T* __restrict s = &src[row * xsize];
      const bool* __restrict mk = &mask[row * xsize];

      // This row's running sums, then add the previous row of the table
      // (vectorises); the final pass does not need the sum of squares
      double* __restrict om = row_m(row);
      double* __restrict ox = row_x<double>(row);
      double* __restrict oy = row_y<double>(row);
      double m = 0;
      double x = 0;
      double y = 0;
      if (with_y) {
        for (std::size_t i = 0; i < xsize; ++i) {
          double v = s[i];
          int mm = (mk[i] && v < BIG) ? 1 : 0;
          m += mm;
          x += mm * v;
          y += mm * v * v;
          om[i] = m;
          ox[i] = x;
          oy[i] = y;
        }
      } else {
        for (std::size_t i = 0; i < xsize; ++i) {
          double v = s[i];
          int mm = (mk[i] && v < BIG) ? 1 : 0;
          m += mm;
          x += mm * v;
          om[i] = m;
          ox[i] = x;
        }
      }
      if (row > 0) {
        const double* __restrict pm = row_m(row - 1);
        const double* __restrict px = row_x<double>(row - 1);
        const double* __restrict py = row_y<double>(row - 1);
        for (std::size_t i = 0; i < xsize; ++i) {
          om[i] = pm[i] + om[i];
          ox[i] = px[i] + ox[i];
        }
        if (with_y) {
          for (std::size_t i = 0; i < xsize; ++i) {
            oy[i] = py[i] + oy[i];
          }
        }
      }
    }

    /**
     * The window count, sum and sum of squares at column i of an image row
     * whose window spans table rows j0 (exclusive, < 0 if none) to j1, with
     * the window half-width kx; the general form, for the image edges.
     */
    template <typename T>
    void window_sums(int i,
                     int j0,
                     int j1,
                     int kx,
                     std::size_t xsize,
                     double& m,
                     double& x,
                     double& y) const {
      int i0 = i - kx - 1, i1 = i + kx;
      i1 = i1 < (int)xsize ? i1 : xsize - 1;
      const double* m0 = j0 >= 0 ? row_m(j0) : NULL;
      const double* x0 = j0 >= 0 ? row_x<double>(j0) : NULL;
      const double* y0 = j0 >= 0 ? row_y<double>(j0) : NULL;
      const double* m1 = row_m(j1);
      const double* x1 = row_x<double>(j1);
      const double* y1 = row_y<double>(j1);
      m = 0;
      x = 0;
      y = 0;
      if (i0 >= 0 && j0 >= 0) {
        m += m0[i0] - (m1[i0] + m0[i1]);
        x += x0[i0] - (x1[i0] + x0[i1]);
        y += y0[i0] - (y1[i0] + y0[i1]);
      } else if (i0 >= 0) {
        m -= m1[i0];
        x -= x1[i0];
        y -= y1[i0];
      } else if (j0 >= 0) {
        m -= m0[i1];
        x -= x0[i1];
        y -= y0[i1];
      }
      m += m1[i1];
      x += x1[i1];
      y += y1[i1];
    }

    /**
     * The columns [ilo, ihi) of a row where the window lies wholly inside the
     * image horizontally (needs j0 >= 0 too for the interior form).
     */
    void interior_columns(int kx, std::size_t xsize, int& ilo, int& ihi) const {
      ilo = kx + 1;
      ihi = (int)xsize - kx;
      if (ihi < ilo) ihi = ilo;
      if (ilo > (int)xsize) ilo = ihi = (int)xsize;
    }

    /** The dispersion test for one pixel (no gain) */
    bool dispersion_pixel(bool mk, double m, double x, double y) const {
      if (!mk) {
        /*
         * Masked pixels are set as non-background in order to
         * prevent them from affecting the erosion calculation.
         */
        return true;
      } else if (m >= min_count_ && x >= 0) {
        double a = m * y - x * x - x * (m - 1);
        double c = x * nsig_b_ * std::sqrt(2 * (m - 1));
        return (a > c);
      }
      return false;
    }

    /**
     * Compute the threshold
     * @param src - The input array
     * @param mask - The mask array
     * @param dst The output array
     */
    template <typename T>
    void compute_dispersion_threshold(const af::const_ref<T, af::c_grid<2> >& src,
                                      const af::const_ref<bool, af::c_grid<2> >& mask,
                                      af::ref<bool, af::c_grid<2> > dst) {
      std::size_t ysize = src.accessor()[0];
      std::size_t xsize = src.accessor()[1];
      int kx = kernel_size_[1];
      int ky = kernel_size_[0];
      int ilo, ihi;
      interior_columns(kx, xsize, ilo, ihi);
      const double nsig_b = nsig_b_;
      const double min_count = min_count_;
      std::size_t next_row = 0;
      for (std::size_t j = 0; j < ysize; ++j) {
        // Table rows for this image row; compute any not yet in the ring
        int j0 = j - ky - 1, j1 = j + ky;
        j1 = j1 < (int)ysize ? j1 : ysize - 1;
        for (; next_row <= (std::size_t)j1; ++next_row) {
          compute_sat_row(next_row, src, mask);
        }
        const bool* __restrict mrow = &mask[j * xsize];
        bool* __restrict drow = &dst[j * xsize];
        int a0 = ilo, a1 = ihi;
        if (j0 < 0) a0 = a1 = 0;
        // Edges in the general form
        for (int i = 0; i < (int)xsize; ++i) {
          if (i == a0 && a1 > a0) {
            i = a1 - 1;
            continue;
          }
          double m, x, y;
          window_sums<double>(i, j0, j1, kx, xsize, m, x, y);
          drow[i] = dispersion_pixel(mrow[i], m, x, y);
        }
        if (a1 <= a0) continue;
        // Interior: the same sums and test, branch free
        const double* __restrict m0 = row_m(j0);
        const double* __restrict x0 = row_x<double>(j0);
        const double* __restrict y0 = row_y<double>(j0);
        const double* __restrict m1 = row_m(j1);
        const double* __restrict x1 = row_x<double>(j1);
        const double* __restrict y1 = row_y<double>(j1);
        const int o0 = -kx - 1, o1 = kx;
        // all-double arithmetic first (vectorises), then the bool output
        double* __restrict t = &scratch_[0];
        for (int i = a0; i < a1; ++i) {
          double m = m0[i + o0] - (m1[i + o0] + m0[i + o1]);
          double x = (double)(x0[i + o0] - (x1[i + o0] + x0[i + o1]));
          double y = (double)(y0[i + o0] - (y1[i + o0] + y0[i + o1]));
          m += m1[i + o1];
          x += x1[i + o1];
          y += y1[i + o1];
          double a = m * y - x * x - x * (m - 1);
          double c = x * nsig_b * std::sqrt(std::max(2 * (m - 1), 0.0));
          bool ok = (m >= min_count) & (x >= 0) & (a > c);
          t[i] = ok ? 1.0 : 0.0;
        }
        for (int i = a0; i < a1; ++i) {
          drow[i] = !mrow[i] | (t[i] != 0.0);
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
    void compute_dispersion_threshold(const af::const_ref<T, af::c_grid<2> >& src,
                                      const af::const_ref<bool, af::c_grid<2> >& mask,
                                      const af::const_ref<double, af::c_grid<2> >& gain,
                                      af::ref<bool, af::c_grid<2> > dst) {
      std::size_t ysize = src.accessor()[0];
      std::size_t xsize = src.accessor()[1];
      int kx = kernel_size_[1];
      int ky = kernel_size_[0];
      std::size_t next_row = 0;
      for (std::size_t j = 0, k = 0; j < ysize; ++j) {
        int j0 = j - ky - 1, j1 = j + ky;
        j1 = j1 < (int)ysize ? j1 : ysize - 1;
        for (; next_row <= (std::size_t)j1; ++next_row) {
          compute_sat_row(next_row, src, mask);
        }
        for (std::size_t i = 0; i < xsize; ++i, ++k) {
          double m, x, y;
          window_sums<double>(i, j0, j1, kx, xsize, m, x, y);
          dst[k] = false;
          if (!mask[k]) {
            dst[k] = true;
          } else if (m >= min_count_ && x >= 0) {
            double a = m * y - x * x;
            double c = gain[k] * x * (m - 1 + nsig_b_ * std::sqrt(2 * (m - 1)));
            dst[k] = (a > c);
          }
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

    /** The final test for one pixel; dst_k is the eroded dispersion mask */
    template <typename T>
    bool final_pixel(bool mk, bool dst_k, T v, double m, double x, double g) const {
      if (mk && m >= 0 && x >= 0) {
        bool dispersion_mask = !dst_k;
        bool global_mask = v > threshold_;
        double mean = (m >= 2 ? (x / m) : 0);
        bool local_mask = v >= (mean + nsig_s_ * std::sqrt(g * mean));
        return dispersion_mask && global_mask && local_mask;
      }
      return false;
    }

    /**
     * Compute the final threshold. The summed area table is filled again from
     * dst; each table row is computed before the pass overwrites that row of
     * dst. gain may be null (unit gain).
     */
    template <typename T>
    void compute_final_threshold(const af::const_ref<T, af::c_grid<2> >& src,
                                 const af::const_ref<bool, af::c_grid<2> >& mask,
                                 const double* gain,
                                 af::ref<bool, af::c_grid<2> > dst) {
      std::size_t ysize = src.accessor()[0];
      std::size_t xsize = src.accessor()[1];
      int kx = kernel_size_[1] + 2;
      int ky = kernel_size_[0] + 2;
      int ilo, ihi;
      interior_columns(kx, xsize, ilo, ihi);
      const double thr = threshold_;
      const double nsig_s = nsig_s_;
      af::const_ref<bool, af::c_grid<2> > dmask(dst.begin(), dst.accessor());
      std::size_t next_row = 0;
      for (std::size_t j = 0; j < ysize; ++j) {
        int j0 = j - ky - 1, j1 = j + ky;
        j1 = j1 < (int)ysize ? j1 : ysize - 1;
        for (; next_row <= (std::size_t)j1; ++next_row) {
          compute_sat_row(next_row, src, dmask, false);
        }
        const bool* __restrict mrow = &mask[j * xsize];
        bool* __restrict drow = &dst[j * xsize];
        const T* __restrict srow = &src[j * xsize];
        const double* grow = gain ? gain + j * xsize : NULL;
        int a0 = ilo, a1 = ihi;
        if (j0 < 0 || gain) a0 = a1 = 0;
        for (int i = 0; i < (int)xsize; ++i) {
          if (i == a0 && a1 > a0) {
            i = a1 - 1;
            continue;
          }
          double m, x, y;
          window_sums<double>(i, j0, j1, kx, xsize, m, x, y);
          drow[i] =
            final_pixel<T>(mrow[i], drow[i], srow[i], m, x, grow ? grow[i] : 1.0);
        }
        if (a1 <= a0) continue;
        const double* __restrict m0 = row_m(j0);
        const double* __restrict x0 = row_x<double>(j0);
        const double* __restrict m1 = row_m(j1);
        const double* __restrict x1 = row_x<double>(j1);
        const int o0 = -kx - 1, o1 = kx;
        // all-double arithmetic first (vectorises), then the bool output
        double* __restrict t = &scratch_[0];
        for (int i = a0; i < a1; ++i) {
          double m = m0[i + o0] - (m1[i + o0] + m0[i + o1]);
          double x = (double)(x0[i + o0] - (x1[i + o0] + x0[i + o1]));
          m += m1[i + o1];
          x += x1[i + o1];
          double v = srow[i];
          double mean = (m >= 2 ? (x / std::max(m, 2.0)) : 0);
          bool ok = (m >= 0) & (x >= 0) & (v > thr)
                    & (v >= (mean + nsig_s * std::sqrt(std::max(mean, 0.0))));
          t[i] = ok ? 1.0 : 0.0;
        }
        for (int i = a0; i < a1; ++i) {
          drow[i] = mrow[i] & !drow[i] & (t[i] != 0.0);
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
      DIALS_ASSERT(sizeof(T) <= sizeof(double));

      // Compute the dispersion threshold, filling the summed area table as it
      // goes. This output is in dst which contains
      // a mask where 1 is valid background and 0 is invalid pixels and stuff
      // above the dispersion threshold
      compute_dispersion_threshold(src, mask, dst);

      // Erode the dispersion mask: N.B. this changes in place the definition of
      // dst from "pixels that are not background" to "pixels that are background"
      erode_dispersion_mask(mask, dst);

      // Compute the final threshold. The summed area table is filled again
      // from dst, now excluding the threshold pixels (which are set to false);
      // each table row is computed before the pass overwrites that row of dst.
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
      DIALS_ASSERT(sizeof(T) <= sizeof(double));
      compute_dispersion_threshold(src, mask, gain, dst);
      erode_dispersion_mask(mask, dst);
      compute_final_threshold(src, mask, gain.begin(), dst);
    }

  private:
    double* row_m(std::size_t row) {
      return &table_m_[(row % table_rows_) * image_size_[1]];
    }
    const double* row_m(std::size_t row) const {
      return &table_m_[(row % table_rows_) * image_size_[1]];
    }
    template <typename T>
    T* row_x(std::size_t row) {
      return reinterpret_cast<T*>(&table_x_[0]) + (row % table_rows_) * image_size_[1];
    }
    template <typename T>
    const T* row_x(std::size_t row) const {
      return reinterpret_cast<const T*>(&table_x_[0])
             + (row % table_rows_) * image_size_[1];
    }
    template <typename T>
    T* row_y(std::size_t row) {
      return reinterpret_cast<T*>(&table_y_[0]) + (row % table_rows_) * image_size_[1];
    }
    template <typename T>
    const T* row_y(std::size_t row) const {
      return reinterpret_cast<const T*>(&table_y_[0])
             + (row % table_rows_) * image_size_[1];
    }

    int2 image_size_;
    int2 kernel_size_;
    double nsig_b_;
    double nsig_s_;
    double threshold_;
    int min_count_;
    std::size_t table_rows_;
    std::vector<double> table_m_;  // integer counts, exact in double
    std::vector<double> table_x_;
    std::vector<double> table_y_;
    std::vector<double> scratch_;
    std::vector<unsigned char> erode_buffer_;
  };

}}  // namespace dials::algorithms

#endif /* DIALS_ALGORITHMS_IMAGE_THRESHOLD_LOCAL_H */
