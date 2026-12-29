/*
 * processor.h
 *
 *  Copyright (C) 2013 Diamond Light Source
 *
 *  Author: James Parkhurst
 *
 *  This code is distributed under the BSD license, a copy of which is
 *  included in the root directory of this package.
 */
#ifndef DIALS_ALGORITHMS_INTEGRATION_PROCESSOR_H
#define DIALS_ALGORITHMS_INTEGRATION_PROCESSOR_H

#include <string>
#include <sstream>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include <cstdlib>
#include <numeric>
#include <list>
#include <vector>
#include <ctime>
#include <atomic>
#include <exception>
#include <mutex>
#include <thread>
#include <condition_variable>
#include <functional>
#include <chrono>
#include <boost/make_shared.hpp>
#include <boost/shared_ptr.hpp>
#include <dials/algorithms/integration/compressed_slice_store.h>
#include <dials/algorithms/integration/buffer_pool.h>
#include <dials/model/data/image.h>
#include <dials/model/data/shoebox.h>
#include <dials/array_family/reflection_table.h>
#include <cmath>
#include <limits>
#include <type_traits>
#include <dxtbx/array_family/flex_table_suite.h>
#include <dials/array_family/boost_python/reflection_table_suite.h>

namespace dials { namespace algorithms {

  using model::Image;
  using model::Shoebox;
  using model::Valid;

  /**
   * The cctbx build system is too messed up to figure out how to build
   * boost::system need by boost::chrono. Therefore just use system clock
   * to get a timestamp in ms
   */
  double timestamp() {
    return ((double)clock()) / ((double)CLOCKS_PER_SEC);
  }

  /**
   * A base class for executor callbacks
   */
  class Executor {
  public:
    virtual void process(int, af::reflection_table) = 0;
  };

  /**
   * A class to extract shoebox pixels from images
   */
  /**
   * exp48: copy rows [i0, i1) of a column to rows index[i0..i1) of an
   * existing column of the same type (scatter), or rows index[i0..i1) of a
   * column to rows [i0, i1) of an existing column (gather), through
   * references only, so no array handle is copied
   */
  struct copy_rows_visitor : public boost::static_visitor<void> {
    af::reflection_table::mapped_type& out;
    af::const_ref<std::size_t> index;
    std::size_t i0, i1;
    bool scatter;
    copy_rows_visitor(af::reflection_table::mapped_type& out_,
                      af::const_ref<std::size_t> index_,
                      std::size_t i0_,
                      std::size_t i1_,
                      bool scatter_)
        : out(out_), index(index_), i0(i0_), i1(i1_), scatter(scatter_) {}
    template <typename U>
    void operator()(const U& column) {
      U* result = boost::get<U>(&out);
      DIALS_ASSERT(result != NULL);
      DIALS_ASSERT(i1 <= index.size());
      if (scatter) {
        DIALS_ASSERT(column.size() == index.size());
        for (std::size_t i = i0; i < i1; ++i) {
          DIALS_ASSERT(index[i] < result->size());
          (*result)[index[i]] = column[i];
        }
      } else {
        DIALS_ASSERT(result->size() == index.size());
        for (std::size_t i = i0; i < i1; ++i) {
          DIALS_ASSERT(index[i] < column.size());
          (*result)[i] = column[index[i]];
        }
      }
    }
  };

  /**
   * exp48: the row ranges of a set of batches of rows, for tasks of at most
   * a given number of rows
   */
  inline std::vector<std::pair<std::size_t, std::pair<std::size_t, std::size_t> > >
  row_chunks(const std::vector<af::shared<std::size_t> >& inds, std::size_t per) {
    std::vector<std::pair<std::size_t, std::pair<std::size_t, std::size_t> > > chunks;
    for (std::size_t b = 0; b < inds.size(); ++b) {
      for (std::size_t i0 = 0; i0 < inds[b].size(); i0 += per) {
        chunks.push_back(std::make_pair(
          b, std::make_pair(i0, std::min(inds[b].size(), i0 + per))));
      }
    }
    return chunks;
  }

  /**
   * exp48: a fixed set of threads to run f(i) for i in [0, n): run() uses
   * this thread and the pool's, and returns when all are done. The first
   * exception thrown is rethrown by run().
   */
  class ParallelFor {
  public:
    explicit ParallelFor(std::size_t nthreads) : generation_(0), stop_(false) {
      for (std::size_t t = 1; t < nthreads; ++t) {
        threads_.emplace_back([this]() { loop(); });
      }
    }

    ~ParallelFor() {
      {
        std::lock_guard<std::mutex> lock(mutex_);
        stop_ = true;
      }
      wake_.notify_all();
      for (std::size_t t = 0; t < threads_.size(); ++t) {
        threads_[t].join();
      }
    }

    std::size_t size() const {
      return threads_.size() + 1;
    }

    void run(std::size_t n, const std::function<void(std::size_t)>& f) {
      if (threads_.empty() || n <= 1) {
        for (std::size_t i = 0; i < n; ++i) {
          f(i);
        }
        return;
      }
      {
        std::lock_guard<std::mutex> lock(mutex_);
        f_ = &f;
        n_ = n;
        next_ = 0;
        busy_ = threads_.size();
        error_ = std::exception_ptr();
        ++generation_;
      }
      wake_.notify_all();
      work();
      std::unique_lock<std::mutex> lock(mutex_);
      done_.wait(lock, [this]() { return busy_ == 0; });
      f_ = NULL;
      if (error_) {
        std::rethrow_exception(error_);
      }
    }

  private:
    void work() {
      for (;;) {
        std::size_t i = next_++;
        if (i >= n_) {
          break;
        }
        try {
          (*f_)(i);
        } catch (...) {
          std::lock_guard<std::mutex> lock(mutex_);
          if (!error_) {
            error_ = std::current_exception();
          }
          next_ = n_;
        }
      }
    }

    void loop() {
      std::size_t seen = 0;
      for (;;) {
        {
          std::unique_lock<std::mutex> lock(mutex_);
          wake_.wait(lock, [&]() { return stop_ || generation_ != seen; });
          if (stop_) {
            return;
          }
          seen = generation_;
        }
        work();
        {
          std::lock_guard<std::mutex> lock(mutex_);
          --busy_;
        }
        done_.notify_one();
      }
    }

    std::vector<std::thread> threads_;
    std::mutex mutex_;
    std::condition_variable wake_, done_;
    const std::function<void(std::size_t)>* f_ = NULL;
    std::size_t n_ = 0;
    std::atomic<std::size_t> next_{0};
    std::size_t busy_ = 0;
    std::size_t generation_;
    bool stop_;
    std::exception_ptr error_;
  };

  class ShoeboxProcessor {
  public:
    /**
     * Initialise the index array. Determine which reflections are recorded on
     * each frame and panel ahead of time to enable quick lookup of the
     * reflections to be written to when processing each image.
     *
     * If compress is set, the slices of each 3D shoebox are kept compressed
     * until its last frame, and only then decoded into the shoebox arrays.
     * Flat shoeboxes are a single slice, so they are never compressed.
     */
    ShoeboxProcessor(af::reflection_table data,
                     std::size_t npanels,
                     int frame0,
                     int frame1,
                     bool save,
                     bool compress = false)
        : data_(data),
          extract_time_(0.0),
          process_time_(0.0),
          save_(save),
          compress_(compress),
          batch_bytes_(0),
          npanels_(npanels),
          frame0_(frame0),
          frame1_(frame1),
          frame_(frame0),
          nframes_(frame1 - frame0) {
      DIALS_ASSERT(frame0_ < frame1_);
      DIALS_ASSERT(npanels_ > 0);
      DIALS_ASSERT(data.is_consistent());
      DIALS_ASSERT(data.contains("shoebox"));
      DIALS_ASSERT(data.size() > 0);
      af::const_ref<Shoebox<> > shoebox = data["shoebox"];
      shoebox_column_ = data["shoebox"];
      std::size_t size = nframes_ * npanels_;
      std::vector<std::size_t> num(size, 0);
      std::vector<std::size_t> count(size, 0);
      flatten_ = shoebox[0].flat;
      for (std::size_t i = 0; i < shoebox.size(); ++i) {
        DIALS_ASSERT(shoebox[i].flat == flatten_);
        DIALS_ASSERT(shoebox[i].is_data_allocated() == false);
        DIALS_ASSERT(shoebox[i].is_background_allocated() == false);
        DIALS_ASSERT(shoebox[i].bbox[1] > shoebox[i].bbox[0]);
        DIALS_ASSERT(shoebox[i].bbox[3] > shoebox[i].bbox[2]);
        DIALS_ASSERT(shoebox[i].bbox[5] > shoebox[i].bbox[4]);
        for (int z = shoebox[i].bbox[4]; z < shoebox[i].bbox[5]; ++z) {
          std::size_t j = shoebox[i].panel + (z - frame0_) * npanels_;
          DIALS_ASSERT(j < num.size());
          num[j]++;
        }
      }
      offset_.push_back(0);
      std::partial_sum(num.begin(), num.end(), std::back_inserter(offset_));
      indices_.resize(offset_.back());
      for (std::size_t i = 0; i < shoebox.size(); ++i) {
        for (int z = shoebox[i].bbox[4]; z < shoebox[i].bbox[5]; ++z) {
          std::size_t j = shoebox[i].panel + (z - frame0_) * npanels_;
          std::size_t k = offset_[j] + count[j];
          DIALS_ASSERT(j < count.size());
          DIALS_ASSERT(k < indices_.size());
          indices_[k] = i;
          count[j]++;
        }
      }
      DIALS_ASSERT(count == num);
      compress_ = compress_ && !flatten_;
      if (compress_) {
        store_ = boost::make_shared<CompressedSliceStore>(shoebox.size());
        finishing_.assign(nframes_, 0);
        for (std::size_t i = 0; i < shoebox.size(); ++i) {
          int z1 = shoebox[i].bbox[5];
          if (z1 > frame0_ && z1 <= frame1_) {
            finishing_[z1 - 1 - frame0_] += decoded_shoebox_bytes(
              shoebox[i].xsize() * shoebox[i].ysize() * shoebox[i].zsize());
          }
        }
        batch_bytes_ = finishing_batch_bytes(finishing_);
      }
    }

    /**
     * Extract the pixels from the image and copy to the relevant shoeboxes.
     * @param image The image to process
     * @param frame The current image frame
     */
    template <typename T>
    void next(const Image<T>& image, Executor& executor) {
      DIALS_ASSERT(frame_ >= frame0_ && frame_ < frame1_);
      DIALS_ASSERT(image.npanels() == npanels_);
      // With compression, if the shoeboxes finishing on this frame would take
      // too much memory decoded all at once, store their last slices too, and
      // decode and process them in batches afterwards.
      bool defer = compress_ && finishing_[frame_ - frame0_] > batch_bytes_;
      af::shared<std::size_t> unprocessed_indices;
      af::shared<std::size_t> process_indices =
        extract(image, defer, unprocessed_indices);
      af::ref<Shoebox<> > shoebox = data_["shoebox"];

      // Process all the reflections and set the reflections
      if (defer) {
        // A shoebox whose last slice is off the image is not processed, but
        // is left allocated, as without compression
        for (std::size_t i = 0; i < unprocessed_indices.size(); ++i) {
          const Shoebox<>& sbox = shoebox[unprocessed_indices[i]];
          decode(unprocessed_indices[i], sbox.bbox[5] - sbox.bbox[4]);
        }
        std::size_t i0 = 0;
        while (i0 < process_indices.size()) {
          std::size_t i1 = i0;
          std::size_t bytes = 0;
          while (i1 < process_indices.size()) {
            const Shoebox<>& sbox = shoebox[process_indices[i1]];
            std::size_t next_bytes =
              decoded_shoebox_bytes(sbox.xsize() * sbox.ysize() * sbox.zsize());
            if (i1 > i0 && bytes + next_bytes > batch_bytes_) {
              break;
            }
            bytes += next_bytes;
            ++i1;
          }
          double decode_start = timestamp();
          for (std::size_t i = i0; i < i1; ++i) {
            const Shoebox<>& sbox = shoebox[process_indices[i]];
            decode(process_indices[i], sbox.bbox[5] - sbox.bbox[4]);
          }
          extract_time_ += timestamp() - decode_start;
          process(af::const_ref<std::size_t>(&process_indices[i0], i1 - i0), executor);
          i0 = i1;
        }
      } else if (process_indices.size() > 0) {
        process(process_indices.const_ref(), executor);
      }

      // Update the frame counter
      frame_++;
    }

    /**
     * Extract the pixels from the image and copy to the relevant shoeboxes.
     * @param image The image to process
     * @param frame The current image frame
     */
    template <typename T>
    void next_data_only(const Image<T>& image) {
      using dials::af::boost_python::reflection_table_suite::select_rows_index;
      using dxtbx::af::flex_table_suite::set_selected_rows_index;
      typedef Shoebox<>::float_type float_type;
      typedef af::ref<float_type, af::c_grid<3> > sbox_data_type;
      typedef af::ref<uint8_t, af::c_grid<3> > sbox_mask_type;
      DIALS_ASSERT(frame_ >= frame0_ && frame_ < frame1_);
      DIALS_ASSERT(image.npanels() == npanels_);

      // Get the initial time
      double start_time = timestamp();

      // For each image, extract shoeboxes of reflections recorded.
      // Allocate data where necessary
      af::ref<Shoebox<> > shoebox = data_["shoebox"];
      af::shared<std::size_t> process_indices;
      for (std::size_t p = 0; p < image.npanels(); ++p) {
        af::const_ref<std::size_t> ind = indices(frame_, p);
        af::const_ref<T, af::c_grid<2> > data = image.data(p);
        af::const_ref<bool, af::c_grid<2> > mask = image.mask(p);
        DIALS_ASSERT(data.accessor().all_eq(mask.accessor()));
        for (std::size_t i = 0; i < ind.size(); ++i) {
          DIALS_ASSERT(ind[i] < shoebox.size());
          Shoebox<>& sbox = shoebox[ind[i]];
          if (frame_ == sbox.bbox[4]) {
            DIALS_ASSERT(sbox.is_data_allocated() == false);
            DIALS_ASSERT(sbox.is_background_allocated() == false);
            sbox.allocate_data();
            sbox.allocate_background();
          }
          int6 b = sbox.bbox;
          sbox_data_type sdata = sbox.data.ref();
          sbox_mask_type smask = sbox.mask.ref();
          DIALS_ASSERT(b[1] > b[0]);
          DIALS_ASSERT(b[3] > b[2]);
          DIALS_ASSERT(b[5] > b[4]);
          DIALS_ASSERT(frame_ >= b[4] && frame_ < b[5]);
          int x0 = b[0];
          int x1 = b[1];
          int y0 = b[2];
          int y1 = b[3];
          int z0 = b[4];
          int xs = x1 - x0;
          int ys = y1 - y0;
          int z = frame_ - z0;
          int yi = (int)data.accessor()[0];
          int xi = (int)data.accessor()[1];
          int xb = x0 >= 0 ? 0 : std::abs(x0);
          int yb = y0 >= 0 ? 0 : std::abs(y0);
          int xe = x1 <= xi ? xs : xs - (x1 - xi);
          int ye = y1 <= yi ? ys : ys - (y1 - yi);
          if (yb >= ye || xb >= xe) {
            continue;
          }
          DIALS_ASSERT(yb >= 0 && ye <= ys);
          DIALS_ASSERT(xb >= 0 && xe <= xs);
          DIALS_ASSERT(yb + y0 >= 0 && ye + y0 <= yi);
          DIALS_ASSERT(xb + x0 >= 0 && xe + x0 <= xi);
          DIALS_ASSERT(sbox.is_consistent());
          if (flatten_) {
            for (std::size_t y = yb; y < ye; ++y) {
              for (std::size_t x = xb; x < xe; ++x) {
                sdata(0, y, x) += data(y + y0, x + x0);
                bool sv = smask(0, y, x) & Valid;
                bool mv = mask(y + y0, x + x0);
                smask(0, y, x) = (mv && (z == 0 ? true : sv) ? Valid : 0);
              }
            }
          } else {
            // exp48: row pointers so the copy vectorises
            const std::size_t nx = xe - xb;
            for (std::size_t y = yb; y < ye; ++y) {
              const T* __restrict drow = &data(y + y0, xb + x0);
              const bool* __restrict mrow = &mask(y + y0, xb + x0);
              float_type* __restrict srow = &sdata(z, y, xb);
              uint8_t* __restrict smrow = &smask(z, y, xb);
              for (std::size_t x = 0; x < nx; ++x) {
                srow[x] = (float_type)drow[x];
                smrow[x] = mrow[x] ? (uint8_t)Valid : (uint8_t)0;
              }
            }
          }
          if (frame_ == sbox.bbox[5] - 1) {
            process_indices.push_back(ind[i]);
          }
        }
      }

      // Update timing info
      double end_time = timestamp();
      extract_time_ += end_time - start_time;

      // Update the frame counter
      frame_++;
    }
    /** @returns The first frame.  */
    int frame0() const {
      return frame0_;
    }

    /** @returns The last frame */
    int frame1() const {
      return frame1_;
    }

    /** @returns The current frame. */
    int frame() const {
      return frame_;
    }

    /** @returns The number of frames  */
    std::size_t nframes() const {
      return nframes_;
    }

    /** @returns The number of panels */
    std::size_t npanels() const {
      return npanels_;
    }

    /**
     * exp48: bounds such that lo <= v <= hi is tl <= v <= th for v of type T.
     * For integer T these are ceil(lo) and floor(hi) clamped to T's range;
     * an empty range gives tl > th.
     */
    template <typename T>
    static void trusted_bounds(double lo, double hi, T& tl, T& th) {
      if (std::is_integral<T>::value) {
        double l = std::ceil(lo), h = std::floor(hi);
        double tmin = (double)std::numeric_limits<T>::min();
        double tmax = (double)std::numeric_limits<T>::max();
        if (!(l <= h) || l > tmax || h < tmin) {
          tl = std::numeric_limits<T>::max();
          th = std::numeric_limits<T>::min();
          return;
        }
        tl = (T)std::max(l, tmin);
        th = (T)std::min(h, tmax);
      } else {
        tl = (T)lo;
        th = (T)hi;
      }
    }

    /**
     * exp48: apply the panels' trusted range [lo, hi] to the shoebox pixels
     * as they are copied, so the caller can pass the static mask instead of
     * a full-frame dynamic mask. Only valid when next() is given raw data.
     */
    /**
     * exp48: per-panel constant gain and pedestal to apply to the pixels as
     * they are copied into the shoeboxes, (value - pedestal) / gain.
     */
    void set_gain_pedestal(const af::const_ref<double>& gain,
                           const af::const_ref<double>& pedestal) {
      DIALS_ASSERT(gain.size() == npanels_);
      DIALS_ASSERT(pedestal.size() == npanels_);
      for (std::size_t i = 0; i < gain.size(); ++i) {
        DIALS_ASSERT(gain[i] > 0);
      }
      gain_.assign(gain.begin(), gain.end());
      pedestal_.assign(pedestal.begin(), pedestal.end());
    }

    void set_trusted_range(const af::const_ref<double>& lo,
                           const af::const_ref<double>& hi) {
      DIALS_ASSERT(lo.size() == npanels_ && hi.size() == npanels_);
      trusted_lo_.assign(lo.begin(), lo.end());
      trusted_hi_.assign(hi.begin(), hi.end());
    }

    /**
     * @returns Is the extraction finished.
     */
    bool finished() const {
      return frame_ == frame1_;
    }

    /**
     * @returns Whether the shoeboxes are kept after processing
     */
    bool save() const {
      return save_;
    }

    /**
     * @returns The extract time
     */
    double extract_time() const {
      return extract_time_;
    }

    /**
     * @returns The process time
     */
    double process_time() const {
      return process_time_;
    }

    /**
     * exp48: for the threaded integrator. Copy the pixels of the image into
     * the shoeboxes, as next() does, but return the reflections whose last
     * frame this is instead of processing them; pass them to take(). Safe to
     * call without the GIL while other threads process taken reflections.
     * @param image The image to process
     * @returns The reflection indices, in the order next() processes them
     */
    template <typename T>
    af::shared<std::size_t> next_extract(const std::vector<const Image<T>*>& images,
                                         std::size_t nthreads) {
      DIALS_ASSERT(!compress_);
      DIALS_ASSERT(!images.empty());
      DIALS_ASSERT(frame_ >= frame0_ && frame_ + (int)images.size() <= frame1_);
      // A flat shoebox sums its frames, so they are copied one at a time
      DIALS_ASSERT(images.size() == 1 || !flatten_);
      for (std::size_t f = 0; f < images.size(); ++f) {
        DIALS_ASSERT(images[f]->npanels() == npanels_);
      }
      double start_time = timestamp();
      af::ref<Shoebox<> > shoebox = shoebox_column_.ref();

      // Split each frame's shoeboxes into contiguous chunks, each copied by
      // one thread. Different frames write different slices of a shoebox, so
      // all of the frames' chunks are copied at once, once the shoeboxes
      // starting on them are allocated. The chunks' completed reflections are
      // joined in frame order, as extract() lists them frame by frame.
      // The shoeboxes are copied in order of their first row on the panel, so
      // that each chunk reads a band of the image, which stays in cache.
      struct Chunk {
        int frame;
        std::size_t panel, i0, i1;
        const std::size_t* order;
      };
      std::size_t total = 0;
      std::vector<std::vector<std::size_t> > orders(images.size() * npanels_);
      for (std::size_t f = 0; f < images.size(); ++f) {
        for (std::size_t p = 0; p < npanels_; ++p) {
          af::const_ref<std::size_t> ind = indices(frame_ + (int)f, p);
          std::vector<std::size_t>& order = orders[f * npanels_ + p];
          order.resize(ind.size());
          for (std::size_t i = 0; i < ind.size(); ++i) {
            order[i] = i;
          }
          std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
            const int6& ba = shoebox[ind[a]].bbox;
            const int6& bb = shoebox[ind[b]].bbox;
            return ba[2] < bb[2] || (ba[2] == bb[2] && a < b);
          });
          total += ind.size();
        }
      }
      std::size_t target = nthreads > 1 ? 4 * nthreads : 1;
      std::size_t per = std::max<std::size_t>(64, (total + target - 1) / target);
      std::vector<Chunk> chunks;
      for (std::size_t f = 0; f < images.size(); ++f) {
        for (std::size_t p = 0; p < npanels_; ++p) {
          std::size_t n = indices(frame_ + (int)f, p).size();
          for (std::size_t i0 = 0; i0 < n; i0 += per) {
            Chunk c = {frame_ + (int)f,
                       p,
                       i0,
                       std::min(n, i0 + per),
                       &orders[f * npanels_ + p].front()};
            chunks.push_back(c);
          }
        }
      }
      if (!pool_ || pool_->size() != nthreads) {
        pool_ = boost::make_shared<ParallelFor>(nthreads);
      }
      if (!buffers_ && std::getenv("EXP48_THR_NO_POOL") == NULL) {
        buffers_ = std::make_shared<BufferPool>();
      }
      static const bool alloc_serial = std::getenv("EXP48_THR_ALLOC_SERIAL") != NULL;
      auto allocate_chunk = [&](std::size_t c) {
        const Chunk& k = chunks[c];
        af::const_ref<std::size_t> ind = indices(k.frame, k.panel);
        std::size_t ny = images[0]->data(k.panel).accessor()[0];
        std::size_t nx = images[0]->data(k.panel).accessor()[1];
        for (std::size_t j = k.i0; j < k.i1; ++j) {
          std::size_t i = k.order[j];
          DIALS_ASSERT(ind[i] < shoebox.size());
          Shoebox<>& sbox = shoebox[ind[i]];
          if (sbox.bbox[4] == k.frame) {
            DIALS_ASSERT(sbox.is_data_allocated() == false);
            DIALS_ASSERT(sbox.is_background_allocated() == false);
            allocate_shoebox(sbox, ny, nx);
          }
        }
      };
      if (alloc_serial) {
        for (std::size_t c = 0; c < chunks.size(); ++c) {
          allocate_chunk(c);
        }
      } else {
        pool_->run(chunks.size(), allocate_chunk);
      }
      std::vector<std::vector<std::size_t> > done(chunks.size());
      af::shared<std::size_t> unprocessed_indices;  // only used with compression
      pool_->run(chunks.size(), [&](std::size_t c) {
        const Chunk& k = chunks[c];
        extract_panel(*images[k.frame - frame_],
                      shoebox,
                      k.panel,
                      k.i0,
                      k.i1,
                      k.frame,
                      false,
                      true,
                      false,
                      done[c],
                      unprocessed_indices,
                      k.order);
      });
      // The completed reflections, in the order extract() lists them
      af::shared<std::size_t> result;
      for (std::size_t f = 0; f < images.size(); ++f) {
        for (std::size_t p = 0; p < npanels_; ++p) {
          af::const_ref<std::size_t> ind = indices(frame_ + (int)f, p);
          for (std::size_t i = 0; i < ind.size(); ++i) {
            if (shoebox[ind[i]].bbox[5] - 1 == frame_ + (int)f) {
              result.push_back(ind[i]);
            }
          }
        }
      }
      frame_ += (int)images.size();
      extract_time_ += timestamp() - start_time;
      return result;
    }

    /**
     * exp48: next_extract(), then the completed reflections not yet returned,
     * in batches of about batch_size, once there are at least batch_size of
     * them or the last frame has been read; otherwise none
     * @param image The image to process
     * @param nthreads The number of threads to copy the pixels with
     * @param batch_size The most reflections in a batch
     * @param batch_bytes The most shoebox bytes in a batch (if more than 0),
     * so the memory of the batches in flight is bounded whatever the
     * shoebox size; a batch has at least one reflection
     * @returns The batches of reflection indices, in order
     */
    template <typename T>
    std::vector<af::shared<std::size_t> > next_batches(
      const std::vector<const Image<T>*>& images,
      std::size_t nthreads,
      std::size_t batch_size,
      std::size_t batch_bytes = 0) {
      DIALS_ASSERT(batch_size > 0);
      double w0 = wall_now();
      af::shared<std::size_t> ind = next_extract(images, nthreads);
      wall_extract_ += wall_now() - w0;
      held_.insert(held_.end(), ind.begin(), ind.end());
      std::vector<af::shared<std::size_t> > result;
      af::const_ref<Shoebox<> > shoebox = shoebox_column_.const_ref();
      std::size_t start = 0, count = 0, bytes = 0;
      for (std::size_t i = 0; i < held_.size(); ++i) {
        const int6& b = shoebox[held_[i]].bbox;
        // data, mask and background
        bytes += (std::size_t)(b[1] - b[0]) * (b[3] - b[2]) * (b[5] - b[4])
                 * (2 * sizeof(Shoebox<>::float_type) + 1);
        count++;
        if (count >= batch_size || (batch_bytes > 0 && bytes >= batch_bytes)) {
          result.push_back(
            af::shared<std::size_t>(&held_[0] + start, &held_[0] + i + 1));
          start = i + 1;
          count = 0;
          bytes = 0;
        }
      }
      if (finished() && start < held_.size()) {
        result.push_back(
          af::shared<std::size_t>(&held_[0] + start, &held_[0] + held_.size()));
        start = held_.size();
      }
      held_.erase(held_.begin(), held_.begin() + start);
      return result;
    }

    ~ShoeboxProcessor() {
      if (async_.joinable()) {
        async_.join();
      }
    }

    /**
     * exp48: start next_batches() on a background thread, so the caller can
     * meanwhile put() earlier batches (which touches other columns of the
     * table) or work in Python; next_batches_wait() returns the result. The
     * images must outlive the call to next_batches_wait().
     */
    template <typename T>
    void next_batches_start(const std::vector<const Image<T>*>& images,
                            std::size_t nthreads,
                            std::size_t batch_size,
                            std::size_t batch_bytes) {
      DIALS_ASSERT(!async_.joinable());
      async_error_ = std::exception_ptr();
      async_result_.clear();
      async_ = std::thread([this, images, nthreads, batch_size, batch_bytes]() {
        try {
          async_result_ = next_batches(images, nthreads, batch_size, batch_bytes);
        } catch (...) {
          async_error_ = std::current_exception();
        }
      });
    }

    /**
     * exp48: wait for next_batches_start()
     * @returns The batches of reflection indices
     */
    std::vector<af::shared<std::size_t> > next_batches_wait() {
      DIALS_ASSERT(async_.joinable());
      async_.join();
      if (async_error_) {
        std::rethrow_exception(async_error_);
      }
      std::vector<af::shared<std::size_t> > result;
      result.swap(async_result_);
      return result;
    }

    /**
     * exp48: the rows of complete shoeboxes, to process on another thread, as
     * process() passes them to the executor. Unless the shoeboxes are saved,
     * the table's copies are released, so the returned rows own their pixels.
     * @param ind The reflection indices
     * @returns The selected rows
     */
    af::reflection_table take(af::const_ref<std::size_t> ind) {
      using dials::af::boost_python::reflection_table_suite::select_rows_index;
      struct Timer {
        double& t;
        double t0;
        Timer(double& t_) : t(t_), t0(wall_now()) {}
        ~Timer() {
          t += wall_now() - t0;
        }
      } timer(wall_take_);
      af::ref<Shoebox<> > shoebox = data_["shoebox"];
      for (std::size_t i = 0; i < ind.size(); ++i) {
        DIALS_ASSERT(ind[i] < shoebox.size());
        if (!shoebox[ind[i]].is_background_allocated()) {
          shoebox[ind[i]].allocate_background();
        }
      }
      af::reflection_table reflections = select_rows_index(data_, ind);
      if (!save_) {
        for (std::size_t i = 0; i < ind.size(); ++i) {
          shoebox[ind[i]].deallocate();
        }
      }
      return reflections;
    }

    /**
     * exp48: store the processed rows from take() back in the table, as
     * process() does. Unless saved, their shoeboxes are left deallocated.
     * @param ind The reflection indices passed to take()
     * @param reflections The processed rows
     */
    void put(af::const_ref<std::size_t> ind, af::reflection_table reflections) {
      using dxtbx::af::flex_table_suite::set_selected_rows_index;
      double w0 = wall_now();
      if (!save_) {
        af::ref<Shoebox<> > shoebox = reflections["shoebox"];
        for (std::size_t i = 0; i < shoebox.size(); ++i) {
          shoebox[i].deallocate();
        }
      }
      set_selected_rows_index(data_, ind, reflections);
      wall_put_ += wall_now() - w0;
    }

    /**
     * exp48: take() of several batches of rows, the columns copied on the
     * thread pool. The output columns are created here; each task then copies
     * one column of one batch through references, so no array handle is
     * copied on two threads.
     * @param inds The reflection indices of each batch
     * @returns The selected rows of each batch
     */
    std::vector<af::reflection_table> take_many(
      const std::vector<af::shared<std::size_t> >& inds) {
      typedef af::reflection_table::mapped_type column_type;
      double w0 = wall_now();
      af::ref<Shoebox<> > shoebox = data_["shoebox"];
      std::vector<af::reflection_table> result;
      std::vector<const column_type*> in;
      for (af::reflection_table::const_iterator it = data_.begin(); it != data_.end();
           ++it) {
        in.push_back(&it->second);
      }
      std::vector<std::vector<column_type*> > out(inds.size());
      double p0 = wall_now();
      for (std::size_t b = 0; b < inds.size(); ++b) {
        af::const_ref<std::size_t> ind = inds[b].const_ref();
        for (std::size_t i = 0; i < ind.size(); ++i) {
          DIALS_ASSERT(ind[i] < shoebox.size());
          if (!shoebox[ind[i]].is_background_allocated()) {
            allocate_shoebox_background(shoebox[ind[i]]);
          }
        }
        result.push_back(af::reflection_table(ind.size()));
        for (af::reflection_table::const_iterator it = data_.begin();
             it != data_.end();
             ++it) {
          dxtbx::af::flex_table_suite::create_column_visitor<af::reflection_table>
            visitor(result.back(), it->first);
          it->second.apply_visitor(visitor);
        }
      }
      for (std::size_t b = 0; b < inds.size(); ++b) {
        for (af::reflection_table::iterator it = result[b].begin();
             it != result[b].end();
             ++it) {
          out[b].push_back(&it->second);
        }
        DIALS_ASSERT(out[b].size() == in.size());
      }
      std::size_t ncols = in.size();
      if (!take_pool_) {
        take_pool_ = boost::make_shared<ParallelFor>(pool_ ? pool_->size() : 1);
      }
      // Unless saved, the shoeboxes are moved to the rows taken, and the
      // table keeps the new rows' empty shoeboxes (with the same bounding
      // boxes), made on this thread: neither copies of the pixel arrays nor
      // allocations of empty arrays on the other threads are left behind.
      std::size_t c_sbox = ncols;
      if (!save_) {
        std::size_t c = 0;
        for (af::reflection_table::const_iterator it = data_.begin();
             it != data_.end();
             ++it, ++c) {
          if (it->first == "shoebox") {
            c_sbox = c;
          }
        }
        DIALS_ASSERT(c_sbox < ncols);
      }
      double p1 = wall_now();
      wall_parts_[0] += p1 - p0;
      std::vector<std::pair<std::size_t, std::pair<std::size_t, std::size_t> > >
        chunks = row_chunks(inds, 1024);
      take_pool_->run(chunks.size() * ncols, [&](std::size_t k) {
        std::size_t c = k % ncols;
        std::size_t b = chunks[k / ncols].first;
        std::pair<std::size_t, std::size_t> r = chunks[k / ncols].second;
        if (c == c_sbox) {
          af::shared<Shoebox<> >& taken =
            boost::get<af::shared<Shoebox<> > >(*out[b][c]);
          af::const_ref<std::size_t> ind = inds[b].const_ref();
          for (std::size_t i = r.first; i < r.second; ++i) {
            Shoebox<>& from = shoebox[ind[i]];
            Shoebox<>& to = taken[i];
            to.panel = from.panel;
            to.bbox = from.bbox;
            to.flat = from.flat;
            std::swap(from.data, to.data);
            std::swap(from.mask, to.mask);
            std::swap(from.background, to.background);
          }
          return;
        }
        copy_rows_visitor visitor(
          *out[b][c], inds[b].const_ref(), r.first, r.second, false);
        in[c]->apply_visitor(visitor);
      });
      double p2 = wall_now();
      wall_parts_[1] += p2 - p1;
      wall_parts_[2] += wall_now() - p2;
      wall_take_ += wall_now() - w0;
      return result;
    }

    /**
     * exp48: put() of several batches, the columns copied on the thread pool
     * as in take_many()
     * @param inds The reflection indices passed to take()
     * @param tables The processed rows
     */
    void put_many(const std::vector<af::shared<std::size_t> >& inds,
                  std::vector<af::reflection_table>& tables) {
      typedef af::reflection_table::mapped_type column_type;
      DIALS_ASSERT(inds.size() == tables.size());
      double w0 = wall_now();
      std::vector<std::pair<std::size_t, const column_type*> > in;
      std::vector<column_type*> out;
      double p0 = wall_now();
      for (std::size_t b = 0; b < tables.size(); ++b) {
        DIALS_ASSERT(inds[b].size() == tables[b].nrows());

        // Create any new columns in the table first
        for (af::reflection_table::const_iterator it = tables[b].begin();
             it != tables[b].end();
             ++it) {
          if (data_.find(it->first) == data_.end()) {
            dxtbx::af::flex_table_suite::create_column_visitor<af::reflection_table>
              visitor(data_, it->first);
            it->second.apply_visitor(visitor);
          }
        }
      }
      for (std::size_t b = 0; b < tables.size(); ++b) {
        for (af::reflection_table::const_iterator it = tables[b].begin();
             it != tables[b].end();
             ++it) {
          // Unless saved, the table already has the (empty) shoeboxes; the
          // pixels go with the rows
          if (!save_ && it->first == "shoebox") {
            continue;
          }
          af::reflection_table::iterator jt = data_.find(it->first);
          DIALS_ASSERT(jt != data_.end());
          in.push_back(std::make_pair(b, &it->second));
          out.push_back(&jt->second);
        }
      }
      if (!pool_) {
        pool_ = boost::make_shared<ParallelFor>(1);
      }
      double p1 = wall_now();
      wall_parts_[3] += p1 - p0;
      // Tasks of up to 1024 rows of one column of one batch
      std::vector<std::pair<std::size_t, std::pair<std::size_t, std::size_t> > >
        chunks;
      for (std::size_t k = 0; k < in.size(); ++k) {
        std::size_t n = inds[in[k].first].size();
        for (std::size_t i0 = 0; i0 < n; i0 += 1024) {
          chunks.push_back(std::make_pair(k, std::make_pair(i0, std::min(n, i0 + 1024))));
        }
      }
      take_pool_->run(chunks.size(), [&](std::size_t t) {
        std::size_t k = chunks[t].first;
        copy_rows_visitor visitor(*out[k],
                                  inds[in[k].first].const_ref(),
                                  chunks[t].second.first,
                                  chunks[t].second.second,
                                  true);
        in[k].second->apply_visitor(visitor);
      });
      wall_parts_[4] += wall_now() - p1;
      wall_put_ += wall_now() - w0;
    }

    /**
     * @returns Whether the shoeboxes are compressed while being read
     */
    bool compressed() const {
      return compress_;
    }

    /**
     * @returns The most memory held at once by compressed slices, in bytes
     */
    std::size_t max_compressed_bytes() const {
      return store_ ? store_->max_bytes_used() : 0;
    }

  private:
    /**
     * Copy the pixels of the image into the shoeboxes recorded on it
     * @param image The image
     * @param defer Store the last slices of compressed shoeboxes too
     * @param unprocessed_indices Deferred shoeboxes with no pixels on the image
     * @returns The reflections whose last frame this is
     */
    template <typename T>
    af::shared<std::size_t> extract(const Image<T>& image,
                                    bool defer,
                                    af::shared<std::size_t>& unprocessed_indices) {
      // Get the initial time
      double start_time = timestamp();

      // For each image, extract shoeboxes of reflections recorded.
      // Allocate data where necessary
      af::ref<Shoebox<> > shoebox = data_["shoebox"];
      std::vector<std::size_t> process_indices;
      for (std::size_t p = 0; p < image.npanels(); ++p) {
        extract_panel(image,
                      shoebox,
                      p,
                      0,
                      indices(frame_, p).size(),
                      frame_,
                      defer,
                      false,
                      true,
                      process_indices,
                      unprocessed_indices);
      }

      // Update timing info
      double end_time = timestamp();
      extract_time_ += end_time - start_time;
      af::shared<std::size_t> result;
      if (!process_indices.empty()) {
        result.insert(result.end(), &process_indices.front(), &process_indices.back() + 1);
      }
      return result;
    }

    /**
     * Allocate a shoebox's data and mask, uninitialised if every element will
     * be written (wholly on the image, all of its frames in this block)
     * @param sbox The shoebox
     * @param ny The height of the panel
     * @param nx The width of the panel
     */
    void allocate_shoebox(Shoebox<>& sbox, std::size_t ny, std::size_t nx) const {
      // exp48: a shoebox wholly on the image whose frames are all in this
      // block has every element written by extract_panel
      bool covered = !flatten_ && sbox.bbox[0] >= 0 && sbox.bbox[2] >= 0
                     && sbox.bbox[1] <= (int)nx && sbox.bbox[3] <= (int)ny
                     && sbox.bbox[5] <= frame1_;
      if (buffers_) {
        // As allocate_data(_uninitialised), from the buffer pool
        af::c_grid<3> accessor(sbox.flat ? 1 : sbox.zsize(), sbox.ysize(), sbox.xsize());
        sbox.data = buffers_->versa<Shoebox<>::float_type>(accessor);
        sbox.mask = buffers_->versa<uint8_t>(accessor);
        if (!covered) {
          std::fill(sbox.data.begin(), sbox.data.end(), 0);
          std::fill(sbox.mask.begin(), sbox.mask.end(), 0);
        }
        return;
      }
      if (covered) {
        sbox.allocate_data_uninitialised();
      } else {
        sbox.allocate_data();
      }
    }

    /**
     * Allocate a shoebox's background, as allocate_background(), from the
     * buffer pool if there is one
     * @param sbox The shoebox
     */
    void allocate_shoebox_background(Shoebox<>& sbox) const {
      if (buffers_) {
        af::c_grid<3> accessor(sbox.flat ? 1 : sbox.zsize(), sbox.ysize(), sbox.xsize());
        sbox.background = buffers_->versa<Shoebox<>::float_type>(accessor);
        std::fill(sbox.background.begin(), sbox.background.end(), 0);
      } else {
        sbox.allocate_background();
      }
    }

    /**
     * Copy a panel's pixels into a range of the shoeboxes recorded on it
     * @param image The image
     * @param shoebox The shoeboxes (taken from the table by the caller, so that
     * threads extracting at once do not share the column's handle)
     * @param p The panel
     * @param i0 The first of the panel's shoeboxes on this frame
     * @param i1 One past the last
     * @param frame The frame of the image
     * @param defer Store the last slices of compressed shoeboxes too
     * @param alloc_background Allocate the background of completed shoeboxes
     * @param allocate Allocate shoeboxes starting on this frame (else they
     * must have been allocated already)
     * @param order If given, the positions in the panel's list to copy are
     * order[i0] to order[i1 - 1]
     * @param process_indices Appended with the reflections completed
     * @param unprocessed_indices Deferred shoeboxes with no pixels on the image
     */
    template <typename T>
    void extract_panel(const Image<T>& image,
                       af::ref<Shoebox<> > shoebox,
                       std::size_t p,
                       std::size_t i0,
                       std::size_t i1,
                       int frame,
                       bool defer,
                       bool alloc_background,
                       bool allocate,
                       std::vector<std::size_t>& process_indices,
                       af::shared<std::size_t>& unprocessed_indices,
                       const std::size_t* order = NULL) {
      typedef Shoebox<>::float_type float_type;
      typedef af::ref<float_type, af::c_grid<3> > sbox_data_type;
      typedef af::ref<uint8_t, af::c_grid<3> > sbox_mask_type;
      af::const_ref<std::size_t> ind = indices(frame, p);
      af::const_ref<T, af::c_grid<2> > data = image.data(p);
      af::const_ref<bool, af::c_grid<2> > mask = image.mask(p);
      DIALS_ASSERT(data.accessor().all_eq(mask.accessor()));
      const bool tr = !trusted_lo_.empty();
      const double tlo = tr ? trusted_lo_[p] : 0.0;
      const double thi = tr ? trusted_hi_[p] : 0.0;
      T tl, th;
      trusted_bounds<T>(tlo, thi, tl, th);
      // exp48: per-panel constant gain and pedestal applied to the copied
      // pixels, (value - pedestal) / gain in double as in
      // ImageSet::get_corrected_data, so raw images can be passed in
      const bool gp = !gain_.empty();
      const double gg = gp ? gain_[p] : 1.0;
      const double pp = gp ? pedestal_[p] : 0.0;
      for (std::size_t k = i0; k < i1; ++k) {
        const std::size_t i = order != NULL ? order[k] : k;
        DIALS_ASSERT(ind[i] < shoebox.size());
        Shoebox<>& sbox = shoebox[ind[i]];
        bool last = frame == sbox.bbox[5] - 1;
        bool packed = compress_ && (!last || defer);
        if (frame == sbox.bbox[4] && !allocate) {
          DIALS_ASSERT(sbox.is_data_allocated());
        } else if (frame == sbox.bbox[4]) {
          DIALS_ASSERT(sbox.is_data_allocated() == false);
          DIALS_ASSERT(sbox.is_background_allocated() == false);
          if (!packed) {
            allocate_shoebox(sbox, data.accessor()[0], data.accessor()[1]);
          }
        } else if (compress_ && last && !packed) {
          // Decode the earlier slices, then write this one in place
          decode(ind[i], frame - sbox.bbox[4]);
        }
        int6 b = sbox.bbox;
        sbox_data_type sdata = sbox.data.ref();
        sbox_mask_type smask = sbox.mask.ref();
        DIALS_ASSERT(b[1] > b[0]);
        DIALS_ASSERT(b[3] > b[2]);
        DIALS_ASSERT(b[5] > b[4]);
        DIALS_ASSERT(frame >= b[4] && frame < b[5]);
        int x0 = b[0];
        int x1 = b[1];
        int y0 = b[2];
        int y1 = b[3];
        int z0 = b[4];
        int xs = x1 - x0;
        int ys = y1 - y0;
        int z = frame - z0;
        int yi = (int)data.accessor()[0];
        int xi = (int)data.accessor()[1];
        int xb = x0 >= 0 ? 0 : std::abs(x0);
        int yb = y0 >= 0 ? 0 : std::abs(y0);
        int xe = x1 <= xi ? xs : xs - (x1 - xi);
        int ye = y1 <= yi ? ys : ys - (y1 - yi);
        if (packed) {
          std::size_t n = (std::size_t)xs * ys;
          if (xb == 0 && yb == 0 && xe == xs && ye == ys) {
            // Every pixel is overwritten below
            slice_data_.resize(n);
            slice_mask_.resize(n);
          } else {
            // Pixels off the image stay zero, as in a newly allocated shoebox
            slice_data_.assign(n, 0);
            slice_mask_.assign(n, 0);
          }
        }
        if (yb >= ye || xb >= xe) {
          if (packed) {
            store_->append(
              ind[i], slice_data_.data(), slice_mask_.data(), slice_data_.size());
            if (last) {
              unprocessed_indices.push_back(ind[i]);
            }
          }
          continue;
        }
        DIALS_ASSERT(yb >= 0 && ye <= ys);
        DIALS_ASSERT(xb >= 0 && xe <= xs);
        DIALS_ASSERT(yb + y0 >= 0 && ye + y0 <= yi);
        DIALS_ASSERT(xb + x0 >= 0 && xe + x0 <= xi);
        if (flatten_ && !packed) {
          for (std::size_t y = yb; y < ye; ++y) {
            for (std::size_t x = xb; x < xe; ++x) {
              T v = data(y + y0, x + x0);
              if (gp) {
                sdata(0, y, x) += ((double)v - pp) / gg;
              } else {
                sdata(0, y, x) += v;
              }
              bool sv = smask(0, y, x) & Valid;
              bool mv = mask(y + y0, x + x0)
                        && (!tr || (tlo <= (double)v && (double)v <= thi));
              smask(0, y, x) = (mv && (z == 0 ? true : sv) ? Valid : 0);
            }
          }
        } else {
          // exp48: row pointers so the copy vectorises; a packed slice is
          // staged in slice_data_/slice_mask_, then appended to the store
          const std::size_t nx = xe - xb;
          for (std::size_t y = yb; y < ye; ++y) {
            const T* __restrict drow = &data(y + y0, xb + x0);
            const bool* __restrict mrow = &mask(y + y0, xb + x0);
            float_type* __restrict srow =
              packed ? slice_data_.data() + y * xs + xb : &sdata(z, y, xb);
            uint8_t* __restrict smrow =
              packed ? slice_mask_.data() + y * xs + xb : &smask(z, y, xb);
            if (gp) {
              const uint8_t* __restrict m8 = reinterpret_cast<const uint8_t*>(mrow);
              for (std::size_t x = 0; x < nx; ++x) {
                const T v = drow[x];
                srow[x] = (float_type)(((double)v - pp) / gg);
                uint8_t ok =
                  m8[x] & (uint8_t)(!tr || ((v >= tl) & (v <= th)));
                smrow[x] = (uint8_t)(ok * (uint8_t)Valid);
              }
            } else if (tr) {
              // compare in T (integer bounds for integer data) with uint8
              // arithmetic so the loop vectorises
              const uint8_t* __restrict m8 = reinterpret_cast<const uint8_t*>(mrow);
              for (std::size_t x = 0; x < nx; ++x) {
                const T v = drow[x];
                srow[x] = (float_type)v;
                uint8_t ok = m8[x] & (uint8_t)(v >= tl) & (uint8_t)(v <= th);
                smrow[x] = (uint8_t)(ok * (uint8_t)Valid);
              }
            } else {
              for (std::size_t x = 0; x < nx; ++x) {
                srow[x] = (float_type)drow[x];
                smrow[x] = mrow[x] ? (uint8_t)Valid : (uint8_t)0;
              }
            }
          }
          if (packed) {
            store_->append(
              ind[i], slice_data_.data(), slice_mask_.data(), slice_data_.size());
          }
        }
        if (frame == sbox.bbox[5] - 1) {
          if (alloc_background) {
            allocate_shoebox_background(sbox);
          }
          process_indices.push_back(ind[i]);
        }
      }
    }

    /**
     * Allocate a shoebox's data and mask, and decode its stored slices into
     * them
     * @param index The reflection index
     * @param nslices The number of slices stored
     */
    void decode(std::size_t index, std::size_t nslices) {
      af::ref<Shoebox<> > shoebox = data_["shoebox"];
      Shoebox<>& sbox = shoebox[index];
      sbox.allocate_data();
      std::size_t n = sbox.xsize() * sbox.ysize();
      store_->extract(index, sbox.data.begin(), sbox.mask.begin(), n, nslices);
    }

    /**
     * Run the executor on a batch of complete shoeboxes, then free them
     * @param ind The reflection indices
     * @param executor The executor
     */
    void process(af::const_ref<std::size_t> ind, Executor& executor) {
      using dials::af::boost_python::reflection_table_suite::select_rows_index;
      using dxtbx::af::flex_table_suite::set_selected_rows_index;
      double start_time = timestamp();
      af::ref<Shoebox<> > shoebox = data_["shoebox"];
      // allocate background only for the selected reflections
      for (std::size_t i = 0; i < ind.size(); ++i) {
        shoebox[ind[i]].allocate_background();
      }
      af::reflection_table reflections = select_rows_index(data_, ind);
      executor.process(frame_, reflections);
      set_selected_rows_index(data_, ind, reflections);
      if (!save_) {
        for (std::size_t i = 0; i < ind.size(); ++i) {
          shoebox[ind[i]].deallocate();
        }
      }
      double end_time = timestamp();
      process_time_ += end_time - start_time;
    }

    /**
     * Get an index array specifying which reflections are recorded on a given
     * frame and panel.
     * @param frame The frame number
     * @param panel The panel number
     * @returns An array of indices
     */
    af::const_ref<std::size_t> indices(int frame, std::size_t panel) const {
      std::size_t j0 = panel + (frame - frame0_) * npanels_;
      DIALS_ASSERT(offset_.size() > 0);
      DIALS_ASSERT(j0 < offset_.size() - 1);
      std::size_t i0 = offset_[j0];
      std::size_t i1 = offset_[j0 + 1];
      DIALS_ASSERT(i1 >= i0);
      std::size_t off = i0;
      std::size_t num = i1 - off;
      DIALS_ASSERT(off + num <= indices_.size());
      return af::const_ref<std::size_t>(indices_.data() + off, num);
    }

    af::reflection_table data_;
    double extract_time_;
    double process_time_;
    bool flatten_;
    bool save_;
    bool compress_;
    std::size_t npanels_;
    std::vector<double> trusted_lo_, trusted_hi_;
    std::vector<double> gain_, pedestal_;
    int frame0_;
    int frame1_;
    int frame_;
    std::size_t nframes_;
    std::vector<std::size_t> indices_;
    std::vector<std::size_t> offset_;
    boost::shared_ptr<CompressedSliceStore> store_;
    std::vector<std::size_t> finishing_;
    std::size_t batch_bytes_;
    std::vector<Shoebox<>::float_type> slice_data_;
    std::vector<uint8_t> slice_mask_;
    std::vector<std::size_t> held_;

  public:
    double wall_parts_[8] = {0, 0, 0, 0, 0, 0, 0, 0};

  private:
    boost::shared_ptr<ParallelFor> pool_;
    boost::shared_ptr<ParallelFor> take_pool_;
    af::shared<Shoebox<> > shoebox_column_;
    std::thread async_;
    std::exception_ptr async_error_;
    std::vector<af::shared<std::size_t> > async_result_;
    std::shared_ptr<BufferPool> buffers_;

  public:
    // exp48: wall times of the threaded path's steps (prototype diagnostics)
    double wall_extract_ = 0, wall_take_ = 0, wall_put_ = 0;
    static double wall_now() {
      return std::chrono::duration<double>(
               std::chrono::steady_clock::now().time_since_epoch())
        .count();
    }
  };

}}  // namespace dials::algorithms

#endif  // DIALS_ALGORITHMS_INTEGRATION_PROCESSOR_H
