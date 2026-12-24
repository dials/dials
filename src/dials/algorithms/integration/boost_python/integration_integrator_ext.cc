/*
 * interface.cc
 *
 *  Copyright (C) 2013 Diamond Light Source
 *
 *  Author: James Parkhurst
 *
 *  This code is distributed under the BSD license, a copy of which is
 *  included in the root directory of this package.
 */
#include <boost/python.hpp>
#include <boost/python/def.hpp>
#include <dials/algorithms/integration/processor.h>
#include <dials/algorithms/integration/integrator.h>
#include <dials/algorithms/integration/manager.h>
#include <dxtbx/array_family/flex_table_suite.h>

using namespace boost::python;

namespace dials { namespace algorithms { namespace boost_python {

  /**
   * Split the reflection table where the blocks are given.
   */
  inline void job_list_split(const JobList& self, af::reflection_table data) {
    // Check the input
    DIALS_ASSERT(data.is_consistent());
    DIALS_ASSERT(data.contains("bbox"));
    DIALS_ASSERT(data.contains("id"));
    DIALS_ASSERT(self.size() > 0);
    DIALS_ASSERT(data.size() > 0);

    // Get the bounding boxes
    af::const_ref<int6> bbox = data["bbox"];
    af::const_ref<int> id = data["id"];

    // Check all the reflections are in range
    for (std::size_t i = 0; i < bbox.size(); ++i) {
      DIALS_ASSERT(id[i] >= 0);
      DIALS_ASSERT(bbox[i][1] > bbox[i][0]);
      DIALS_ASSERT(bbox[i][3] > bbox[i][2]);
      DIALS_ASSERT(bbox[i][5] > bbox[i][4]);
    }

    // Create the lookup
    JobRangeLookup lookup(self);

    // Split the reflections
    af::shared<int6> bbox_new;
    af::shared<std::size_t> indices;
    for (std::size_t i = 0; i < bbox.size(); ++i) {
      int z0 = bbox[i][4];
      int z1 = bbox[i][5];
      std::size_t eid = id[i];
      std::size_t j0 = lookup.first(eid, z0);
      std::size_t j1 = lookup.last(eid, z1 - 1);
      DIALS_ASSERT(j0 < self.size());
      DIALS_ASSERT(j1 < self.size());
      DIALS_ASSERT(j1 >= j0);
      DIALS_ASSERT(z0 >= self[j0].frames()[0]);
      DIALS_ASSERT(z1 <= self[j1].frames()[1]);
      bool inside = false;
      for (std::size_t j = j0; j <= j1; ++j) {
        int jz0 = self[j].frames()[0];
        int jz1 = self[j].frames()[1];
        if (z0 >= jz0 && z1 <= jz1) {
          inside = true;
          break;
        }
      }
      if (inside) {
        bbox_new.push_back(bbox[i]);
        indices.push_back(i);
      } else {
        int6 b = bbox[i];
        std::vector<int> divisions;
        for (std::size_t j = j0; j <= j1; ++j) {
          divisions.push_back(self[j].frames()[0]);
          divisions.push_back(self[j].frames()[1]);
        }
        std::size_t k = 1;
        for (std::size_t j = 1; j < divisions.size(); ++j) {
          if (divisions[j] > divisions[j - 1]) {
            divisions[k] = divisions[j];
            k++;
          } else if (divisions[j] == divisions[j - 1]) {
            continue;
          } else {
            int a = divisions[j];
            int b = divisions[j - 1];
            int c = (a + b) / 2;
            DIALS_ASSERT(c >= a);
            DIALS_ASSERT(c < b);
            divisions[k] = c;
          }
        }
        divisions.resize(k);
        divisions[0] = b[4];
        k = 1;
        for (std::size_t j = 1; j < divisions.size(); ++j) {
          if (divisions[j] >= b[5]) {
            break;
          } else if (divisions[j] > divisions[j - 1]) {
            k++;
          } else {
            continue;
          }
        }
        divisions[k++] = b[5];
        divisions.resize(k);
        for (std::size_t j = 1; j < divisions.size(); ++j) {
          DIALS_ASSERT(divisions[j] > divisions[j - 1]);
        }
        for (std::size_t j = 1; j < divisions.size(); ++j) {
          b[5] = divisions[j];
          DIALS_ASSERT(b[5] > b[4]);
          bbox_new.push_back(b);
          indices.push_back(i);
          b[4] = b[5];
        }
      }
    }

    // Resize the reflection table
    DIALS_ASSERT(bbox_new.size() == indices.size());
    data.resize(bbox_new.size());

    // Reorder the reflections
    dxtbx::af::flex_table_suite::reorder(data, indices.const_ref());

    // Set the new bounding boxes
    dxtbx::af::flex_table_suite::setitem_column(data, "bbox", bbox_new.const_ref());
    dxtbx::af::flex_table_suite::setitem_column(
      data, "partial_id", indices.const_ref());
  }

  /**
   * Compute the peak shoebox memory needed to process the selected
   * reflections over the frame range [frame0, frame1). This mirrors the
   * allocation pattern in ShoeboxProcessor: the Shoebox objects and the
   * frame lookup exist for the whole job, the data and mask are allocated on
   * the first frame of the bounding box, the background is only allocated on
   * the last frame, and then all three are freed. The executor may also add
   * columns to the reflection table, costing bytes_per_reflection for every
   * reflection in the job.
   *
   * With compress (3D shoeboxes only), the slices before the last frame are
   * held compressed instead, at an assumed size per pixel plus a partly filled
   * chunk, and the arrays are only allocated on the last frame. On frames
   * where unusually many shoeboxes finish, they are decoded and processed in
   * batches of at most finishing_batch_bytes (or one shoebox, if larger), and
   * their last slices are compressed too.
   */
  inline std::size_t peak_shoebox_memory(af::const_ref<int6> bbox,
                                         af::const_ref<std::size_t> indices,
                                         int frame0,
                                         int frame1,
                                         bool flatten,
                                         std::size_t bytes_per_reflection,
                                         bool compress = false) {
    DIALS_ASSERT(frame1 > frame0);
    af::shared<std::size_t> memory_to_alloc(frame1 - frame0, 0);
    af::shared<std::size_t> memory_to_free(frame1 - frame0, 0);
    af::shared<std::size_t> memory_transient(frame1 - frame0, 0);
    // Before allocation, each of the three arrays in a Shoebox holds a
    // sharing_handle and a zero-size buffer on the heap, which with malloc
    // overhead take 48 bytes more than the handle itself
    const std::size_t shoebox_object_bytes =
      sizeof(Shoebox<>) + 3 * (sizeof(af::sharing_handle) + 48);
    compress = compress && !flatten;
    const double compressed_bytes_per_pixel =
      CompressedSliceStore::assumed_bytes_per_pixel();
    std::vector<std::size_t> finishing(frame1 - frame0, 0);
    std::vector<std::size_t> largest(frame1 - frame0, 0);
    std::vector<std::size_t> last_slices(frame1 - frame0, 0);
    std::size_t memory_fixed = 0;
    for (std::size_t j = 0; j < indices.size(); ++j) {
      DIALS_ASSERT(indices[j] < bbox.size());
      int6 b = bbox[indices[j]];
      DIALS_ASSERT(b[4] >= frame0);
      DIALS_ASSERT(b[5] <= frame1);
      DIALS_ASSERT(b[5] > b[4]);
      DIALS_ASSERT(b[3] > b[2]);
      DIALS_ASSERT(b[1] > b[0]);
      std::size_t xsize = b[1] - b[0];
      std::size_t ysize = b[3] - b[2];
      std::size_t zsize = b[5] - b[4];
      std::size_t size = xsize * ysize;
      if (!flatten) {
        size *= zsize;
      }
      std::size_t persistent = 0;
      std::size_t transient = 0;
      std::size_t array_bytes =
        size * (sizeof(Shoebox<>::float_type) + sizeof(uint8_t));
      if (compress) {
        // Compressed slices persist until the last frame, when the data, mask
        // and background are allocated and processed
        if (zsize > 1) {
          persistent = static_cast<std::size_t>(compressed_bytes_per_pixel * xsize
                                                * ysize * (zsize - 1))
                       + CompressedSliceStore::chunk_size;
        }
        transient = decoded_shoebox_bytes(size);
        std::size_t k = b[5] - frame0 - 1;
        finishing[k] += transient;
        largest[k] = std::max(largest[k], transient);
        last_slices[k] +=
          static_cast<std::size_t>(compressed_bytes_per_pixel * xsize * ysize)
          + (zsize == 1 ? CompressedSliceStore::chunk_size : 0);
      } else {
        // Data and mask persist for the lifetime of the shoebox
        persistent = array_bytes;
        // Background only exists while the shoebox is processed
        transient = size * sizeof(Shoebox<>::float_type);
      }
      memory_to_alloc[b[4] - frame0] += persistent;
      memory_to_free[b[5] - frame0 - 1] += persistent;
      memory_transient[b[5] - frame0 - 1] += transient;
      // The Shoebox object, and one frame lookup index per frame it spans
      memory_fixed +=
        shoebox_object_bytes + zsize * sizeof(std::size_t) + bytes_per_reflection;
      if (compress) {
        memory_fixed += CompressedSliceStore::bytes_per_reflection;
      }
    }
    if (compress) {
      std::size_t batch_bytes = finishing_batch_bytes(finishing);
      for (std::size_t k = 0; k < finishing.size(); ++k) {
        if (finishing[k] > batch_bytes) {
          memory_transient[k] = std::max(batch_bytes, largest[k]) + last_slices[k];
        }
      }
    }
    std::size_t max_memory_usage = 0;
    std::size_t cur_memory_usage = 0;
    for (int frame = frame0; frame < frame1; ++frame) {
      std::size_t j = frame - frame0;
      cur_memory_usage += memory_to_alloc[j];
      DIALS_ASSERT(memory_to_free[j] <= cur_memory_usage);
      max_memory_usage =
        std::max(max_memory_usage, cur_memory_usage + memory_transient[j]);
      cur_memory_usage -= memory_to_free[j];
    }
    DIALS_ASSERT(cur_memory_usage == 0);
    return memory_fixed + max_memory_usage;
  }

  /**
   * Compute the memory for each job
   */
  af::shared<std::size_t> job_list_shoebox_memory(const JobList& self,
                                                  af::reflection_table data,
                                                  bool flatten,
                                                  std::size_t bytes_per_reflection,
                                                  bool compress) {
    // Check the input
    DIALS_ASSERT(data.is_consistent());
    DIALS_ASSERT(data.contains("bbox"));
    DIALS_ASSERT(data.contains("id"));
    DIALS_ASSERT(data.contains("flags"));
    DIALS_ASSERT(self.size() > 0);
    DIALS_ASSERT(data.size() > 0);

    // Get the bounding boxes
    af::const_ref<int6> bbox = data["bbox"];
    af::const_ref<int> id = data["id"];
    af::const_ref<std::size_t> flags = data["flags"];

    // Check all the reflections are in range
    for (std::size_t i = 0; i < bbox.size(); ++i) {
      DIALS_ASSERT(id[i] >= 0);
      DIALS_ASSERT(bbox[i][1] > bbox[i][0]);
      DIALS_ASSERT(bbox[i][3] > bbox[i][2]);
      DIALS_ASSERT(bbox[i][5] > bbox[i][4]);
    }

    // Create the lookup
    ReflectionLookup lookup(id, flags, bbox, self);

    // Compute the memory for each job
    af::shared<std::size_t> result(lookup.size());
    for (std::size_t i = 0; i < result.size(); ++i) {
      int frame0 = lookup.job(i).frames()[0];
      int frame1 = lookup.job(i).frames()[1];
      af::const_ref<std::size_t> indices = lookup.indices(i);
      result[i] = peak_shoebox_memory(
        bbox, indices, frame0, frame1, flatten, bytes_per_reflection, compress);
    }

    // Return the result
    return result;
  }

  // compute max integration memory needed for whole reflection table.
  std::size_t max_memory_needed(af::reflection_table data,
                                int frame0,
                                int frame1,
                                bool flatten,
                                std::size_t bytes_per_reflection,
                                bool compress) {
    // Check the input
    DIALS_ASSERT(data.is_consistent());
    DIALS_ASSERT(data.contains("bbox"));
    DIALS_ASSERT(data.contains("id"));
    DIALS_ASSERT(data.size() > 0);

    // Get the bounding boxes
    af::const_ref<int6> bbox = data["bbox"];
    af::const_ref<int> id = data["id"];

    // Check all the reflections are in range
    for (std::size_t i = 0; i < bbox.size(); ++i) {
      DIALS_ASSERT(id[i] >= 0);
      DIALS_ASSERT(bbox[i][1] > bbox[i][0]);
      DIALS_ASSERT(bbox[i][3] > bbox[i][2]);
      DIALS_ASSERT(bbox[i][5] > bbox[i][4]);
    }

    af::shared<std::size_t> indices(data.size());
    for (std::size_t j = 0; j < indices.size(); ++j) {
      indices[j] = j;
    }
    return peak_shoebox_memory(bbox,
                               indices.const_ref(),
                               frame0,
                               frame1,
                               flatten,
                               bytes_per_reflection,
                               compress);
  }

  /**
   * Wrapper class to allow python function to inherit
   */
  struct ExecutorWrapper : Executor, wrapper<Executor> {
    void process(int frame, af::reflection_table data) {
      this->get_override("process")(frame, data);
    }
  };

  BOOST_PYTHON_MODULE(dials_algorithms_integration_integrator_ext) {
    class_<GroupList::Group>("Group", no_init)
      .def("index", &GroupList::Group::index)
      .def("nindex", &GroupList::Group::nindex)
      .def("expr", &GroupList::Group::expr)
      .def("nexpr", &GroupList::Group::nexpr)
      .def("frames", &GroupList::Group::frames)
      .def("nframes", &GroupList::Group::nframes);

    class_<GroupList>("GroupList")
      .def("__len__", &GroupList::size)
      .def("__getitem__", &GroupList::operator[], return_internal_reference<>());

    class_<JobList::Job>("Job", no_init)
      .def("index", &JobList::Job::index)
      .def("expr", &JobList::Job::expr)
      .def("nexpr", &JobList::Job::nexpr)
      .def("frames", &JobList::Job::frames)
      .def("nframes", &JobList::Job::nframes);

    class_<JobList>("JobList")
      .def(init<tiny<int, 2>, const af::const_ref<tiny<int, 2> >&>())
      .def("add", &JobList::add)
      .def("__len__", &JobList::size)
      .def("__getitem__", &JobList::operator[], return_internal_reference<>())
      .def("split", &job_list_split)
      .def("shoebox_memory",
           &job_list_shoebox_memory,
           (arg("data"),
            arg("flatten"),
            arg("bytes_per_reflection") = 0,
            arg("compress") = false));

    class_<ReflectionManager>("ReflectionManager", no_init)
      .def(init<const JobList&, af::reflection_table>((arg("jobs"), arg("data"))))
      .def("__len__", &ReflectionManager::size)
      .def("finished", &ReflectionManager::finished)
      .def("accumulate", &ReflectionManager::accumulate)
      .def("split", &ReflectionManager::split)
      .def("job", &ReflectionManager::job, return_internal_reference<>())
      .def("data", &ReflectionManager::data)
      .def("num_reflections", &ReflectionManager::num_reflections);

    class_<ReflectionManagerPerImage>("ReflectionManagerPerImage", no_init)
      .def(init<int2, af::reflection_table>((arg("frames"), arg("data"))))
      .def("__len__", &ReflectionManagerPerImage::size)
      .def("finished", &ReflectionManagerPerImage::finished)
      .def("accumulate", &ReflectionManagerPerImage::accumulate)
      .def("split", &ReflectionManagerPerImage::split)
      .def("frames", &ReflectionManagerPerImage::frames)
      .def("data", &ReflectionManagerPerImage::data)
      .def("num_reflections", &ReflectionManagerPerImage::num_reflections);

    class_<ExecutorWrapper, boost::noncopyable>("Executor")
      .def("process", pure_virtual(&Executor::process))
      .enable_pickling();

    class_<ShoeboxProcessor>("ShoeboxProcessor", no_init)
      .def(init<af::reflection_table, std::size_t, int, int, bool, bool>(
        (arg("data"),
         arg("npanels"),
         arg("frame0"),
         arg("frame1"),
         arg("save"),
         arg("compress") = false)))
      .def("next", &ShoeboxProcessor::next<double>)
      .def("next", &ShoeboxProcessor::next<int>)
      .def("next_data_only", &ShoeboxProcessor::next_data_only<double>)
      .def("next_data_only", &ShoeboxProcessor::next_data_only<int>)
      .def("frame0", &ShoeboxProcessor::frame0)
      .def("frame1", &ShoeboxProcessor::frame1)
      .def("frame", &ShoeboxProcessor::frame)
      .def("nframes", &ShoeboxProcessor::nframes)
      .def("npanels", &ShoeboxProcessor::npanels)
      .def("finished", &ShoeboxProcessor::finished)
      .def("extract_time", &ShoeboxProcessor::extract_time)
      .def("process_time", &ShoeboxProcessor::process_time)
      .def("compressed", &ShoeboxProcessor::compressed)
      .def("max_compressed_bytes", &ShoeboxProcessor::max_compressed_bytes)
      .def("set_trusted_range", &ShoeboxProcessor::set_trusted_range)
      .def("set_gain_pedestal", &ShoeboxProcessor::set_gain_pedestal);

    def("max_memory_needed",
        &max_memory_needed,
        (arg("reflection table"),
         arg("frame0"),
         arg("frame1"),
         arg("flatten"),
         arg("bytes_per_reflection") = 0,
         arg("compress") = false));
  }

}}}  // namespace dials::algorithms::boost_python
