/*
 * multi_experiment_modeller.h
 *
 *  Copyright (C) 2013 Diamond Light Source
 *
 *  Author: James Parkhurst
 *
 *  This code is distributed under the BSD license, a copy of which is
 *  included in the root directory of this package.
 */

#ifndef DIALS_ALGORITHMS_PROFILE_MODEL_MODELLER_MULTI_EXPERIMENT_MODELLER_H
#define DIALS_ALGORITHMS_PROFILE_MODEL_MODELLER_MULTI_EXPERIMENT_MODELLER_H

#include <vector>
#include <numeric>
#include <dials/array_family/reflection_table.h>
#include <dials/array_family/boost_python/reflection_table_suite.h>
#include <dxtbx/array_family/flex_table_suite.h>
#include <dials/algorithms/profile_model/modeller/modeller_interface.h>

namespace dials { namespace algorithms {

  /**
   * A class to compute reference profiles for each experiment.
   */
  class MultiExpProfileModeller {
  public:
    typedef ProfileModellerIface::pointer modeller_pointer;

    /**
     * Initialize the multi experiment profile modeller
     */
    MultiExpProfileModeller() {}

    /**
     * Add a profile modeller
     * @param modeller The profile modeller
     */
    void add(modeller_pointer modeller) {
      DIALS_ASSERT(modeller != NULL);
      modellers_.push_back(modeller);
    }

    /**
     * Get the modeller for a particular index
     * @param index The index
     * @return The modeller
     */
    modeller_pointer operator[](std::size_t index) const {
      DIALS_ASSERT(index < modellers_.size());
      return modellers_[index];
    }

    /**
     * The work of model_prepare() for each experiment's reflections
     */
    class Prepared {
    public:
      af::reflection_table reflections;
      std::vector<af::shared<std::size_t> > indices;
      std::vector<af::reflection_table> subsets;
      std::vector<std::shared_ptr<ProfileModellerPrepared> > prepared;
    };

    /**
     * Model the reflections
     * @param reflections The reflection table
     */
    void model(af::reflection_table reflections) {
      model_accumulate(model_prepare(reflections));
    }

    /**
     * Prepare each experiment's reflections with its modeller's
     * model_prepare(); see ProfileModellerIface
     * @param reflections The reflection table
     * @returns The prepared work
     */
    std::shared_ptr<Prepared> model_prepare(af::reflection_table reflections) const {
      using dials::af::boost_python::reflection_table_suite::select_rows_index;
      using dxtbx::af::flex_table_suite::set_selected_rows_index;

      // Check some stuff
      DIALS_ASSERT(size() > 0);
      DIALS_ASSERT(reflections.size() > 0);
      DIALS_ASSERT(reflections.contains("id"));

      // Get the experiment id
      af::const_ref<int> id = reflections["id"];

      // The indices of each experiment's reflections, in order
      std::shared_ptr<Prepared> result = std::make_shared<Prepared>();
      result->reflections = reflections;
      std::vector<std::size_t> num(size(), 0);
      for (std::size_t i = 0; i < id.size(); ++i) {
        DIALS_ASSERT(id[i] >= 0);
        DIALS_ASSERT(id[i] < num.size());
        num[id[i]]++;
      }
      result->indices.resize(size());
      for (std::size_t i = 0; i < size(); ++i) {
        result->indices[i].reserve(num[i]);
      }
      for (std::size_t i = 0; i < id.size(); ++i) {
        result->indices[id[i]].push_back(i);
      }

      // Prepare the reflections of each experiment that has any
      result->subsets.resize(size());
      result->prepared.resize(size());
      for (std::size_t i = 0; i < modellers_.size(); ++i) {
        DIALS_ASSERT(result->indices[i].size() == num[i]);
        if (num[i] > 0) {
          af::const_ref<std::size_t> ind = result->indices[i].const_ref();
          af::reflection_table subset = select_rows_index(reflections, ind);
          DIALS_ASSERT(modellers_[i] != NULL);
          result->prepared[i] = modellers_[i]->model_prepare(subset);
          set_selected_rows_index(reflections, ind, subset);
          result->subsets[i] = subset;
        }
      }
      return result;
    }

    /**
     * Add the work of model_prepare() to each experiment's profiles
     * @param prepared The prepared work
     */
    void model_accumulate(std::shared_ptr<Prepared> prepared) {
      using dxtbx::af::flex_table_suite::set_selected_rows_index;
      DIALS_ASSERT(prepared != NULL);
      DIALS_ASSERT(prepared->prepared.size() == modellers_.size());
      for (std::size_t i = 0; i < modellers_.size(); ++i) {
        if (prepared->prepared[i] != NULL) {
          modellers_[i]->model_accumulate(prepared->prepared[i]);
          // A modeller may set flags here too
          set_selected_rows_index(prepared->reflections,
                                  prepared->indices[i].const_ref(),
                                  prepared->subsets[i]);
        }
      }
    }

    /**
     * Do the profile fitting
     * @param reflections
     */
    af::shared<bool> fit(af::reflection_table reflections) const {
      using dials::af::boost_python::reflection_table_suite::select_rows_index;
      using dxtbx::af::flex_table_suite::set_selected_rows_index;

      // Check some stuff
      DIALS_ASSERT(size() > 0);
      DIALS_ASSERT(reflections.size() > 0);
      DIALS_ASSERT(reflections.contains("id"));

      // Get the experiment id
      af::const_ref<int> id = reflections["id"];

      // Compute the number of reflections for each experiment
      std::vector<std::size_t> num1(size(), 0);
      for (std::size_t i = 0; i < id.size(); ++i) {
        DIALS_ASSERT(id[i] >= 0);
        DIALS_ASSERT(id[i] < num1.size());
        num1[id[i]]++;
      }

      // Compute the offset array
      std::vector<std::size_t> offset(1, 0);
      std::partial_sum(num1.begin(), num1.end(), std::back_inserter(offset));
      DIALS_ASSERT(offset.size() == num1.size() + 1);
      DIALS_ASSERT(offset.back() == id.size());

      // Compute the indices
      std::vector<std::size_t> indices(id.size());
      std::vector<std::size_t> num2(num1.size(), 0);
      for (std::size_t i = 0; i < id.size(); ++i) {
        DIALS_ASSERT(id[i] < num1.size());
        std::size_t o1 = offset[id[i]];
        std::size_t o2 = offset[id[i] + 1];
        std::size_t n1 = num1[id[i]];
        std::size_t n2 = num2[id[i]];
        std::size_t j = o1 + n2;
        DIALS_ASSERT(j < o2);
        DIALS_ASSERT(n2 < n1);
        indices[j] = i;
        num2[id[i]]++;
      }

      // Check we've assigned everything
      for (std::size_t i = 0; i < num1.size(); ++i) {
        DIALS_ASSERT(num1[i] == num2[i]);
      }

      // Process all the reflections
      af::shared<bool> success(reflections.size(), false);
      for (std::size_t i = 0; i < modellers_.size(); ++i) {
        // Get the indices
        std::size_t o1 = offset[i];
        std::size_t o2 = offset[i + 1];
        DIALS_ASSERT(o2 <= indices.size());
        DIALS_ASSERT(o1 <= o2);
        std::size_t n = o2 - o1;

        // If there are any reflections, do the fitting
        if (n > 0) {
          af::const_ref<std::size_t> ind(&indices[o1], n);
          af::reflection_table subset = select_rows_index(reflections, ind);
          af::shared<bool> subset_success = modellers_[i]->fit(subset);
          set_selected_rows_index(reflections, ind, subset);
          for (std::size_t j = 0; j < ind.size(); ++j) {
            success[ind[j]] = subset_success[j];
          }
        }
      }

      // Return success
      return success;
    }

    /**
     * Do the profile validation
     * @param reflections
     */
    void validate(af::reflection_table reflections) const {
      using dials::af::boost_python::reflection_table_suite::select_rows_index;
      using dxtbx::af::flex_table_suite::set_selected_rows_index;

      // Check some stuff
      DIALS_ASSERT(size() > 0);
      DIALS_ASSERT(reflections.size() > 0);
      DIALS_ASSERT(reflections.contains("id"));

      // Get the experiment id
      af::const_ref<int> id = reflections["id"];

      // Compute the number of reflections for each experiment
      std::vector<std::size_t> num1(size(), 0);
      for (std::size_t i = 0; i < id.size(); ++i) {
        DIALS_ASSERT(id[i] >= 0);
        DIALS_ASSERT(id[i] < num1.size());
        num1[id[i]]++;
      }

      // Compute the offset array
      std::vector<std::size_t> offset(1, 0);
      std::partial_sum(num1.begin(), num1.end(), std::back_inserter(offset));
      DIALS_ASSERT(offset.size() == num1.size() + 1);
      DIALS_ASSERT(offset.back() == id.size());

      // Compute the indices
      std::vector<std::size_t> indices(id.size());
      std::vector<std::size_t> num2(num1.size(), 0);
      for (std::size_t i = 0; i < id.size(); ++i) {
        DIALS_ASSERT(id[i] < num1.size());
        std::size_t o1 = offset[id[i]];
        std::size_t o2 = offset[id[i] + 1];
        std::size_t n1 = num1[id[i]];
        std::size_t n2 = num2[id[i]];
        std::size_t j = o1 + n2;
        DIALS_ASSERT(j < o2);
        DIALS_ASSERT(n2 < n1);
        indices[j] = i;
        num2[id[i]]++;
      }

      // Check we've assigned everything
      for (std::size_t i = 0; i < num1.size(); ++i) {
        DIALS_ASSERT(num1[i] == num2[i]);
      }

      // Process all the reflections
      for (std::size_t i = 0; i < modellers_.size(); ++i) {
        // Get the indices
        std::size_t o1 = offset[i];
        std::size_t o2 = offset[i + 1];
        DIALS_ASSERT(o2 <= indices.size());
        DIALS_ASSERT(o1 < o2);
        std::size_t n = o2 - o1;

        // The indices
        af::const_ref<std::size_t> ind(&indices[o1], n);

        // Get the reflections
        af::reflection_table subset = select_rows_index(reflections, ind);

        // Do the fitting
        modellers_[i]->validate(subset);

        // Set any results
        set_selected_rows_index(reflections, ind, subset);
      }
    }

    /**
     * Add the profiles from another modeller
     * @param other The other modeller
     */
    void accumulate(const MultiExpProfileModeller& other) {
      DIALS_ASSERT(size() == other.size());
      for (std::size_t i = 0; i < size(); ++i) {
        modellers_[i]->accumulate(other.modellers_[i]);
      }
    }

    /**
     * Finalize the profiles
     */
    void finalize() {
      for (std::size_t i = 0; i < modellers_.size(); ++i) {
        modellers_[i]->finalize();
      }
    }

    /**
     * @return Is the model finalized
     */
    bool finalized() const {
      bool result = false;
      for (std::size_t i = 0; i < modellers_.size(); ++i) {
        if (modellers_[i]->finalized()) {
          result = true;
          break;
        }
      }
      return result;
    }

    /**
     * @return the number of modllers.
     */
    std::size_t size() const {
      return modellers_.size();
    }

    /**
     * Do a deep copy
     */
    MultiExpProfileModeller copy() const {
      MultiExpProfileModeller result;
      for (std::size_t i = 0; i < modellers_.size(); ++i) {
        result.modellers_.push_back(modellers_[i]->copy());
      }
      return result;
    }

  private:
    std::vector<modeller_pointer> modellers_;
  };

}}  // namespace dials::algorithms

#endif  // DIALS_ALGORITHMS_PROFILE_MODEL_MODELLER_MULTI_EXPERIMENT_MODELLER_H
