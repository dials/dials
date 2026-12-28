/*
 * modeller_interface.h
 *
 *  Copyright (C) 2013 Diamond Light Source
 *
 *  Author: James Parkhurst
 *
 *  This code is distributed under the BSD license, a copy of which is
 *  included in the root directory of this package.
 */

#ifndef DIALS_ALGORITHMS_PROFILE_MODEL_MODELLER_MODELLER_INTERFACE_H
#define DIALS_ALGORITHMS_PROFILE_MODEL_MODELLER_MODELLER_INTERFACE_H

#include <memory>
#include <dials/array_family/reflection_table.h>
#include <dials/error.h>

namespace dials { namespace algorithms {

  /**
   * The work of ProfileModellerIface::model_prepare(), to be added to a
   * modeller with model_accumulate()
   */
  class ProfileModellerPrepared {
  public:
    virtual ~ProfileModellerPrepared() {}
  };

  /**
   * The reflections themselves, for modellers that do all the work in
   * model_accumulate()
   */
  class ProfileModellerDeferred : public ProfileModellerPrepared {
  public:
    explicit ProfileModellerDeferred(af::reflection_table reflections_)
        : reflections(reflections_) {}

    af::reflection_table reflections;
  };

  /**
   * The interface for profile modellers
   */
  class ProfileModellerIface {
  public:
    typedef af::versa<double, af::c_grid<3> > data_type;
    typedef af::versa<bool, af::c_grid<3> > mask_type;
    typedef af::ref<double, af::c_grid<3> > data_reference;
    typedef af::ref<bool, af::c_grid<3> > mask_reference;
    typedef af::const_ref<double, af::c_grid<3> > data_const_reference;
    typedef af::const_ref<bool, af::c_grid<3> > mask_const_reference;
    typedef std::shared_ptr<ProfileModellerIface> pointer;

    virtual ~ProfileModellerIface() {}

    virtual void model(af::reflection_table) = 0;

    /**
     * The part of model() that treats each reflection on its own, which may
     * run on a copy of the modeller on another thread. It may set flags in
     * the reflections. model_accumulate() adds the result to the profiles,
     * in the order the reflections are to be added: preparing and then
     * accumulating each batch of reflections gives the same profiles as
     * model(). By default all the work is done in model_accumulate().
     * @param reflections The reflections
     * @returns The prepared work
     */
    virtual std::shared_ptr<ProfileModellerPrepared> model_prepare(
      af::reflection_table reflections) const {
      return std::make_shared<ProfileModellerDeferred>(reflections);
    }

    /**
     * Add the work of model_prepare() to the profiles
     * @param prepared The prepared work
     */
    virtual void model_accumulate(std::shared_ptr<ProfileModellerPrepared> prepared) {
      ProfileModellerDeferred* deferred =
        dynamic_cast<ProfileModellerDeferred*>(prepared.get());
      DIALS_ASSERT(deferred != NULL);
      model(deferred->reflections);
    }

    virtual void accumulate(std::shared_ptr<ProfileModellerIface>) = 0;

    virtual void finalize() = 0;

    virtual bool finalized() const = 0;

    virtual data_type data(std::size_t) const = 0;

    virtual mask_type mask(std::size_t) const = 0;

    virtual std::size_t size() const = 0;

    virtual af::shared<bool> fit(af::reflection_table) const = 0;

    virtual void validate(af::reflection_table) const = 0;

    virtual pointer copy() const = 0;
  };

}}  // namespace dials::algorithms

#endif  // DIALS_ALGORITHMS_PROFILE_MODEL_MODELLER_MODELLER_INTERFACE_H
