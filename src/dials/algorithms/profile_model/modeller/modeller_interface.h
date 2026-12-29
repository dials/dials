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
   * exp48: the work of ProfileModellerIface::fit_prepare(), finished by
   * fit_finish() once the reference profiles it needs are final
   */
  class ProfileFitPrepared {
  public:
    virtual ~ProfileFitPrepared() {}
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

    /**
     * exp48: whether the modeller supports integrating in one pass:
     * fit_prepare(), fit_finish(), fit_profiles(), profile_contributors()
     * and finalize_profile(). By default not.
     */
    virtual bool supports_fit_prepare() const {
      return false;
    }

    /**
     * exp48: the part of fit() that needs no reference profiles, done while
     * the reflections have their shoeboxes
     * @param reflections The reflections
     * @returns The prepared work
     */
    virtual std::shared_ptr<ProfileFitPrepared> fit_prepare(
      af::reflection_table reflections) const {
      throw DIALS_ERROR("fit_prepare is not supported");
    }

    /**
     * exp48: finish fit() with the reference profiles of this modeller,
     * which must be final for the profiles fit_profiles() lists; writes the
     * same results as fit() into the reflections fit_prepare() was given (the
     * shoeboxes are not used). Uses no reference counts of shared arrays, so
     * threads may call it on one modeller at once.
     * @param prepared The result of fit_prepare()
     * @param reflections The reflections
     * @returns Success for each reflection
     */
    virtual af::shared<bool> fit_finish(std::shared_ptr<ProfileFitPrepared> prepared,
                                        af::reflection_table reflections) const {
      throw DIALS_ERROR("fit_finish is not supported");
    }

    /**
     * exp48: the reference profiles fit_finish() needs for the prepared work
     */
    virtual af::shared<std::size_t> fit_profiles(
      std::shared_ptr<ProfileFitPrepared> prepared) const {
      throw DIALS_ERROR("fit_profiles is not supported");
    }

    /**
     * exp48: the reference profiles that modelling each reflection could add
     * to (whether or not it is used), as a list for each reflection given by
     * offsets into one array of profile indices
     * @param reflections The reflections
     * @param offsets The offsets of each reflection's list (size + 1)
     * @param profiles The profile indices
     */
    virtual void profile_contributors(af::reflection_table reflections,
                                      af::shared<std::size_t> offsets,
                                      af::shared<std::size_t> profiles) const {
      throw DIALS_ERROR("profile_contributors is not supported");
    }

    /**
     * exp48: finalize one profile, to which nothing more is to be added;
     * finalize() then finalizes the others
     */
    virtual void finalize_profile(std::size_t index) {
      throw DIALS_ERROR("finalize_profile is not supported");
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
