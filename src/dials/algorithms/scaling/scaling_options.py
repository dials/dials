"""
Phil scope of options for scaling.
"""

from __future__ import annotations

import iotbx.phil

phil_scope = iotbx.phil.parse(
    """
  anomalous = False
    .type = bool
    .help = "Separate anomalous pairs in scaling and error model optimisation."
    .expert_level=0
  overwrite_existing_models = False
    .type = bool
    .help = "If True, create new scaling models for all datasets"
    .expert_level = 0
  reflection_selection {
    method = quasi_random intensity_ranges use_all random *auto
      .type = choice
      .help = "Method to use when choosing a reflection subset for scaling model"
              "minimisation. The auto option chooses intensity_ranges for still shot"
              "data and quasi_random for rotation data."
              "The quasi_random option randomly selects reflections groups"
              "within a dataset, and also selects groups which have good"
              "connectedness across datasets for multi-dataset cases. The random"
              "option selects reflection groups randomly for both single"
              "and multi dataset scaling, so for a single dataset"
              "quasi_random == random."
              "The intensity_ranges option uses the E2_range, Isigma_range and"
              "d_range options to the subset of reflections"
              "The use_all option uses all suitable reflections, which may be"
              "slow for large datasets."
    random {
      multi_dataset {
        Isigma_cutoff = 1.0
          .type = float
          .help = "Minimum average I/sigma of reflection groups to use when"
                  "selecting random reflections for minimisation."
      }
      min_groups = 2000
        .type = int
        .help = "The minimum number of symmetry groups to use during"
                "minimisation."
        .expert_level=1
      min_reflections = 50000
        .type = int
        .help = "The minimum number of reflections to use during minimisation."
        .expert_level=1
    }
    best_unit_cell = None
      .type = unit_cell
      .help = "Best unit cell value, to use when performing resolution cutting"
              "and merging statistics. If None, the median cell will be used."
    E2_range = 0.8, 5.0
      .type = floats(size=2)
      .help = "Minimum and maximum normalised E^2 value to used to select a"
              "subset of reflections for minimisation."
      .expert_level = 1
    Isigma_range = 2.0, 0.0
      .type = floats(size=2)
      .help = "Minimum and maximum I/sigma values used to select a subset of"
              "reflections for minimisation. A value of 0.0 for the maximum"
              "indicates that no upper limit should be applied."
      .expert_level = 1
    d_range = None
      .type = floats(size=2)
      .help = "Minimum and maximum d-values used to select a subset of"
              "reflections for minimisation."
      .expert_level = 1
    min_partiality = 0.25
      .type = float
      .help = "Minimum partiality to use when selecting reflections to use"
              "to determine the scaling model and error model."
      .expert_level = 2
    intensity_choice = profile sum *combine
      .alias = intensity
      .type = choice
      .help = "Option to choose from profile fitted or summation intensities, or
               an optimised combination of profile/sum."
      .expert_level = 1
    combine.Imid = None
      .type = floats
      .help = "A list of values to try for the midpoint, for profile/sum combination
               calculation: the value with the lowest Rmeas will be chosen.
               0 and 1 are special values that can be supplied to include profile
               and sum respectively in the comparison."
      .expert_level = 2
    combine.joint_analysis = True
      .type = bool
      .help = "Option of whether to do intensity combination optimisation
              separately (i.e. different Imid per dataset) or joint for
              multiple datasets"
      .expert_level = 2
  }
  weighting {
    weighting_scheme = *invvar
      .type = choice
      .help = "Weighting scheme used during Ih calculation. Weighting schemes
              other than invvar and unity may trigger iterative reweighting
              during minimisation, which may be unstable for certain minimisation
              engines (LBFGS)."
      .expert_level = 2
    error_model {
      include scope dials.algorithms.scaling.error_model.error_model.phil_scope
    }
  }
  cut_data {
    d_min = None
      .type = float
      .help = "Option to apply a high resolution cutoff for the dataset (i.e."
              "the chosen reflections have d > d_min)."
              "Setting d_min=auto will apply a cutoff at the end of scaling based"
              "on the estimated resolution limit determined from the merging"
              "statistics, determined as the resolution value at which a fit of"
              "a tanh curve to CC1/2 vs resolution crosses 0.3."
      .expert_level = 1
    d_max = None
      .type = float
      .help = "Option to apply a low resolution cutoff for the dataset (i.e.
               the chosen reflections have d < d_max)."
      .expert_level = 1
    partiality_cutoff = 0.25
      .type = float
      .help = "Value below which reflections are removed from the dataset due
               to low partiality."
      .expert_level = 1
    min_isigi = -5
      .type = float
      .help = "Value below which reflections are removed from the dataset due"
              "to low I/sigI in either profile or summation intensity estimates"
      .expert_level = 1
    small_scale_cutoff = auto
      .type = float
      .help = "After scaling, remove reflections with scale factors below this"
              "value, in order to avoid reflections with negative scale factors,"
              "and to avoid reflections being greatly scaled when model parameters"
              "refine to very low values. Defaults to 0.001, except when scaling"
              "against a target, where an assessment is made based on the relative"
              "scale of intensities."
      .expert_level = 3
  }
  scaling_options {
    check_consistent_indexing = False
      .type = bool
      .help = "If True, run dials.cosym on all data in the data preparation"
              "step, to ensure consistent indexing."
    target_cycle = True
      .type = bool
      .help = "Option to turn of initial round of targeted scaling
               if some datasets are already scaled."
      .expert_level = 2
    only_target = False
      .type = bool
      .help = "Option to only do targeted scaling if some datasets
               are already scaled."
      .expert_level = 2
    only_save_targeted = True
      .type = bool
      .help = "If only_target is true, this option to change whether the dataset
              that is being scaled will be saved on its own, or combined with the
              already scaled dataset."
      .expert_level = 2
    target_model = None
      .type = path
      .help = "Path to cif or pdb file to use to calculate target intensities for"
              "scaling."
              "Deprecated, please use the reference= option instead."
      .expert_level = 2
    target_mtz = None
      .type = path
      .help = "Path to merged mtz file to use as a target for scaling."
              "Deprecated, please use the reference= option instead."
      .expert_level = 2
    reference = None
      .type = path
      .help = "Path to a file to use as a reference for scaling. This can be a"
              "data file containing intensities/amplitudes (.mtz or .cif), or a"
              "model file containing a structure that can be used to calculate"
              "intensities (.cif or .pdb)".
      .expert_level = 2
    include scope dials.util.reference.reference_phil_str
    reference_model {
      mtz_labels = None
        .type = strings
        .help = "Optional MTZ column label(s) to extract reference intensities"
                "or model structure factors from when reference is an MTZ file"
                "(e.g. 'FC_ALL_LS,PHIC_ALL_LS' or 'FMODEL,PHIFMODEL')."
        .expert_level = 2
      sigma_a_weighting = True
        .type = bool
        .help = "When scaling against calculated model intensities (which lack"
                "experimental sigmas), empirically estimate resolution-dependent"
                "model-error variances (analogous to Read sigma_A uncertainty)"
                "and include them in target scaling weights and targeted outlier"
                "rejection."
        .expert_level = 2
      min_fractional_error = 0.05
        .type = float(value_min=0.0)
        .help = "Minimum fractional intensity uncertainty assumed for calculated"
                "model intensities during sigma_A variance estimation."
        .expert_level = 3
      exclude_free_set = *auto True False
        .type = choice
        .help = "Exclude crystallographic FreeR test-set reflections from the"
                "target reference table during targeted scaling so R_free remains"
                "independent of the reference model. Smooth scaling models are"
                "still expanded to all reflections after minimisation. 'auto'"
                "excludes FreeR reflections whenever free_set_file is provided"
                "or when scaling against calculated model intensities."
        .expert_level = 2
      free_set_file = None
        .type = path
        .help = "Optional MTZ or mmCIF reflection file containing FreeR flags to"
                "exclude from the target reference table when scaling against a"
                "reference model or datafile."
        .expert_level = 2
      free_set_value = 0
        .type = int
        .help = "Integer flag value identifying the free test set in FreeR_flag"
                "(default 0, standard CCP4 convention)."
        .expert_level = 3
    }
    targeted_outlier_rejection = *auto both internal target none
      .type = choice
      .help = "Outlier rejection strategy when scaling against a target/reference."
              "Comparing individual reflection observations against model-calculated"
              "intensities at a low z-score cutoff ('target') can introduce selection"
              "bias against unmodelled features (such as bound ligands), whereas"
              "purely internal symmetry rejection ('internal') misses positive"
              "overlap spikes in low-multiplicity groups. 'both' takes the union of"
              "internal symmetry rejection (at outlier_zmax) and target-based"
              "rejection (at targeted_outlier_zmax). 'auto' resolves to 'both' for"
              "rotation sweeps and 'target' when all datasets are stills."
      .expert_level = 2
    targeted_outlier_zmax = 10.0
      .type = float(value_min=3.0)
      .help = "Cutoff z-score value for the target-comparison pass when"
              "targeted_outlier_rejection is 'both' (or 'auto' on rotation"
              "sweeps). Explicit 'target' mode continues to use outlier_zmax."
      .expert_level = 2
    nproc = 1
      .type = int(value_min=1)
      .help = "Number of blocks to divide the data into for minimisation.
              This also sets the number of processes to use if the option is
              available."
      .expert_level = 2
    use_free_set = False
      .type = bool
      .help = "Option to use a free set during scaling to check for overbiasing.
              This free set is used to calculate an RMSD, which is shown alongisde
              the 'working' RMSD during refinement, but is not currently used
              to terminate refinement or make any choices on the model."
      .expert_level = 2
    free_set_percentage = 10.0
      .type = float
      .help = "Percentage of symmetry equivalent groups to use for the free set,
              if use_free_set is True."
      .expert_level = 2
    free_set_offset = 0
      .type = int
      .help = "Offset for choosing unique groups for the free set from the whole
               set of unique groups."
      .expert_level = 2
    full_matrix = auto
      .type = bool
      .help = "Use GN/LM refinement round used to determine error estimates on scale factors."
              "This can be computationally expensive. The auto value is False for still-shot"
              "data or if there are more than 10 datasets."
      .expert_level = 2
    outlier_rejection = *standard simple
      .type = choice
      .help = "Choice of outlier rejection routine. Standard may take a
        significant amount of time to run for large datasets or high
        multiplicities, whereas simple should be quick for these datasets."
      .expert_level = 1
    outlier_zmax = 6.0
      .type = float(value_min=3.0)
      .help = "Cutoff z-score value for identifying outliers based on their
               normalised deviation within the group of equivalent reflections"
      .expert_level = 1
    emax = 10
      .type = float(value_min = 0)
      .help = "Reject reflections with normalised intensities E^2 > emax^2"
      .expert_level = 2
  }
  """,
    process_includes=True,
)
