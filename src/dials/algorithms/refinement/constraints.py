from __future__ import annotations

import logging
import re
from collections import Counter
from functools import reduce

from libtbx.phil import parse
from scitbx import sparse
from scitbx.array_family import flex

from dials.algorithms.refinement import DialsRefineConfigError

logger = logging.getLogger(__name__)

# PHIL options for constraints
phil_str = """
constraints
  .help = "Parameter equal shift constraints to use in refinement."
  .expert_level = 2
  .multiple = True
{
  id = None
    .help = "Select only the specified experiments when looking up which "
            "parameterisations to apply the constraint to. If an identified "
            "parameterisation affects multiple experiments then the index "
            "of any one of those experiments suffices to identify that "
            "parameterisation. If None (the default) then constraints will be "
            "applied to all parameterisations of this type."
    .type = ints(value_min=0)

  parameter = None
    .type = str
    .help = "Identify which parameter of each parameterisation to constrain by "
            "a (partial) parameter name to match. Model name prefixes such as "
            "'Detector1' will be ignored as parameterisations are already "
            "identified by experiment id"
}
"""

phil_scope = parse(phil_str)


class EqualShiftConstraint:
    """A single constraint between parameters of the same type in different
    parameterisations"""

    def __init__(self, indices, parameter_vector):
        self.indices = indices
        parameter_vector = flex.double(parameter_vector)
        self.constrained_value = flex.mean(parameter_vector.select(indices))
        self._shifts = parameter_vector.select(indices) - self.constrained_value

    def set_constrained_value(self, val):
        self.constrained_value = val

    def get_expanded_values(self):
        return self.constrained_value + self._shifts


class ConstraintManager:
    def __init__(self, constraints, n_full_params, param_names=None):
        self._constraints = [e for e in constraints if e is not None]

        # constraints should be a list of EqualShiftConstraint objects
        assert len(self._constraints) > 0

        self._n_full_params = n_full_params
        full_idx = flex.size_t_range(n_full_params)
        self._constrained_gps = [c.indices for c in self._constraints]
        self._constrained_idx = flex.size_t(
            [i for c in self._constrained_gps for i in c]
        )
        dup_indices = sorted(
            i for i, n in Counter(self._constrained_idx).items() if n > 1
        )
        if dup_indices:
            if param_names is not None:
                dup_desc = ", ".join(param_names[i] for i in dup_indices)
            else:
                dup_desc = ", ".join(str(i) for i in dup_indices)
            raise DialsRefineConfigError(
                f"Multiple constraints cannot share the same parameter ({dup_desc})"
            )
        keep = flex.bool(self._n_full_params, True)
        keep.set_selected(self._constrained_idx, False)
        self._unconstrained_idx = full_idx.select(keep)
        self._n_unconstrained_params = len(self._unconstrained_idx)

    def get_constrained_parameter_indices(self):
        return [c.indices for c in self._constraints]

    def constrain_parameters(self, x):
        assert len(x) == self._n_full_params

        constrained_vals = flex.double([c.constrained_value for c in self._constraints])

        # select unconstrained parameters only
        unconstrained_x = x.select(self._unconstrained_idx)

        constrained_x = flex.double.concatenate(unconstrained_x, constrained_vals)

        return constrained_x

    def expand_parameters(self, constrained_x):
        unconstrained_part = constrained_x[0 : self._n_unconstrained_params]
        constrained_part = constrained_x[self._n_unconstrained_params :]

        # update constrained parameter values
        for v, c in zip(constrained_part, self._constraints):
            c.set_constrained_value(v)

        expanded = flex.double(
            [v for c in self._constraints for v in c.get_expanded_values()]
        )

        full_x = flex.double(self._n_full_params)
        full_x.set_selected(self._unconstrained_idx, unconstrained_part)
        full_x.set_selected(self._constrained_idx, expanded)

        return full_x

    def constrain_jacobian(self, jacobian):
        if isinstance(jacobian, sparse.matrix):
            return self._constrain_sparse_jacobian(jacobian)
        return self._constrain_dense_jacobian(jacobian)

    def _constrain_dense_jacobian(self, jacobian):
        # set up result matrix
        nrow = jacobian.all()[0]
        ncol = self._n_unconstrained_params + len(self._constraints)
        constrained_jacobian = flex.double(flex.grid(nrow, ncol))

        # create constrained columns
        constr_block = flex.double(flex.grid(nrow, len(self._constraints)))
        for i, gp in enumerate(self._constrained_gps):
            cols = [jacobian.matrix_copy_column(j) for j in gp]
            sum_col = reduce(lambda x, y: x + y, cols)
            constr_block.matrix_paste_column_in_place(sum_col, i)

        # copy unconstrained columns into the result
        for i, j in enumerate(self._unconstrained_idx):
            col = jacobian.matrix_copy_column(j)
            constrained_jacobian.matrix_paste_column_in_place(col, i)

        # copy the constrained block into the result
        constrained_jacobian.matrix_paste_block_in_place(
            constr_block, 0, self._n_unconstrained_params
        )

        return constrained_jacobian

    def _constrain_sparse_jacobian(self, jacobian):
        # select unconstrained columns only
        unconstr_block = jacobian.select_columns(self._unconstrained_idx)

        # create constrained columns
        constr_block = sparse.matrix(jacobian.n_rows, len(self._constraints))

        for i, (gp, c) in enumerate(zip(self._constrained_gps, constr_block.cols())):
            # this copies, so c is no longer the matrix column but a new vector
            for j in gp:
                c += jacobian.col(j)
            # so assign back into the matrix directly
            constr_block[:, i] = c

        # construct the constrained Jacobian
        constrained_jacobian = sparse.matrix(
            jacobian.n_rows, unconstr_block.n_cols + constr_block.n_cols
        )
        constrained_jacobian.assign_block(unconstr_block, 0, 0)
        constrained_jacobian.assign_block(constr_block, 0, unconstr_block.n_cols)

        return constrained_jacobian

    def constrain_gradient_vector(self, grad):
        # extract unconstrained gradients into the result
        result = list(flex.double(grad).select(self._unconstrained_idx))

        # append constrained gradients
        for gp in self._constrained_gps:
            vals = [grad[j] for j in gp]
            result.append(sum(vals))

        return result

    def constrain_parameter_names(self, names):
        assert len(names) == self._n_full_params
        result = [names[i] for i in self._unconstrained_idx]
        for gp in self._constrained_gps:
            result.append("+".join(names[i] for i in gp))
        return result


# Retained for backwards compatibility; ConstraintManager handles both matrix types
SparseConstraintManager = ConstraintManager


class ConstraintManagerFactory:
    """Build equal shift constraints as requested in params and package into
    a constraints manager to be linked to the Refinery"""

    def __init__(self, refinement_phil, pred_param, sparse=False):
        # Note: `sparse` is ignored (retained for API compatibility); dense/sparse
        # dispatch happens automatically in ConstraintManager.constrain_jacobian.
        self._params = refinement_phil
        self._pred_param = pred_param

    def build_constraint(self, constraint_scope, parameterisation, model_type):
        """Create a constraint for a single parameter specified by
        constraint_scope"""

        if not constraint_scope.parameter:
            raise DialsRefineConfigError("Constraint parameter name must be specified")

        exp_ids = constraint_scope.id
        if exp_ids is None:
            # get one experiment id for each parameterisation to apply to all
            exp_ids = [e.get_experiment_ids()[0] for e in parameterisation]

        # find which parameterisations are involved
        prefixes = []
        for p in parameterisation:
            if hasattr(p, "num_samples"):
                raise DialsRefineConfigError(
                    "Constraints cannot be created between scan-varying "
                    "parameterisations."
                )
            for j in p.get_experiment_ids():
                if j in exp_ids:
                    prefixes.append(p.model_identifier)
                    break
        if not prefixes:
            logger.warning(
                "Constraint on %s: no free %s parameterisation matches experiment id(s) %s",
                constraint_scope.parameter,
                model_type,
                exp_ids,
            )
            return None
        logger.debug(
            "\nSelection of experiments by id has identified the following "
            "models to link by constraints:\n  " + "\n  ".join(prefixes)
        )

        # ignore model name prefixes
        patt1 = re.compile("^" + model_type + "[0-9]+")
        pname = patt1.sub("", constraint_scope.parameter)

        # Use a regex to find the parameters to constrain from a list of all the
        # parameter names. There are multiple parts to this. The first part
        # identifies the relevant model type and parameterisation ordinal index,
        # accepting those that were chosen according to the supplied experiment
        # ids. The next part allows for additional text, like 'Group1' that may
        # be used by a multi-panel detector parameterisation. Then the parameter
        # name itself, like 'Dist'.
        patt2 = re.compile(
            "^(" + "|".join(prefixes) + r"){1}(?![0-9])(\w*" + pname + ")$"
        )
        indices = [j for j, s in enumerate(self._all_names) if patt2.match(s)]
        if len(indices) < 2:
            logger.warning(
                "Constraint on %s (%s, experiment id(s) %s) matched %d free parameter(s); "
                "at least two are required",
                constraint_scope.parameter,
                model_type,
                exp_ids,
                len(indices),
            )
            return None
        logger.debug(
            "The following parameters will be constrained "
            "to enforce equal shifts at each step of refinement:\n  "
            + "\n  ".join([self._all_names[k] for k in indices])
        )

        return EqualShiftConstraint(indices, self._all_vals)

    def __call__(self):
        # shorten options path
        options = self._params.refinement.parameterisation

        # shorten options paths further for individual parameterisation types
        detector_c = options.detector.constraints
        beam_c = options.beam.constraints
        orientation_c = options.crystal.orientation.constraints
        cell_c = options.crystal.unit_cell.constraints
        goniometer_c = options.goniometer.constraints

        # full parameter names and values
        self._all_names = self._pred_param.get_param_names()
        self._all_vals = self._pred_param.get_param_vals()

        # quit early if there are no constraints to apply
        n_constraints = sum(
            len(e) for e in [detector_c, beam_c, orientation_c, cell_c, goniometer_c]
        )
        if n_constraints == 0:
            return None

        logger.debug("\nConfiguring constraints")

        # list of constraint objects to build up
        constraints = []

        detector_p = self._pred_param.get_detector_parameterisations()
        beam_p = self._pred_param.get_beam_parameterisations()
        orientation_p = self._pred_param.get_crystal_orientation_parameterisations()
        cell_p = self._pred_param.get_crystal_unit_cell_parameterisations()
        goniometer_p = self._pred_param.get_goniometer_parameterisations()

        for constr in detector_c:
            constraints.append(self.build_constraint(constr, detector_p, "Detector"))
        for constr in beam_c:
            constraints.append(self.build_constraint(constr, beam_p, "Beam"))
        for constr in orientation_c:
            constraints.append(self.build_constraint(constr, orientation_p, "Crystal"))
        for constr in cell_c:
            constraints.append(self.build_constraint(constr, cell_p, "Crystal"))
        for constr in goniometer_c:
            constraints.append(
                self.build_constraint(constr, goniometer_p, "Goniometer")
            )

        constraints = [c for c in constraints if c is not None]
        if len(constraints) == 0:
            return None

        # return constraints manager
        return ConstraintManager(
            constraints, len(self._all_vals), param_names=self._all_names
        )
