from __future__ import annotations

import itertools
import os
import weakref

import dials.util.mp
from dials.array_family import flex

# exp48: pristine copies of each modeller set, made in the parent before any
# worker forks, keyed by a token. A forked worker sends back only the state of
# the per-experiment modellers it filled; the parent rebuilds the rest from
# the template. Pickling every modeller in full (with its beam, detector,
# goniometer and scan, rebuilt by the constructor) cost the 6NKQ parent 21 s
# of serial unpickling between the integrate phases (168 results, 7 sweeps).
_TEMPLATES = {}
_TOKENS = itertools.count()


def _rebuild_from_template(token, states):
    template = _TEMPLATES[token]
    modellers = [m.copy() for m in template]
    for fold, fold_states in zip(modellers, states):
        for i, state in fold_states:
            fold[i].__setstate__(state)
    result = ValidatedMultiExpProfileModeller.__new__(ValidatedMultiExpProfileModeller)
    result.modellers = modellers
    result.finalized_modeller = None
    result._template_token = token
    return result


class ValidatedMultiExpProfileModeller:
    """
    A class to wrap profile modeller for validation
    """

    def __init__(self, modellers):
        """
        Init the list of MultiExpProfileModeller modellers
        """
        self.modellers = modellers
        self.finalized_modeller = None
        self._template_token = None
        if not os.environ.get("EXP48_FULL_MODELLER_PICKLE"):
            try:
                template = [m.copy() for m in modellers]
            except Exception:
                template = None
            if template is not None:
                token = (os.getpid(), next(_TOKENS))
                _TEMPLATES[token] = template
                self._template_token = token
                weakref.finalize(self, _TEMPLATES.pop, token, None)

    def _compact_states(self):
        """The state of each per-experiment modeller that holds reflections,
        or None if this object cannot be sent against its template."""
        token = getattr(self, "_template_token", None)
        if token is None or token not in _TEMPLATES:
            return None
        if self.finalized_modeller is not None:
            return None
        template = _TEMPLATES[token]
        if len(template) != len(self.modellers):
            return None
        states = []
        for fold, tfold in zip(self.modellers, template):
            if len(fold) != len(tfold):
                return None
            fold_states = []
            for i in range(len(fold)):
                try:
                    state = fold[i].__getstate__()
                except Exception:
                    return None
                # (data, mask, n_reflections, finalized): skip untouched ones
                if sum(state[2]) == 0 and not state[3]:
                    continue
                fold_states.append((i, state))
            states.append(fold_states)
        return states

    def __reduce_ex__(self, protocol):
        if dials.util.mp.in_forked_child():
            states = self._compact_states()
            if states is not None:
                return (_rebuild_from_template, (self._template_token, states))
        return super().__reduce_ex__(protocol)

    def __getitem__(self, index):
        """
        Get a modeller
        """
        return self.modellers[index]

    def model(self, reflections):
        """
        Do the modelling for all modellers
        """

        if "profile.index" not in reflections:
            assert len(self.modellers) == 1
            self.modellers[0].model(reflections)
        else:
            for i, modeller in enumerate(self.modellers):
                mask = reflections["profile.index"] != i
                indices = flex.size_t_range(len(mask)).select(mask)
                if len(indices) > 0:
                    subsample = reflections.select(indices)
                    modeller.model(subsample)
                    reflections.set_selected(indices, subsample)

    def model_prepare(self, reflections):
        """
        The part of model() that treats each reflection on its own; see
        ProfileModellerIface.model_prepare
        """
        if "profile.index" not in reflections:
            assert len(self.modellers) == 1
            return reflections, [
                (None, None, self.modellers[0].model_prepare(reflections))
            ]
        prepared = []
        for i, modeller in enumerate(self.modellers):
            mask = reflections["profile.index"] != i
            indices = flex.size_t_range(len(mask)).select(mask)
            if len(indices) > 0:
                subsample = reflections.select(indices)
                prepared.append((indices, subsample, modeller.model_prepare(subsample)))
                reflections.set_selected(indices, subsample)
            else:
                prepared.append(None)
        return reflections, prepared

    def model_accumulate(self, prepared):
        """
        Add the result of model_prepare to the profiles
        """
        reflections, prepared = prepared
        for modeller, item in zip(self.modellers, prepared):
            if item is None:
                continue
            indices, subsample, work = item
            modeller.model_accumulate(work)
            if indices is not None:
                # the folds overlap, so add the flags set here to those set by
                # the other folds
                flags = reflections["flags"].select(indices).as_numpy_array()
                flags |= subsample["flags"].as_numpy_array()
                reflections["flags"].set_selected(indices, flex.size_t(flags))

    def validate(self, reflections):
        """
        Do the validation.
        """

        results = []
        for i, modeller in enumerate(self.modellers):
            mask = reflections["profile.index"] != i
            indices = flex.size_t_range(len(mask)).select(mask)
            if len(indices) > 0:
                subsample = reflections.select(indices)
                modeller.validate(subsample)
                reflections.set_selected(indices, subsample)
                corr = subsample["profile.correlation"]
                mean_corr = flex.mean(corr)
            else:
                mean_corr = None
            results.append(mean_corr)
        return results

    def accumulate(self, other):
        """
        Accumulate the modellers
        """
        assert len(self) == len(other)
        for ms, mo in zip(self, other):
            ms.accumulate(mo)

    def finalize(self):
        """
        Finalize the model
        """
        assert not self.finalized()
        for m in self:
            if self.finalized_modeller is None:
                self.finalized_modeller = m.copy()
            else:
                self.finalized_modeller.accumulate(m)
            m.finalize()
        self.finalized_modeller.finalize()

    def finalized(self):
        """
        Check if the model has been finalized.
        """
        return self.finalized_modeller is not None

    def finalized_model(self):
        """
        Get the finalized model
        """
        assert self.finalized
        return self.finalized_modeller

    def __iter__(self):
        """
        Iterate through the modellers
        """
        yield from self.modellers

    def __len__(self):
        """
        Return the number of modellers
        """
        return len(self.modellers)
