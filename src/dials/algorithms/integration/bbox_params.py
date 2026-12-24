"""
Parameters controlling the size of shoebox bounding boxes.

dials.integrate, dials.predict and dev.dials.simple_integrate all include this
scope, so that they share the same defaults.
"""

from __future__ import annotations

import dataclasses
import functools
import logging

from libtbx.phil import parse

from dials.util import Sorry

logger = logging.getLogger(__name__)

phil_scope = parse(
    """
bbox
  .expert_level = 3
{
  background_region_method = *auto sigma_b_multiplier min_added_volume
    .type = choice
    .optional = False
    .help = "The method to use for determining the background region. auto"
            "uses sigma_b_multiplier if that is set, and min_added_volume"
            "otherwise."

  sigma_b_multiplier = None
    .type = float(value_min=1.0)
    .help = "Bounding box expansion factor for the sigma_b_multiplier"
            "method (2.0 if not set). With background_region_method=auto,"
            "setting this selects the sigma_b_multiplier method."

  min_added_volume = 4400
    .type = int(value_min=1)
    .help = "Target minimum added pixel volume for the background region of"
            "bounding boxes."

  margin_range = 3,16
    .type = ints(size=2, value_min=0)
    .help = "The allowed range of margin values to use for bounding box expansion."
}
"""
)

METHODS = ("auto", "sigma_b_multiplier", "min_added_volume")
DEFAULT_SIGMA_B_MULTIPLIER = 2.0


@dataclasses.dataclass(frozen=True)
class BboxParams:
    """Bounding box parameters, as in the bbox phil scope."""

    background_region_method: str
    sigma_b_multiplier: float | None
    min_added_volume: int
    margin_range: tuple[int, int]

    @classmethod
    def from_params(cls, params):
        """Copy any object with the bbox phil scope's attributes."""
        return cls(
            background_region_method=params.background_region_method,
            sigma_b_multiplier=params.sigma_b_multiplier,
            min_added_volume=params.min_added_volume,
            margin_range=tuple(params.margin_range),
        )


@functools.cache
def default_bbox_params():
    """The default bbox parameters, extracted once."""
    return BboxParams.from_params(phil_scope.extract().bbox)


def bbox_params_with_sigma_b_multiplier(bbox_params, sigma_b_multiplier):
    """A copy of bbox_params that uses the sigma_b_multiplier method."""
    return dataclasses.replace(
        BboxParams.from_params(bbox_params),
        background_region_method="sigma_b_multiplier",
        sigma_b_multiplier=sigma_b_multiplier,
    )


@functools.cache
def _warn_sigma_b_multiplier_ignored(sigma_b_multiplier):
    # Cached so that the warning is given once, not once per experiment
    logger.warning(
        "sigma_b_multiplier=%s is ignored because "
        "background_region_method=min_added_volume",
        sigma_b_multiplier,
    )


def resolve_bbox_params(bbox_params):
    """Work out how to compute bounding boxes from bbox parameters.

    :returns: (sigma_b_multiplier, min_added_volume, margin_range), where
        min_added_volume and margin_range are None if no inflation is wanted.
    """
    method = bbox_params.background_region_method
    if method not in METHODS:
        raise Sorry(f"Unknown background_region_method: {method}")
    if method == "auto":
        if bbox_params.sigma_b_multiplier is not None:
            method = "sigma_b_multiplier"
        else:
            method = "min_added_volume"

    if method == "sigma_b_multiplier":
        sigma_b_multiplier = bbox_params.sigma_b_multiplier
        if sigma_b_multiplier is None:
            sigma_b_multiplier = DEFAULT_SIGMA_B_MULTIPLIER
        return sigma_b_multiplier, None, None

    if bbox_params.sigma_b_multiplier is not None:
        _warn_sigma_b_multiplier_ignored(bbox_params.sigma_b_multiplier)
    if bbox_params.min_added_volume is None or bbox_params.margin_range is None:
        # phil does not enforce .optional = False for int types, so check here
        raise Sorry(
            "min_added_volume and margin_range must be set for "
            "background_region_method=min_added_volume"
        )
    return 1.0, bbox_params.min_added_volume, tuple(sorted(bbox_params.margin_range))
