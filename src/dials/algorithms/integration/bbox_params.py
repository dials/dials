"""
Parameters controlling the size of shoebox bounding boxes.

dials.integrate, dials.predict and dials.simple_integrate all include this
scope, so that they share the same defaults.
"""

from __future__ import annotations

import functools
from types import SimpleNamespace

from libtbx.phil import parse

phil_scope = parse(
    """
bbox
  .expert_level = 3
{
  background_region_method = sigma_b_multiplier *min_added_volume
    .type = choice
    .help = "The method to use for determining the background region."

  sigma_b_multiplier = None
    .type = float(value_min=1.0)
    .help = "Bounding box expansion factor for the sigma_b_multiplier"
            "method (2.0 if not set). Setting this selects"
            "background_region_method=sigma_b_multiplier."

  min_added_volume = 4400
    .type = int(value_min=1)
    .help = "Target minimum added pixel volume for the background region of"
            "bounding boxes."

  margin_range = 3,16
    .type = ints(size=2, value_min=1)
    .help = "The allowed range of margin values to use for bounding box expansion."
}
"""
)


@functools.cache
def default_bbox_params():
    """The default bbox parameters, extracted once. Do not modify the result."""
    return phil_scope.extract().bbox


def bbox_params_with_sigma_b_multiplier(bbox_params, sigma_b_multiplier):
    """A copy of bbox_params that uses the sigma_b_multiplier method."""
    return SimpleNamespace(
        background_region_method="sigma_b_multiplier",
        sigma_b_multiplier=sigma_b_multiplier,
        min_added_volume=bbox_params.min_added_volume,
        margin_range=bbox_params.margin_range,
    )
