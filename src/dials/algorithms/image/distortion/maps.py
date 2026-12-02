"""Attach dx, dy offset maps to experiments, as dials.import lookup.dx, dy do."""

from __future__ import annotations

import os

from dxtbx.format.image import ImageDouble
from dxtbx.model import OffsetParallaxCorrectedPxMmStrategy, OffsetPxMmStrategy

from dials.util import Sorry


def attach_offset_maps(experiments, dx, dy, *, dx_filename, dy_filename):
    """Attach offset maps to experiments.

    The maps are attached to the imagesets, so that they are written to the
    experiment list, and to every detector model, as an experiment's detector
    need not be its imageset's.

    Args:
        experiments: The experiments, whose detectors match the maps
        dx, dy: Tuples with one flex.double map per panel
        dx_filename, dy_filename: The files that hold the maps

    Raises:
        Sorry: If a detector has a lens distortion model, which the maps
            cannot be combined with
    """
    for detector in experiments.detectors():
        if any(p.get_px_mm_strategy().name() == "OpticsPxMmStrategy" for p in detector):
            raise Sorry(
                "The detector has a lens distortion model, which cannot be "
                "combined with dx, dy maps"
            )
    for imageset in experiments.imagesets():
        imageset.external_lookup.dx.filename = os.path.abspath(dx_filename)
        imageset.external_lookup.dx.data = ImageDouble(dx)
        imageset.external_lookup.dy.filename = os.path.abspath(dy_filename)
        imageset.external_lookup.dy.data = ImageDouble(dy)

    for detector in experiments.detectors():
        for panel, panel_dx, panel_dy in zip(detector, dx, dy):
            name = panel.get_px_mm_strategy().name()
            if name in (
                "ParallaxCorrectedPxMmStrategy",
                "OffsetParallaxCorrectedPxMmStrategy",
            ):
                panel.set_px_mm_strategy(
                    OffsetParallaxCorrectedPxMmStrategy(
                        panel.get_mu(), panel.get_thickness(), panel_dx, panel_dy
                    )
                )
            elif name in ("SimplePxMmStrategy", "OffsetPxMmStrategy"):
                panel.set_px_mm_strategy(OffsetPxMmStrategy(panel_dx, panel_dy))
