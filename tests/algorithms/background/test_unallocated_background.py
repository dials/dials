from __future__ import annotations

import pytest

from dials.algorithms.background.glm import BackgroundAlgorithm as GLMAlgorithm
from dials.algorithms.background.simple import BackgroundAlgorithm as SimpleAlgorithm
from dials.algorithms.shoebox import MaskCode
from dials.array_family import flex
from dials.model.data import Shoebox


def shoeboxes_without_background(n=5):
    # Like spot-finding shoeboxes: data and mask allocated, background not
    shoeboxes = flex.shoebox(n)
    for i in range(n):
        sbox = Shoebox(0, (0, 10, 0, 10, 0, 3))
        sbox.data = flex.real(flex.grid(3, 10, 10), 10.0 + i)
        sbox.mask = flex.uint8(
            flex.grid(3, 10, 10), MaskCode.Valid | MaskCode.Background
        )
        assert not sbox.is_background_allocated()
        shoeboxes[i] = sbox
    return shoeboxes


@pytest.mark.parametrize(
    "algorithm",
    [
        pytest.param(lambda: SimpleAlgorithm(None, outlier="null"), id="simple"),
        pytest.param(lambda: GLMAlgorithm(None), id="glm"),
    ],
)
def test_background_is_allocated_on_demand(algorithm):
    reflections = flex.reflection_table()
    reflections["shoebox"] = shoeboxes_without_background()
    success = algorithm().compute_background(reflections)
    assert success.all_eq(True)
    for i, sbox in enumerate(reflections["shoebox"]):
        assert sbox.is_background_allocated()
        assert list(sbox.background) == pytest.approx([10.0 + i] * 300, rel=0.01)
