"""Tests for the Sheeran--Parberry Slices(2) generator."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.sheeran_parberry import (
    SheeranParberryGenerator,
    _max_width_fanout2,
    _min_depth_for_width,
)
from prefixgen.gen.registry import get, list_generators

# On-sequence widths (M(2, d) exactly) and off-sequence widths (cropped).
_WIDTHS = [2, 3, 5, 6, 7, 9, 11, 13, 15, 16, 23, 31, 32]


@pytest.mark.parametrize("n", _WIDTHS)
def test_sheeran_parberry_min_depth(n: int) -> None:
    gen = SheeranParberryGenerator(depths="min")
    results = gen.generate(n)
    assert len(results) == 1
    r = results[0]
    cm = r.cell_map
    assert cm.n == n
    assert valid_cascade(cm.data)
    # ZD identity in standard notation: cells + standard_depth == 2N - 2.
    assert cm.standard_is_zero_deficient
    assert cm.cells == 2 * n - 2 - cm.standard_depth
    # The shallowest depth realises the fan-out-2 DSO bound.
    assert cm.standard_depth == _min_depth_for_width(n)
    assert r.params["depth"] == cm.standard_depth


@pytest.mark.parametrize("n", list(range(2, 34)) + [47, 63, 64])
def test_sheeran_parberry_all_depths(n: int) -> None:
    gen = SheeranParberryGenerator(depths="all")
    results = gen.generate(n)
    depths = [r.params["depth"] for r in results]
    assert depths == list(range(_min_depth_for_width(n), n))
    for r in results:
        cm = r.cell_map
        assert cm.n == n
        assert valid_cascade(cm.data)
        assert cm.standard_is_zero_deficient
        assert cm.cells == 2 * n - 2 - cm.standard_depth
        assert r.params["depth"] == cm.standard_depth


@pytest.mark.parametrize(
    "depth, expected_max_width",
    [
        (1, 2),
        (2, 3),
        (3, 5),
        (4, 7),
        (5, 11),
        (6, 15),
        (7, 23),
        (8, 31),
        (9, 47),
        (10, 63),
        (11, 95),
        (12, 127),
    ],
)
def test_max_widths(depth: int, expected_max_width: int) -> None:
    assert _max_width_fanout2(depth) == expected_max_width
    # An on-sequence width realises exactly this depth in "min" mode.
    results = SheeranParberryGenerator(depths="min").generate(expected_max_width)
    assert results[0].cell_map.standard_depth == depth


def test_max_width_sequence() -> None:
    seq = [_max_width_fanout2(d) for d in range(1, 13)]
    assert seq == [2, 3, 5, 7, 11, 15, 23, 31, 47, 63, 95, 127]


def test_invalid_depths_mode() -> None:
    with pytest.raises(ValueError):
        SheeranParberryGenerator(depths="bogus")
    with pytest.raises(ValueError):
        SheeranParberryGenerator().generate(8, depths="bogus")


def test_generate_kwarg_override() -> None:
    gen = SheeranParberryGenerator()  # defaults to "min"
    assert len(gen.generate(16)) == 1
    assert len(gen.generate(16, depths="all")) == 16 - _min_depth_for_width(16)


def test_n_below_2_returns_empty() -> None:
    assert SheeranParberryGenerator().generate(1) == []


def test_sheeran_parberry_registered_globally() -> None:
    assert "sheeran_parberry" in list_generators()
    gen = get("sheeran_parberry")
    assert isinstance(gen, SheeranParberryGenerator)
