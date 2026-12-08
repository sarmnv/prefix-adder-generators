"""Tests for the Lin-Shih depth-size optimal ZD generator."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.lin_shih import (
    LinShihGenerator,
    build_lin_shih,
    lin_shih_depth_range,
    sl_depth,
)
from prefixgen.gen.registry import get, list_generators


@pytest.mark.parametrize(
    ("n", "depth"),
    [
        (12, 5),
        (12, 6),
        (12, 10),
        (12, 11),
        (16, 6),
        (16, 10),
        (32, 8),
        (64, 10),
        (100, 12),
    ],
)
def test_lin_shih_zd_at_depth(n: int, depth: int) -> None:
    M = build_lin_shih(n, depth)
    from prefixgen.core.types import CellMap

    cm = CellMap(n, M)
    assert cm.standard_depth == depth
    assert cm.standard_is_zero_deficient
    assert valid_cascade(cm.data)


@pytest.mark.parametrize("n", [12, 16, 32, 64])
def test_lin_shih_minimum_depth(n: int) -> None:
    result = LinShihGenerator().generate(n)[0]
    expected = sl_depth(n)
    assert result.standard_depth == expected
    assert result.cell_map.standard_is_zero_deficient


@pytest.mark.parametrize("n", [16, 32, 64])
def test_lin_shih_depth_range(n: int) -> None:
    lo, hi = lin_shih_depth_range(n)
    for depth in range(lo, hi + 1):
        result = LinShihGenerator().generate(n, depth=depth)[0]
        assert result.standard_depth == depth
        assert result.cell_map.standard_is_zero_deficient


def test_lin_shih_ripple_depth() -> None:
    n = 16
    result = LinShihGenerator().generate(n, depth=n - 1)[0]
    assert result.cells == n - 1


def test_lin_shih_depth_bounds() -> None:
    n = 16
    lo, hi = lin_shih_depth_range(n)
    with pytest.raises(ValueError):
        LinShihGenerator().generate(n, depth=lo - 1)
    with pytest.raises(ValueError):
        LinShihGenerator().generate(n, depth=hi + 1)


def test_lin_shih_not_implemented_for_small_n() -> None:
    with pytest.raises(NotImplementedError):
        build_lin_shih(8)
    with pytest.raises(NotImplementedError):
        lin_shih_depth_range(8)
    with pytest.raises(NotImplementedError):
        LinShihGenerator().generate(8)


def test_lin_shih_registered_globally() -> None:
    assert "lin_shih" in list_generators()
    gen = get("lin_shih")
    assert isinstance(gen, LinShihGenerator)
