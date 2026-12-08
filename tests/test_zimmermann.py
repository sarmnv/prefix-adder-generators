"""Tests for the Zimmermann 1996 prefix synthesis generator."""

from __future__ import annotations

import math

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.zimmermann import PrefixGraph, ZimmermannGenerator
from prefixgen.gen.registry import get, list_generators


def _min_depth(n: int) -> int:
    return int(math.ceil(math.log2(n))) if n > 1 else 0


@pytest.mark.parametrize(
    ("n", "depth", "expected_cells"),
    [
        # Reference sizes from Zimmermann's dissertation, Fig. 6.8 (n=32).
        (32, 5, 74),
        (32, 6, 59),
        (32, 7, 55),
        (32, 8, 54),
        (32, 12, 50),
        # Boundary cases.
        (16, 15, 15),  # serial prefix
        (16, 4, 31),  # minimum depth, not ZD
    ],
)
def test_zimmermann_regression(n: int, depth: int, expected_cells: int) -> None:
    result = ZimmermannGenerator(depth=depth).generate(n)[0]
    assert result.standard_depth == depth
    assert result.cells == expected_cells
    assert valid_cascade(result.cell_map.data)


@pytest.mark.parametrize("n", [8, 16, 32, 48, 64])
def test_zimmermann_valid_cascade_all_depths(n: int) -> None:
    for depth in range(_min_depth(n), n):
        result = ZimmermannGenerator(depth=depth).generate(n)[0]
        assert result.standard_depth == depth
        assert valid_cascade(result.cell_map.data)


@pytest.mark.parametrize("n", [16, 32, 64])
def test_zimmermann_depth_range(n: int) -> None:
    with pytest.raises(ValueError):
        ZimmermannGenerator(depth=_min_depth(n) - 1).generate(n)
    with pytest.raises(ValueError):
        ZimmermannGenerator(depth=n).generate(n)


def test_zimmermann_requires_depth() -> None:
    with pytest.raises(ValueError):
        ZimmermannGenerator().generate(16)


def test_zimmermann_serial_prefix_is_zd() -> None:
    n = 32
    result = ZimmermannGenerator(depth=n - 1).generate(n)[0]
    assert result.cells == n - 1
    assert result.cell_map.standard_is_zero_deficient


@pytest.mark.parametrize("n", [16, 32, 64])
def test_zimmermann_linear_region_is_zd(n: int) -> None:
    """For D >= 2*ceil(log2 n) - 3 the algorithm should be ZD."""
    threshold = 2 * _min_depth(n) - 3
    for depth in range(max(threshold, _min_depth(n)), n):
        result = ZimmermannGenerator(depth=depth).generate(n)[0]
        assert result.cell_map.standard_is_zero_deficient, (
            f"n={n}, depth={depth}: cells={result.cells}, "
            f"expected ZD {2 * n - 2 - depth}"
        )


def test_prefix_graph_margins_validation() -> None:
    with pytest.raises(ValueError):
        PrefixGraph(8, rmin=[0, 0, 0], rmax=[2, 1, 0])  # mismatched lengths
    with pytest.raises(ValueError):
        PrefixGraph(4, rmin=[0, 0, 1, 0], rmax=[0, 0, 0, 1])  # rmax < rmin


def test_zimmermann_registered_globally() -> None:
    assert "zimmermann" in list_generators()
    gen = get("zimmermann")
    assert isinstance(gen, ZimmermannGenerator)
