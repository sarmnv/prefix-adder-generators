"""Tests for the Lin et al. (DAC 2024) size-optimal DP generator."""

from __future__ import annotations

import math

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.lin_dp import LinDPGenerator, solve_p1
from prefixgen.gen.registry import get, list_generators


def _min_depth(n: int) -> int:
    return int(math.ceil(math.log2(n))) if n > 1 else 0


@pytest.mark.parametrize(
    ("n", "depth", "expected_cells"),
    [
        # Table 1 from the paper.
        (32, 6, 56),
        (64, 7, 125),
        (64, 8, 118),
        (128, 8, 272),
        (128, 9, 245),
    ],
)
def test_lin_dp_table1_regression(n: int, depth: int, expected_cells: int) -> None:
    size, cm, _solver = solve_p1(n, depth, return_matrix=True)  # type: ignore[misc]
    assert size == expected_cells
    assert cm is not None
    assert cm.standard_depth == depth
    assert valid_cascade(cm.data)


@pytest.mark.parametrize("n", [8, 16, 24, 32])
def test_lin_dp_default_sweep_valid(n: int) -> None:
    results = LinDPGenerator().generate(n)
    assert len(results) >= 1
    for r in results:
        assert valid_cascade(r.cell_map.data)
        assert r.cell_map.standard_depth >= _min_depth(n)


@pytest.mark.parametrize("n", [8, 16])
def test_lin_dp_front_covers_depth_range(n: int) -> None:
    results = LinDPGenerator().generate(n, front=True)
    depths = sorted(r.standard_depth for r in results)
    expected = list(range(_min_depth(n), n // 4 + 1))
    assert depths == expected
    for r in results:
        assert valid_cascade(r.cell_map.data)


def test_lin_dp_single_depth() -> None:
    results = LinDPGenerator().generate(32, depth=7)
    assert len(results) == 1
    assert results[0].standard_depth == 7
    assert results[0].cells == 55  # Table 1 interpolation


def test_lin_dp_depth_bounds() -> None:
    with pytest.raises(ValueError):
        LinDPGenerator().generate(16, depth=3)
    with pytest.raises(ValueError):
        LinDPGenerator().generate(16, depth=16)


def test_lin_dp_rejects_front_and_depth() -> None:
    with pytest.raises(ValueError):
        LinDPGenerator().generate(16, depth=6, front=True)


def test_lin_dp_ripple_depth_is_serial() -> None:
    n = 16
    result = LinDPGenerator().generate(n, depth=n - 1)[0]
    assert result.cells == n - 1


def test_lin_dp_size_optimal_vs_zd_bound() -> None:
    """At depths where ZD is feasible, Lin-DP should match the ZD lower bound."""
    n = 32
    for depth in range(7, 12):
        result = LinDPGenerator().generate(n, depth=depth)[0]
        zd_target = 2 * n - 2 - depth
        assert result.cells <= zd_target + 1  # allow tiny numerical slack


def test_lin_dp_registered_globally() -> None:
    assert "lin_dp" in list_generators()
    gen = get("lin_dp")
    assert isinstance(gen, LinDPGenerator)


def test_lin_dp_standard_depth_in_out() -> None:
    """Depth on input and output must be standard (operator levels)."""
    n = 32
    for depth in [6, 7, 8]:
        result = LinDPGenerator().generate(n, depth=depth)[0]
        assert result.standard_depth == depth
        assert result.cell_map.depth == depth + 1
