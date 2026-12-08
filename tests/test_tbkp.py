"""Tests for the Truncated Brent–Kung Pruned (TBKP) generator."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.tbkp import TruncatedBKPrunedGenerator
from prefixgen.gen.registry import get, list_generators


@pytest.mark.parametrize("n", [4, 8, 12, 16, 32, 64])
def test_tbkp_all_points_zd(n: int) -> None:
    results = TruncatedBKPrunedGenerator().generate(n)
    assert len(results) >= 1
    for r in results:
        assert r.cell_map.standard_is_zero_deficient
        assert valid_cascade(r.cell_map.data)


@pytest.mark.parametrize("n", [8, 16, 32, 64])
def test_tbkp_depth_range(n: int) -> None:
    results = TruncatedBKPrunedGenerator().generate(n)
    depths = [r.standard_depth for r in results]
    assert depths == sorted(depths)
    assert depths[0] < depths[-1]
    # The deepest point must be ripple (standard depth n - 1).
    assert depths[-1] == n - 1


@pytest.mark.parametrize("n", [16, 32, 64])
def test_tbkp_reaches_ripple(n: int) -> None:
    results = TruncatedBKPrunedGenerator().generate(n)
    ripple = results[-1]
    assert ripple.standard_depth == n - 1
    assert ripple.cells == n - 1


def test_tbkp_n1() -> None:
    results = TruncatedBKPrunedGenerator().generate(1)
    assert len(results) == 1
    assert results[0].cell_map.n == 1


def test_tbkp_fanout_aware() -> None:
    n = 32
    results = TruncatedBKPrunedGenerator(fanout_aware=True).generate(n)
    assert len(results) >= 1
    for r in results:
        assert r.cell_map.standard_is_zero_deficient
        assert valid_cascade(r.cell_map.data)


def test_tbkp_registered_globally() -> None:
    assert "truncated_bk_pruned" in list_generators()
    gen = get("truncated_bk_pruned")
    assert isinstance(gen, TruncatedBKPrunedGenerator)
