"""Tests for the span-bounded generator."""

from __future__ import annotations

import math

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.span_bounded import SpanBoundedGenerator
from prefixgen.gen.registry import get, list_generators


@pytest.mark.parametrize("n", [2, 4, 8, 16, 32, 64])
def test_span_bounded_default_sklansky(n: int) -> None:
    gen = SpanBoundedGenerator()
    results = gen.generate(n)
    assert len(results) == 1
    cm = results[0].cell_map
    assert valid_cascade(cm.data)
    expected_depth = math.ceil(math.log2(n)) if n > 1 else 0
    assert cm.standard_depth == expected_depth


@pytest.mark.parametrize("n", [8, 16, 32])
def test_span_bounded_different_seeds_to_ripple(n: int) -> None:
    # Every seed can be pruned down to the serial (ripple) depth.
    target = n - 1
    for seed in ["brent_kung", "kogge_stone", "sklansky"]:
        gen = SpanBoundedGenerator(depth=target, seed=seed)
        results = gen.generate(n)
        assert len(results) == 1, f"seed={seed} n={n} returned no result"
        cm = results[0].cell_map
        assert valid_cascade(cm.data)
        assert cm.standard_depth == target
        assert cm.cells == n - 1


@pytest.mark.parametrize(
    "order",
    ["row_desc", "row_asc", "col_asc", "col_desc", "span_asc", "span_desc"],
)
def test_span_bounded_orders(order: str) -> None:
    n = 16
    gen = SpanBoundedGenerator(depth=n - 1, seed="sklansky", order=order)
    results = gen.generate(n)
    assert len(results) == 1
    cm = results[0].cell_map
    assert valid_cascade(cm.data)
    assert cm.standard_depth == n - 1


def test_span_bounded_infeasible_depth_returns_empty() -> None:
    # Standard depth 0 is impossible for any n > 1 because column-0 cells
    # already force at least one prefix level.
    gen = SpanBoundedGenerator(depth=0, seed="brent_kung")
    assert gen.generate(16) == []


def test_span_bounded_unknown_seed_raises() -> None:
    with pytest.raises(ValueError):
        SpanBoundedGenerator(seed="no_such_seed").generate(16)


def test_span_bounded_unknown_order_raises() -> None:
    with pytest.raises(ValueError):
        SpanBoundedGenerator(order="no_such_order").generate(16)


def test_span_bounded_cellmap_seed() -> None:
    from prefixgen.gen.parametric import PARAMETRIC_GENERATORS

    n = 16
    seed_cm = PARAMETRIC_GENERATORS["sklansky"].generate(n)[0].cell_map
    gen = SpanBoundedGenerator(depth=n - 1, seed=seed_cm)
    results = gen.generate(n)
    assert len(results) == 1
    assert results[0].cell_map.standard_depth == n - 1


def test_span_bounded_registered_globally() -> None:
    assert "span_bounded" in list_generators()
    gen = get("span_bounded")
    assert isinstance(gen, SpanBoundedGenerator)
