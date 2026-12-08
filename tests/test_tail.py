"""Tests for tail generators."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import max_fanout, valid_cascade
from prefixgen.gen.analytical.tail import TailBurstGenerator, TailFanoutGenerator, TailJumpGenerator
from prefixgen.gen.registry import get, list_generators


@pytest.mark.parametrize("n", [8, 12, 16])
def test_tail_burst_zd(n: int) -> None:
    results = TailBurstGenerator().generate(n)
    assert len(results) >= 1
    for r in results:
        assert r.cell_map.standard_is_zero_deficient
        assert valid_cascade(r.cell_map.data)


@pytest.mark.parametrize("n", [8, 12, 16])
def test_tail_burst_burst_mode(n: int) -> None:
    results = TailBurstGenerator(mode="burst").generate(n)
    for r in results:
        assert r.cell_map.standard_is_zero_deficient
        assert valid_cascade(r.cell_map.data)


@pytest.mark.parametrize("n", [8, 12, 16])
def test_tail_jump_zd(n: int) -> None:
    results = TailJumpGenerator().generate(n)
    assert len(results) >= 1
    for r in results:
        assert r.cell_map.standard_is_zero_deficient
        assert valid_cascade(r.cell_map.data)


@pytest.mark.parametrize("n", [8, 12])
def test_tail_jump_ripple_included(n: int) -> None:
    # max_extra=0 should produce only ripple.
    results = TailJumpGenerator(max_extra=0).generate(n)
    assert len(results) == 1
    assert results[0].standard_depth == n - 1
    assert results[0].cells == n - 1


def test_tail_burst_registered_globally() -> None:
    assert "tail_burst" in list_generators()
    gen = get("tail_burst")
    assert isinstance(gen, TailBurstGenerator)


def test_tail_jump_registered_globally() -> None:
    assert "tail_jump" in list_generators()
    gen = get("tail_jump")
    assert isinstance(gen, TailJumpGenerator)


@pytest.mark.parametrize("k", [1, 2, 3, 4])
@pytest.mark.parametrize("n", [8, 12])
def test_tail_fanout_zd_and_bounded(n: int, k: int) -> None:
    results = TailFanoutGenerator(max_fanout=k, max_extra=4, max_span=3).generate(n)
    assert len(results) >= 1
    for r in results:
        assert r.cell_map.standard_is_zero_deficient
        assert valid_cascade(r.cell_map.data)
        assert max_fanout(r.cell_map.data) <= k


def test_tail_fanout_extends_shallower_with_k() -> None:
    n = 12
    mins = {}
    for k in [1, 2, 3, 4]:
        res = TailFanoutGenerator(max_fanout=k, max_extra=4, max_span=3).generate(n)
        mins[k] = min(r.standard_depth for r in res)
    assert mins[1] == n - 1  # fan-out 1 → ripple only
    assert mins[4] < mins[2] < mins[1]  # higher fan-out admits shallower circuits
    assert mins[3] <= mins[2]


def test_tail_fanout_registered_globally() -> None:
    assert "tail_fanout" in list_generators()
    gen = get("tail_fanout")
    assert isinstance(gen, TailFanoutGenerator)
