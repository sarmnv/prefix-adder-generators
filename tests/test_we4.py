"""Tests for the WE4 generator (Lin & Hsiao, JPDC 2004)."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import max_fanout, valid_cascade
from prefixgen.gen.analytical.we4 import (
    WE4Generator,
    _build_wl,
    _build_wv,
    build_we4,
    we4_depth,
    wl_inputs,
    wv_inputs,
)
from prefixgen.gen.registry import get, list_generators


def test_we4_paper_example() -> None:
    # Paper's example: WE4(27) = Q(15) • WV(5) • W(4) with depth 6.
    cm = WE4Generator().generate(27)[0].cell_map
    assert cm.standard_depth == 6
    assert cm.standard_is_zero_deficient


def test_we4_depth_table() -> None:
    # Theorem 10 / Table 1 boundaries.
    assert we4_depth(21) == 6
    assert we4_depth(28) == 6
    assert we4_depth(29) == 7
    assert we4_depth(32) == 7
    assert we4_depth(33) == 7
    assert we4_depth(46) == 7
    assert we4_depth(47) == 8
    assert we4_depth(64) == 8
    assert we4_depth(65) == 9
    assert we4_depth(102) == 9
    assert we4_depth(103) == 10
    assert we4_depth(138) == 10
    assert we4_depth(139) == 11


@pytest.mark.parametrize("n", list(range(21, 65)))
def test_we4_small_widths(n: int) -> None:
    M = build_we4(n)
    cm = WE4Generator().generate(n)[0].cell_map
    assert valid_cascade(M)
    assert cm.standard_is_zero_deficient
    assert cm.standard_depth == we4_depth(n)


def test_we4_requires_n21() -> None:
    with pytest.raises(ValueError):
        WE4Generator().generate(20)


@pytest.mark.parametrize("t", [5, 6, 7])
def test_wl_wv_block_sizes(t: int) -> None:
    # Theorem 7/8: input counts and SOPC sizes.
    wl = _build_wl(t)
    assert wl.n == wl_inputs(t)
    assert len(wl.nodes) == 2 * wl.n - 2 + wl.ia - wl.level
    wv = _build_wv(t)
    assert wv.n == wv_inputs(t)
    assert len(wv.nodes) == 2 * wv.n - 2 + wv.ia - wv.level


@pytest.mark.parametrize("n", [24, 32, 48, 64, 128])
def test_we4_fanout_bounded(n: int) -> None:
    # Paper fan-out is 4 (duplication-node model); the operation-graph fanout
    # is larger but stays small and bounded.
    M = build_we4(n)
    assert max_fanout(M) <= 9


def test_we4_registered_globally() -> None:
    assert "we4" in list_generators()
    gen = get("we4")
    assert isinstance(gen, WE4Generator)
