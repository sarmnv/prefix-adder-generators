"""Tests for the C2 generator (Lin & Hung, ACM TODAES 2009)."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import max_fanout, valid_cascade
from prefixgen.gen.analytical.c2 import (
    C2Generator,
    _c2_split,
    _h_nodes,
    build_c2,
    c2_depth,
    h_depth,
)
from prefixgen.gen.registry import get, list_generators


def test_c2_paper_example() -> None:
    # Paper's example: C2(14) = HI(2) • H(4) • HD(1) with depth 6.
    cm = C2Generator().generate(14)[0].cell_map
    assert cm.standard_depth == 6
    assert cm.standard_is_zero_deficient


def test_c2_split_cases() -> None:
    assert _c2_split(3) == (1, 0)
    assert _c2_split(14) == (1, 2)
    assert _c2_split(16) == (2, 2)
    assert _c2_split(40) == (3, 3)
    assert _c2_split(48) == (1, 4)


def test_c2_depth_table() -> None:
    assert c2_depth(14) == 6
    assert c2_depth(16) == 7
    assert c2_depth(32) == 9
    assert c2_depth(48) == 10
    assert c2_depth(64) == 11


def test_h_block_sizes() -> None:
    # H(n) has 2n − 3 operation nodes and depth 2r + 1, r = ⌈lg(n − 1)⌉.
    for n in (2, 3, 4, 5, 7, 9, 17):
        assert len(_h_nodes(n)) == 2 * n - 3
        assert h_depth(n) == 2 * max(0, (n - 2).bit_length()) + 1


@pytest.mark.parametrize("n", list(range(3, 33)))
def test_c2_small_widths(n: int) -> None:
    M = build_c2(n)
    cm = C2Generator().generate(n)[0].cell_map
    assert valid_cascade(M)
    assert cm.standard_is_zero_deficient
    assert cm.standard_depth == c2_depth(n)


def test_c2_requires_n3() -> None:
    with pytest.raises(ValueError):
        C2Generator().generate(2)


@pytest.mark.parametrize("n", [16, 32, 48, 64, 128])
def test_c2_fanout_bounded(n: int) -> None:
    # Paper fan-out is 2 (duplication-node model); the operation-graph fanout
    # is larger but stays small and bounded.
    M = build_c2(n)
    assert max_fanout(M) <= 8


def test_c2_registered_globally() -> None:
    assert "c2" in list_generators()
    gen = get("c2")
    assert isinstance(gen, C2Generator)
