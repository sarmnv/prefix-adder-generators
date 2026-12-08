"""Tests for the H4 generator (Lin, Hsu & Liu, J. Supercomputing, 2003)."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import max_fanout, valid_cascade
from prefixgen.gen.analytical.h4 import (
    H4Generator,
    _cl4_nodes,
    build_h4,
    cl4_inputs,
    h4_depth,
)
from prefixgen.gen.registry import get, list_generators


def test_h4_paper_example() -> None:
    # Paper's example: H4(38) = Q(28) • CL4(3) • W(4) with depth 7.
    cm = H4Generator().generate(38)[0].cell_map
    assert cm.standard_depth == 7
    assert cm.standard_is_zero_deficient


def test_h4_depth_table() -> None:
    # Theorem 11 / Table 1 boundaries.
    assert h4_depth(15) == 5
    assert h4_depth(18) == 5
    assert h4_depth(19) == 6
    assert h4_depth(26) == 6
    assert h4_depth(27) == 7
    assert h4_depth(41) == 7
    assert h4_depth(42) == 8
    assert h4_depth(57) == 8
    assert h4_depth(58) == 9
    assert h4_depth(64) == 9


@pytest.mark.parametrize("n", list(range(15, 27)))
def test_h4_small_widths(n: int) -> None:
    M = build_h4(n)
    cm = H4Generator().generate(n)[0].cell_map
    assert valid_cascade(M)
    assert cm.standard_is_zero_deficient
    assert cm.standard_depth == h4_depth(n)


def test_h4_requires_n15() -> None:
    with pytest.raises(ValueError):
        H4Generator().generate(14)


@pytest.mark.parametrize("t", [3, 4, 5])
def test_cl4_block_sizes(t: int) -> None:
    # CL4(t) has n = 7u+1 inputs and 14u - 1 operation nodes (Theorem 10).
    u = 1 << (t - 3)
    assert cl4_inputs(t) == 7 * u + 1
    assert len(_cl4_nodes(t)) == 14 * u - 1


@pytest.mark.parametrize("n", [16, 32, 48, 64, 128])
def test_h4_fanout_bounded(n: int) -> None:
    # Paper fan-out is 4 (duplication-node model); the operation-graph fanout
    # is larger but stays small and bounded.
    M = build_h4(n)
    assert max_fanout(M) <= 8


def test_h4_registered_globally() -> None:
    assert "h4" in list_generators()
    gen = get("h4")
    assert isinstance(gen, H4Generator)
