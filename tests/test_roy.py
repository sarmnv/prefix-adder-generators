"""Tests for the Roy exact prefix solver."""

from __future__ import annotations

import math

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.roy import RoyGenerator, RoySolver, generate_roy_front


def test_roy_solve_n1() -> None:
    cm = RoySolver(target_depth=0).solve(1)
    assert cm is not None
    assert cm.n == 1


def test_roy_solve_small_n() -> None:
    for n in range(2, 9):
        for d in range(max(1, math.ceil(math.log2(n))), n):
            cm = RoySolver(target_depth=d, delta=1).solve(n)
            assert cm is not None, f"n={n}, d={d}"
            assert cm.standard_depth <= d
            assert valid_cascade(cm.data)


def test_roy_generator_default_depth() -> None:
    result = RoyGenerator().generate(8)[0]
    assert result.standard_depth == math.ceil(math.log2(8))
    assert valid_cascade(result.cell_map.data)


def test_roy_generator_specific_depth() -> None:
    result = RoyGenerator(target_depth=4).generate(8)[0]
    assert result.standard_depth <= 4
    assert valid_cascade(result.cell_map.data)


def test_roy_front_small_n() -> None:
    results = generate_roy_front(6, delta=1)
    assert len(results) >= 3
    for r in results:
        assert r["is_zero_deficient"]
        assert r["max_fanout"] <= 4


def test_roy_refuses_large_n() -> None:
    with pytest.raises(ValueError, match="dangerous"):
        RoySolver(target_depth=5).solve(13)
    with pytest.raises(ValueError, match="dangerous"):
        generate_roy_front(13)
