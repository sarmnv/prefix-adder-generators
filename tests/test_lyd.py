"""Tests for LYD generator."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.lyd import LYDGenerator, lyd_depth, lyd_split
from prefixgen.gen.registry import get, list_generators


def test_lyd_depth_matches_split() -> None:
    for n in range(9, 256):
        assert lyd_depth(n) == lyd_split(n).d


@pytest.mark.parametrize(
    ("n", "expected_depth"),
    [
        (16, 5),
        (32, 6),
        (64, 8),
    ],
)
def test_lyd_depth_examples(n: int, expected_depth: int) -> None:
    assert lyd_depth(n) == expected_depth


@pytest.mark.parametrize("n", [16, 32, 48, 64, 128, 256])
def test_lyd_produces_valid_cascade(n: int) -> None:
    cm = LYDGenerator().generate(n)[0].cell_map
    assert valid_cascade(cm.data)


@pytest.mark.parametrize("n", [16, 32, 48, 64, 128, 256])
def test_lyd_is_zero_deficient(n: int) -> None:
    cm = LYDGenerator().generate(n)[0].cell_map
    assert cm.standard_is_zero_deficient
    assert cm.cells + cm.standard_depth == 2 * n - 2


@pytest.mark.parametrize("n", [16, 32, 48, 64, 128, 256])
def test_lyd_depth_matches_formula(n: int) -> None:
    cm = LYDGenerator().generate(n)[0].cell_map
    assert cm.standard_depth == lyd_depth(n)


def test_lyd_registered_globally() -> None:
    assert "lyd" in list_generators()
    gen = get("lyd")
    assert isinstance(gen, LYDGenerator)
