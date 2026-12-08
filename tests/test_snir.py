"""Tests for Snir's SN(n) generator."""

from __future__ import annotations

import math

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.snir import SnirGenerator, snir_depth, snir_split
from prefixgen.gen.registry import get, list_generators


def test_snir_depth_formula() -> None:
    for n in range(2, 512):
        expected = max(2 * math.ceil(math.log2(n)) - 2, math.ceil(math.log2(n)))
        assert snir_depth(n) == expected


@pytest.mark.parametrize(
    ("n", "expected_n1", "expected_n2"),
    [
        (16, 14, 3),
        (32, 29, 4),
        (64, 60, 5),
    ],
)
def test_snir_split_examples(n: int, expected_n1: int, expected_n2: int) -> None:
    n1, n2 = snir_split(n)
    assert n1 == expected_n1
    assert n2 == expected_n2
    assert n1 + n2 - 1 == n


@pytest.mark.parametrize("n", [8, 16, 32, 48, 64, 128])
def test_snir_produces_valid_cascade(n: int) -> None:
    gen = SnirGenerator()
    results = gen.generate(n)
    assert len(results) == 1
    cm = results[0].cell_map
    assert valid_cascade(cm.data)


@pytest.mark.parametrize("n", [8, 16, 32, 48, 64, 128])
def test_snir_is_zero_deficient(n: int) -> None:
    cm = SnirGenerator().generate(n)[0].cell_map
    assert cm.standard_is_zero_deficient
    assert cm.cells + cm.standard_depth == 2 * n - 2


@pytest.mark.parametrize("n", [8, 16, 32, 48, 64, 128])
def test_snir_depth_matches_formula(n: int) -> None:
    cm = SnirGenerator().generate(n)[0].cell_map
    assert cm.standard_depth == snir_depth(n)


@pytest.mark.parametrize(
    ("n", "expected_depth", "expected_cells"),
    [
        (16, 6, 24),
        (32, 8, 54),
        (64, 10, 116),
    ],
)
def test_snir_regression(n: int, expected_depth: int, expected_cells: int) -> None:
    result = SnirGenerator().generate(n)[0]
    assert result.standard_depth == expected_depth
    assert result.cells == expected_cells


def test_snir_front_covers_full_depth_range() -> None:
    for n in [8, 16, 32]:
        results = SnirGenerator().generate(n, front=True)
        depths = sorted(r.standard_depth for r in results)
        expected = list(range(snir_depth(n), n))
        assert depths == expected
        for r in results:
            assert r.cell_map.standard_is_zero_deficient


def test_snir_front_size_formula() -> None:
    n = 16
    for r in SnirGenerator().generate(n, front=True):
        assert r.cells + r.standard_depth == 2 * n - 2


def test_snir_front_unique() -> None:
    results = SnirGenerator().generate(32, front=True)
    depths = [r.standard_depth for r in results]
    assert len(depths) == len(set(depths))


def test_snir_registered_globally() -> None:
    assert "snir" in list_generators()
    gen = get("snir")
    assert isinstance(gen, SnirGenerator)
