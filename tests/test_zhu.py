"""Tests for the Zhu-Cheng-Graham Z(d) / ZX(n, d) generator."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.zhu import ZhuGenerator
from prefixgen.gen.analytical.zhu_zd import build_zx, min_zd_depth, verify_z_d, verify_zx
from prefixgen.gen.registry import get, list_generators


def test_min_zd_depth_regression() -> None:
    assert min_zd_depth(2) == 1
    assert min_zd_depth(8) == 4
    assert min_zd_depth(16) == 5
    assert min_zd_depth(32) == 6
    assert min_zd_depth(64) == 8
    assert min_zd_depth(100) == 9


@pytest.mark.parametrize(
    ("paper_depth", "expected_width", "expected_size"),
    [
        (1, 2, 1),
        (2, 4, 4),
        (3, 7, 9),
        (4, 12, 18),
        (5, 20, 33),
        (6, 33, 58),
    ],
)
def test_z_d_properties(paper_depth: int, expected_width: int, expected_size: int) -> None:
    width, d, size, is_zd = verify_z_d(paper_depth)
    assert width == expected_width
    assert d == paper_depth
    assert size == expected_size
    assert is_zd


def test_zd_invariant_for_z_d() -> None:
    for d in range(1, 13):
        width, d_out, size, is_zd = verify_z_d(d)
        assert d_out == d
        assert size + d == 2 * width - 2
        assert is_zd


@pytest.mark.parametrize(
    ("n", "paper_depth", "expected_cells"),
    [
        (16, 5, 25),
        (32, 6, 56),
        (64, 8, 118),
        (100, 9, 189),
    ],
)
def test_zx_regression(n: int, paper_depth: int, expected_cells: int) -> None:
    _, _, size, exp_size, is_zd = verify_zx(n, paper_depth)
    assert size == expected_cells
    assert size == exp_size
    assert is_zd


@pytest.mark.parametrize("n", [8, 16, 32, 48, 64, 100])
def test_zx_default_is_minimum_depth_and_zd(n: int) -> None:
    gen = ZhuGenerator()
    results = gen.generate(n)
    assert len(results) == 1
    cm = results[0].cell_map
    assert cm.standard_depth == min_zd_depth(n)
    assert cm.standard_is_zero_deficient
    assert valid_cascade(cm.data)


@pytest.mark.parametrize("n", [8, 16, 32, 48, 64])
def test_zx_front_covers_full_depth_range(n: int) -> None:
    results = ZhuGenerator().generate(n, front=True)
    depths = sorted(r.standard_depth for r in results)
    expected = list(range(min_zd_depth(n), n))
    assert depths == expected
    for r in results:
        assert r.cell_map.standard_is_zero_deficient
        assert valid_cascade(r.cell_map.data)


@pytest.mark.parametrize("n", [16, 32, 64])
def test_zx_front_unique_depths(n: int) -> None:
    results = ZhuGenerator().generate(n, front=True)
    depths = [r.standard_depth for r in results]
    assert len(depths) == len(set(depths))


@pytest.mark.parametrize("n", [16, 32, 64])
def test_zx_explicit_depth_matches_request(n: int) -> None:
    for d in range(min_zd_depth(n), n):
        results = ZhuGenerator().generate(n, depth=d)
        assert len(results) == 1
        assert results[0].standard_depth == d
        assert results[0].cell_map.standard_is_zero_deficient


def test_zx_rejects_infeasible_depth() -> None:
    with pytest.raises(ValueError):
        ZhuGenerator().generate(16, depth=4)


def test_zx_rejects_too_deep() -> None:
    with pytest.raises(ValueError):
        ZhuGenerator().generate(16, depth=16)


def test_zx_rejects_width_one() -> None:
    with pytest.raises(ValueError):
        ZhuGenerator().generate(1)


def test_zx_rejects_front_and_depth_together() -> None:
    with pytest.raises(ValueError):
        ZhuGenerator().generate(16, depth=6, front=True)


def test_zhu_registered_globally() -> None:
    assert "zhu" in list_generators()
    gen = get("zhu")
    assert isinstance(gen, ZhuGenerator)


def test_build_zx_returns_correct_width() -> None:
    for n in [16, 32, 64]:
        for d in range(min_zd_depth(n), n):
            dag, outputs = build_zx(n, d)
            assert len(outputs) == n
