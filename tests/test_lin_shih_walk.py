"""Tests for the Lin-Shih walk generator."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.lin_shih_walk import LinShihWalkGenerator
from prefixgen.gen.registry import get, list_generators


@pytest.mark.parametrize("n", [16, 24, 32])
def test_lin_shih_walk_sl_fixed_width_zd(n: int) -> None:
    gen = LinShihWalkGenerator(base="sl", fixed_width=True)
    results = gen.generate(n)
    assert len(results) == n - lin_shih_walk_min_depth(n, "sl")
    for r in results:
        assert r.cell_map.standard_is_zero_deficient
        assert valid_cascade(r.cell_map.data)


@pytest.mark.parametrize("n", [8, 12, 16, 24, 32])
def test_lin_shih_walk_snir_fixed_width_zd(n: int) -> None:
    gen = LinShihWalkGenerator(base="snir", fixed_width=True)
    results = gen.generate(n)
    assert len(results) >= 1
    for r in results:
        assert r.cell_map.standard_is_zero_deficient
        assert valid_cascade(r.cell_map.data)


@pytest.mark.parametrize("n", [16, 24, 32])
def test_lin_shih_walk_sl_fixed_width_depth_range(n: int) -> None:
    from prefixgen.gen.analytical.lin_shih import sl_depth

    gen = LinShihWalkGenerator(base="sl", fixed_width=True)
    results = gen.generate(n)
    depths = sorted(r.standard_depth for r in results)
    expected = list(range(sl_depth(n), n))
    assert depths == expected


@pytest.mark.parametrize("n", [8, 12, 16, 24, 32])
def test_lin_shih_walk_snir_fixed_width_depth_range(n: int) -> None:
    from prefixgen.gen.analytical.snir import snir_depth

    gen = LinShihWalkGenerator(base="snir", fixed_width=True)
    results = gen.generate(n)
    depths = sorted(r.standard_depth for r in results)
    assert depths[0] == snir_depth(n)
    assert depths[-1] == n - 1
    assert len(depths) == len(set(depths))


@pytest.mark.parametrize("n", [8, 12, 16])
def test_lin_shih_walk_snir_chain(n: int) -> None:
    gen = LinShihWalkGenerator(base="snir", fixed_width=False, max_width=n + 4)
    results = gen.generate(n)
    assert len(results) == 5  # base + 4 serial steps
    prev = None
    for r in results:
        assert r.cell_map.standard_is_zero_deficient
        assert valid_cascade(r.cell_map.data)
        if prev is not None:
            assert r.cell_map.n == prev.cell_map.n + 1
            assert r.standard_depth == prev.standard_depth + 1
            assert r.cells == prev.cells + 1
        prev = r


@pytest.mark.parametrize("base", ["c2", "h4", "we4"])
def test_lin_shih_walk_bounded_fanout_bases(base: str) -> None:
    # c2 starts at n=3, h4 at n=15, we4 at n=21.
    n = {"c2": 16, "h4": 24, "we4": 32}[base]
    gen = LinShihWalkGenerator(base=base, fixed_width=True)
    results = gen.generate(n)
    assert len(results) >= 1
    for r in results:
        assert r.cell_map.standard_is_zero_deficient
        assert valid_cascade(r.cell_map.data)


def test_lin_shih_walk_unknown_base_raises() -> None:
    gen = LinShihWalkGenerator(base="no_such_base")
    with pytest.raises(ValueError):
        gen.generate(16)


def test_lin_shih_walk_cellmap_base_requires_chain_mode() -> None:
    cm = LinShihWalkGenerator(base="snir").generate(16)[0].cell_map
    LinShihWalkGenerator(base=cm, fixed_width=False, max_width=20).generate(16)
    with pytest.raises(ValueError):
        LinShihWalkGenerator(base=cm, fixed_width=True)


def test_lin_shih_walk_registered_globally() -> None:
    assert "lin_shih_walk" in list_generators()
    gen = get("lin_shih_walk")
    assert isinstance(gen, LinShihWalkGenerator)


def test_lin_shih_walk_base_via_generate_params() -> None:
    """The sweep alias mechanism passes base= through generate() params.

    Regression: aliases like lin_shih_walk_c2 silently fell back to the
    default 'sl' base because generate() ignored the 'base' param, making
    all lin_shih_walk_* variants produce identical digest sets.
    """
    gen = LinShihWalkGenerator()  # default base "sl"
    sl = {r.cell_map.digest for r in gen.generate(24)}
    c2 = {r.cell_map.digest for r in gen.generate(24, base="c2")}
    assert sl != c2
    assert all(r.params["base"] == "c2" for r in gen.generate(24, base="c2"))


def lin_shih_walk_min_depth(n: int, base: str) -> int:
    """Return the minimum depth produced by the walk at width n."""
    gen = LinShihWalkGenerator(base=base, fixed_width=True)
    return gen.generate(n)[0].standard_depth
