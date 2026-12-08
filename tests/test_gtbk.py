"""Tests for the Generalized-TBK walk and GTBK-Lin generator."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.gtbk import (
    GeneralizedTBKWalkGenerator,
    GTBKLinGenerator,
)
from prefixgen.gen.registry import get, list_generators


@pytest.mark.parametrize("n", [8, 12, 16])
def test_gtbk_lin_zd(n: int) -> None:
    results = GTBKLinGenerator(paper_depth_range=4).generate(n)
    assert len(results) >= 1
    for r in results:
        assert r.cell_map.standard_is_zero_deficient
        assert valid_cascade(r.cell_map.data)


@pytest.mark.parametrize("n", [8, 12, 16])
def test_generalized_tbk_walk_zd(n: int) -> None:
    gen = GeneralizedTBKWalkGenerator(
        seed_topology="brent_kung",
        orders=["row_desc", "col_desc"],
        n_random_trials=1,
    )
    results = gen.generate(n)
    assert len(results) >= 1
    for r in results:
        assert r.cell_map.standard_is_zero_deficient
        assert valid_cascade(r.cell_map.data)


def test_gtbk_lin_registered_globally() -> None:
    assert "gtbk_lin" in list_generators()
    gen = get("gtbk_lin")
    assert isinstance(gen, GTBKLinGenerator)


def test_generalized_tbk_walk_registered_globally() -> None:
    assert "generalized_tbk_walk" in list_generators()
    gen = get("generalized_tbk_walk")
    assert isinstance(gen, GeneralizedTBKWalkGenerator)
