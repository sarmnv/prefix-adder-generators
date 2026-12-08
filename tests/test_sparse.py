"""Tests for sparse Sklansky and sparse-reinforced generators."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.sparse import (
    SparseReinforcedGenerator,
    SparseReinforcedSweepGenerator,
    SparseSklanskyGenerator,
    SparseSklanskySweepGenerator,
)
from prefixgen.gen.registry import get, list_generators


@pytest.mark.parametrize("base", ["sklansky", "lin_dp"])
@pytest.mark.parametrize("n", [8, 16, 32])
def test_sparse_sklansky_default(base: str, n: int) -> None:
    gen = SparseSklanskyGenerator(base=base)
    results = gen.generate(n)
    assert len(results) == 1
    cm = results[0].cell_map
    assert valid_cascade(cm.data)
    assert cm.standard_depth <= n - 1


@pytest.mark.parametrize("base", ["sklansky", "lin_dp"])
def test_sparse_sklansky_target_depth(base: str) -> None:
    n = 16
    target = 5
    gen = SparseSklanskyGenerator(base=base, depth=target)
    results = gen.generate(n)
    assert len(results) == 1
    cm = results[0].cell_map
    assert valid_cascade(cm.data)
    assert cm.standard_depth <= target


def test_sparse_sklansky_unknown_base_raises() -> None:
    with pytest.raises(ValueError):
        SparseSklanskyGenerator(base="no_such_base").generate(16)


def test_sparse_sklansky_sweep() -> None:
    n = 16
    gen = SparseSklanskySweepGenerator(max_fanout_values=[4, 8, 16])
    results = gen.generate(n)
    assert results
    for r in results:
        assert valid_cascade(r.cell_map.data)


@pytest.mark.parametrize("base", ["sklansky", "lin_dp"])
@pytest.mark.parametrize("n", [8, 16, 32])
def test_sparse_reinforced_default(base: str, n: int) -> None:
    gen = SparseReinforcedGenerator(base=base)
    results = gen.generate(n)
    assert len(results) == 1
    cm = results[0].cell_map
    assert valid_cascade(cm.data)
    assert cm.standard_depth <= n - 1


@pytest.mark.parametrize("base", ["sklansky", "lin_dp"])
def test_sparse_reinforced_target_depth(base: str) -> None:
    n = 16
    target = 5
    gen = SparseReinforcedGenerator(base=base, depth=target)
    results = gen.generate(n)
    assert len(results) == 1
    cm = results[0].cell_map
    assert valid_cascade(cm.data)
    assert cm.standard_depth <= target


def test_sparse_reinforced_unknown_base_raises() -> None:
    with pytest.raises(ValueError):
        SparseReinforcedGenerator(base="no_such_base").generate(16)


def test_sparse_reinforced_sweep() -> None:
    n = 16
    gen = SparseReinforcedSweepGenerator(
        bases=["sklansky"], depths=[4, 5], max_fanout_values=[4, 8]
    )
    results = gen.generate(n)
    assert results
    for r in results:
        assert valid_cascade(r.cell_map.data)


def test_sparse_generators_registered_globally() -> None:
    for name in (
        "sparse_sklansky",
        "sparse_sklansky_sweep",
        "sparse_reinforced",
        "sparse_reinforced_sweep",
    ):
        assert name in list_generators()
        gen = get(name)
        assert gen is not None
