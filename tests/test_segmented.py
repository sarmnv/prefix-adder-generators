"""Tests for the segmented generator."""

from __future__ import annotations

import pytest

from prefixgen.core.cell_map import valid_cascade
from prefixgen.gen.analytical.segmented import SegmentedGenerator
from prefixgen.gen.registry import get, list_generators


@pytest.mark.parametrize("n", [8, 16, 32])
def test_segmented_default_pareto(n: int) -> None:
    gen = SegmentedGenerator()
    results = gen.generate(n)
    assert results
    for r in results:
        assert r.generator == "segmented"
        assert valid_cascade(r.cell_map.data)
        assert r.cell_map.n == n


def test_segmented_filter_modes() -> None:
    n = 16
    none_results = SegmentedGenerator(filter_mode="none").generate(n)
    pareto_results = SegmentedGenerator(filter_mode="pareto").generate(n)
    best_results = SegmentedGenerator(filter_mode="best_per_depth").generate(n)

    assert len(none_results) >= len(pareto_results)
    assert len(best_results) >= 1

    pareto_pairs = {(r.cell_map.standard_depth, r.cell_map.cells) for r in pareto_results}
    for r in none_results:
        pair = (r.cell_map.standard_depth, r.cell_map.cells)
        if pair not in pareto_pairs:
            # Every non-Pareto point must be dominated by at least one Pareto point.
            assert any(
                pd <= r.cell_map.standard_depth and pc <= r.cell_map.cells
                for pd, pc in pareto_pairs
            )

    best_depths = {r.cell_map.standard_depth for r in best_results}
    assert len(best_depths) == len(best_results)


def test_segmented_require_block_size() -> None:
    n = 16
    all_results = SegmentedGenerator(filter_mode="none").generate(n)
    filtered = SegmentedGenerator(
        filter_mode="none", require_block_size=4
    ).generate(n)
    assert len(filtered) <= len(all_results)
    for r in filtered:
        assert 4 in r.params["partition"]


def test_segmented_max_fanout() -> None:
    n = 16
    results = SegmentedGenerator(filter_mode="none", max_fanout=4).generate(n)
    for r in results:
        from prefixgen.core.cell_map import max_fanout as compute_max_fanout

        assert compute_max_fanout(r.cell_map.data) <= 4


def test_segmented_unknown_intra_raises() -> None:
    with pytest.raises(ValueError):
        SegmentedGenerator(intra_styles=["no_such_style"]).generate(16)


def test_segmented_unknown_inter_raises() -> None:
    with pytest.raises(ValueError):
        SegmentedGenerator(inter_styles=["no_such_style"]).generate(16)


def test_segmented_unknown_filter_mode() -> None:
    gen = SegmentedGenerator(filter_mode="no_such_mode")
    # The current implementation falls through to best_per_depth logic for any
    # unknown mode.  We just verify it does not crash.
    results = gen.generate(16)
    assert isinstance(results, list)


def test_segmented_registered_globally() -> None:
    assert "segmented" in list_generators()
    gen = get("segmented")
    assert isinstance(gen, SegmentedGenerator)
