"""Tests for buffer-estimation proxies (TODO #14)."""

from __future__ import annotations

import pytest

import prefixgen.gen.analytical  # noqa: F401  # register analytical families
import prefixgen.gen.parametric  # noqa: F401  # register parametric families
from prefixgen.core.cell_map import (
    _buffer_tree_extra_levels,
    _buffer_tree_nodes,
    buffered_depth,
    cells_per_column,
    compute_fanouts,
    estimated_buffer_cells,
    fanout_histogram,
    generate_base_matrix,
    legalize_completion,
    max_cells_per_column,
    max_fanout,
    update_level_map,
)
from prefixgen.gen.registry import get as get_generator


def _ripple(n: int):
    return legalize_completion(generate_base_matrix(n))


class TestBufferTreeMath:
    """Hand-checks of the full-t-ary tree estimates."""

    @pytest.mark.parametrize(
        ("leaves", "expected"),
        [(0, 0), (1, 0), (2, 0), (3, 1), (4, 2), (5, 3), (9, 7)],
    )
    def test_nodes_binary(self, leaves: int, expected: int) -> None:
        assert _buffer_tree_nodes(leaves, 2) == expected

    @pytest.mark.parametrize(
        ("leaves", "expected"),
        [(0, 0), (3, 0), (4, 1), (5, 1), (7, 2), (9, 3)],
    )
    def test_nodes_ternary(self, leaves: int, expected: int) -> None:
        assert _buffer_tree_nodes(leaves, 3) == expected

    @pytest.mark.parametrize(
        ("leaves", "expected"),
        [(0, 0), (2, 0), (3, 1), (4, 1), (5, 2), (8, 2), (9, 3)],
    )
    def test_extra_levels_binary(self, leaves: int, expected: int) -> None:
        assert _buffer_tree_extra_levels(leaves, 2) == expected

    def test_target_below_two_raises(self) -> None:
        with pytest.raises(ValueError):
            _buffer_tree_nodes(4, 1)


class TestFanoutHistogram:
    def test_histogram_covers_all_nodes(self) -> None:
        for name in ("ripple", "brent_kung", "sklansky", "kogge_stone"):
            cm = get_generator(name).generate(8)[0].cell_map
            hist = fanout_histogram(cm.data)
            n_nodes = sum(hist.values())
            # diagonal primary inputs + off-diagonal cells
            assert n_nodes == 8 + cm.cells
            assert max(hist) == max_fanout(cm.data)

    def test_histogram_is_sorted(self) -> None:
        cm = get_generator("sklansky").generate(8)[0].cell_map
        hist = fanout_histogram(cm.data)
        assert list(hist) == sorted(hist)


class TestEstimatedBufferCells:
    def test_fanout_bounded_networks_need_no_buffers(self) -> None:
        # ripple has fanout 1 in the compressed operation graph
        cm = get_generator("ripple").generate(8)[0].cell_map
        assert max_fanout(cm.data) == 1
        assert estimated_buffer_cells(cm.data, 2) == 0
        assert buffered_depth(cm.data, 2) == int(update_level_map(cm.data).max())

    def test_high_fanout_networks_need_buffers(self) -> None:
        # NB: in the *compressed* graph even Kogge-Stone has fanout up to 4
        # (paper fan-out 2 is a property of the buffered circuit, see
        # docs/dev/fanout-duplication-model.md)
        for name in ("sklansky", "kogge_stone"):
            cm = get_generator(name).generate(8)[0].cell_map
            assert max_fanout(cm.data) > 2
            assert estimated_buffer_cells(cm.data, 2) > 0

    def test_monotone_in_target(self) -> None:
        cm = get_generator("sklansky").generate(16)[0].cell_map
        counts = [
            estimated_buffer_cells(cm.data, t) for t in (2, 3, 4, 8)
        ]
        assert counts == sorted(counts, reverse=True)

    def test_target_below_two_raises(self) -> None:
        with pytest.raises(ValueError):
            estimated_buffer_cells(_ripple(8), 1)


class TestBufferedDepth:
    def test_bounded_networks_keep_depth(self) -> None:
        for name in ("ripple", "kogge_stone"):
            cm = get_generator(name).generate(8)[0].cell_map
            assert buffered_depth(cm.data, 2) == int(update_level_map(cm.data).max())

    def test_sklansky_grows(self) -> None:
        cm = get_generator("sklansky").generate(8)[0].cell_map
        assert buffered_depth(cm.data, 2) > int(update_level_map(cm.data).max())

    def test_never_below_unbuffered_depth(self) -> None:
        for name in ("brent_kung", "ladner_fischer_2", "han_carlson_2", "c2", "zhu"):
            cm = get_generator(name).generate(16)[0].cell_map
            assert buffered_depth(cm.data, 2) >= int(update_level_map(cm.data).max())

    def test_extra_levels_match_hand_computation(self) -> None:
        # buffered depth = unbuffered depth + tallest buffer tree below any node
        counts = compute_fanouts
        cm = get_generator("sklansky").generate(4)[0].cell_map
        assert buffered_depth(cm.data, 2) == int(update_level_map(cm.data).max()) + max(
            _buffer_tree_extra_levels(c, 2) for c in counts(cm.data).values()
        )


class TestCellsPerColumn:
    """Column-density metric (Zimmermann #max analogue, TODO #16)."""

    def test_output_column_excluded(self) -> None:
        # Column 0 always holds exactly n-1 cells (one per row) and must not
        # be counted, otherwise the metric degenerates to n-1 for every net.
        for name in ("ripple", "brent_kung", "sklansky", "kogge_stone"):
            cm = get_generator(name).generate(8)[0].cell_map
            cpc = cells_per_column(cm.data)
            assert len(cpc) == 7
            assert sum(cpc) == cm.cells - 7

    def test_ripple_is_column_empty(self) -> None:
        # ripple chains only along the diagonal: no internal columns at all
        cm = get_generator("ripple").generate(8)[0].cell_map
        assert cells_per_column(cm.data) == (0,) * 7
        assert max_cells_per_column(cm.data) == 0

    def test_dense_networks_have_dense_columns(self) -> None:
        cm = get_generator("kogge_stone").generate(8)[0].cell_map
        assert max_cells_per_column(cm.data) == 3
        cm = get_generator("brent_kung").generate(8)[0].cell_map
        assert max_cells_per_column(cm.data) == 2

    def test_max_never_exceeds_cells(self) -> None:
        for name in ("brent_kung", "ladner_fischer_2", "han_carlson_2", "c2"):
            cm = get_generator(name).generate(16)[0].cell_map
            assert max_cells_per_column(cm.data) <= cm.cells
