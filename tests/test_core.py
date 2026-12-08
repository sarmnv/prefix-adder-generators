"""Smoke tests for core abstractions and helpers."""

from __future__ import annotations

import numpy as np
import pytest

from prefixgen.core.cell_map import (
    compute_fanouts,
    compute_spans,
    generate_base_matrix,
    legalize_completion,
    level_max_spans,
    max_fanout,
    max_span,
    update_level_map,
    valid_cascade,
)
from prefixgen.core.pareto import ParetoFront, ParetoPoint, filter_pareto
from prefixgen.core.sparse import build_source_lists, sparse_depth
from prefixgen.core.types import CellMap


def _ripple_matrix(n: int) -> np.ndarray:
    """Return a legalized ripple-carry matrix."""
    return legalize_completion(generate_base_matrix(n))


def _sklansky_matrix(n: int) -> np.ndarray:
    """Explicit Sklansky construction for small n."""
    M = generate_base_matrix(n)
    for i in range(n):
        t, now, x = i, i, 1
        while t > 0:
            if t & 1:
                now -= x
                M[i, now] = 1
            t >>= 1
            x <<= 1
    return legalize_completion(M)


def _brent_kung_matrix(n: int) -> np.ndarray:
    """Explicit Brent-Kung construction for small n."""
    M = generate_base_matrix(n)
    t = 2
    while t < n:
        for i in range(t - 1, n, t):
            M[i, i - t + 1] = 1
        t <<= 1
    return legalize_completion(M)


class TestCellMap:
    def test_ripple_invariants(self) -> None:
        for n in [4, 8, 16]:
            cm = CellMap(n, _ripple_matrix(n))
            assert cm.cells == n - 1
            assert cm.depth == n
            assert cm.standard_depth == n - 1
            assert cm.is_zero_deficient
            assert cm.standard_is_zero_deficient

    def test_brent_kung_depth(self) -> None:
        for n in [8, 16, 32]:
            cm = CellMap(n, _brent_kung_matrix(n))
            # prefixgen depth includes the input level.
            expected_depth = 2 * int(np.log2(n)) - 1
            assert cm.depth == expected_depth

    def test_sklansky_depth(self) -> None:
        for n in [8, 16, 32]:
            cm = CellMap(n, _sklansky_matrix(n))
            expected_depth = int(np.ceil(np.log2(n))) + 1
            assert cm.depth == expected_depth

    def test_hash_and_equality(self) -> None:
        cm1 = CellMap(8, _ripple_matrix(8))
        cm2 = CellMap(8, _ripple_matrix(8).copy())
        cm3 = CellMap(8, _sklansky_matrix(8))
        assert cm1 == cm2
        assert hash(cm1) == hash(cm2)
        assert cm1 != cm3

    def test_upper_triangle_must_be_zero(self) -> None:
        M = generate_base_matrix(4)
        M[0, 1] = 1  # invalid upper-triangle cell
        with pytest.raises(ValueError):
            CellMap(4, M)

    def test_invalid_shape_raises(self) -> None:
        with pytest.raises(ValueError):
            CellMap(4, np.eye(5, dtype=np.uint8))


class TestCellMapHelpers:
    def test_legalize_completion_makes_valid_cascade(self) -> None:
        for n in [4, 8, 16]:
            M = legalize_completion(generate_base_matrix(n))
            assert valid_cascade(M)

    def test_update_level_map_matches_cellmap_depth(self) -> None:
        for n in [4, 8, 16]:
            M = _ripple_matrix(n)
            levels = update_level_map(M)
            assert levels.max() == CellMap(n, M).depth

    def test_ripple_max_fanout(self) -> None:
        M = _ripple_matrix(8)
        assert max_fanout(M) == 1

    def test_compute_fanouts_counts_consumers(self) -> None:
        M = _ripple_matrix(8)
        fo = compute_fanouts(M)
        # The last carry (7, 0) is consumed by no cell; its output only feeds
        # the cout port, so its operation-graph fanout is 0.
        assert fo[(7, 0)] == 0
        # Primary input bit 0 feeds exactly one cell: the GREY cell (1, 0).
        assert fo[(0, 0)] == 1

    def test_sparse_depth_matches_level_map(self) -> None:
        matrices = {
            "ripple": _ripple_matrix(8),
            "brent_kung": _brent_kung_matrix(8),
            "sklansky": _sklansky_matrix(8),
        }
        for name, M in matrices.items():
            row_sources, _ = build_source_lists(M)
            expected = int(update_level_map(M).max())
            assert sparse_depth(row_sources, len(M)) == expected, name


class TestCellMapSpans:
    """Wiring proxies: horizontal spans (Harris wiring-tracks analogue)."""

    def test_ripple_spans(self) -> None:
        M = _ripple_matrix(8)
        cm = CellMap(8, M)
        # Row x holds a single cell reaching from column x to column 0.
        assert max_span(M) == 7
        assert cm.max_span == 7
        assert cm.level_max_spans == (0, 1, 2, 3, 4, 5, 6, 7)
        assert all(isinstance(v, int) for v in cm.level_max_spans)
        assert level_max_spans(M) == cm.level_max_spans

    def test_sklansky_spans(self) -> None:
        M = _sklansky_matrix(8)
        cm = CellMap(8, M)
        assert cm.max_span == 4
        assert cm.level_max_spans == (0, 1, 2, 4)

    def test_brent_kung_spans(self) -> None:
        M = _brent_kung_matrix(8)
        cm = CellMap(8, M)
        assert cm.max_span == 6
        assert cm.level_max_spans == (0, 1, 2, 4, 6)

    def test_total_span_is_constant_identity(self) -> None:
        # Per-row spans telescope to x (column 0 always holds a cell), so the
        # sum over the whole network is n(n-1)/2 for every network of size n.
        for name, fn in (
            ("ripple", _ripple_matrix),
            ("sklansky", _sklansky_matrix),
            ("brent_kung", _brent_kung_matrix),
        ):
            M = fn(8)
            assert sum(compute_spans(M).values()) == 28, name

    def test_fanout_std_regularity_proxy(self) -> None:
        # Ripple is a uniform chain (fanout ~1 everywhere), Sklansky has a
        # broad fanout spread; the std must reflect that ordering.
        ripple_std = CellMap(8, _ripple_matrix(8)).fanout_std
        bk_std = CellMap(8, _brent_kung_matrix(8)).fanout_std
        sklansky_std = CellMap(8, _sklansky_matrix(8)).fanout_std
        assert 0 < ripple_std < bk_std < sklansky_std


class TestCellMapDigest:
    def test_digest_is_stable_hex_sha256(self) -> None:
        cm = CellMap(8, _ripple_matrix(8))
        assert len(cm.digest) == 64
        assert all(c in "0123456789abcdef" for c in cm.digest)
        # Equal matrices must yield equal digests.
        cm2 = CellMap(8, _ripple_matrix(8))
        assert cm.digest == cm2.digest
        # Different matrices must yield different digests.
        cm3 = CellMap(8, _brent_kung_matrix(8))
        assert cm.digest != cm3.digest

    def test_hash_is_stable_between_instances(self) -> None:
        cm1 = CellMap(8, _ripple_matrix(8))
        cm2 = CellMap(8, _ripple_matrix(8))
        assert hash(cm1) == hash(cm2)


class TestPareto:
    def test_filter_pareto_minimizes_both(self) -> None:
        items = [(5, 10), (4, 12), (3, 15), (4, 11), (5, 9)]
        filtered = filter_pareto(items, key_fn=lambda x: x)
        assert (3, 15) in filtered
        assert (4, 11) in filtered
        assert (5, 9) in filtered
        assert (5, 10) not in filtered
        assert (4, 12) not in filtered

    def test_pareto_front_deduplicates(self) -> None:
        cm = CellMap(4, _ripple_matrix(4))
        front = ParetoFront()
        assert front.add(ParetoPoint(cm, "a"))
        assert not front.add(ParetoPoint(cm, "b"))
        assert len(front) == 1


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
