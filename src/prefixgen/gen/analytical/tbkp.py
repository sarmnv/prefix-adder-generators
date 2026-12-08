"""Truncated Brent–Kung with pruning (TBKP) — deterministic ZD front.

The generator starts from a classical Brent–Kung matrix, prunes it to the
shallowest ZD point, and then repeatedly removes the bottom cell of a column
chain.  Each successful removal raises depth by exactly one and lowers the
cell count by exactly one, so the zero-deficiency invariant
``cells + depth == 2N - 1`` (prefixgen logic levels) is preserved.

The implementation keeps sparse row/column source lists so that each trial
removal costs ``O(cells)`` rather than ``O(N^2)``.
"""
from __future__ import annotations

import bisect

import numpy as np

from prefixgen.core.sparse import build_source_lists, sparse_depth, valid_cascade_sparse
from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.base import Generator
from prefixgen.gen.parametric import PARAMETRIC_GENERATORS


def _build_fanout_counts(
    row_sources: list[list[int]], n: int
) -> dict[tuple[int, int], int]:
    """Build fanout-counts dict from *row_sources*.

    Each entry ``counts[(r, c)]`` records how many cells consume the
    output of cell ``(r, c)``.  Matches the semantics of
    :func:`prefixgen.core.cell_map.compute_fanouts`.
    """
    counts: dict[tuple[int, int], int] = {}
    for x in range(n - 1, 0, -1):
        srcs = row_sources[x]
        if len(srcs) < 2:
            continue
        last_y = srcs[-1]
        for i in range(len(srcs) - 2, -1, -1):
            y = srcs[i]
            k1 = (x, last_y)
            counts[k1] = counts.get(k1, 0) + 1
            k2 = (last_y - 1, y)
            counts[k2] = counts.get(k2, 0) + 1
            last_y = y
    return counts


def _fanout_delta(
    x: int, y: int, row_sources: list[list[int]]
) -> dict[tuple[int, int], int]:
    """Return the fanout-count delta when cell ``(x, y)`` is removed.

    The result maps ``(r, c) -> diff`` where *diff* is added to the
    current fanout count for ``(r, c)``.
    """
    srcs = row_sources[x]
    idx = bisect.bisect_left(srcs, y)
    next_y = srcs[idx - 1] if idx > 0 else None
    last_y = srcs[idx + 1] if idx < len(srcs) - 1 else None

    delta: dict[tuple[int, int], int] = {}
    if last_y is not None:
        delta[(last_y - 1, y)] = -1
        if next_y is None:
            delta[(x, last_y)] = -1
    if next_y is not None:
        delta[(x, y)] = -1
        delta[(y - 1, next_y)] = -1
    if next_y is not None and last_y is not None:
        delta[(last_y - 1, next_y)] = 1
    return delta


def _prune_bk_sparse(
    M: np.ndarray,
    max_depth: int,
) -> tuple[np.ndarray, list[list[int]], list[list[int]]]:
    """Cascade-aware depth-preserving pruning using only existing cells.

    This is a sparse replacement for dense pruning when the input is already a
    legalized prefix tree (Brent–Kung).  It runs in ``O(passes * cells)``.
    """
    n = len(M)
    row_sources, col_rows = build_source_lists(M)
    changed = True
    while changed:
        changed = False
        for x in range(n - 1, 0, -1):
            i = 0
            srcs = row_sources[x]
            while i < len(srcs):
                y = srcs[i]
                if y == 0 or y == x:
                    i += 1
                    continue

                # Tentatively remove cell (x, y).
                M[x, y] = 0
                srcs.pop(i)
                if col_rows[y] and col_rows[y][-1] == x:
                    col_rows[y].pop()
                else:
                    col_rows[y].remove(x)

                ok = (
                    valid_cascade_sparse(row_sources)
                    and sparse_depth(row_sources, n) <= max_depth
                )

                if ok:
                    changed = True
                else:
                    # Revert.
                    M[x, y] = 1
                    bisect.insort(srcs, y)
                    bisect.insort(col_rows[y], x)
                    i += 1
    return M, row_sources, col_rows


class TruncatedBKPrunedGenerator(Generator):
    """Deterministic ZD family from greedy chain-bottom pruning.

    The generator starts from a pruned Brent–Kung matrix and repeatedly
    removes the bottom cell of a column chain.  Each successful removal
    raises depth by exactly one and lowers the cell count by exactly one,
    preserving the zero-deficiency invariant
    ``cells + depth == 2N - 1`` in prefixgen logic levels
    (``cells + standard_depth == 2N - 2`` in literature notation).

    Parameters
    ----------
    fanout_aware:
        If ``True``, candidates at each step are ranked by the predicted
        ``max_fanout`` after removal (lexicographic order is used as a
        tie-breaker).  This tends to produce a ZD walk with smaller fanout
        in the knee region, which usually maps to better practical delay.
        The default ``False`` preserves the original deterministic walk.
    """

    name = "truncated_bk_pruned"

    def __init__(self, fanout_aware: bool = False) -> None:
        self.fanout_aware = fanout_aware

    def generate(self, n: int, **kwargs: object) -> list[GeneratorResult]:
        if n <= 0:
            raise ValueError("n must be positive")
        if n == 1:
            return [
                GeneratorResult(
                    cell_map=CellMap(1, np.eye(1, dtype=np.uint8)),
                    generator=self.name,
                )
            ]

        raw_bk = PARAMETRIC_GENERATORS["brent_kung"].generate(n)[0]
        M, row_sources, col_rows = _prune_bk_sparse(
            raw_bk.cell_map.data.copy(),
            max_depth=raw_bk.depth,
        )
        chains: dict[int, tuple[int, int, int]] = {
            col: (rows[0], rows[-1], len(rows))
            for col, rows in enumerate(col_rows)
            if rows
        }
        cells = int(np.sum(M)) - n
        depth = sparse_depth(row_sources, n)
        valid_check_interval = max(1, n // 32)
        step = 0

        results: list[GeneratorResult] = []
        seen_depths: set[int] = set()
        while True:
            if depth + cells == 2 * n - 1 and depth not in seen_depths:
                seen_depths.add(depth)
                results.append(
                    GeneratorResult(
                        cell_map=CellMap(n, M.copy()),
                        generator=self.name,
                    )
                )
            if depth >= n:
                break

            candidates = [
                (end, col) for col, (_start, end, _length) in chains.items()
            ]
            removed = False

            if self.fanout_aware:
                candidates.sort()
                best_key: tuple[int, int, int] | None = None
                best_xy: tuple[int, int] | None = None
                best_new_depth: int = depth
                zd_checked = 0
                fanout_counts = _build_fanout_counts(row_sources, n)
                saved_delta: dict[tuple[int, int], int] = {}

                for x, y in candidates:
                    if not M[x, y]:
                        continue

                    saved_delta.clear()
                    delta = _fanout_delta(x, y, row_sources)
                    for key, diff in delta.items():
                        saved_delta[key] = fanout_counts.get(key, 0)
                        new_val = saved_delta[key] + diff
                        if new_val <= 0:
                            fanout_counts.pop(key, None)
                        else:
                            fanout_counts[key] = new_val

                    # Trial remove.
                    M[x, y] = 0
                    idx = bisect.bisect_left(row_sources[x], y)
                    row_sources[x].pop(idx)
                    col_rows[y].pop()
                    old_chain_y = chains.get(y)
                    if col_rows[y]:
                        chains[y] = (
                            col_rows[y][0],
                            col_rows[y][-1],
                            len(col_rows[y]),
                        )
                    elif y in chains:
                        del chains[y]

                    cells_after = cells - 1
                    if valid_cascade_sparse(row_sources):
                        new_depth = sparse_depth(row_sources, n)
                    else:
                        new_depth = n + 1
                    zd_ok = (
                        new_depth == depth + 1
                        and cells_after + new_depth == 2 * n - 1
                    )

                    if zd_ok:
                        zd_checked += 1
                        trial_max = max(fanout_counts.values()) if fanout_counts else 0
                        trial_key = (trial_max, x, y)
                        if best_key is None or trial_key < best_key:
                            best_key = trial_key
                            best_xy = (x, y)
                            best_new_depth = new_depth
                        if zd_checked >= 10:
                            # Revert trial and fanout before breaking.
                            M[x, y] = 1
                            bisect.insort(row_sources[x], y)
                            col_rows[y].append(x)
                            if old_chain_y is not None:
                                chains[y] = old_chain_y
                            elif y in chains:
                                del chains[y]
                            for key2, old_val in saved_delta.items():
                                if old_val <= 0:
                                    fanout_counts.pop(key2, None)
                                else:
                                    fanout_counts[key2] = old_val
                            break

                    # Revert trial.
                    M[x, y] = 1
                    bisect.insort(row_sources[x], y)
                    col_rows[y].append(x)
                    if old_chain_y is not None:
                        chains[y] = old_chain_y
                    elif y in chains:
                        del chains[y]
                    # Revert fanout.
                    for key2, old_val in saved_delta.items():
                        if old_val <= 0:
                            fanout_counts.pop(key2, None)
                        else:
                            fanout_counts[key2] = old_val

                if best_xy is not None:
                    x, y = best_xy
                    delta = _fanout_delta(x, y, row_sources)
                    for key, diff in delta.items():
                        new_val = fanout_counts.get(key, 0) + diff
                        if new_val <= 0:
                            fanout_counts.pop(key, None)
                        else:
                            fanout_counts[key] = new_val
                    M[x, y] = 0
                    idx = bisect.bisect_left(row_sources[x], y)
                    row_sources[x].pop(idx)
                    col_rows[y].pop()
                    if col_rows[y]:
                        chains[y] = (
                            col_rows[y][0],
                            col_rows[y][-1],
                            len(col_rows[y]),
                        )
                    else:
                        del chains[y]
                    cells = cells - 1
                    depth = best_new_depth
                    removed = True
            else:
                candidates.sort()
                for x, y in candidates:
                    if not M[x, y]:
                        continue

                    # Tentatively remove the bottom cell of the chain in column y.
                    M[x, y] = 0
                    idx = bisect.bisect_left(row_sources[x], y)
                    row_sources[x].pop(idx)
                    col_rows[y].pop()
                    old_chain_y = chains.get(y)
                    if col_rows[y]:
                        chains[y] = (
                            col_rows[y][0],
                            col_rows[y][-1],
                            len(col_rows[y]),
                        )
                    else:
                        del chains[y]
                    cells_after = cells - 1

                    if valid_cascade_sparse(row_sources):
                        new_depth = sparse_depth(row_sources, n)
                    else:
                        new_depth = n + 1
                    if (
                        new_depth == depth + 1
                        and cells_after + new_depth == 2 * n - 1
                    ):
                        cells = cells_after
                        depth = new_depth
                        removed = True
                        break

                    # Revert: this bottom cell is not critical at this step.
                    M[x, y] = 1
                    bisect.insort(row_sources[x], y)
                    col_rows[y].append(x)
                    if old_chain_y is not None:
                        chains[y] = old_chain_y
                    elif y in chains:
                        del chains[y]

            if not removed:
                break

            step += 1
            if step % valid_check_interval == 0 and not valid_cascade_sparse(
                row_sources
            ):
                raise RuntimeError(
                    "TruncatedBKPrunedGenerator produced an invalid cascade; "
                    "the bottom-cell independence assumption is violated for "
                    f"N={n}."
                )

        if not valid_cascade_sparse(row_sources):
            raise RuntimeError(
                f"TruncatedBKPrunedGenerator finished with an invalid cascade for N={n}."
            )

        # Results are already produced at unique, increasing depths.
        return results
