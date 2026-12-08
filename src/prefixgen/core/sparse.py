"""Sparse helpers for prefix-network traversal.

These routines work with explicit source-column lists instead of dense
matrices, so operations such as trial cell removals and depth updates cost
``O(cells)`` rather than ``O(N^2)``.
"""
from __future__ import annotations

import bisect

import numpy as np


def build_source_lists(
    M: np.ndarray,
) -> tuple[list[list[int]], list[list[int]]]:
    """Return row-wise and column-wise source lists for a sparse prefix tree.

    ``row_sources[x]`` is the sorted list of columns ``y <= x`` with
    ``M[x, y] == 1`` (including the diagonal ``y == x``).
    ``col_rows[y]`` is the sorted list of rows ``x > y`` with ``M[x, y] == 1``.
    """
    n = len(M)
    row_sources: list[list[int]] = []
    col_rows: list[list[int]] = [[] for _ in range(n)]
    for x in range(n):
        srcs = np.where(M[x, : x + 1] == 1)[0].tolist()
        row_sources.append(srcs)
        for y in srcs:
            if y != x:
                col_rows[y].append(x)
    for y in range(n):
        col_rows[y].sort()
    return row_sources, col_rows


def sparse_depth(row_sources: list[list[int]], n: int) -> int:
    """Compute network depth using only existing cells.

    Levels are 1-based (primary inputs are at level 1), matching
    :func:`prefixgen.core.cell_map.update_level_map`.  Depth is the maximum
    level over all cells, which is not necessarily located in the last row.
    """
    source_level: list[dict[int, int]] = [{0: 1} for _ in range(n)]
    for x in range(1, n):
        srcs = row_sources[x]
        last_y = x
        last_level = 1  # level of the block to the right; starts at diagonal.
        # Walk sources right-to-left, excluding the diagonal.
        for y in reversed(srcs[:-1]):
            below = source_level[last_y - 1][y]
            level_y = max(last_level, below) + 1
            source_level[x][y] = level_y
            last_y = y
            last_level = level_y
        source_level[x][x] = 1
    return max(level for row in source_level for level in row.values())


def valid_cascade_sparse(row_sources: list[list[int]]) -> bool:
    """Sparse ``O(cells)`` version of :func:`prefixgen.core.cell_map.valid_cascade`."""
    n = len(row_sources)
    for x in range(n - 1, 0, -1):
        last_y = x
        for y in reversed(row_sources[x]):
            if y == x:
                continue
            srcs = row_sources[last_y - 1]
            idx = bisect.bisect_left(srcs, y)
            if idx == len(srcs) or srcs[idx] != y:
                return False
            last_y = y
    return True
