"""Cascade-aware pruning helpers.

These are intentionally low-level building blocks used by generators such as
``span_bounded`` and TBKP-style pruners.  They operate directly on
lower-triangular prefix matrices.
"""

from __future__ import annotations

import numpy as np


def _valid_depth(M: np.ndarray, max_depth: int) -> tuple[bool, int]:
    """Validate cascade and compute depth, exiting early if depth is exceeded.

    Returns ``(valid, depth)``.  ``valid`` is ``False`` if the cascade is
    broken or if any cell level exceeds ``max_depth``.
    """
    n = len(M)
    levels = np.zeros((n, n), dtype=int)
    levels[0, 0] = 1
    for x in range(1, n):
        levels[x, x] = 1
        last_y = x
        srcs = np.where(M[x, :x] == 1)[0]
        for y in reversed(srcs):
            if y != 0 and M[last_y - 1, y] == 0:
                return False, 0
            v = max(levels[x, last_y], levels[last_y - 1, y]) + 1
            if v > max_depth:
                return False, 0
            levels[x, y] = v
            last_y = y
    return True, int(levels.max())


def _prune_once(
    M: np.ndarray,
    max_depth: int,
    order: list[tuple[int, int]],
) -> np.ndarray:
    """Single cascade-aware pruning pass with a fixed cell evaluation order.

    Cells are considered for removal in the given order.  A cell is removed
    only if the resulting matrix remains a valid cascade whose depth does not
    exceed *max_depth*.
    """
    M = M.copy()
    np.fill_diagonal(M, 1)
    M[:, 0] = 1
    changed = True
    while changed:
        changed = False
        for i, j in order:
            if M[i, j] == 1:
                M[i, j] = 0
                ok, _ = _valid_depth(M, max_depth)
                if ok:
                    changed = True
                else:
                    M[i, j] = 1
    return M


def prune_to_depth(M: np.ndarray, max_depth: int) -> np.ndarray:
    """Prune a prefix matrix to *max_depth* using a default row-desc order.

    This is a convenience wrapper around :func:`_prune_once`.
    """
    n = len(M)
    np.fill_diagonal(M, 1)
    M[:, 0] = 1
    cells = [
        (i, j)
        for i in range(n - 1, 0, -1)
        for j in range(i - 1, 0, -1)
        if M[i, j] == 1
    ]
    return _prune_once(M, max_depth, cells)
