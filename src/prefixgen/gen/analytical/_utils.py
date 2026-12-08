"""Shared construction utilities for analytical generators.

The node notation follows the Lin-Shih/Snir literature: a node is a pair
``(i, j)`` (1-based) meaning "combine the current prefix block ending at line
``i`` with the block on line ``j`` to produce a new block ending at line ``j``".
"""

from __future__ import annotations

import math

import numpy as np


def layered_nodes(n: int) -> list[tuple[int, int]]:
    """Return nodes of Snir's layered prefix circuit ``P(n)``.

    The construction is the ``g_k`` sets from Section 2 of Snir (1986) and
    Section 2 of Lin & Shih (1999).  Nodes are returned in topological order.
    """
    if n < 1:
        raise ValueError(f"n must be positive, got {n}")
    m = math.ceil(math.log2(n)) if n > 1 else 1
    nodes: list[tuple[int, int]] = []

    # Upward phase: g_t for t = 1..m.
    for t in range(1, m + 1):
        k = 1
        while True:
            i = k * (1 << t) - (1 << (t - 1))
            j = min(n, k * (1 << t))
            if i >= n:
                break
            if i < j:
                nodes.append((i, j))
            k += 1

    # Downward phase: g_{m+t} for t = 1..m-1.
    for t in range(1, m):
        step = 1 << (m - t)
        half = 1 << (m - t - 1)
        kmax = int(math.floor((n - 1) / step - 0.5 + 1e-9))
        for k in range(1, kmax + 1):
            i = k * step
            j = i + half
            if j > n:
                break
            nodes.append((i, j))

    return nodes


def serial_nodes(n: int) -> list[tuple[int, int]]:
    """Return nodes of the serial circuit ``S(n)``: ``(k, k+1)`` for ``k=1..n-1``."""
    if n < 1:
        raise ValueError(f"n must be positive, got {n}")
    return [(k, k + 1) for k in range(1, n)]


def nodes_to_cellmap(n: int, nodes: list[tuple[int, int]]) -> np.ndarray:
    """Convert article nodes into a lower-triangular prefix matrix.

    Each node ``(i, j)`` requires the current block on line ``i`` to end at
    ``i`` and the current block on line ``j`` to start at ``i + 1``.  It
    produces the block ``(i', j)`` where ``i'`` is the start of the left block,
    which becomes matrix cell ``(j - 1, i' - 1)`` (0-based).
    """
    if n < 1:
        raise ValueError(f"n must be positive, got {n}")
    blocks = {j: (j, j) for j in range(1, n + 1)}
    M = np.eye(n, dtype=np.uint8)
    for i, j in nodes:
        li, ri = blocks[i]
        lj, rj = blocks[j]
        if ri != i or lj != i + 1 or rj != j:
            raise RuntimeError(
                f"node ({i}, {j}): left block {blocks[i]}, right block {blocks[j]}"
            )
        M[j - 1, li - 1] = 1
        blocks[j] = (li, j)
    for j in range(1, n + 1):
        if blocks[j] != (1, j):
            raise RuntimeError(f"line {j} final block {blocks[j]} is not the prefix")
    return M


def compose_blocks(
    blocks: list[tuple[list[tuple[int, int]], int]],
) -> tuple[list[tuple[int, int]], int]:
    """Compose prefix blocks left to right: ``B1 • B2 • … • Bk``.

    Each block is ``(nodes, n_inputs)``.  In the composition, block ``k``'s
    line ``j`` becomes line ``offset + j`` (1-based), where ``offset`` is the
    number of inputs of the preceding part minus one; its line 1 starts with
    the full prefix of the preceding part.
    """
    out: list[tuple[int, int]] = []
    offset = 0
    for nodes, nb in blocks:
        out.extend((offset + i, offset + j) for i, j in nodes)
        offset += nb - 1
    return out, offset + 1


def serial_compose(base: np.ndarray, extra_rows: int) -> np.ndarray:
    """``B(m) · S(extra_rows + 1)``: extend a prefix matrix with col-0-only rows.

    This is the serial composition used in Snir's case (a) and in the
    Lin-Shih walk: each new row carries only the column-0 cell, reading the
    previous row's prefix through the cascade.
    """
    if extra_rows < 0:
        raise ValueError(f"extra_rows must be non-negative, got {extra_rows}")
    m = len(base)
    n = m + extra_rows
    if n == m:
        return base.copy()
    M = np.eye(n, dtype=np.uint8)
    M[:m, :m] = base
    M[m:, 0] = 1
    return M
