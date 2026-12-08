"""LYD depth-size optimal prefix circuits (Lakshmivarahan-Yang-Dhall, 1987)."""

from __future__ import annotations

import math
from typing import Any, NamedTuple

import numpy as np

from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.analytical._utils import layered_nodes, nodes_to_cellmap
from prefixgen.gen.base import Generator


def _ceil_lg(x: int) -> int:
    return int(math.ceil(math.log2(x))) if x > 1 else 0


# ---------------------------------------------------------------------------
#  Q(m): the (s, d)-optimal block of Section 6.4.1
# ---------------------------------------------------------------------------


def _q_nodes(t: int) -> tuple[list[tuple[int, int, int]], list[tuple[int, int, int]]]:
    """Return nodes of ``Q(n2)`` with ``n2 = t(t+1)/2 + 1`` inputs.

    Returns ``(tree_nodes, fill_nodes)``.  The tree spans levels ``1..t`` and
    produces checkpoint prefixes ``1:pos_k`` at ``pos_k = 1 + k(k-1)/2``.
    The fill level ``g_{t+1}`` is moved to level ``t+2`` in the LYD circuit.
    """
    if t < 1:
        return [], []
    g: dict[tuple[int, int], tuple[int, int]] = {}
    g[(1, 1)] = (1, 2)
    if t >= 2:
        g[(1, 2)] = (3, 4)
    for j in range(3, t + 1):
        pl, pr = g[(1, j - 1)]
        g[(1, j)] = (pl + (j - 1), pr + (j - 1))
    for i in range(2, t + 1):
        g[(i, 1)] = (g[(i - 1, 1)][1], g[(i - 1, 2)][1])
        for j in range(2, t + 2 - i):
            r = g[(i - 1, j + 1)][1]
            g[(i, j)] = (r, r + 1)
    tree = [(lev, x, y) for (lev, _), (x, y) in sorted(g.items())]

    fill: list[tuple[int, int, int]] = []
    for i in range(1, t):
        y = g[(i, 1)][1]
        for j in range(1, i + 1):
            fill.append((t + 1, y, y + j))
    return tree, fill


def _q_size(t: int) -> int:
    """Number of operation nodes of ``Q``: ``t^2``."""
    return t * t


def _q_t(n2: int) -> int:
    """Invert ``n2 = t(t+1)/2 + 1``; raises if *n2* is not of this form."""
    t = int((math.sqrt(8 * n2 - 7) - 1) / 2)
    if t < 1 or t * (t + 1) // 2 + 1 != n2:
        raise ValueError(f"n2={n2} is not of the form t(t+1)/2 + 1")
    return t


# ---------------------------------------------------------------------------
#  n_i selection (the book's algorithm)
# ---------------------------------------------------------------------------


class LYDSplit(NamedTuple):
    n1: int
    n2: int
    n3: int
    n4: int
    d: int


def _split_case2(n: int) -> LYDSplit:
    """Explicit tables for ``9 <= n < 64`` (Case II of the algorithm)."""
    if n < 16:  # 8 <= n < 16
        d = 4 if n < 12 else 5
        if n < 14:
            return LYDSplit(4, 4, d - 4, n - (d + 4), d)
        return LYDSplit(5, 7, d - 5, n - (d + 7), d)
    if n < 32:  # 16 <= n < 32
        d = 5 if n <= 20 else 6
        if n < 22:
            return LYDSplit(8, 7, d - 5, n - (d + 10), d)
        if n < 25:
            return LYDSplit(9, 11, 0, n - (d + 14), d)
        return LYDSplit(n - (d + 11), 11, 0, d, d)
    # 32 <= n < 64
    d = 6 if n < 33 else (7 if n < 54 else 8)
    if n < 35:
        return LYDSplit(16, 11, d - 6, n - (d + 21), d)
    if n < 39:
        return LYDSplit(17, 16, 0, n - 33, d)
    if n < 57:
        return LYDSplit(n - (2 * d + 9), 16, d - 7, d, d)
    if n < 62:
        return LYDSplit(33, 22, 0, n - 55, d)
    return LYDSplit(n - 30, 22, 0, 8, d)


def _split_case1(n: int) -> LYDSplit:
    """Threshold algorithm for ``n >= 64`` (Case I)."""
    k = _ceil_lg(n)
    # depth ranges per subcase; try shallowest first, fall back if invalid
    if n > 3 * (1 << (k - 2)) + (3 * k - 10) + k * (k + 1) // 2:
        candidates = [2 * k - 3]
    elif n > (1 << (k - 1)) + (3 * k - 11) + k * (k - 1) // 2:
        candidates = [2 * k - 4, 2 * k - 3]
    elif n > 3 * (1 << (k - 3)) + (3 * k - 13) + k * (k - 1) // 2:
        candidates = [2 * k - 5, 2 * k - 4, 2 * k - 3]
    else:
        candidates = [2 * k - 6, 2 * k - 5, 2 * k - 4, 2 * k - 3]

    for d in candidates:
        b1 = (1 << (k - 1)) + 2 * d + k * (k - 1) // 2 - 1
        b2 = (1 << (k - 1)) + 2 * d + k * (k - 3) // 2
        b3 = (1 << (k - 2)) + 2 * d + k * (k - 3) // 2
        if n > b1:
            n4 = d
            n3 = d - (k + 2)
            n2 = k * (k + 1) // 2 + 1
            split = LYDSplit(n - (n2 + n3 + n4), n2, n3, n4, d)
        elif n > b2:
            n2 = k * (k + 1) // 2 + 1
            n3 = d - (k + 2)
            split = LYDSplit(
                (1 << (k - 1)) + 1,
                n2,
                n3,
                n - (1 << (k - 1)) - 1 - n2 - n3,
                d,
            )
        elif n > b3:
            n4 = d
            n3 = d - (k + 1)
            n2 = k * (k - 1) // 2 + 1
            split = LYDSplit(n - (n2 + n3 + n4), n2, n3, n4, d)
        else:
            n2 = k * (k - 1) // 2 + 1
            n3 = d - (k + 1)
            split = LYDSplit(
                (1 << (k - 2)) + 1,
                n2,
                n3,
                n - (1 << (k - 2)) - 1 - n2 - n3,
                d,
            )
        if _valid_split(n, split):
            return split
    raise RuntimeError(f"no valid LYD split found for n={n}")


def _valid_split(n: int, s: LYDSplit) -> bool:
    if s.n1 <= 0 or s.n2 <= 0 or s.n4 <= 0 or s.n3 < 0:
        return False
    if s.n1 + s.n2 + s.n3 + s.n4 != n:
        return False
    try:
        tq = _q_t(s.n2)
    except ValueError:
        return False
    t1 = _ceil_lg(s.n1)
    if max(t1, tq) + 2 + s.n3 != s.d:
        return False
    if s.n4 > s.d:
        return False
    return True


def lyd_split(n: int) -> LYDSplit:
    """Return the ``(n1, n2, n3, n4, d)`` decomposition of ``LYD(n)``."""
    if n < 9:
        raise ValueError(f"LYD is defined for n >= 9, got {n}")
    if n < 64:
        split = _split_case2(n)
        if not _valid_split(n, split):
            raise RuntimeError(f"invalid LYD split {split} for n={n}")
        return split
    return _split_case1(n)


def lyd_depth(n: int) -> int:
    """Return the paper standard depth of ``LYD(n)``."""
    return lyd_split(n).d


# ---------------------------------------------------------------------------
#  Construction
# ---------------------------------------------------------------------------


def build_lyd_matrix(n: int) -> np.ndarray:
    """Build the LYD circuit for width *n* as a lower-triangular prefix matrix."""
    s = lyd_split(n)
    t1 = _ceil_lg(s.n1)
    tq = _q_t(s.n2)

    nodes: list[tuple[int, int]] = []

    # Part 1: CR(n1) = layered circuit on lines 1..n1.
    nodes.extend(layered_nodes(s.n1))

    # Part 2: Q tree (local lines 1..n2 remapped by +n1), link, fill.
    tree, fill = _q_nodes(tq)
    merged_top = tq == t1 + 1
    pos_tq = 1 + tq * (tq - 1) // 2
    if merged_top:
        tree = [(lv, x, y) for lv, x, y in tree if not (x == pos_tq and y == s.n2)]
    nodes.extend((x + s.n1, y + s.n1) for _, x, y in tree)
    last_link = tq if merged_top else tq + 1
    for k in range(1, last_link + 1):
        pos = 1 + k * (k - 1) // 2
        nodes.append((s.n1, s.n1 + pos))
    if merged_top:
        nodes.append((s.n1 + pos_tq, s.n1 + s.n2))
    nodes.extend((x + s.n1, y + s.n1) for _, x, y in fill)

    # Part 3: serial tail.
    base = s.n1 + s.n2
    nodes.extend((base + j - 1, base + j) for j in range(1, s.n3 + 1))

    # Part 4: serial block chain + fill fan.
    n0 = base + s.n3
    nodes.extend((n0 + i, n0 + i + 1) for i in range(1, s.n4))
    nodes.extend((n0, n0 + j) for j in range(1, s.n4 + 1))

    return nodes_to_cellmap(n, nodes)


class LYDGenerator(Generator):
    """LYD depth-size optimal prefix circuit (Lakshmivarahan-Yang-Dhall, 1987).

    Produces a single zero-deficient circuit per width ``n >= 9`` with the
    algorithmic depth from the paper.
    """

    name = "lyd"

    def generate(self, n: int, **params: Any) -> list[GeneratorResult]:
        if n < 9:
            raise ValueError(f"LYD is defined for n >= 9, got {n}")
        cm = CellMap(n, build_lyd_matrix(n))
        expected = lyd_depth(n)
        if cm.standard_depth != expected:
            raise RuntimeError(
                f"LYD({n}) depth mismatch: expected {expected}, got {cm.standard_depth}"
            )
        if not cm.standard_is_zero_deficient:
            raise RuntimeError(
                f"LYD({n}) is not ZD: depth={cm.standard_depth}, cells={cm.cells}"
            )
        return [GeneratorResult(cell_map=cm, generator=self.name)]
