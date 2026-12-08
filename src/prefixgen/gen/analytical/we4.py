"""WE4 depth-size optimal prefix circuit with fan-out 4 (JPDC, 2004).

Yen-Chun Lin, Jun-Wei Hsiao, "A new approach to constructing optimal
parallel prefix circuits with small depth", J. Parallel and Distributed
Computing, 64(1), 97–107 (2004).  DOI: 10.1016/j.jpdc.2003.09.004.

WE4 is a depth-size optimal (ZD) prefix circuit with fan-out 4, composed
from size-optimal blocks:

* ``Q(n)`` — Snir's layered circuit (same node set as in Lin-Shih/H4).
* ``W(n)``, ``S(2)`` — the small blocks from the H4 paper.
* ``WL(t)`` — SOPC(3·2^(t-3)+1, t, t+1), depth 2t−3, built from WL(5) by
  **Algorithm A**: ``WL(t+1) = (WA(t) • WB(t)) − v + {v_A, v_B}``, where
  WA/WB are WL(t) with nodes moved down (a pure re-schedule — same DAG),
  the deleted node ``v`` is the composed circuit's final prefix node, and
  the added nodes ``v_A = (n1, 2n1−1)`` (reading the *unfinished* seam
  block ``2:n1``) and ``v_B = (1, 2n1−1)`` restore the prefix.
* ``WV(t)`` — SOPC(9·2^(t-5)+1, t−1, t), depth 2t−4, built from WV(5) by
  the analogous **Algorithm B**.
* ``WG(t) = WL(t) • WL(t−1) • … • WL(5) • W(4)``.

The subtle part (vs. H4): the added node ``v_A`` must be processed while
the composition seam still holds the block ``2:n1`` — i.e. *before* the
left part's final prefix node.  We therefore build WL/WV with
level-tagged node lists and process nodes in paper-level order, which
places ``v_A`` exactly right.  Outer compositions (WG, WE4) are plain
concatenations as in H4.

Case 10 of the WE4 definition prints ``Q(n − 21·2^(t−5) + 9)``, which
gives a negative input count for the whole case range; the composition
arithmetic (Q + WV(t−1) + WG(t−2) − 2 = n) requires ``21·2^(t−6)``.
We use the corrected exponent and verify the input count of every
constructed circuit.
"""

from __future__ import annotations

import math
from typing import NamedTuple

import numpy as np

from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.analytical._utils import (
    compose_blocks,
    layered_nodes,
    nodes_to_cellmap,
)
from prefixgen.gen.analytical.h4 import _w_nodes
from prefixgen.gen.base import Generator

Node = tuple[int, int, int]  # (level, x, y), 1-based lines


class _Circuit(NamedTuple):
    nodes: list[Node]
    n: int
    ia: int
    level: int
    d: int


# ---------------------------------------------------------------------------
#  Base blocks WL(5) and WV(5) (Section 3 / Section 4, explicit node sets)
# ---------------------------------------------------------------------------

_WL5: list[Node] = [
    (1, 2, 3), (1, 6, 7), (1, 10, 11),
    (2, 3, 4), (2, 7, 8), (2, 11, 12),
    (3, 4, 5), (3, 8, 9), (3, 12, 13),
    (4, 5, 9),
    (5, 9, 13),
    (6, 1, 5), (6, 1, 9), (6, 1, 13),
    (7, 1, 2), (7, 1, 3), (7, 1, 4),
    (7, 5, 6), (7, 5, 7), (7, 5, 8),
    (7, 9, 10), (7, 9, 11), (7, 9, 12),
]

_WV5: list[Node] = [
    (1, 2, 3), (1, 5, 6), (1, 8, 9),
    (2, 3, 4), (2, 6, 7), (2, 9, 10),
    (3, 4, 7),
    (4, 7, 10),
    (5, 1, 4), (5, 1, 7), (5, 1, 10),
    (6, 1, 2), (6, 1, 3),
    (6, 4, 5), (6, 4, 6),
    (6, 7, 8), (6, 7, 9),
]


def wl_inputs(t: int) -> int:
    """Inputs of ``WL(t)``: ``3·2^(t-3) + 1``."""
    return 3 * (1 << (t - 3)) + 1


def wv_inputs(t: int) -> int:
    """Inputs of ``WV(t)``: ``9·2^(t-5) + 1``."""
    return 9 * (1 << (t - 5)) + 1


def wg_inputs(t: int) -> int:
    """Inputs of ``WG(t)``: ``3·2^(t-2) − 8``."""
    return 3 * (1 << (t - 2)) - 8


# ---------------------------------------------------------------------------
#  Algorithms A and B
# ---------------------------------------------------------------------------


def _build_wl(t: int) -> _Circuit:
    """Build ``WL(t)`` for ``t >= 5`` via Algorithm A (Theorem 7)."""
    if t < 5:
        raise ValueError(f"WL requires t >= 5, got {t}")
    if t == 5:
        return _Circuit(list(_WL5), 13, ia=5, level=6, d=7)
    prev = _build_wl(t - 1)  # WL(t-1): n1 inputs; Algorithm A with t_alg = t-1
    n1 = prev.n
    wa: list[Node] = []
    wb: list[Node] = []
    for lev, x, y in prev.nodes:
        in_n = t <= lev <= 2 * t - 5  # levels t_alg+1 .. 2*t_alg-3 of WL(t_alg)
        is_final = x == 1 and y == n1
        if not in_n:
            wa.append((lev, x, y))
            wb.append((lev, x, y))
        elif is_final:
            wa.append((lev + 1, x, y))  # moved down by 1: t -> t+1
            wb.append((lev + 2, x, y))  # moved down by 2
        else:
            wa.append((lev + 2, x, y))
            wb.append((lev + 2, x, y))
    # Compose WA • WB (shift 0 since l(WA) = ia(WB) = t+1), remap WB lines,
    # drop WB's final prefix node, add v_A (level t) and v_B (level t+1).
    nodes: list[Node] = list(wa)
    nodes.extend(
        (lev, x + n1 - 1, y + n1 - 1)
        for lev, x, y in wb
        if not (x == 1 and y == n1)
    )
    nodes.append((t, n1, 2 * n1 - 1))
    nodes.append((t + 1, 1, 2 * n1 - 1))
    nodes.sort()
    return _Circuit(nodes, 2 * n1 - 1, ia=t, level=t + 1, d=2 * t - 3)


def _build_wv(t: int) -> _Circuit:
    """Build ``WV(t)`` for ``t >= 5`` via Algorithm B (Theorem 8)."""
    if t < 5:
        raise ValueError(f"WV requires t >= 5, got {t}")
    if t == 5:
        return _Circuit(list(_WV5), 10, ia=4, level=5, d=6)
    prev = _build_wv(t - 1)  # WV(t-1): n1 inputs; Algorithm B with t_alg = t-1
    n1 = prev.n
    va: list[Node] = []
    vb: list[Node] = []
    for lev, x, y in prev.nodes:
        in_n = t - 1 <= lev <= 2 * t - 6  # levels t_alg .. 2*t_alg-4 of WV(t_alg)
        is_final = x == 1 and y == n1
        if not in_n:
            va.append((lev, x, y))
            vb.append((lev, x, y))
        elif is_final:
            va.append((lev + 1, x, y))  # moved down by 1: t-1 -> t
            vb.append((lev + 2, x, y))
        else:
            va.append((lev + 2, x, y))
            vb.append((lev + 2, x, y))
    nodes: list[Node] = list(va)
    nodes.extend(
        (lev, x + n1 - 1, y + n1 - 1)
        for lev, x, y in vb
        if not (x == 1 and y == n1)
    )
    nodes.append((t - 1, n1, 2 * n1 - 1))
    nodes.append((t, 1, 2 * n1 - 1))
    nodes.sort()
    return _Circuit(nodes, 2 * n1 - 1, ia=t - 1, level=t, d=2 * t - 4)


# ---------------------------------------------------------------------------
#  WG and WE4
# ---------------------------------------------------------------------------


def _wg_nodes(t: int) -> tuple[list[tuple[int, int]], int]:
    """``WG(t) = WL(t) • WL(t−1) • … • WL(5) • W(4)`` (``WG(4) = W(4)``)."""
    if t == 4:
        return _w_nodes(4), 4
    blocks: list[tuple[list[tuple[int, int]], int]] = [
        ([(x, y) for _, x, y in _build_wl(i).nodes], wl_inputs(i))
        for i in range(t, 4, -1)
    ]
    blocks.append((_w_nodes(4), 4))
    return compose_blocks(blocks)


def _we4_split(n: int) -> list[tuple[str, int]]:
    """Block decomposition of ``WE4(n)`` (Section 5, ten cases).

    Returns a list of ``(kind, param)`` with kinds ``Q``, ``S2``, ``W``,
    ``WV``, ``WG``; *param* is the input count for ``Q``/``W`` and the
    ``t`` value for ``WV``/``WG``.
    """
    if n < 21:
        raise ValueError(f"WE4 is defined for n >= 21, got {n}")
    if n <= 28:
        return [("Q", n - 12), ("WV", 5), ("W", 4)]
    if n <= 32:
        return [("Q", n - 16), ("S2", 0), ("WG", 5)]
    if 48 <= n <= 62:
        return [("Q", n - 15), ("WG", 5)]
    if 63 <= n <= 64:
        return [("Q", n - 33), ("WV", 6), ("WG", 5)]
    for t in range(6, 60):
        c: list[tuple[int, int, list[tuple[str, int]]]] = []
        if t >= 8:
            c.append(((1 << (t - 1)) + 1, 9 * (1 << (t - 4)) - 10,
                      [("Q", n - 3 * (1 << (t - 4)) + 9), ("WG", t - 2)]))
            c.append((9 * (1 << (t - 4)) - 9, 37 * (1 << (t - 6)) - 10,
                      [("Q", n - 21 * (1 << (t - 6)) + 9), ("WV", t - 1), ("WG", t - 2)]))
        if t >= 7:
            c.append((37 * (1 << (t - 6)) - 9, 5 * (1 << (t - 3)) - 8,
                      [("Q", n - 3 * (1 << (t - 3)) + 8), ("S2", 0), ("WG", t - 1)]))
        c.append((5 * (1 << (t - 3)) - 7, 7 * (1 << (t - 3)) - 10,
                  [("Q", n - 3 * (1 << (t - 3)) + 9), ("WG", t - 1)]))
        c.append((7 * (1 << (t - 3)) - 9, 7 * (1 << (t - 3)) - 9,
                  [("Q", n - 3 * (1 << (t - 3)) + 8), ("S2", 0), ("WG", t - 1)]))
        if t >= 7:
            c.append((7 * (1 << (t - 3)) - 8, 1 << t,
                      [("Q", n - 3 * (1 << (t - 3)) + 9), ("WG", t - 1)]))
        for lo, hi, blocks in c:
            if lo <= n <= hi:
                return blocks
    raise ValueError(f"no WE4 case found for n={n}")


def we4_depth(n: int) -> int:
    """Paper depth of ``WE4(n)`` (Theorem 10) = prefixgen standard depth."""
    if n < 21:
        raise ValueError(f"WE4 is defined for n >= 21, got {n}")
    t = math.ceil(math.log2(n))
    if n <= 28:
        return 2 * t - 4
    if n <= 32:
        return 2 * t - 3
    if n <= 46:
        return 2 * t - 5
    if n <= 64:
        return 2 * t - 4
    for tt in range(7, 60):
        if 7 * (1 << (tt - 3)) - 9 <= n <= (1 << tt):
            return 2 * t - 4
        if 37 * (1 << (tt - 6)) - 9 <= n <= 7 * (1 << (tt - 3)) - 10:
            return 2 * t - 5
        if tt >= 8 and (1 << (tt - 1)) < n <= 37 * (1 << (tt - 6)) - 10:
            return 2 * t - 6
    raise ValueError(f"no WE4 depth case for n={n}")


def build_we4(n: int) -> np.ndarray:
    """Build the WE4 circuit for width *n* (``n >= 21``) as a CellMap matrix."""
    blocks: list[tuple[list[tuple[int, int]], int]] = []
    for kind, param in _we4_split(n):
        if kind == "Q":
            blocks.append((layered_nodes(param), param))
        elif kind == "S2":
            blocks.append(([(1, 2)], 2))
        elif kind == "W":
            blocks.append((_w_nodes(param), param))
        elif kind == "WV":
            blocks.append(([(x, y) for _, x, y in _build_wv(param).nodes], wv_inputs(param)))
        else:  # WG
            blocks.append(_wg_nodes(param))
    nodes, total = compose_blocks(blocks)
    if total != n:
        raise RuntimeError(f"WE4({n}): composed circuit has {total} inputs")
    return nodes_to_cellmap(n, nodes)


class WE4Generator(Generator):
    """WE4 depth-size optimal prefix circuit (Lin & Hsiao, JPDC 2004).

    Produces a single circuit per width ``n >= 21``: a fan-out-4 ZD circuit
    whose depth is the smallest among bounded-fan-out optimal circuits in
    most ranges of its publication time.  The emitted circuit is verified
    to be ZD with the paper depth of Theorem 10.
    """

    name = "we4"

    def generate(self, n: int, **params: object) -> list[GeneratorResult]:
        if n < 21:
            raise ValueError(f"WE4 is defined for n >= 21, got {n}")
        M = build_we4(n)
        cm = CellMap(n, M)
        expected = we4_depth(n)
        if not cm.standard_is_zero_deficient:
            raise RuntimeError(
                f"WE4({n}) is not ZD: depth={cm.standard_depth}, cells={cm.cells}"
            )
        if cm.standard_depth != expected:
            raise RuntimeError(
                f"WE4({n}) depth mismatch: expected {expected}, got {cm.standard_depth}"
            )
        return [
            GeneratorResult(
                cell_map=cm,
                generator=self.name,
                params={"depth": expected},
            )
        ]
