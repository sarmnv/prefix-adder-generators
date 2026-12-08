"""H4 depth-size optimal prefix circuit with fan-out 4 (J. Supercomputing, 2003).

Yen-Chun Lin, Yao-Hsien Hsu, Chun-Keng Liu, "Constructing H4, a Fast
Depth-Size Optimal Parallel Prefix Circuit", The Journal of Supercomputing,
24, 279–304 (2003).  DOI: 10.1023/A:1022084814175.

H4 is a depth-size optimal (ZD) prefix circuit with fan-out 4, built by
composing three kinds of size-optimal blocks (Section 5 of the paper):

* ``Q(n)`` — the circuit derived from Snir's layered circuit ``P(n)`` by
  moving nodes at levels ``m+1 .. 2m-1`` up (Section 2).  Moving nodes is a
  pure re-schedule: the node set (and hence the prefixgen CellMap, which
  re-derives levels via ASAP) is identical to ``P(n)``, so we reuse
  :func:`prefixgen.gen.analytical._utils.layered_nodes`.
* ``CL4(t)`` — a size-optimal block with ``n = 7·2^(t-3) + 1`` inputs,
  paper depth ``2t − 1``, ``ia = t``, ``l = t + 1``, fan-out 4.
* ``W(n)`` — a size-optimal block with paper depth ``n − 1``,
  ``ia = n − 2``, ``l = n − 1``.

H4 itself (Section 6) is a chain of compositions ``Q • CL4 • … • W`` chosen
by a case analysis on ``n``.  As with Lin-Shih, prefixgen only needs the
node lists: an article node producing the block ``(a, b)`` is the cell
``(b-1, a-1)`` (0-based), levels are re-derived by ``update_level_map``,
and the paper depth equals prefixgen's ``standard_depth`` (verified
numerically against Theorem 11 for every ``n`` up to 512).
"""

from __future__ import annotations

import math

import numpy as np

from prefixgen.core.cell_map import max_fanout
from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.analytical._utils import (
    compose_blocks,
    layered_nodes,
    nodes_to_cellmap,
)
from prefixgen.gen.base import Generator


def _w_nodes(n: int) -> list[tuple[int, int]]:
    """Nodes of the size-optimal circuit ``W(n)`` (Section 5.1).

    ``G_i = {(i+1, i+2)}`` for ``i = 1..n-2`` builds the block ``2:i`` on
    line ``i``; ``G_{n-1} = {(1, i) : i = 2..n}`` completes the prefixes.
    """
    nodes = [(i + 1, i + 2) for i in range(1, n - 1)]
    nodes.extend((1, i) for i in range(2, n + 1))
    return nodes


def _cl4_nodes(t: int) -> list[tuple[int, int]]:
    """Nodes of the size-optimal circuit ``CL4(t)`` (Section 5.2), ``t >= 3``.

    ``CL4(t)`` has ``n = 7u + 1`` inputs with ``u = 2^(t-3)`` and paper
    depth ``2t - 1``.  The six level groups follow the definitions in
    Section 5.2 / the appendix; nodes are returned in level order.
    """
    if t < 3:
        raise ValueError(f"CL4 requires t >= 3, got {t}")
    u = 1 << (t - 3)
    a = [max(2, math.ceil(i / u)) for i in range(1, 3 * u + 1)]  # a_i, i = 1..3u
    b = [1]
    for i in range(1, 3 * u + 1):
        b.append(1 + sum(a[:i]))  # b_i = 1 + a_1 + ... + a_i

    g: dict[tuple[int, int], tuple[int, int]] = {}
    # 1. Level 1.
    for j in range(1, 3 * u + 1):
        g[(1, j)] = (b[j - 1] + 1, b[j - 1] + 2)
    # 2. Level 2.
    for j in range(1, u + 1):
        g[(2, j)] = (g[(1, 2 * j - 1)][1], g[(1, 2 * j)][1])
    for j in range(u + 1, 2 * u + 1):
        g[(2, j)] = (g[(1, j + u)][1], g[(1, j + u)][1] + 1)
    # 3. Levels 3..t.
    for i in range(3, t + 1):
        for j in range(1, (1 << (t - i)) + 1):
            g[(i, j)] = (g[(i - 1, 2 * j - 1)][1], g[(i - 1, 2 * j)][1])
    # 4. Level t+1.
    for j in range(1, 4):
        g[(t + 1, j)] = (1, b[u * j])
    # 5. Levels t+2 .. 2t-2:  g = (b_idx, b_{idx + 2^(2t-i-2)}).
    for i in range(t + 2, 2 * t - 1):
        for j in range(1, 3 * (1 << (i - t - 2)) + 1):
            x_idx = (j - 1) * (1 << (2 * t - i - 1))
            g[(i, j)] = (b[x_idx], b[x_idx + (1 << (2 * t - i - 2))])
    # 6. Level 2t-1.
    idx = 0
    for i in range(1, 3 * u + 1):
        for j in range(1, a[i - 1]):
            idx += 1
            g[(2 * t - 1, idx)] = (b[i - 1], b[i - 1] + j)

    return [g[key] for key in sorted(g)]


def cl4_inputs(t: int) -> int:
    """Number of inputs of ``CL4(t)``: ``7·2^(t-3) + 1``."""
    return 7 * (1 << (t - 3)) + 1


def _h4_split(n: int) -> list[tuple[str, int]]:
    """Return the block decomposition of ``H4(n)`` (Section 6).

    The result is a list of ``(block_kind, block_param)`` where the kind is
    ``"Q"``, ``"CL4"``, or ``"W"`` and the parameter is the input count
    (for ``Q``/``W``) or the ``t`` value (for ``CL4``).
    """
    if n < 15:
        raise ValueError(f"H4 is defined for n >= 15, got {n}")
    if n <= 26:
        return [("Q", n - 10), ("CL4", 3), ("W", 4)]

    r = math.ceil(math.log2(n))
    a1 = 23 * (1 << (r - 5)) - 4
    a2 = 31 * (1 << (r - 5)) - 4
    a3 = 7 * (1 << (r - 5)) - 4
    a4 = 7 * (1 << (r - 4)) - 4

    if n == a1:
        return (
            [("Q", (1 << (r - 1)) + 1)]
            + [("CL4", t) for t in range(r - 3, 2, -1)]
            + [("W", 3)]
        )
    if a2 <= n <= (1 << r):
        return (
            [("Q", n - a4)]
            + [("CL4", t) for t in range(r - 2, 2, -1)]
            + [("W", 4)]
        )
    # 2^(r-1) < n < A2, n != A1
    return (
        [("Q", n - a3)]
        + [("CL4", t) for t in range(r - 3, 2, -1)]
        + [("W", 4)]
    )


def h4_depth(n: int) -> int:
    """Paper depth of ``H4(n)`` (Theorem 11) = prefixgen standard depth."""
    if n < 15:
        raise ValueError(f"H4 is defined for n >= 15, got {n}")
    if n <= 18:
        return 5
    if n <= 26:
        return 6
    r = math.ceil(math.log2(n))
    a1 = 23 * (1 << (r - 5)) - 4
    a2 = 31 * (1 << (r - 5)) - 4
    if n < a1:
        return 2 * r - 5
    if n < a2:
        return 2 * r - 4
    return 2 * r - 3


def build_h4(n: int) -> np.ndarray:
    """Build the H4 circuit for width *n* (``n >= 15``) as a CellMap matrix."""
    blocks: list[tuple[list[tuple[int, int]], int]] = []
    for kind, param in _h4_split(n):
        if kind == "Q":
            blocks.append((layered_nodes(param), param))
        elif kind == "CL4":
            blocks.append((_cl4_nodes(param), cl4_inputs(param)))
        else:
            blocks.append((_w_nodes(param), param))
    nodes, total = compose_blocks(blocks)
    if total != n:
        raise RuntimeError(f"H4({n}): composed circuit has {total} inputs")
    return nodes_to_cellmap(n, nodes)


class H4Generator(Generator):
    """H4 depth-size optimal prefix circuit (Lin, Hsu & Liu, 2003).

    Produces a single circuit per width: the fan-out-4 ZD circuit with the
    smallest known depth among bounded-fan-out optimal circuits (at its
    publication time).  The emitted circuit is verified to be ZD with the
    paper depth of Theorem 11.
    """

    name = "h4"

    def generate(self, n: int, **params: object) -> list[GeneratorResult]:
        if n < 15:
            raise ValueError(f"H4 is defined for n >= 15, got {n}")
        M = build_h4(n)
        cm = CellMap(n, M)
        expected = h4_depth(n)
        if not cm.standard_is_zero_deficient:
            raise RuntimeError(
                f"H4({n}) is not ZD: depth={cm.standard_depth}, cells={cm.cells}"
            )
        if cm.standard_depth != expected:
            raise RuntimeError(
                f"H4({n}) depth mismatch: expected {expected}, got {cm.standard_depth}"
            )
        return [
            GeneratorResult(
                cell_map=cm,
                generator=self.name,
                params={"depth": expected, "max_fanout": int(max_fanout(cm.data))},
            )
        ]
