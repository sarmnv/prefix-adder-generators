"""C2 depth-size optimal prefix circuits with fan-out 2 (ACM TODAES, 2009).

Yen-Chun Lin, Li-Ling Hung, "Straightforward Construction of Depth-Size
Optimal, Parallel Prefix Circuits with Fan-Out 2", ACM Transactions on
Design Automation of Electronic Systems, 14(1), Article 15 (2009).
DOI: 10.1145/1455229.1455244.

C2 is a depth-size optimal (ZD) family with fan-out 2, built by plain
composition of small "waist-size optimal" blocks:

* ``H(n)`` — WSO(n, r, r+1), depth 2r+1, fan-out 2, where
  ``r = ⌈lg(n − 1)⌉`` [Lin & Hung 2009].  Explicit level sets:
  ``G_t = {(k·2^t − 2^(t−1) + 1, min(n, k·2^t + 1)) | k = 1..⌊(n−2)/2^t + 1/2⌋}``
  for ``t = 1..r``, then ``G_{r+1} = {(1, n)}``, then the downward fill
  ``G_{r+t+1} = {(k·2^(r−t+1) + 1, k·2^(r−t+1) + 2^(r−t) + 1) |
  k = 0..⌊(n−2)/2^(r−t+1) − 1/2⌋}`` for ``t = 1..r``.
* ``HI(i) = H(2) · H(3) · H(5) · … · H(2^i + 1)`` — WSO(2^(i+1), 0, i+1),
  depth 2i+1 (Lemma 4).
* ``HD(i) = H(2^i + 1) · … · H(3) · H(2)`` — WSO(2^(i+1), i, 2i+1),
  depth 2i+1 (Lemma 5);  ``HD(-1)`` is the composition unit.

``C2(n)`` for ``n ≥ 3`` is one of three composition chains by case
(Section 4); the depth is ``2k+2`` (case 1) or ``2k+3`` (cases 2–3)
(Theorem 6).  All compositions are plain (no delete/add surgery), so the
implementation reuses the generic block-composition helper from
``prefixgen.gen.analytical._utils``.  As with the other Lin-family papers,
an article node producing the block ``(a, b)`` is the cell ``(b-1, a-1)``
(0-based), and the paper depth equals prefixgen's ``standard_depth``.
"""

from __future__ import annotations

import math

import numpy as np

from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.analytical._utils import compose_blocks, nodes_to_cellmap
from prefixgen.gen.base import Generator


def _ceil_log2(x: int) -> int:
    return int(math.ceil(math.log2(x))) if x > 1 else 0


def _h_nodes(n: int) -> list[tuple[int, int]]:
    """Nodes of the waist-size optimal circuit ``H(n)`` (Section 2)."""
    if n < 2:
        raise ValueError(f"H requires n >= 2, got {n}")
    r = _ceil_log2(n - 1)
    nodes: list[tuple[int, int]] = []
    # Upward phase: G_t, t = 1..r.
    for t in range(1, r + 1):
        kmax = math.floor((n - 2) / (1 << t) + 0.5)
        for k in range(1, kmax + 1):
            i = k * (1 << t) - (1 << (t - 1)) + 1
            j = min(n, k * (1 << t) + 1)
            if i < j:
                nodes.append((i, j))
    # G_{r+1}: the final prefix node.
    nodes.append((1, n))
    # Downward fill: G_{r+t+1}, t = 1..r.
    for t in range(1, r + 1):
        mult = 1 << (r - t + 1)
        off = 1 << (r - t)
        kmax = math.floor((n - 2) / mult - 0.5)
        for k in range(0, kmax + 1):
            i = k * mult + 1
            j = i + off
            if j <= n:
                nodes.append((i, j))
    return nodes


def h_depth(n: int) -> int:
    """Paper depth of ``H(n)``: ``2r + 1`` with ``r = ⌈lg(n − 1)⌉``."""
    return 2 * _ceil_log2(n - 1) + 1


def _hi_nodes(i: int) -> tuple[list[tuple[int, int]], int]:
    """``HI(i) = H(2) · H(3) · … · H(2^i + 1)``, ``i >= 0`` (Lemma 4)."""
    blocks = [(_h_nodes((1 << j) + 1), (1 << j) + 1) for j in range(0, i + 1)]
    return compose_blocks(blocks)


def _hd_nodes(i: int) -> tuple[list[tuple[int, int]], int]:
    """``HD(i) = H(2^i + 1) · … · H(3) · H(2)``, ``i >= 0`` (Lemma 5)."""
    blocks = [(_h_nodes((1 << j) + 1), (1 << j) + 1) for j in range(i, -1, -1)]
    return compose_blocks(blocks)


def _c2_split(n: int) -> tuple[int, int]:
    """Return ``(case, k)`` for ``C2(n)`` (Section 4)."""
    if n < 3:
        raise ValueError(f"C2 is defined for n >= 3, got {n}")
    for k in range(0, 60):
        if 3 * (1 << k) <= n < (1 << (k + 2)):
            return (1, k)
        if (1 << (k + 2)) <= n < 5 * (1 << k):
            return (2, k)
        if 5 * (1 << k) <= n < 3 * (1 << (k + 1)):
            return (3, k)
    raise ValueError(f"no C2 case found for n={n}")


def c2_depth(n: int) -> int:
    """Paper depth of ``C2(n)`` (Theorem 6) = prefixgen standard depth."""
    case, k = _c2_split(n)
    return 2 * k + 2 if case == 1 else 2 * k + 3


def build_c2(n: int) -> np.ndarray:
    """Build the C2 circuit for width *n* (``n >= 3``) as a CellMap matrix."""
    case, k = _c2_split(n)
    blocks: list[tuple[list[tuple[int, int]], int]] = []
    if case == 1:
        blocks.append(_hi_nodes(k))
        blocks.append((_h_nodes(n - 3 * (1 << k) + 2), n - 3 * (1 << k) + 2))
    elif case == 2:
        blocks.append(_hi_nodes(k))
        blocks.append((_h_nodes((1 << k) + 1), (1 << k) + 1))
        blocks.append((_h_nodes(n - (1 << (k + 2)) + 2), n - (1 << (k + 2)) + 2))
    else:
        blocks.append(_hi_nodes(k + 1))
        blocks.append((_h_nodes(n - 5 * (1 << k) + 2), n - 5 * (1 << k) + 2))
    if k >= 1:
        blocks.append(_hd_nodes(k - 1))
    nodes, total = compose_blocks(blocks)
    if total != n:
        raise RuntimeError(f"C2({n}): composed circuit has {total} inputs")
    return nodes_to_cellmap(n, nodes)


class C2Generator(Generator):
    """C2 depth-size optimal prefix circuit with fan-out 2 (Lin & Hung, 2009).

    Produces a single circuit per width ``n >= 3``: a fan-out-2 ZD circuit
    with the minimum depth among fan-out-2 optimal circuits.  The emitted
    circuit is verified to be ZD with the paper depth of Theorem 6.
    """

    name = "c2"

    def generate(self, n: int, **params: object) -> list[GeneratorResult]:
        if n < 3:
            raise ValueError(f"C2 is defined for n >= 3, got {n}")
        M = build_c2(n)
        cm = CellMap(n, M)
        expected = c2_depth(n)
        if not cm.standard_is_zero_deficient:
            raise RuntimeError(
                f"C2({n}) is not ZD: depth={cm.standard_depth}, cells={cm.cells}"
            )
        if cm.standard_depth != expected:
            raise RuntimeError(
                f"C2({n}) depth mismatch: expected {expected}, got {cm.standard_depth}"
            )
        return [
            GeneratorResult(
                cell_map=cm,
                generator=self.name,
                params={"depth": expected},
            )
        ]
