"""Lin-Shih depth-size optimal prefix circuits (J. Supercomputing, 1999).

Yen-Chun Lin, Jing-Yang Jou, Cheng-Jiun Shih,
"Optimal Synthesis of Fast Feed-Forward Parallel-Prefix Adders",
Journal of Supercomputing, 1999.

The paper proves that ZD prefix circuits exist for every standard depth in
``[d(SL(n)), n-1]`` when ``n >= 12`` and gives explicit constructions:

* ``P(n)`` — Snir's layered prefix circuit (Section 2), compressed to
  ``P'(n)`` by merging duplication nodes; in prefixgen's explicit-cascade
  model the compression is just ASAP level assignment, which
  ``update_level_map`` performs automatically.
* ``SL(n) = P'(n1) o S(n2)`` — Theorem 1, with ``(n1, n2)`` from the case
  analysis in the proof (see :func:`_choose_sl_parts`).
* Circuits of greater depth — Theorem 2: ``C(k, t) = C(k-1, t-1) o S(2)``
  by induction.  The induction base for ``n = 12`` is Figure 7 of the
  paper; all six base circuits are compositions ``P'(n1) o S(n2)`` and are
  tabulated in :data:`_BASE_12`.
"""
from __future__ import annotations

import math
from typing import cast

import numpy as np

from prefixgen.core.cell_map import generate_base_matrix
from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.base import Generator

# ---------------------------------------------------------------------------
#  Base circuits from Figure 7 of the paper (n = 12, standard depths 5..10).
# ---------------------------------------------------------------------------

# Mapping target_depth -> (n1, n2) for SL(12) = P'(n1) o S(n2).
_BASE_12: dict[int, tuple[int, int]] = {
    5: (11, 2),
    6: (10, 3),
    7: (9, 4),
    8: (7, 6),
    9: (6, 7),
    10: (5, 8),
}


# ---------------------------------------------------------------------------
#  Lin-Shih depth formulas
# ---------------------------------------------------------------------------


def compressed_layered_depth(n: int) -> int:
    """Standard depth d(P'(n)) of the compressed layered prefix circuit.

    Property 1 of Lin-Shih.  The interval boundaries use the convention
    from the original paper: for ``r = ceil(log2 n)``,

    * ``2r - 4`` when ``2^{r-1} <= n < 3 * 2^{r-2}``,
    * ``2r - 3`` when ``3 * 2^{r-2} <= n < 2^r``,
    * ``2r - 2`` when ``n = 2^r`` (powers of two fall in the next step).

    Small cases ``n <= 7`` are handled explicitly.
    """
    if n <= 2:
        return 1
    if n <= 4:
        return 2
    if n <= 7:
        return 3
    r = math.ceil(math.log2(n))
    mid = 3 * (1 << (r - 2))
    upper = 1 << r
    if n == upper:
        return 2 * r - 2
    if n >= mid:
        return 2 * r - 3
    return 2 * r - 4


def sl_depth(n: int) -> int:
    """Standard depth d(SL(n)) from Theorem 1 (n >= 12)."""
    r = math.ceil(math.log2(n))
    lower1 = 3 * (1 << (r - 2))
    upper1 = 1 << r
    threshold = (1 << (r - 1)) + r - 4

    if r >= 4 and lower1 <= n <= upper1:
        return 2 * r - 3
    if r >= 6 and (1 << (r - 1)) < n < threshold:
        return 2 * r - 5
    return 2 * r - 4


def _choose_sl_parts(n: int) -> tuple[int, int]:
    """Return (n1, n2) such that SL(n) = P'(n1) ∘ S(n2).

    The choice follows the proof of Theorem 1.  n2 >= 1 and n1 >= 2.
    """
    r = math.ceil(math.log2(n))
    lower1 = 3 * (1 << (r - 2))
    upper1 = 1 << r
    threshold = (1 << (r - 1)) + r - 4

    if r >= 4 and lower1 <= n <= upper1:
        n2 = r - 2
    elif r >= 6 and (1 << (r - 1)) < n < threshold:
        n2 = r - 3
    elif n == threshold:
        n2 = r - 2
    else:
        n2 = r - 3

    n1 = n - n2 + 1
    return n1, n2


def lin_shih_depth_range(n: int) -> tuple[int, int]:
    """Return the theoretical Lin-Shih depth range.

    The construction is defined only for ``n >= 12``.  For ``n < 2`` the
    trivial 1-bit circuit is returned; otherwise a
    :class:`NotImplementedError` is raised.
    """
    if n < 2:
        return (0, 0)
    if n < 12:
        raise NotImplementedError(
            "Lin-Shih construction is not defined for n < 12; "
            "use an exact point solver for small widths."
        )
    return (sl_depth(n), n - 1)


# ---------------------------------------------------------------------------
#  Direct construction
# ---------------------------------------------------------------------------


def _layered_nodes(n: int) -> list[tuple[int, int]]:
    """Nodes of Snir's layered prefix circuit ``P(n)``.

    Returns ``(i, j)`` pairs (1-based lines) in topological order: a node on
    line ``j`` whose left input is the current block on line ``i``.  The
    formulas are the ``g_k`` sets from Section 2 of the paper.
    """
    m = math.ceil(math.log2(n)) if n > 1 else 1
    nodes: list[tuple[int, int]] = []
    # Upward phase: g_t, t = 1..m.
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
    # Downward phase: g_{m+t}, t = 1..m-1.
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


def _serial_nodes(n: int) -> list[tuple[int, int]]:
    """Nodes of the serial circuit ``S(n)``: ``(k, k+1)`` for ``k = 1..n-1``."""
    return [(k, k + 1) for k in range(1, n)]


def _nodes_to_cellmap(n: int, nodes: list[tuple[int, int]]) -> np.ndarray:
    """Emit a CellMap from article nodes, tracking per-line blocks.

    A node ``(i, j)`` requires the current block on line ``i`` to end at
    ``i`` and the current block on line ``j`` to start at ``i + 1``; it
    produces the block ``(i', j)`` where ``i'`` is the start of the left
    block, i.e. the cell ``(j-1, i'-1)`` (0-based).
    """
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


def _compose_pprime_serial(n1: int, n2: int) -> np.ndarray:
    """``P'(n1) o S(n2)``: compressed layered circuit followed by a serial chain.

    The resulting circuit has ``n = n1 + n2 - 1`` inputs.
    """
    n = n1 + n2 - 1
    serial = [
        (n1 + i - 1, n1 + j - 1) for i, j in _serial_nodes(n2)
    ]
    nodes = _layered_nodes(n1) + serial
    return _nodes_to_cellmap(n, nodes)


def _sl_cellmap(n: int) -> np.ndarray:
    """``SL(n) = P'(n1) o S(n2)`` from Theorem 1."""
    n1, n2 = _choose_sl_parts(n)
    return _compose_pprime_serial(n1, n2)


def _build_direct(n: int, target_depth: int) -> np.ndarray:
    """Build the Lin-Shih circuit of standard depth *target_depth* directly.

    * ``t = n-1`` — the serial circuit ``S(n)``.
    * ``t = d(SL(n))`` (and ``n >= 12``) — ``SL(n)`` from Theorem 1.
    * ``n = 12`` and intermediate depths — explicit ``P'(n1) o S(n2)``
      compositions from Figure 7 (:data:`_BASE_12`).
    * otherwise (``n > 12``) — ``C(n-1, t-1) o S(2)`` by the induction of
      Theorem 2.
    """
    if target_depth == n - 1:
        return generate_base_matrix(n)
    if n == 12 and target_depth in _BASE_12:
        return _compose_pprime_serial(*_BASE_12[target_depth])
    if n >= 12 and target_depth == sl_depth(n):
        return _sl_cellmap(n)
    if n < 12:
        raise NotImplementedError(
            f"Lin-Shih direct construction is not defined for n={n}"
        )
    sub = _build_direct(n - 1, target_depth - 1)
    M = np.eye(n, dtype=np.uint8)
    M[: n - 1, : n - 1] = sub
    M[n - 1, 0] = 1
    return M


def build_lin_shih(
    n: int,
    target_depth: int | None = None,
) -> np.ndarray:
    """Build an exact Lin-Shih ZD circuit for width *n*.

    Uses the direct construction from the paper (``P'``/``SL``/Theorem-2
    induction).  The construction is defined for ``n >= 12``; smaller widths
    raise :class:`NotImplementedError`.

    Parameters
    ----------
    n:
        Bit width.
    target_depth:
        Desired standard depth.  If ``None``, the theoretical minimum
        ``d(SL(n))`` is requested.

    Raises
    ------
    ValueError:
        If *target_depth* is outside the theoretical Lin-Shih range.
    NotImplementedError:
        If ``n < 12``.
    RuntimeError:
        If the direct construction did not produce an exact ZD circuit at
        *target_depth*.
    """
    if n <= 0:
        raise ValueError("n must be positive")
    if n == 1:
        return np.eye(1, dtype=np.uint8)

    min_depth, max_depth = lin_shih_depth_range(n)
    if target_depth is None:
        target_depth = min_depth
    if not min_depth <= target_depth <= max_depth:
        raise ValueError(
            f"target_depth {target_depth} out of theoretical range "
            f"[{min_depth}, {max_depth}] for n={n}"
        )

    M = _build_direct(n, target_depth)
    cm = CellMap(n, M)
    if not (cm.standard_is_zero_deficient and cm.standard_depth == target_depth):
        raise RuntimeError(
            f"Lin-Shih direct construction failed for n={n}, depth={target_depth}: "
            f"depth={cm.standard_depth}, cells={cm.cells}, ZD={cm.standard_is_zero_deficient}"
        )
    return cm.data


# ---------------------------------------------------------------------------
#  Generator
# ---------------------------------------------------------------------------


class LinShihGenerator(Generator):
    """Lin-Shih depth-size optimal prefix circuits (J. Supercomputing, 1999).

    Produces an exact ZD circuit at the requested standard depth using the
    direct construction from the paper (``P'``/``SL``/Theorem-2 induction).
    The construction is defined for ``n >= 12``.

    Parameters
    ----------
    depth:
        Desired standard depth.  If ``None``, the theoretical minimum
        ``d(SL(n))`` is requested.
    """

    name = "lin_shih"

    def __init__(self, depth: int | None = None) -> None:
        self._depth = depth

    def generate(self, n: int, **params: object) -> list[GeneratorResult]:
        if n <= 0:
            raise ValueError("n must be positive")
        if n == 1:
            return [
                GeneratorResult(
                    cell_map=CellMap(1, np.eye(1, dtype=np.uint8)),
                    generator=self.name,
                )
            ]

        target = params.get("depth", self._depth)
        if target is None:
            target = lin_shih_depth_range(n)[0]
        target = cast(int, target)

        M = build_lin_shih(n, target)
        cm = CellMap(n, M)
        if not cm.standard_is_zero_deficient:
            raise RuntimeError(
                f"Lin-Shih produced non-ZD circuit for n={n}: "
                f"depth={cm.standard_depth}, cells={cm.cells}"
            )
        if cm.standard_depth != target:
            raise RuntimeError(
                f"Lin-Shih depth mismatch for n={n}: expected {target}, "
                f"got {cm.standard_depth}"
            )
        return [
            GeneratorResult(
                cell_map=cm,
                generator=self.name,
                params={"depth": target},
            )
        ]
