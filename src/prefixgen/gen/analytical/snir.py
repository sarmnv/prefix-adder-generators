"""Snir's depth-size optimal prefix circuits SN(n)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np

from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.analytical._utils import (
    compose_blocks,
    layered_nodes,
    nodes_to_cellmap,
    serial_compose,
    serial_nodes,
)
from prefixgen.gen.base import Generator


def snir_depth(n: int) -> int:
    """Return the minimum standard depth of ``SN(n)``.

    Snir's Theorem 8 gives the range
    ``max(2·⌈lg n⌉ − 2, ⌈lg n⌉) ≤ t ≤ n − 1``; this function returns its
    lower bound.
    """
    if n < 2:
        return 0
    return max(2 * math.ceil(math.log2(n)) - 2, math.ceil(math.log2(n)))


def snir_split(n: int) -> tuple[int, int]:
    """Return ``(n1, n2)`` such that ``SN(n) = P'(n1) ∘ S(n2)``.

    This is Theorem 8, case (b), with ``k = ⌈lg n⌉ − 1``:

    * ``2^k < n < 2^k + k``      → ``n1 = n − k``,     ``n2 = k + 1``
    * ``2^k + k ≤ n ≤ 2^(k+1)``  → ``n1 = n + 1 − k``, ``n2 = k``
    """
    if n < 3:
        raise ValueError(f"SN is defined for n >= 3, got {n}")
    k = math.ceil(math.log2(n)) - 1
    if n < (1 << k) + k:
        return n - k, k + 1
    return n + 1 - k, k


def build_snir_matrix(n: int) -> np.ndarray:
    """Build Snir's ``SN(n)`` as a lower-triangular prefix matrix."""
    if n < 3:
        M = np.eye(n, dtype=np.uint8)
        M[:, 0] = 1
        return M
    n1, n2 = snir_split(n)
    nodes, total = compose_blocks(
        [(layered_nodes(n1), n1), (serial_nodes(n2), n2)]
    )
    if total != n:
        raise RuntimeError(f"SN({n}): composed circuit has {total} inputs")
    return nodes_to_cellmap(n, nodes)


# Memoized store for the recursive fixed-width Snir front.
_SNIR_FRONT_CACHE: dict[int, dict[int, np.ndarray]] = {}


def build_snir_front(n: int) -> dict[int, np.ndarray]:
    """Build the full fixed-width Snir front for width ``n``.

    Returns a mapping ``{standard_depth: matrix}`` for every depth in
    ``[snir_depth(n), n - 1]``.

    Uses Snir's case (a): ``G(n, t) = G(n - 1, t - 1) ∘ S(2)`` for
    ``t > snir_depth(n)``.
    """
    if n < 2:
        return {0: np.eye(n, dtype=np.uint8)}
    if n in _SNIR_FRONT_CACHE:
        return _SNIR_FRONT_CACHE[n]

    front: dict[int, np.ndarray] = {}
    d0 = snir_depth(n)
    front[d0] = build_snir_matrix(n)

    for t in range(d0 + 1, n):
        prev = build_snir_front(n - 1)
        if (t - 1) in prev:
            front[t] = serial_compose(prev[t - 1], 1)

    _SNIR_FRONT_CACHE[n] = front
    return front


class SnirGenerator(Generator):
    """Snir's SN(n) depth-size optimal prefix circuit.

    By default produces a single zero-deficient circuit per width ``n >= 2``
    with the minimum Snir depth ``2·⌈lg n⌉ − 2``.

    Pass ``front=True`` to generate the full fixed-width Snir front (one
    circuit per depth in ``[snir_depth(n), n - 1]``).
    """

    name = "snir"

    def generate(self, n: int, **params: Any) -> list[GeneratorResult]:
        if n < 2:
            raise ValueError(f"SN is defined for n >= 2, got {n}")

        front = bool(params.get("front", False))
        matrices = (
            build_snir_front(n).items()
            if front
            else [(snir_depth(n), build_snir_matrix(n))]
        )

        results: list[GeneratorResult] = []
        for depth, M in matrices:
            cm = CellMap(n, M)
            if cm.standard_depth != depth:
                raise RuntimeError(
                    f"SN({n}) depth mismatch: expected {depth}, got {cm.standard_depth}"
                )
            if not cm.standard_is_zero_deficient:
                raise RuntimeError(
                    f"SN({n}) is not ZD: depth={cm.standard_depth}, cells={cm.cells}"
                )
            results.append(
                GeneratorResult(
                    cell_map=cm,
                    generator=self.name,
                    params={"front": front, "depth": cm.standard_depth},
                )
            )
        return results
