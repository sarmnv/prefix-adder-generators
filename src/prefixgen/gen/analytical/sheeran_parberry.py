"""Sheeran--Parberry ``Slices(2)`` fan-out-2 DSO prefix circuits.

For a given width ``n`` the generator builds the widest possible
depth-size-optimal (DSO) prefix circuit with fan-out 2 (counting duplication
nodes) and then crops it to exactly ``n`` inputs while keeping the DSO
property and the original depth.

The construction is described in:

    Mary Sheeran and Ian Parberry,
    "A new approach to the design of optimal parallel prefix circuits",
    Technical Report 2006:1, Chalmers University of Technology, 2006.

Only the fan-out-2 case is implemented; ``f > 2`` requires a different
recursive slice construction (see docs/algorithms/sheeran-parberry.md).
"""

from __future__ import annotations

from typing import Any

import numpy as np

from prefixgen.core.cell_map import legalize_completion
from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.base import Generator

Node = tuple[int, int]


def _max_width_fanout2(depth: int) -> int:
    """Maximum number of inputs of ``Slices(2, depth)``.

    Width(d) = 1 + sum_{k=0}^{d-1} 2^{min(k, d-k-1)}.
    """
    if depth <= 0:
        return 1
    total = 1
    for i in range(depth):
        total += 1 << min(i, depth - i - 1)
    return total


# Pre-computed table for fast depth lookup.
_MAX_WIDTH_FANOUT2 = [_max_width_fanout2(d) for d in range(81)]


def _min_depth_for_width(n: int) -> int:
    """Smallest depth d with ``_max_width_fanout2(d) >= n``."""
    if n <= 1:
        return 0
    for d, width in enumerate(_MAX_WIDTH_FANOUT2):
        if width >= n:
            return d
    raise ValueError(f"n={n} is too large for the precomputed fan-out-2 table")


def _full_widths(depth: int) -> list[int]:
    """New-line counts of the maximal ``Slices(2, depth)`` construction."""
    return [1 << min(i, depth - i - 1) for i in range(depth)]


def _crop_widths(depth: int, n: int) -> list[int]:
    """Reduce the maximal widths so that exactly ``n`` inputs remain.

    Cropping proceeds from the rightmost slice leftwards, never removing the
    last new line of a slice (that would turn the slice into a plain wire and
    break the ``d``-slice composition).
    """
    widths = _full_widths(depth)
    excess = _max_width_fanout2(depth) - n
    if excess < 0:
        raise ValueError(f"width {n} exceeds maximum {_max_width_fanout2(depth)} at depth {depth}")
    for i in range(depth - 1, -1, -1):
        if excess <= 0:
            break
        removable = widths[i] - 1
        take = min(removable, excess)
        widths[i] -= take
        excess -= take
    if excess != 0:
        raise ValueError(f"cannot crop depth {depth} construction to width {n}")
    return widths


def _build_slices_2(n: int, widths: list[int]) -> CellMap:
    """Construct ``Slices(2, d)`` cropped to ``n`` inputs.

    Returns a :class:`CellMap` with ``n`` inputs/outputs that is
    depth-size optimal for the implied depth ``d = len(widths)``.
    """
    if sum(widths) != n - 1:
        raise ValueError(f"widths {widths} sum to {sum(widths)}, expected {n - 1}")

    # Start line of each slice (1-indexed).
    slice_starts: list[int] = [1]
    for w in widths:
        slice_starts.append(slice_starts[-1] + w)

    dag: dict[Node, tuple[Node, Node]] = {}

    def add_op(left: Node, right: Node) -> Node:
        j = max(left[0], right[0])
        start = min(left[1], right[1])
        node: Node = (j, start)
        if node in dag:
            # Should only happen when the same prefix is built identically.
            existing = dag[node]
            if existing != (left, right):
                raise RuntimeError(
                    f"node {node} built from both {existing} and {(left, right)}"
                )
            return node
        dag[node] = (left, right)
        return node

    # Top reduction trees, indexed by (end_line, start_line).
    top: dict[Node, Node] = {}

    def build_top(a: int, b: int) -> Node:
        """Perfect/balanced binary reduction tree over inputs ``a..b``."""
        if a == b:
            leaf: Node = (a, a)
            top[(b, a)] = leaf
            return leaf
        mid = (a + b) // 2
        left = build_top(a, mid)
        right = build_top(mid + 1, b)
        node = add_op(left, right)
        top[(b, a)] = node
        return node

    def build_bottom(source: Node, a: int, b: int) -> list[Node]:
        """Bottom tree: prefixes of ``source .. inputs a..b-1``.

        The final prefix ``source .. a..b`` is produced by the caller (waist).
        """
        if a >= b:
            return []
        mid = (a + b) // 2
        left_total = top[(mid, a)]
        mid_prefix = add_op(source, left_total)
        left_outs = build_bottom(source, a, mid)
        right_outs = build_bottom(mid_prefix, mid + 1, b)
        return left_outs + [mid_prefix] + right_outs

    outputs: list[Node] = [None] * n  # type: ignore[list-item]
    outputs[0] = (1, 1)

    source: Node = (1, 1)
    for i, w in enumerate(widths):
        if w == 0:
            continue
        L = slice_starts[i]
        build_top(L + 1, L + w)
        if w > 1:
            bottoms = build_bottom(source, L + 1, L + w)
            for idx, node in enumerate(bottoms):
                outputs[L + idx] = node
        waist = add_op(source, top[(L + w, L + 1)])
        outputs[L + w - 1] = waist
        source = waist

    # Any line that did not receive an operator is just its own input.
    for j in range(1, n + 1):
        if outputs[j - 1] is None:
            outputs[j - 1] = (j, j)

    # Convert the DAG to a CellMap.
    M = np.eye(n, dtype=np.uint8)
    M[:, 0] = 1
    for (j, start), _ in dag.items():
        if 1 <= start <= j <= n:
            M[j - 1, start - 1] = 1
    M = legalize_completion(M)
    return CellMap(n, M)


class SheeranParberryGenerator(Generator):
    """Sheeran--Parberry ``Slices(f)`` construction with fan-out 2.

    For a given width ``n`` the generator builds the widest possible
    depth-size-optimal prefix circuit with fan-out 2 (counting duplication
    nodes) and then crops it to exactly ``n`` inputs while keeping the DSO
    property and the original depth.

    Note on fan-out: the paper counts duplication nodes when measuring
    fan-out, but a :class:`CellMap` stores only operation nodes, so the raw
    structural fan-out (``prefixgen.core.cell_map.max_fanout``) can be larger
    than 2.  The construction is valid once explicit duplication buffers are
    inserted.

    Parameters
    ----------
    depths:
        ``"min"`` (default) returns only the shallowest realisable depth;
        ``"all"`` returns every depth ``d`` such that a fan-out-2 DSO circuit
        with ``n`` inputs exists.  May be overridden per call via the
        ``depths`` keyword of :meth:`generate`.
    """

    name = "sheeran_parberry"

    def __init__(self, depths: str = "min") -> None:
        if depths not in ("min", "all"):
            raise ValueError("depths must be 'min' or 'all'")
        self.depths = depths

    def generate(self, n: int, **params: Any) -> list[GeneratorResult]:
        depths = str(params.get("depths", self.depths))
        if depths not in ("min", "all"):
            raise ValueError("depths must be 'min' or 'all'")
        if n < 2:
            return []

        min_depth = _min_depth_for_width(n)
        max_depth = n - 1  # serial prefix is always possible

        if depths == "min":
            depth_list = [min_depth]
        else:
            depth_list = list(range(min_depth, max_depth + 1))

        results: list[GeneratorResult] = []
        for d in depth_list:
            widths = _crop_widths(d, n)
            cm = _build_slices_2(n, widths)
            results.append(
                GeneratorResult(
                    cell_map=cm,
                    generator=self.name,
                    params={"depth": d},
                )
            )
        return results
