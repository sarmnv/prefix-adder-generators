"""Roy et al. exact/strongly-pruned prefix-network solver.

Reference:
    D. Roy, S. Choudhury, S. Puri, and P. Pan,
    "Towards Optimal Performance-area Trade-off in Adders by Synthesis of
    Parallel Prefix Structures", IEEE TCAD, 2014 (also DAC 2013).

The solver builds prefix graphs incrementally from width 1 to *n*, keeping
only candidates whose cell count is within ``delta`` of the current minimum.
It is practical only for small widths (``n`` up to about 8 for a full front,
single points up to ``n ≈ 10-12`` depending on depth).  For safety the
implementation refuses ``n`` larger than ``_MAX_N``.
"""
from __future__ import annotations

import math
from typing import cast

import numpy as np

from prefixgen.core.cell_map import max_fanout
from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.base import Generator

# Largest width for which the exponential Roy solver is considered safe.
_MAX_N = 12


class _Candidate:
    """Sparse candidate using bitmask row_sources and dict-based levels.

    ``masks``: tuple of ints, one per row.  ``masks[i]`` has bit *j* set iff
    column *j* is a source in row *i* (including the diagonal bit *i* and
    the always-present bit 0).

    ``levels``: dict mapping ``r * stride + c`` → int for each active cell.
    Only cells that exist have entries (no zero-fill), so copying is
    O(cells) rather than O(n²).
    """

    __slots__ = ("masks", "cells", "depth", "levels", "max_n")

    def __init__(
        self,
        masks: tuple[int, ...],
        cells: int,
        depth: int,
        levels: dict[int, int],
        max_n: int,
    ) -> None:
        self.masks = masks
        self.cells = cells
        self.depth = depth
        self.levels = levels
        self.max_n = max_n


def _base_candidate(n: int) -> _Candidate:
    return _Candidate(masks=(1,), cells=0, depth=1, levels={0: 1}, max_n=n)


def _masks_to_matrix(masks: tuple[int, ...], n: int) -> np.ndarray:
    M = np.eye(n, dtype=np.uint8)
    M[:, 0] = 1
    for i in range(min(len(masks), n)):
        mask = masks[i]
        bits = mask & ((1 << i) - 1)
        while bits:
            lowbit = bits & -bits
            j = lowbit.bit_length() - 1
            bits ^= lowbit
            M[i, j] = 1
    return M


def _enumerate_extensions(
    cand: _Candidate,
    target_depth: int,
    k: int,
) -> list[_Candidate]:
    """Enumerate all valid extensions for row *k*.

    DFS walks right-to-left from the diagonal to column 0, computing
    levels incrementally.  Branches exceeding *target_depth* (standard
    notation) are pruned immediately.
    """
    masks = cand.masks
    levels = cand.levels
    n = cand.max_n
    stride = n
    results: list[_Candidate] = []
    append = results.append

    def dfs(current: int, path: list[int], lvl_current: int, lvls: list[int]) -> None:
        if current == 0:
            new_mask = 0
            new_cells = 0
            for col in path:
                new_mask |= 1 << col
                if col != k:
                    new_cells += 1

            new_levels = levels.copy()
            new_levels[k * stride + k] = 1
            max_depth = cand.depth
            for col, lv in zip(path, lvls):
                new_levels[k * stride + col] = lv
                if lv > max_depth:
                    max_depth = lv

            append(
                _Candidate(
                    masks + (new_mask,),
                    cand.cells + new_cells,
                    max_depth,
                    new_levels,
                    n,
                )
            )
            return

        row_mask = masks[current - 1] if current - 1 < len(masks) else 0
        bits = row_mask & ((1 << current) - 1)
        while bits:
            lowbit = bits & -bits
            prev = lowbit.bit_length() - 1
            bits ^= lowbit

            dep2 = levels.get((current - 1) * stride + prev, 0)
            v = lvl_current + 1 if lvl_current >= dep2 else dep2 + 1
            if v - 1 > target_depth:
                continue
            path.append(prev)
            lvls.append(v)
            dfs(prev, path, v, lvls)
            path.pop()
            lvls.pop()

    dfs(k, [k], 1, [1])
    return results


class RoySolver:
    """Bottom-up exhaustive enumeration with dynamic size pruning.

    Parameters
    ----------
    target_depth:
        Maximum allowed **standard** depth (operator levels, excluding the
        input generation stage).  Internally prefixgen stores logic levels,
        so the bound is ``depth - 1 <= target_depth``.
    delta:
        Dynamic-size pruning window (default 3, matching the paper).
    """

    def __init__(self, target_depth: int, delta: int = 3) -> None:
        self.target_depth = target_depth
        self.delta = delta

    def solve(self, n: int) -> CellMap | None:
        """Return a CellMap of width ``n`` within ``target_depth``, or None."""
        if n <= 0:
            raise ValueError("n must be positive")
        if n > _MAX_N:
            raise ValueError(
                f"Roy et al. solver is exponential and dangerous for n > {_MAX_N}; "
                f"got n={n}. Use a width <= {_MAX_N}."
            )
        if n == 1:
            return CellMap(1, np.eye(1, dtype=np.uint8))

        G: list[_Candidate] = [_base_candidate(n)]

        for width in range(1, n):
            candidates: dict[tuple[int, ...], _Candidate] = {}
            for cand in G:
                for child in _enumerate_extensions(cand, self.target_depth, width):
                    key = child.masks
                    old = candidates.get(key)
                    if old is None or child.depth < old.depth:
                        candidates[key] = child

            if not candidates:
                return None

            unique = list(candidates.values())
            min_cells = min(c.cells for c in unique)
            G = [c for c in unique if c.cells <= min_cells + self.delta]

        if not G:
            return None

        best = min(G, key=lambda c: (c.cells, c.depth))
        M = _masks_to_matrix(best.masks, n)
        cm = CellMap(n, M)
        assert cm.depth == best.depth, f"depth mismatch: {cm.depth} vs {best.depth}"
        assert cm.cells == best.cells, f"cell mismatch: {cm.cells} vs {best.cells}"
        return cm

    def solve_front(self, n: int) -> list[_Candidate]:
        """DEPRECATED: kept for API compatibility, but do not use for N > 8."""
        raise NotImplementedError(
            "solve_front is disabled: run solve(n) for each target_depth instead"
        )


class RoyGenerator(Generator):
    """Roy et al. exact/strongly-pruned point solver as a prefixgen generator."""

    name = "roy"

    def __init__(self, target_depth: int | None = None, delta: int = 3) -> None:
        self.target_depth = target_depth
        self.delta = delta

    def _min_depth(self, n: int) -> int:
        return max(1, math.ceil(math.log2(n)))

    def generate(self, n: int, **params: object) -> list[GeneratorResult]:
        target = params.get("depth", self.target_depth)
        if target is None:
            target = self._min_depth(n)
        target = cast(int, target)
        delta = cast(int, params.get("delta", self.delta))
        solver = RoySolver(target_depth=target, delta=delta)
        cm = solver.solve(n)
        if cm is None:
            return []
        return [
            GeneratorResult(
                cell_map=cm,
                generator=self.name,
                params={"depth": target, "delta": delta},
            )
        ]


def generate_roy_front(n: int, delta: int = 3) -> list[dict[str, object]]:
    """Build a structural front by running the Roy solver per depth."""
    if n > _MAX_N:
        raise ValueError(
            f"Roy et al. solver is exponential and dangerous for n > {_MAX_N}; "
            f"got n={n}. Use a width <= {_MAX_N}."
        )
    results: list[dict[str, object]] = []
    min_std = max(1, math.ceil(math.log2(n)))
    for std_depth in range(min_std, n):
        solver = RoySolver(target_depth=std_depth, delta=delta)
        cm = solver.solve(n)
        if cm is None:
            continue
        results.append(
            {
                "source": "roy",
                "depth": cm.depth,
                "std_depth": cm.standard_depth,
                "cells": cm.cells,
                "is_zero_deficient": cm.standard_is_zero_deficient,
                "max_fanout": int(max_fanout(cm.data)),
            }
        )
    return results
