"""Sparse Sklansky / reinforced sparse generators.

These generators build low-delay prefix networks by starting from a dense
classical base (Sklansky or Lin-DP), then greedily removing non-trivial cells
while preserving cascade validity, a target standard depth, and an optional
fanout limit.  The reinforced variant additionally adds back selected
short-span cells to improve structural robustness before mapping.
"""

from __future__ import annotations

import logging
from typing import Any, Callable

import numpy as np

from prefixgen.core.cell_map import (
    legalize_completion,
    update_level_map,
    valid_cascade,
)
from prefixgen.core.cell_map import (
    max_fanout as _max_fanout_fn,
)
from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.analytical.lin_dp import LinDPGenerator
from prefixgen.gen.base import Generator
from prefixgen.gen.parametric import PARAMETRIC_GENERATORS

logger = logging.getLogger(__name__)


def _compute_depth(cell_map: np.ndarray) -> int:
    """Return prefixgen depth (inputs are level 1)."""
    return int(update_level_map(cell_map).max())


def _cell_fanout_map(cell_map: np.ndarray) -> dict[tuple[int, int], int]:
    """Return fanout count for every active source cell."""
    n = cell_map.shape[0]
    fanout: dict[tuple[int, int], int] = {}
    for x in range(n - 1, 0, -1):
        last_y = x
        srcs = np.where(cell_map[x, :x] == 1)[0]
        for y in reversed(srcs):
            fanout[(x, last_y)] = fanout.get((x, last_y), 0) + 1
            fanout[(last_y - 1, y)] = fanout.get((last_y - 1, y), 0) + 1
            last_y = y
    return fanout


def _structural_cost(
    cell_map: np.ndarray,
    fanout_cache: dict[tuple[int, int], int],
) -> dict[tuple[int, int], float]:
    """Return cost of every non-trivial off-diagonal cell as fanout * span."""
    n = cell_map.shape[0]
    tri = np.tril(np.ones((n, n), dtype=bool), k=-1)
    rows, cols = np.where(cell_map.astype(bool) & tri)
    cost: dict[tuple[int, int], float] = {}
    for i, j in zip(rows, cols):
        if j == 0:
            continue
        cost[(int(i), int(j))] = fanout_cache.get(
            (int(i), int(j)), 1
        ) * max(1, int(i) - int(j))
    return cost


def _resolve_base(base: str, n: int, target_depth: int) -> np.ndarray:
    """Return the base topology matrix for the requested base style."""
    gen: Generator
    if base == "sklansky":
        gen = PARAMETRIC_GENERATORS["sklansky"]
        return gen.generate(n)[0].cell_map.data.copy()
    if base == "lin_dp":
        gen = LinDPGenerator()
        return gen.generate(n, depth=target_depth)[0].cell_map.data.copy()
    raise ValueError(f"unknown base: {base}")


class SparseSklanskyGenerator(Generator):
    """Generate sparse low-delay networks based on Sklansky/Lin-DP.

    Parameters for ``generate``:
      - base: "sklansky" or "lin_dp" (default "sklansky").
      - depth: desired standard depth (default ceil(log2 n)).
      - max_fanout: hard limit on max fanout (default n // 2).
      - target_size: stop pruning when size reaches this value (optional).
      - cost_fn: optional callable(cell_map, i, j, fanout_map) -> float.
    """

    name = "sparse_sklansky"

    def __init__(
        self,
        base: str = "sklansky",
        depth: int | None = None,
        max_fanout: int | None = None,
        target_size: int | None = None,
        cost_fn: Callable[[np.ndarray, int, int, dict[tuple[int, int], int]], float]
        | None = None,
    ) -> None:
        self._base = base
        self._depth = depth
        self._max_fanout = max_fanout
        self._target_size = target_size
        self._cost_fn = cost_fn

    def generate(self, n: int, **params: Any) -> list[GeneratorResult]:
        base = params.get("base", self._base)
        target_depth = params.get("depth", self._depth)
        if target_depth is None:
            target_depth = int(np.ceil(np.log2(n)))
        internal_target = target_depth + 1
        max_fanout = params.get("max_fanout", self._max_fanout)
        if max_fanout is None:
            max_fanout = n // 2
        target_size = params.get("target_size", self._target_size)
        cost_fn = params.get("cost_fn", self._cost_fn)

        cell_map = _resolve_base(base, n, target_depth)
        current_depth = _compute_depth(cell_map)
        if current_depth > internal_target:
            raise ValueError(
                f"base {base} depth {current_depth - 1} > target {target_depth}"
            )

        fanout = _cell_fanout_map(cell_map)

        while True:
            cost = _structural_cost(cell_map, fanout)
            if cost_fn is not None:
                for (i, j), _ in list(cost.items()):
                    cost[(i, j)] = cost_fn(cell_map, i, j, fanout)

            candidates = sorted(cost.items(), key=lambda kv: -kv[1])
            improved = False
            for (i, j), _ in candidates:
                if cell_map[i, j] == 0 or j == 0:
                    continue
                trial = cell_map.copy()
                trial[i, j] = 0
                trial = legalize_completion(trial)
                if trial[i, j] == 1:
                    continue
                if not valid_cascade(trial):
                    continue
                if _compute_depth(trial) > internal_target:
                    continue
                if _max_fanout_fn(trial) > max_fanout:
                    continue
                cell_map = trial
                improved = True
                if target_size is not None and int(cell_map.sum()) - n <= target_size:
                    break

            if not improved:
                break
            fanout = _cell_fanout_map(cell_map)
            if target_size is not None and int(cell_map.sum()) - n <= target_size:
                break

        cm = CellMap(n, cell_map)
        return [
            GeneratorResult(
                cell_map=cm,
                generator=self.name,
                params={"base": base, "depth": target_depth, "max_fanout": max_fanout},
            )
        ]


class SparseSklanskySweepGenerator(Generator):
    """Generate a family of sparse Sklansky points by sweeping depth and fanout."""

    name = "sparse_sklansky_sweep"

    def __init__(
        self,
        base: str | None = None,
        bases: list[str] | None = None,
        depth: int | None = None,
        depths: list[int] | None = None,
        max_fanout_values: list[int] | None = None,
        target_size: int | None = None,
    ) -> None:
        self._base = base
        self._bases = bases
        self._depth = depth
        self._depths = depths
        self._max_fanout_values = max_fanout_values
        self._target_size = target_size

    def generate(self, n: int, **params: Any) -> list[GeneratorResult]:
        base = params.get("base", self._base)
        bases = params.get("bases", self._bases)
        if bases is None:
            bases = [base] if base is not None else ["lin_dp", "sklansky"]
        depth = params.get("depth", self._depth)
        depths = params.get("depths", self._depths)
        if depths is None:
            depths = [depth] if depth is not None else None
        if depths is None:
            logn = int(np.ceil(np.log2(n)))
            depths = list(range(logn, logn + 6))
        max_fanout_values = params.get(
            "max_fanout_values", self._max_fanout_values
        )
        if max_fanout_values is None:
            max_fanout_values = list(
                range(max(4, n // 4), n // 2 + 1, max(2, n // 16))
            )
        target_size = params.get("target_size", self._target_size)

        gen = SparseSklanskyGenerator()
        results: list[GeneratorResult] = []
        seen_hashes: set[int] = set()
        for base_name in bases:
            for target_depth in depths:
                for max_fanout in max_fanout_values:
                    try:
                        res = gen.generate(
                            n,
                            base=base_name,
                            depth=target_depth,
                            max_fanout=max_fanout,
                            target_size=target_size,
                        )[0]
                    except (ValueError, IndexError, KeyError) as exc:
                        logger.warning(
                            "SparseSklansky sweep skipped for %s n=%d depth=%d: %s",
                            base_name,
                            n,
                            target_depth,
                            exc,
                        )
                        continue
                    h = hash(res.cell_map)
                    if h not in seen_hashes:
                        seen_hashes.add(h)
                        results.append(res)
        return results


class SparseReinforcedGenerator(Generator):
    """Generate low-delay networks by sparsifying a base and reinforcing diagonals.

    Parameters for ``generate``:
      - base: "sklansky" or "lin_dp" (default "lin_dp").
      - depth: desired standard depth (default ceil(log2 n)).
      - max_fanout: hard limit on max fanout (default n // 2).
      - target_size: stop pruning when size (non-trivial cells) reaches this.
      - reinforce_diagonals: list of span values k for which cells (i, i-k) are
        added when missing and beneficial.  Default [1] adds the sub-diagonal.
    """

    name = "sparse_reinforced"

    def __init__(
        self,
        base: str = "lin_dp",
        depth: int | None = None,
        max_fanout: int | None = None,
        target_size: int | None = None,
        reinforce_diagonals: list[int] | None = None,
    ) -> None:
        self._base = base
        self._depth = depth
        self._max_fanout = max_fanout
        self._target_size = target_size
        self._reinforce_diagonals = reinforce_diagonals

    def generate(self, n: int, **params: Any) -> list[GeneratorResult]:
        base = params.get("base", self._base)
        target_depth = params.get("depth", self._depth)
        if target_depth is None:
            target_depth = int(np.ceil(np.log2(n)))
        internal_target = target_depth + 1
        max_fanout = params.get("max_fanout", self._max_fanout)
        if max_fanout is None:
            max_fanout = n // 2
        target_size = params.get("target_size", self._target_size)
        reinforce_diagonals = params.get(
            "reinforce_diagonals", self._reinforce_diagonals
        ) or [1]

        cell_map = _resolve_base(base, n, target_depth)
        current_depth = _compute_depth(cell_map)
        if current_depth > internal_target:
            raise ValueError(
                f"base {base} depth {current_depth - 1} > target {target_depth}"
            )

        # Phase 1: greedy cell removal while keeping depth/fanout constraints.
        while True:
            fanout = _cell_fanout_map(cell_map)
            tri = np.tril(np.ones((n, n), dtype=bool), k=-1)
            rows, cols = np.where(cell_map.astype(bool) & tri)
            cost = {
                (int(i), int(j)): fanout.get((int(i), int(j)), 1)
                * max(1, int(i) - int(j))
                for i, j in zip(rows, cols)
                if int(j) != 0
            }
            candidates = sorted(cost.items(), key=lambda kv: -kv[1])
            improved = False
            for (i, j), _ in candidates:
                if cell_map[i, j] == 0 or j == 0:
                    continue
                trial = cell_map.copy()
                trial[i, j] = 0
                trial = legalize_completion(trial)
                if trial[i, j] == 1:
                    continue
                if not valid_cascade(trial):
                    continue
                if _compute_depth(trial) > internal_target:
                    continue
                if _max_fanout_fn(trial) > max_fanout:
                    continue
                cell_map = trial
                improved = True
                if target_size is not None and int(np.tril(cell_map, -1).sum()) <= target_size:
                    break
            if not improved:
                break
            if target_size is not None and int(np.tril(cell_map, -1).sum()) <= target_size:
                break

        # Phase 2: reinforce selected diagonals.
        for k in sorted(reinforce_diagonals):
            for i in range(k + 1, n):
                j = i - k
                if j <= 0 or cell_map[i, j] == 1:
                    continue
                trial = cell_map.copy()
                trial[i, j] = 1
                trial = legalize_completion(trial)
                if not valid_cascade(trial):
                    continue
                if _compute_depth(trial) > internal_target:
                    continue
                if _max_fanout_fn(trial) > max_fanout:
                    continue
                cell_map = trial

        cm = CellMap(n, cell_map)
        return [
            GeneratorResult(
                cell_map=cm,
                generator=self.name,
                params={
                    "base": base,
                    "depth": target_depth,
                    "max_fanout": max_fanout,
                    "reinforce_diagonals": reinforce_diagonals,
                },
            )
        ]


class SparseReinforcedSweepGenerator(Generator):
    """Sweep sparse-reinforced parameters to cover the low-delay region."""

    name = "sparse_reinforced_sweep"

    def __init__(
        self,
        bases: list[str] | None = None,
        depths: list[int] | None = None,
        max_fanout_values: list[int] | None = None,
        target_sizes: list[int | None] | None = None,
        reinforce_sets: list[list[int]] | None = None,
    ) -> None:
        self._bases = bases
        self._depths = depths
        self._max_fanout_values = max_fanout_values
        self._target_sizes = target_sizes
        self._reinforce_sets = reinforce_sets

    def generate(self, n: int, **params: Any) -> list[GeneratorResult]:
        bases = params.get("bases", self._bases) or ["lin_dp"]
        depths = params.get("depths", self._depths)
        if depths is None:
            logn = int(np.ceil(np.log2(n)))
            depths = list(range(logn, logn + 6))
        max_fanout_values = (
            params.get("max_fanout_values", self._max_fanout_values)
            or list(range(4, n // 2 + 1, 2))
        )
        target_sizes = params.get("target_sizes", self._target_sizes) or [None]
        reinforce_sets = (
            params.get("reinforce_sets", self._reinforce_sets)
            or [[1], [1, n // 4], [1, n // 2]]
        )

        gen = SparseReinforcedGenerator()
        results: list[GeneratorResult] = []
        seen_hashes: set[int] = set()
        for base in bases:
            for td in depths:
                for mfo in max_fanout_values:
                    for size in target_sizes:
                        for diags in reinforce_sets:
                            try:
                                batch = gen.generate(
                                    n,
                                    base=base,
                                    depth=td,
                                    max_fanout=mfo,
                                    target_size=size,
                                    reinforce_diagonals=diags,
                                )
                            except Exception:
                                continue
                            for r in batch:
                                h = hash(r.cell_map)
                                if h not in seen_hashes:
                                    seen_hashes.add(h)
                                    results.append(r)
        return results
