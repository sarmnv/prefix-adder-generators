"""Generalized TBK walk and GTBK-Lin composite generator.

The Generalized-TBK walk is a version of the TBKP chain-bottom walk that
starts from an arbitrary prefix seed and repeatedly removes the bottom cell
of a column chain while the depth grows by exactly one per accepted removal.
The ZD deficit is invariant along such steps (depth +1, cells -1), so the
walk stays exactly on the ZD front and emits every ZD matrix it visits.

``GTBKLinGenerator`` combines size-optimal Lin-DP seeds with the
Generalized-TBK walk.  This tends to cover the low-delay / knee region better
than either method alone.
"""
from __future__ import annotations

import bisect
import math
import random
import zlib
from typing import Any

import numpy as np

from prefixgen.core.cell_map import update_level_map, valid_cascade
from prefixgen.core.sparse import build_source_lists, sparse_depth, valid_cascade_sparse
from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.analytical.lin_dp import solve_p1
from prefixgen.gen.base import Generator
from prefixgen.gen.parametric import PARAMETRIC_GENERATORS

# ---------------------------------------------------------------------------
#  Pruning helpers (mirrors the old prefixgen.core.prune subset used here)
# ---------------------------------------------------------------------------


def _valid_depth(M: np.ndarray, max_depth: int) -> tuple[bool, int]:
    """Single-pass cascade validation + depth check.

    Returns ``(valid, depth)``.  If the cascade is broken or the depth exceeds
    *max_depth* the scan stops early and ``valid`` is ``False``.
    """
    n = len(M)
    L = np.zeros((n, n), dtype=int)
    L[0, 0] = 1
    for x in range(1, n):
        L[x, x] = 1
        last_y = x
        srcs = np.where(M[x, :x] == 1)[0]
        for y in reversed(srcs):
            if y != 0 and M[last_y - 1, y] == 0:
                return False, 0
            v = max(L[x, last_y], L[last_y - 1, y]) + 1
            if v > max_depth:
                return False, 0
            L[x, y] = v
            last_y = y
    return True, int(L.max())


def _prune_once(
    M: np.ndarray,
    max_depth: int,
    order: list[tuple[int, int]],
) -> np.ndarray:
    """Single pruning pass with given cell evaluation order (fixed-point)."""
    M = M.copy()
    np.fill_diagonal(M, 1)
    M[:, 0] = 1
    changed = True
    while changed:
        changed = False
        for i, j in order:
            if M[i, j] == 1:
                M[i, j] = 0
                ok, depth = _valid_depth(M, max_depth)
                if ok and depth <= max_depth:
                    changed = True
                    continue
                M[i, j] = 1
    return M


# ---------------------------------------------------------------------------
#  Generalized TBK walk
# ---------------------------------------------------------------------------


class GeneralizedTBKWalkGenerator(Generator):
    """Chain-bottom walk from arbitrary parametric seeds.

    Like ``TruncatedBKPrunedGenerator`` but allows starting from any
    parametric seed.  Each accepted removal grows the depth by exactly one
    and removes one cell, so the ZD deficit is invariant along the walk;
    only true ZD points (deficit == 0) are emitted.

    Parameters
    ----------
    seed_topology:
        Parametric generator name to start from (e.g. ``"brent_kung"``,
        ``"sklansky"``, ``"kogge_stone"``).
    orders:
        Chain removal orders.  Defaults to row/col/span variants + random.
    n_random_trials:
        Number of random-order trials per (seed, order) when ``"random"`` is
        in *orders*.  Each trial uses a different RNG seed.
    """

    name = "generalized_tbk_walk"

    ORDERS = [
        "row_desc",
        "row_asc",
        "col_asc",
        "col_desc",
        "span_asc",
        "span_desc",
        "random",
    ]

    def __init__(
        self,
        seed_topology: str | list[str] = "brent_kung",
        orders: list[str] | None = None,
        n_random_trials: int = 3,
    ) -> None:
        self._seed_topology = (
            [seed_topology] if isinstance(seed_topology, str) else seed_topology
        )
        self._orders = orders if orders is not None else self.ORDERS
        self._n_random_trials = n_random_trials

    @staticmethod
    def _candidate_chains(
        row_sources: list[list[int]],
        col_rows: list[list[int]],
        order: str,
        rng: random.Random,
    ) -> list[tuple[int, int]]:
        chains = [(rows[-1], col) for col, rows in enumerate(col_rows) if rows]
        if order == "row_desc":
            return sorted(chains)
        if order == "row_asc":
            return sorted(chains, reverse=True)
        if order == "col_asc":
            return sorted(chains, key=lambda x: x[1])
        if order == "col_desc":
            return sorted(chains, key=lambda x: -x[1])
        if order == "span_asc":
            return sorted(chains, key=lambda x: x[0] - x[1])
        if order == "span_desc":
            return sorted(chains, key=lambda x: -(x[0] - x[1]))
        if order == "random":
            c = chains[:]
            rng.shuffle(c)
            return c
        raise ValueError(order)

    @classmethod
    def _walk(
        cls,
        M: np.ndarray,
        order: str,
        rng_seed: int,
    ) -> list[np.ndarray]:
        """Run a chain-bottom walk and return visited ZD matrices."""
        n = len(M)
        row_sources, col_rows = build_source_lists(M)
        two_nm1 = 2 * n - 1
        depth = sparse_depth(row_sources, n)
        cells = int(M.sum()) - n
        deficit = int(depth + cells - two_nm1)

        seen: set[int] = set()
        matrices: list[np.ndarray] = []

        def record() -> None:
            h = hash(M.copy().tobytes())
            if h in seen:
                return
            seen.add(h)
            matrices.append(M.copy())

        # The deficit is invariant under accepted steps (depth +1, cells -1),
        # so a non-ZD seed can never emit anything.
        if deficit != 0:
            return matrices
        record()

        rng = random.Random(rng_seed)
        for _step in range(n * n):
            if depth >= n:
                break

            candidates = cls._candidate_chains(row_sources, col_rows, order, rng)
            removed = False
            for x, col in candidates:
                if M[x, col] == 0:
                    continue
                M[x, col] = 0
                idx = bisect.bisect_left(row_sources[x], col)
                row_sources[x].pop(idx)
                col_rows[col].pop()

                if not valid_cascade_sparse(row_sources):
                    M[x, col] = 1
                    bisect.insort(row_sources[x], col)
                    col_rows[col].append(x)
                    col_rows[col].sort()
                    continue

                new_depth = sparse_depth(row_sources, n)

                if new_depth == depth + 1:
                    depth = new_depth
                    removed = True
                    record()
                    break

                M[x, col] = 1
                bisect.insort(row_sources[x], col)
                col_rows[col].append(x)
                col_rows[col].sort()

            if not removed:
                break

        return matrices

    def generate(self, n: int, **kwargs: Any) -> list[GeneratorResult]:
        results: list[GeneratorResult] = []
        seen: set[CellMap] = set()

        for seed_name in self._seed_topology:
            gen = PARAMETRIC_GENERATORS.get(seed_name)
            if gen is None:
                continue

            M0 = gen.generate(n)[0].cell_map.data.copy()
            max_depth = int(update_level_map(M0).max())
            cells = [
                (i, j)
                for i in range(n - 1, 0, -1)
                for j in range(i - 1, 0, -1)
                if M0[i, j] == 1
            ]
            M = _prune_once(M0, max_depth=max_depth, order=cells)
            if not valid_cascade(M):
                continue

            for order in self._orders:
                n_trials = self._n_random_trials if order == "random" else 1
                for trial in range(n_trials):
                    # Stable seed: builtin hash() is salted per process and
                    # would make the random order non-reproducible.
                    rng_seed = 1000 + zlib.crc32(
                        repr((seed_name, order, trial)).encode()
                    ) % 10**6
                    for M_walked in self._walk(M.copy(), order, rng_seed):
                        cm = CellMap(n, M_walked)
                        if cm in seen:
                            continue
                        seen.add(cm)
                        results.append(
                            GeneratorResult(
                                cell_map=cm,
                                generator=f"{self.name}/{seed_name}",
                            )
                        )

        return results


# ---------------------------------------------------------------------------
#  GTBK-Lin: Lin-DP seeds + Generalized-TBK walk
# ---------------------------------------------------------------------------


def _gtbk_lin_walk(
    n: int,
    seed_cm: CellMap,
    idx: int,
    orders: list[str],
) -> list[CellMap]:
    """Run Generalized-TBK walk on a pruned Lin-DP seed."""
    M0 = seed_cm.data.copy()
    max_depth = int(update_level_map(M0).max())
    cells = [
        (i, j)
        for i in range(n - 1, 0, -1)
        for j in range(i - 1, 0, -1)
        if M0[i, j] == 1
    ]
    M = _prune_once(M0, max_depth=max_depth, order=cells)
    if not valid_cascade(M):
        return []

    results: list[CellMap] = []
    for order in orders:
        rng_seed = 1000 + zlib.crc32(repr((idx, order)).encode()) % 10**6
        walked = GeneralizedTBKWalkGenerator._walk(M.copy(), order, rng_seed)
        for Mw in walked:
            results.append(CellMap(n, Mw))
    return results


class GTBKLinGenerator(Generator):
    """GTBK-Lin: Lin-DP seeds + Generalized TBK walk.

    Parameters
    ----------
    orders:
        Cell orderings to try (default ``["row_desc", "col_desc", "span_desc"]``).
    paper_depth_range:
        How many Lin-DP paper depths to use as seeds, starting from
        ``ceil(log2 n)``.
    """

    name = "gtbk_lin"

    def __init__(
        self,
        orders: list[str] | None = None,
        paper_depth_range: int = 8,
    ) -> None:
        self.orders = orders if orders is not None else ["row_desc", "col_desc", "span_desc"]
        self.paper_depth_range = paper_depth_range

    def generate(self, n: int, **kwargs: Any) -> list[GeneratorResult]:
        min_paper_depth = math.ceil(math.log2(n))
        paper_depth_range = int(
            kwargs.get("paper_depth_range", self.paper_depth_range)
        )

        lin_seeds: list[tuple[int, CellMap]] = []
        for paper_depth in range(
            min_paper_depth, min_paper_depth + paper_depth_range
        ):
            ret = solve_p1(n, paper_depth, return_matrix=True)
            if not isinstance(ret, tuple) or ret[0] is None:
                continue
            _, seed_cm, _ = ret
            if seed_cm is None:
                continue
            lin_seeds.append((paper_depth, seed_cm))

        seen: set[CellMap] = set()
        results: list[GeneratorResult] = []

        for idx, (seed_depth, seed_cm) in enumerate(lin_seeds):
            for cm in _gtbk_lin_walk(
                n, seed_cm, idx, self.orders
            ):
                if cm in seen:
                    continue
                seen.add(cm)
                results.append(
                    GeneratorResult(
                        cell_map=cm,
                        generator=self.name,
                        params={"seed_paper_depth": seed_depth},
                    )
                )
        return results
