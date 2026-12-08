"""Lin et al. (DAC 2024) size-optimal depth-constrained prefix circuits.

Solves Problem P1(N, D): minimum-size N-bit prefix circuit with depth <= D,
using the auxiliary problem AP1(n, d, [p0, ..., pm]) and the divide-and-conquer
recurrence described in Sections 3.2-3.5 of the paper.

Reference:
    S. Lin, B. Jiang, W. Sheng, and E. Young,
    "Size-Optimized Depth-Constrained Large Parallel Prefix Circuits",
    Proc. ACM/IEEE DAC, 2024.
"""
from __future__ import annotations

import math
from functools import lru_cache
from typing import Any, Sequence

import numpy as np

from prefixgen.core.cell_map import legalize_completion
from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.base import Generator

INF = 10**18


def depth_xjm(p: tuple[int, ...], j: int) -> int:
    r"""Depth of x_{j,m} in the fully-connected part of AP1.

    The fully-connected part contains x_{i,j} = x_i \circ x_{i+1,j}
    for 1 <= i < j <= m.  With strictly decreasing input depths
    p_1 > ... > p_m, this yields depth(x_{j,m}) = p_j + 1 for j < m,
    and depth(x_{m,m}) = p_m.

    Args:
        p: [p0, p1, ..., pm] (0-indexed: p[0] = p0 is the target output
           depth; p[1:] are input depths of the fully-connected part).
        j: 1-based index in [1, m].

    Returns:
        Depth of node x_{j,m}.
    """
    m = len(p) - 1
    if j == m:
        return p[j]
    return p[j] + 1


def valid_j(p: tuple[int, ...], j: int) -> bool:
    """Check whether choice j keeps the right subproblem strictly decreasing.

    The right subproblem uses input depths
        [p1, ..., p_{j-1}, depth(x_{j,m}), d-1].
    Strict decrease requires p_{j-1} > depth(x_{j,m}).  For j == m this is
    automatic; otherwise it requires p_{j-1} >= p_j + 2.
    """
    m = len(p) - 1
    if j == m:
        return True
    # p_{j-1} > p_j + 1  (strict, integers)
    return p[j - 1] > p[j] + 1


@lru_cache(maxsize=None)
def enumerate_j(p: tuple[int, ...]) -> tuple[int, ...]:
    """Return admissible j values for AP1 state (n, d, p).

    Paper Theorem 1 states S = {m} U {j in [1, m-1] : p_{j+1} < p_{j-1}}.
    We additionally enforce the stricter condition needed for property 2
    of AP1 (strictly decreasing input depths in the right subproblem):
    p_{j-1} > p_j + 1 for j < m.
    """
    m = len(p) - 1
    if m == 0:
        return ()
    valid: list[int] = [m]
    for j in range(1, m):
        if valid_j(p, j):
            valid.append(j)
    return tuple(valid)


class LinSolver:
    """DP solver for P1(N, D) and P2(N, D, Q)."""

    def __init__(self, q: tuple[int, ...] | None = None) -> None:
        self._q = np.asarray(q, dtype=int) if q is not None else None
        self._uniform = q is None or all(v == 0 for v in q)
        self._cache: dict[
            tuple[int, int, tuple[int, ...]] | tuple[int, int, tuple[int, ...], int],
            tuple[int, tuple[int, int] | None],
        ] = {}
        self._calls = 0
        self._hits = 0

    def _key(
        self, n: int, d: int, p: tuple[int, ...], offset: int
    ) -> tuple[int, int, tuple[int, ...]] | tuple[int, int, tuple[int, ...], int]:
        if self._uniform:
            return (n, d, p)
        return (n, d, p, offset)

    def solve(
        self,
        n: int,
        d: int,
        p: tuple[int, ...] | None = None,
        offset: int = 0,
    ) -> int:
        """Return minimum size of AP1(n, d, p) or AP2 when Q is non-uniform.

        For P1(N, D) call solve(N, D, (D,), 0).
        For P2(N, D, Q) the solver is constructed with the arrival-time vector
        and offset tracks the original bit position of the to-be-computed part.
        """
        if p is None:
            p = (d,)
        assert p[0] >= d
        assert all(p[i] > p[i + 1] for i in range(len(p) - 1))

        key = self._key(n, d, p, offset)
        if key in self._cache:
            self._hits += 1
            return self._cache[key][0]
        self._calls += 1

        best = INF
        choice: tuple[int, int] | None = None

        m = len(p) - 1

        # Cheap lower-bound prune for non-uniform arrivals.
        if not self._uniform and self._q is not None and n > 1:
            segment = self._q[offset : offset + n]
            min_paper_depth = max(
                int(segment.max()) + 1,
                int(math.ceil(math.log2(n))),
            )
            if d < min_paper_depth:
                self._cache[key] = (INF, None)
                return INF

        # Base cases
        if n <= 0:
            best = 0
        elif d < 0:
            best = INF
        elif n == 1:
            if self._uniform:
                best = 0
            else:
                best = 0 if self._q is not None and self._q[offset] <= d else INF
        elif d == 0:
            best = INF
        else:
            # Pre-fill known optimal: for d >= n-1, ripple achieves n-1 cells.
            if self._uniform and d >= n - 1 and m == 0:
                best = n - 1

            lower_bound = n - 1 if self._uniform else 0

            if self._uniform:
                # --- m == 0 (no j enumeration) ---
                if m == 0:
                    right_p: tuple[int, ...] = (p[0], d - 1)
                    lo, hi = 1, n - 1
                    while hi - lo > 3:
                        m1 = lo + (hi - lo) // 3
                        m2 = hi - (hi - lo) // 3

                        lc1 = self.solve(m1, d - 1, p, offset)
                        rc1 = self.solve(n - m1, d - 1, right_p, offset + m1)
                        f1 = 1 + lc1 + rc1 if lc1 < INF and rc1 < INF else INF

                        lc2 = self.solve(m2, d - 1, p, offset)
                        rc2 = self.solve(n - m2, d - 1, right_p, offset + m2)
                        f2 = 1 + lc2 + rc2 if lc2 < INF and rc2 < INF else INF

                        if f1 >= INF and f2 >= INF:
                            lo = m1 + 1
                            hi = m2 - 1
                        elif f1 >= INF:
                            lo = m1 + 1
                        elif f2 >= INF:
                            hi = m2 - 1
                        elif f1 < f2:
                            hi = m2 - 1
                        else:
                            lo = m1 + 1
                        if lo > hi:
                            break

                    for left_width in range(lo, hi + 1):
                        lc = self.solve(left_width, d - 1, p, offset)
                        if lc >= INF:
                            continue
                        rc = self.solve(n - left_width, d - 1, right_p, offset + left_width)
                        if rc >= INF:
                            continue
                        total = 1 + lc + rc
                        if total < best:
                            best = total
                            choice = (left_width, 0)
                            if best <= lower_bound:
                                break
                    self._cache[key] = (best, choice)
                    return best

                # --- m > 0: for each j, ternary search over i ---
                for j in enumerate_j(p):
                    step_cost = j + 1
                    dx = depth_xjm(p, j)
                    right_p = p[:j] + (dx, d - 1)

                    lo, hi = 1, n - 1
                    best_for_j = INF
                    best_lw = 0

                    while hi - lo > 3:
                        m1 = lo + (hi - lo) // 3
                        m2 = hi - (hi - lo) // 3

                        lc1 = self.solve(m1, d - 1, p, offset)
                        if lc1 < INF:
                            rc1 = self.solve(n - m1, d - 1, right_p, offset + m1)
                            f1 = step_cost + lc1 + rc1 if rc1 < INF else INF
                        else:
                            f1 = INF

                        lc2 = self.solve(m2, d - 1, p, offset)
                        if lc2 < INF:
                            rc2 = self.solve(n - m2, d - 1, right_p, offset + m2)
                            f2 = step_cost + lc2 + rc2 if rc2 < INF else INF
                        else:
                            f2 = INF

                        if f1 >= INF and f2 >= INF:
                            lo = m1 + 1
                            hi = m2 - 1
                        elif f1 >= INF:
                            lo = m1 + 1
                        elif f2 >= INF:
                            hi = m2 - 1
                        elif f1 < f2:
                            hi = m2 - 1
                        else:
                            lo = m1 + 1
                        if lo > hi:
                            break

                    for left_width in range(lo, hi + 1):
                        lc = self.solve(left_width, d - 1, p, offset)
                        if lc >= INF:
                            continue
                        rc = self.solve(n - left_width, d - 1, right_p, offset + left_width)
                        if rc >= INF:
                            continue
                        total = step_cost + lc + rc
                        if total < best_for_j:
                            best_for_j = total
                            best_lw = left_width
                            if best_for_j <= lower_bound:
                                break

                    if best_for_j < best:
                        best = best_for_j
                        choice = (m + best_lw, j)
                        if best <= lower_bound:
                            break

                self._cache[key] = (best, choice)
                return best

            # ------------------------------------------------------------------
            # Non-uniform case: full enumeration (offset breaks unimodality).
            # ------------------------------------------------------------------
            for i in range(m + 1, m + n):
                left_width = i - m
                left_cost = self.solve(left_width, d - 1, p, offset)
                if left_cost >= INF:
                    continue

                if m == 0:
                    right_p = (p[0], d - 1)
                    right_offset = offset + i
                    right_cost = self.solve(n - i, d - 1, right_p, right_offset)
                    if right_cost >= INF:
                        continue
                    total = 1 + left_cost + right_cost
                    if total < best:
                        best = total
                        choice = (i, 0)
                    continue

                for j in enumerate_j(p):
                    step_cost = j + 1
                    dx = depth_xjm(p, j)
                    right_p = p[:j] + (dx, d - 1)
                    right_width = m + n - i
                    right_offset = offset + (i - m)
                    right_cost = self.solve(right_width, d - 1, right_p, right_offset)
                    if right_cost >= INF:
                        continue
                    total = step_cost + left_cost + right_cost
                    if total < best:
                        best = total
                        choice = (i, j)

        self._cache[key] = (best, choice)
        return best

    def get_choice(
        self, n: int, d: int, p: tuple[int, ...], offset: int = 0
    ) -> tuple[int, int] | None:
        key = self._key(n, d, p, offset)
        if key not in self._cache:
            self.solve(n, d, p, offset)
        return self._cache[key][1]

    def reconstruct(
        self,
        n: int,
        d: int,
        p: tuple[int, ...] | None = None,
        offset: int = 0,
    ) -> set[tuple[int, int]]:
        """Return set of prefix cells as original (a, b) spans, a <= b."""
        if p is None:
            p = (d,)
        cells: set[tuple[int, int]] = set()
        self._reconstruct_global(n, d, p, 1, [], cells, offset)
        return cells

    def _reconstruct_global(
        self,
        n: int,
        d: int,
        p: tuple[int, ...],
        start: int,
        spans: list[tuple[int, int]],
        cells: set[tuple[int, int]],
        offset: int = 0,
    ) -> None:
        """Reconstruct using original bit spans.

        Args:
            n: width of the to-be-computed part.
            d: depth constraint for x_{m+1, m+n}.
            p: [p0, ..., pm]; spans[k] is the original span of input x_{k+1}.
            start: original index of the first bit of the whole subproblem range.
            spans: list of m original spans for the fully-connected inputs.
            cells: accumulator for prefix cells as (start, end) original spans.
            offset: original bit position of the first to-be-computed bit.
        """
        m = len(p) - 1
        if n <= 1 or d < 0:
            return

        choice = self.get_choice(n, d, p, offset)
        if choice is None:
            return
        i, j = choice

        # Start of the to-be-computed part in original indexing.
        tc_start = spans[-1][1] + 1 if spans else start
        cells.add((tc_start, tc_start + n - 1))

        if m == 0:
            self._reconstruct_global(i, d - 1, p, start, [], cells, offset)
            right_spans = [(start, start + i - 1)]
            right_offset = offset + i
            self._reconstruct_global(
                n - i, d - 1, (p[0], d - 1), start, right_spans, cells, right_offset
            )
            return

        xi_end = tc_start + (i - m) - 1

        for a in range(1, j + 1):
            cells.add((spans[a - 1][0], xi_end))

        self._reconstruct_global(i - m, d - 1, p, start, spans, cells, offset)

        new_spans: list[tuple[int, int]] = spans[: j - 1] if j > 1 else []
        if j == m:
            new_spans.append(spans[m - 1])
        else:
            new_spans.append((spans[j - 1][0], spans[-1][1]))
        new_spans.append((tc_start, xi_end))

        dx = depth_xjm(p, j)
        right_p = p[:j] + (dx, d - 1)
        right_offset = offset + (i - m)
        self._reconstruct_global(
            m + n - i, d - 1, right_p, start, new_spans, cells, right_offset
        )


def lin_to_cellmap(n: int, cells: set[tuple[int, int]]) -> np.ndarray:
    """Convert paper cells (a,b) to prefixgen CellMap matrix.

    Paper x_{a,b} (1-indexed, prefix from bit a to bit b) maps to
    prefixgen M[b-1, a-1] = 1.
    """
    M = np.zeros((n, n), dtype=np.uint8)
    np.fill_diagonal(M, 1)
    M[:, 0] = 1
    for a, b in cells:
        if 1 <= a <= b <= n:
            M[b - 1, a - 1] = 1
    return legalize_completion(M)


def solve_p1(
    n: int,
    depth: int,
    return_matrix: bool = False,
    solver: LinSolver | None = None,
) -> int | tuple[int | None, CellMap | None, LinSolver | None]:
    """Solve P1(n, depth).  depth is in standard paper notation (operator levels).

    If ``solver`` is provided, its cache is reused across multiple depth calls.
    """
    if solver is None:
        solver = LinSolver()
    size = solver.solve(n, depth, (depth,))
    if size >= INF:
        return (None, None, None) if return_matrix else None  # type: ignore[return-value]

    if not return_matrix:
        return size

    cells = solver.reconstruct(n, depth, (depth,))
    M = lin_to_cellmap(n, cells)
    cm = CellMap(n, M)
    return size, cm, solver


def solve_p2(
    n: int,
    depth: int,
    q: Sequence[int],
    return_matrix: bool = False,
    solver: LinSolver | None = None,
) -> int | tuple[int | None, CellMap | None, LinSolver | None]:
    """Solve P2(n, depth, Q).  depth is in prefixgen units (logic levels incl. input).

    The paper uses operator levels with input depth 0; therefore the internal
    paper depth is ``depth - 1``.  ``q`` must have length ``n`` and contain
    non-negative integers.
    """
    q_arr = np.asarray(q, dtype=int)
    if q_arr.shape != (n,):
        raise ValueError(f"q shape {q_arr.shape} does not match n={n}")
    if np.any(q_arr < 0):
        raise ValueError("arrival times must be non-negative")

    paper_depth = depth - 1
    if paper_depth < 0:
        return (None, None, None) if return_matrix else None  # type: ignore[return-value]

    if solver is None:
        solver = LinSolver(q=tuple(q_arr.tolist()))

    size = solver.solve(n, paper_depth, (paper_depth,), offset=0)
    if size >= INF:
        return (None, None, None) if return_matrix else None  # type: ignore[return-value]

    if not return_matrix:
        return size

    cells = solver.reconstruct(n, paper_depth, (paper_depth,), offset=0)
    M = lin_to_cellmap(n, cells)
    cm = CellMap(n, M)
    return size, cm, solver


class LinDPGenerator(Generator):
    """Lin et al. size-optimal prefix circuit for a bounded standard depth.

    Parameters
    ----------
    depth:
        Target depth in standard literature notation (operator levels,
        input level not counted).  If ``None`` and ``front=False``, the
        solver sweeps the low-delay range from ``ceil(log2 n)`` up to
        ``ceil(log2 n) + depth_range``.
    depth_range:
        Number of depths to sweep when ``depth`` is ``None`` and
        ``front=False``.
    max_depth:
        Maximum depth to include when ``front=True``.  Defaults to ``n // 4``
        to keep runtimes reasonable; set explicitly to sweep further.
    """

    name = "lin_dp"

    def __init__(
        self,
        depth: int | None = None,
        depth_range: int = 8,
        max_depth: int | None = None,
    ) -> None:
        self._depth = depth
        self.depth_range = depth_range
        self.max_depth = max_depth

    def _min_depth(self, n: int) -> int:
        return int(math.ceil(math.log2(n))) if n > 1 else 0

    def generate(self, n: int, **params: Any) -> list[GeneratorResult]:
        if n < 2:
            raise ValueError(f"lin_dp is defined for n >= 2, got {n}")

        depth = params.get("depth", self._depth)
        front = bool(params.get("front", False))
        max_depth = params.get("max_depth", self.max_depth)

        if depth is not None and front:
            raise ValueError("cannot specify both 'depth' and 'front' for lin_dp")

        min_depth = self._min_depth(n)
        max_valid = n - 1

        if front:
            if max_depth is None:
                max_depth = n // 4
            max_depth = min(int(max_depth), max_valid)
            depths = list(range(min_depth, int(max_depth) + 1))
        elif depth is not None:
            d = int(depth)
            if not (min_depth <= d <= max_valid):
                raise ValueError(
                    f"depth={d} out of range for n={n}: [{min_depth}, {max_valid}]"
                )
            depths = [d]
        else:
            depths = list(
                range(min_depth, min(min_depth + self.depth_range, max_valid) + 1)
            )

        results: list[GeneratorResult] = []
        solver = LinSolver()
        for d in depths:
            ret = solve_p1(n, d, return_matrix=True, solver=solver)
            size, cm, _solver = ret  # type: ignore[misc]
            if cm is None or size is None:
                continue
            if cm.standard_depth != d:
                raise RuntimeError(
                    f"lin_dp({n}, {d}) depth mismatch: expected {d}, got {cm.standard_depth}"
                )
            results.append(
                GeneratorResult(
                    cell_map=cm,
                    generator=self.name,
                    params={"depth": d},
                )
            )
        return results
