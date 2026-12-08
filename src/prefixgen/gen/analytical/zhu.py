"""Zhu-Cheng-Graham Z(d) / ZX(n, d) generator (ACM TODAES 2006)."""

from __future__ import annotations

from typing import Any

import numpy as np

from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.analytical.zhu_zd import Dag, build_zx, min_zd_depth
from prefixgen.gen.base import Generator


def _dag_to_matrix(n: int, dag: Dag) -> np.ndarray:
    """Translate a prefix DAG into a CellMap matrix.

    Every computation node ``(a, b, level)`` represents the partial prefix
    ``y[a:b]`` (1-based, inclusive) and maps to the matrix cell
    ``M[a-1, b-1] = 1``.  Diagonal and column 0 are set by construction.
    The prefixgen cascade then reconstructs the dependency levels.
    """
    M = np.eye(n, dtype=np.uint8)
    M[:, 0] = 1
    for a, b, _lvl in dag:
        if a > b and a - 1 < n:
            M[a - 1, b - 1] = 1
    return M


class ZhuGenerator(Generator):
    """Implementation of the Z(d) / ZX(n, d) construction by Zhu, Cheng & Graham.

    Builds the zero-deficiency Fibonacci-bound prefix circuit ``Z(d)`` of
    maximum width ``N_Z(d) = F(d + 3) - 1`` for the requested depth, or
    ``ZX(n, d)`` (Algorithm 4) for an arbitrary feasible width ``n``, and
    converts the resulting prefix DAG into a prefixgen ``CellMap``.

    The heavy lifting lives in ``prefixgen.gen.analytical.zhu_zd``; this class
    is a thin adapter that turns the DAG into a ``CellMap``.  The overlap/wire
    schedule of the paper is realised structurally, so the topological depth
    equals the paper depth ``d`` and the ``CellMap`` is zero-deficient.

    Parameters
    ----------
    depth : int | None
        Requested paper (standard) depth.  If ``None``, the minimum ZD depth
        ``d_min(n)`` is used.
    front : bool
        If True, generate all feasible depths for the requested width ``n``,
        i.e. ``d`` from ``d_min(n)`` to ``n - 1``.

    Notes
    -----
    The construction is from
    "Constructing Zero-deficiency Parallel Prefix Circuits of Minimum Depth",
    ACM TODAES 2006.  ``Z(d)`` is always ZD.  ``ZX(n, d)`` is exact ZD for
    every tested feasible ``(n, d)`` pair; a local post-processor
    (``_exact_adjust`` in ``prefixgen.gen.analytical.zhu_zd``) repairs the raw
    Algorithm 4 construction in the remaining cases.
    """

    name = "zhu"

    def generate(self, n: int, **params: Any) -> list[GeneratorResult]:
        if n < 2:
            raise ValueError(f"Zhu Z(d)/ZX(n,d) is defined for n >= 2, got {n}")

        requested_depth = params.get("depth")
        front = bool(params.get("front", False))

        if front and requested_depth is not None:
            raise ValueError("cannot specify both 'depth' and 'front' for zhu generator")

        d_min = min_zd_depth(n)
        max_depth = n - 1

        if requested_depth is not None:
            depths = [int(requested_depth)]
        elif front:
            depths = list(range(d_min, max_depth + 1))
        else:
            depths = [d_min]

        results: list[GeneratorResult] = []
        for paper_depth in depths:
            if paper_depth < d_min:
                raise ValueError(
                    f"ZX({n}, {paper_depth}) is infeasible: minimum ZD depth is {d_min}"
                )
            if paper_depth > max_depth:
                raise ValueError(
                    f"ZX({n}, {paper_depth}) is infeasible: maximum depth is {max_depth}"
                )

            dag, _outputs = build_zx(n, paper_depth)
            M = _dag_to_matrix(n, dag)
            cm = CellMap(n, M)

            if cm.standard_depth != paper_depth:
                raise RuntimeError(
                    f"Zhu ZX({n}, {paper_depth}) depth mismatch: "
                    f"expected {paper_depth}, got {cm.standard_depth}"
                )
            if not cm.standard_is_zero_deficient:
                raise RuntimeError(
                    f"Zhu ZX({n}, {paper_depth}) is not ZD: "
                    f"depth={cm.standard_depth}, cells={cm.cells}"
                )

            results.append(
                GeneratorResult(
                    cell_map=cm,
                    generator=self.name,
                    params={"depth": paper_depth},
                )
            )

        return results
