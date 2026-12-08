"""Span-bounded generator: prune a dense classical seed to a target depth.

The generator takes any parametric seed (e.g. ``sklansky``) and greedily
removes cells while preserving both cascade validity and the target depth.
Varying the seed and the target depth produces a compact family of low-delay
networks with controlled span/fanout.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

from prefixgen.core.cell_map import valid_cascade
from prefixgen.core.prune import _prune_once
from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.base import Generator
from prefixgen.gen.parametric import PARAMETRIC_GENERATORS


class SpanBoundedGenerator(Generator):
    """Deterministic low-delay generator by pruning a dense classical seed.

    Parameters
    ----------
    depth:
        Target standard depth.  Defaults to ``ceil(log2 n)``.
    seed:
        Dense seed topology to prune.  Either a registered parametric name
        (e.g. ``"sklansky"``) or an already constructed ``CellMap`` /
        ``np.ndarray`` lower-triangular matrix.
    order:
        Cell removal order.  One of ``"row_desc"`` (default), ``"row_asc"``,
        ``"col_asc"``, ``"col_desc"``, ``"span_asc"``, ``"span_desc"``.
    """

    name = "span_bounded"

    def __init__(
        self,
        depth: int | None = None,
        seed: str | CellMap | np.ndarray = "sklansky",
        order: str = "row_desc",
    ) -> None:
        self.depth = depth
        self.seed = seed
        self.order = order

    def _resolve_seed(self, n: int, seed: str | CellMap | np.ndarray) -> np.ndarray:
        """Return a validated lower-triangular seed matrix."""
        if isinstance(seed, str):
            gen = PARAMETRIC_GENERATORS.get(seed)
            if gen is None:
                raise ValueError(f"unknown seed {seed!r} for span_bounded")
            m0 = gen.generate(n)[0].cell_map.data.copy()
        elif isinstance(seed, CellMap):
            if seed.n != n:
                raise ValueError(f"seed CellMap has N={seed.n}, expected {n}")
            m0 = seed.data.copy()
        elif isinstance(seed, np.ndarray):
            m0 = seed.copy()
            if m0.shape != (n, n):
                raise ValueError(f"seed matrix has shape {m0.shape}, expected ({n}, {n})")
        else:
            raise TypeError(
                f"seed must be str, CellMap, or np.ndarray, got {type(seed).__name__}"
            )

        np.fill_diagonal(m0, 1)
        m0[:, 0] = 1
        return m0

    def _seed_label(self, seed: str | CellMap | np.ndarray) -> str:
        """Short label used in the result provenance."""
        if isinstance(seed, str):
            return seed
        if isinstance(seed, CellMap):
            return "cellmap"
        if isinstance(seed, np.ndarray):
            return "array"
        return "unknown"

    def _make_order(
        self, cells: list[tuple[int, int]], order: str
    ) -> list[tuple[int, int]]:
        if order == "row_desc":
            return cells
        if order == "row_asc":
            return list(reversed(cells))
        if order == "col_asc":
            return sorted(cells, key=lambda x: x[1])
        if order == "col_desc":
            return sorted(cells, key=lambda x: -x[1])
        if order == "span_asc":
            return sorted(cells, key=lambda x: x[0] - x[1])
        if order == "span_desc":
            return sorted(cells, key=lambda x: -(x[0] - x[1]))
        raise ValueError(f"unknown pruning order: {order!r}")

    def generate(self, n: int, **params: Any) -> list[GeneratorResult]:
        target_depth = params.get("depth", self.depth)
        if target_depth is None:
            target_depth = math.ceil(math.log2(n)) if n > 1 else 0
        target_depth = int(target_depth)

        seed = params.get("seed", self.seed)
        order = params.get("order", self.order)

        m0 = self._resolve_seed(n, seed)
        cells = [
            (i, j)
            for i in range(n - 1, 0, -1)
            for j in range(i - 1, 0, -1)
            if m0[i, j] == 1
        ]
        ordered_cells = self._make_order(cells, order)
        # _prune_once works in prefixgen levels (inputs are level 1).
        m = _prune_once(m0, target_depth + 1, ordered_cells)

        if not valid_cascade(m):
            return []

        cm = CellMap(n, m)
        if cm.standard_depth != target_depth:
            # Target standard depth was infeasible for this seed/order.
            return []

        label = self._seed_label(seed)
        return [
            GeneratorResult(
                cell_map=cm,
                generator=self.name,
                params={"seed": label, "depth": target_depth, "order": order},
            )
        ]
