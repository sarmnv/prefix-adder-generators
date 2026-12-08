"""Hub-based generator for low-delay prefix networks.

Observed pattern in PrefixGPT delay-reward mapped Pareto points: the matrix
uses a set of "hub" columns.  Every row connects to column 0, the first hub,
the nearest hub below it, and the diagonal.  In "segment" mode, rows between
hubs additionally form a short chain to the previous row, mirroring the
structure found in delay-optimised PrefixGPT sweeps.
"""

from __future__ import annotations

import logging
from typing import Any

import numpy as np

from prefixgen.core.cell_map import legalize_completion
from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.base import Generator

logger = logging.getLogger(__name__)


class HubNetGenerator(Generator):
    """Generate a prefix network from a hub column set.

    Parameters for ``generate``:
      - hubs: explicit list of hub columns.  If None, a geometric default is
        used.  Column 0 and the diagonal are always present.
      - mode: "nearest" (each row connects to column 0 + first hub + nearest
        hub below it), "all" (each row connects to column 0 + all hubs below
        it), or "segment" (hub rows connect to 0 + first hub; rows between
        hubs connect to 0 + first hub + nearest hub + previous row).
    """

    name = "hub_net"

    def __init__(
        self,
        hubs: list[int] | None = None,
        mode: str = "nearest",
    ) -> None:
        self._hubs = hubs
        self._mode = mode

    def generate(self, n: int, **params: Any) -> list[GeneratorResult]:
        hubs = params.get("hubs", self._hubs)
        mode = params.get("mode", self._mode)

        mat = np.zeros((n, n), dtype=np.uint8)
        np.fill_diagonal(mat, 1)
        mat[:, 0] = 1

        if hubs is None:
            step = max(2, n // 8)
            hubs = list(range(step, n, step))
        hubs = sorted({int(h) for h in hubs if 0 < int(h) < n})
        if not hubs:
            cm = CellMap(n, legalize_completion(mat))
            return [
                GeneratorResult(
                    cell_map=cm,
                    generator=self.name,
                    params={"mode": mode, "hubs": []},
                )
            ]

        first_hub = hubs[0]
        hub_set = set(hubs)
        for i in range(1, n):
            below = [h for h in hubs if h < i]
            if not below:
                continue
            if mode == "nearest":
                mat[i, first_hub] = 1
                mat[i, below[-1]] = 1
            elif mode == "all":
                for h in below:
                    mat[i, h] = 1
            elif mode == "segment":
                mat[i, first_hub] = 1
                if i in hub_set:
                    continue
                mat[i, below[-1]] = 1
                # chain to previous row if it lies between the same two hubs
                if i - 1 > 0 and i - 1 not in hub_set:
                    prev_below = [h for h in hubs if h < i - 1]
                    if prev_below and prev_below[-1] == below[-1]:
                        mat[i, i - 1] = 1
            else:
                raise ValueError(f"unknown mode: {mode}")

        mat = legalize_completion(mat)
        cm = CellMap(n, mat)
        return [
            GeneratorResult(
                cell_map=cm,
                generator=self.name,
                params={"mode": mode, "hubs": hubs},
            )
        ]


class HubNetSweepGenerator(Generator):
    """Sweep hub placements / modes to produce a family of points."""

    name = "hub_net_sweep"

    def __init__(
        self,
        hub_counts: list[int] | None = None,
        modes: list[str] | None = None,
    ) -> None:
        self._hub_counts = hub_counts
        self._modes = modes

    def generate(self, n: int, **params: Any) -> list[GeneratorResult]:
        hub_counts = params.get("hub_counts", self._hub_counts) or [2, 3, 4, 6, 8]
        modes = params.get("modes", self._modes) or ["nearest", "all", "segment"]

        gen = HubNetGenerator()
        results: list[GeneratorResult] = []
        seen: set[int] = set()
        for mode in modes:
            for k in hub_counts:
                if k < 1 or k >= n:
                    continue
                step = max(1, n // k)
                hubs = list(range(step, n, step))[:k]
                if not hubs:
                    continue
                try:
                    res = gen.generate(n, hubs=hubs, mode=mode)[0]
                except (ValueError, IndexError, KeyError) as exc:
                    logger.warning(
                        "HubNet sweep skipped for n=%d hubs=%s mode=%s: %s",
                        n,
                        hubs,
                        mode,
                        exc,
                    )
                    continue
                h = hash(res.cell_map)
                if h not in seen:
                    seen.add(h)
                    results.append(res)
        return results
