"""Segmented / blocked prefix-network generator.

Builds a prefix graph by partitioning the width ``N`` into contiguous blocks,
filling each block with a parametric generator, and connecting the blocks with
a simple inter-block topology.  Unlike zero-deficiency analytical methods, this
generator keeps all produced matrices (including non-ZD ones), so it can cover
the low-delay / high-cell region where dense segmented structures outperform
ZD-only families.
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

from prefixgen.core.cell_map import legalize_completion
from prefixgen.core.cell_map import max_fanout as _max_fanout_fn
from prefixgen.core.pareto import filter_pareto
from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.base import Generator
from prefixgen.gen.parametric import PARAMETRIC_GENERATORS


class SegmentedGenerator(Generator):
    """Blocked prefix generator with tunable block topology and density.

    Parameters
    ----------
    max_parts:
        Maximum number of blocks.  Default ``ceil(log2 N)``.
    min_block_size:
        Smallest allowed block size.  Default ``2`` for ``N >= 8``.
    intra_styles:
        Parametric generators used inside blocks.
        Default ``["brent_kung", "sklansky", "kogge_stone"]``.
    inter_styles:
        How adjacent block prefixes are combined.
        ``"serial"`` connects every cell of the next block to the previous
        block prefix; ``"bridge"`` connects only the last cell of the next
        block.
    filter_mode:
        ``"pareto"`` keeps only structurally non-dominated (depth, cells)
        points; ``"best_per_depth"`` keeps the smallest-cell matrix per
        standard depth; ``"none"`` keeps all generated matrices.
    require_block_size:
        If set, keep only partitions that contain at least one block of this
        size.  Useful for focusing on the power-of-two dominant block pattern
        observed in near-Pareto low-delay points.
    max_fanout:
        If set, discard matrices whose structural max fanout exceeds this
        value before returning.
    """

    name = "segmented"

    INTRA_BLOCK_STYLES = ["brent_kung", "sklansky", "kogge_stone"]
    INTER_BLOCK_STYLES = ["serial", "bridge"]

    def __init__(
        self,
        max_parts: int | None = None,
        min_block_size: int | None = None,
        intra_styles: list[str] | None = None,
        inter_styles: list[str] | None = None,
        filter_mode: str = "pareto",
        require_block_size: int | None = None,
        max_fanout: int | None = None,
    ) -> None:
        self._max_parts = max_parts
        self._min_block_size = min_block_size
        self._intra_styles = intra_styles or self.INTRA_BLOCK_STYLES
        self._inter_styles = inter_styles or self.INTER_BLOCK_STYLES
        self._filter_mode = filter_mode
        self._require_block_size = require_block_size
        self._max_fanout = max_fanout

    @staticmethod
    def _lowdelay_partitions(n: int) -> list[list[int]]:
        """Curated partitions for the low-delay/knee region.

        Rule extracted from mapped Pareto-front analysis: winning segmented
        points have 2-4 contiguous blocks with small head blocks and one large
        tail block (>= ceil(N/3)).
        """
        parts: set[tuple[int, ...]] = set()
        half = n // 2
        parts.add((half, n - half))
        third = n // 3
        parts.add((third, n - third))
        tail_min = (n + 2) // 3
        for a in (2, 3, 4):
            for b in (4, 5, 8, 12):
                if a + b <= n - tail_min:
                    parts.add((a, b, n - a - b))
        for a in (2, 3, 4):
            for b in (4, 8):
                for c in (4, 8, 12):
                    if a + b + c <= n - tail_min:
                        parts.add((a, b, c, n - a - b - c))
        return [list(p) for p in sorted(parts)]

    @staticmethod
    def _partition_sets(
        n: int,
        max_parts: int | None = None,
        min_block_size: int | None = None,
    ) -> list[list[int]]:
        """Curated contiguous block-size partitions."""
        max_parts = max_parts or max(2, int(math.ceil(math.log2(n))))
        if min_block_size is None:
            min_block_size = 1 if n < 8 else 2

        def fibs_up_to(x: int) -> list[int]:
            a, b = 1, 1
            out = [1]
            while b <= x:
                out.append(b)
                a, b = b, a + b
            return out

        def pow2s_up_to(x: int) -> list[int]:
            out: list[int] = []
            p = 1
            while p <= x:
                out.append(p)
                p <<= 1
            return out

        allowed = set(pow2s_up_to(n))
        allowed.update(fibs_up_to(n))
        allowed.add(n // 2)
        allowed.discard(0)
        allowed_sizes = sorted(s for s in allowed if s >= min_block_size)

        partitions: list[list[int]] = []

        def gen(remaining: int, parts: int, lo: int, cur: list[int]) -> None:
            if parts == 1:
                if remaining >= lo:
                    partitions.append(cur + [remaining])
                return
            for s in allowed_sizes:
                if s < lo or s > remaining - (parts - 1) * min_block_size:
                    continue
                gen(remaining - s, parts - 1, s, cur + [s])

        for k in range(2, max_parts + 1):
            gen(n, k, min_block_size, [])

        seen: set[tuple[int, ...]] = set()
        out: list[list[int]] = []
        for p in partitions:
            key = tuple(p)
            if key in seen:
                continue
            seen.add(key)
            out.append(p)
        return out

    @staticmethod
    def _build_matrix(
        n: int,
        partition: list[int],
        intra: str,
        inter: str,
    ) -> np.ndarray:
        """Construct a lower-triangular prefix matrix from contiguous blocks."""
        M = np.eye(n, dtype=np.uint8)
        M[:, 0] = 1
        starts = [0]
        for size in partition[:-1]:
            starts.append(starts[-1] + size)

        gen = PARAMETRIC_GENERATORS[intra]

        for start, size in zip(starts, partition):
            if size == 1:
                continue
            sub = gen.generate(size)[0].cell_map.data.copy()
            for i in range(1, size):
                for j in range(i):
                    if sub[i, j] == 1 and j != i:
                        M[start + i, start + j] = 1

        for b in range(1, len(partition)):
            prev_end = starts[b] - 1
            cur_start = starts[b]
            cur_size = partition[b]
            if inter == "serial":
                for i in range(cur_start, cur_start + cur_size):
                    M[i, prev_end] = 1
            elif inter == "bridge":
                M[cur_start + cur_size - 1, prev_end] = 1
            else:
                raise ValueError(f"unknown inter style: {inter}")

        return legalize_completion(M)

    def generate(self, n: int, **kwargs: Any) -> list[GeneratorResult]:
        """Generate segmented prefix networks for width ``n``."""
        max_parts = kwargs.get("max_parts", self._max_parts)
        min_block_size = kwargs.get("min_block_size", self._min_block_size)
        intra_styles = kwargs.get("intra_styles", self._intra_styles)
        inter_styles = kwargs.get("inter_styles", self._inter_styles)
        filter_mode = kwargs.get("filter_mode", self._filter_mode)
        require_block_size = kwargs.get(
            "require_block_size", self._require_block_size
        )
        max_fanout = kwargs.get("max_fanout", self._max_fanout)
        lowdelay = kwargs.get("lowdelay", False)

        if lowdelay:
            partitions = self._lowdelay_partitions(n)
            # Match the historical low-delay family: allow Sklansky and BK intra.
            intra_styles = kwargs.get(
                "intra_styles", ["sklansky", "brent_kung"]
            )
            inter_styles = kwargs.get("inter_styles", ["bridge"])
            filter_mode = kwargs.get("filter_mode", "none")
        else:
            partitions = self._partition_sets(n, max_parts, min_block_size)
        if require_block_size is not None:
            partitions = [
                p for p in partitions if require_block_size in p
            ]

        results: list[GeneratorResult] = []
        seen_hashes: set[int] = set()

        for partition in partitions:
            for intra in intra_styles:
                if intra not in PARAMETRIC_GENERATORS:
                    raise ValueError(f"unknown intra style: {intra}")
                for inter in inter_styles:
                    if inter not in self.INTER_BLOCK_STYLES:
                        raise ValueError(f"unknown inter style: {inter}")
                    M = self._build_matrix(n, partition, intra, inter)
                    cm = CellMap(n, M)
                    h = hash(cm)
                    if h in seen_hashes:
                        continue
                    if max_fanout is not None:
                        if int(_max_fanout_fn(cm.data)) > max_fanout:
                            continue
                    seen_hashes.add(h)
                    results.append(
                        GeneratorResult(
                            cell_map=cm,
                            generator=self.name,
                            params={
                                "partition": partition,
                                "intra": intra,
                                "inter": inter,
                            },
                        )
                    )

        if filter_mode == "none":
            return results
        if filter_mode == "pareto":
            return filter_pareto(
                results,
                key_fn=lambda r: (
                    r.cell_map.standard_depth,
                    r.cell_map.cells,
                ),
            )

        best: dict[int, tuple[int, CellMap, dict[str, Any]]] = {}
        for r in results:
            d = r.cell_map.standard_depth
            c = r.cell_map.cells
            if d not in best or c < best[d][0]:
                best[d] = (c, r.cell_map, r.params)
        return [
            GeneratorResult(
                cell_map=best[d][1],
                generator=self.name,
                params=best[d][2],
            )
            for d in sorted(best)
        ]
