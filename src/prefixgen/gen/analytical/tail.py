"""Tail ZD generators for the deepest (ripple-like) region of the front.

These generators cover the high-delay / low-area corner better than generic
ZD families.  They are based on the observation that mapped tail Pareto points
are usually ripple plus a few short local jumps rather than long single-skip
bridges.
"""
from __future__ import annotations

import itertools
from typing import cast

import numpy as np

from prefixgen.core.cell_map import (
    generate_base_matrix,
    legalize_completion,
    max_fanout,
    valid_cascade,
)
from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.base import Generator


class TailBurstGenerator(Generator):
    """Ripple + suffix bursts / two-row adjacent pairs (+ optional bridge).

    Parameters
    ----------
    mode:
        ``"burst"`` — suffix bursts only (minimal family, suffices for ASAP7);
        ``"full"`` — bursts + two-row pairs + bridge (needed for Nangate45).
    odd_gap_only:
        Restrict the two-row variant to row pairs with an odd row gap
        (the dominant Nangate45 front pattern).
    bridge:
        Also add the ``(N-1, N-2)`` last-carry bridge variants.
    two_burst:
        Add two suffix bursts in two different rows.
    two_burst_per_depth:
        Limit the number of two-burst variants kept per depth.
    """

    name = "tail_burst"

    def __init__(
        self,
        mode: str = "full",
        odd_gap_only: bool = False,
        bridge: bool = True,
        two_burst: bool = True,
        two_burst_per_depth: int = 3,
        two_burst_only: bool = False,
    ) -> None:
        if mode not in ("burst", "full"):
            raise ValueError(f"unknown mode: {mode}")
        self.mode = mode
        self.odd_gap_only = odd_gap_only
        self.bridge = bridge
        self.two_burst = two_burst
        self.two_burst_per_depth = two_burst_per_depth
        self.two_burst_only = two_burst_only

    def _valid(self, M: np.ndarray) -> CellMap | None:
        M = legalize_completion(M)
        if not valid_cascade(M):
            return None
        cm = CellMap(len(M), M)
        if not cm.standard_is_zero_deficient:
            return None
        return cm

    def generate(self, n: int, **kwargs: object) -> list[GeneratorResult]:
        mode = str(kwargs.get("mode", self.mode))
        odd_gap_only = bool(kwargs.get("odd_gap_only", self.odd_gap_only))
        bridge = bool(kwargs.get("bridge", self.bridge))
        two_burst = bool(kwargs.get("two_burst", self.two_burst))
        two_burst_per_depth = cast(
            int, kwargs.get("two_burst_per_depth", self.two_burst_per_depth)
        )
        two_burst_only = bool(kwargs.get("two_burst_only", self.two_burst_only))
        base = generate_base_matrix(n)
        seen: set[CellMap] = set()

        def add(M: np.ndarray) -> None:
            cm = self._valid(M)
            if cm is not None:
                seen.add(cm)

        if not two_burst_only:
            # ripple itself
            add(legalize_completion(base.copy()))
            # 1) suffix burst in one row
            for i in range(2, n):
                for L in range(1, i):
                    M = base.copy()
                    for c in range(i - L, i):
                        M[i, c] = 1
                    add(M)
            # 2) two adjacent cells in two different rows (full mode only)
            if mode == "full":
                for i in range(2, n):
                    for j in range(2, n):
                        if i == j:
                            continue
                        if odd_gap_only and (max(i, j) - min(i, j)) % 2 == 0:
                            continue
                        M = base.copy()
                        M[i, i - 1] = 1
                        M[j, j - 1] = 1
                        add(M)
        # 3) two suffix bursts in two rows — extends the tail below the
        #    single-burst limit.
        if two_burst:
            per_d: dict[int, int] = {}
            for i in range(4, n):
                for L1 in range(1, min(i, 12)):
                    for j in range(i + 1, n):
                        for L2 in range(1, min(j, 12)):
                            M = base.copy()
                            for c in range(i - L1, i):
                                M[i, c] = 1
                            for c in range(j - L2, j):
                                M[j, c] = 1
                            M = legalize_completion(M)
                            if not valid_cascade(M):
                                continue
                            cm = self._valid(M)
                            if cm is None or cm in seen:
                                continue
                            d = cm.standard_depth
                            if per_d.get(d, 0) >= two_burst_per_depth:
                                continue
                            per_d[d] = per_d.get(d, 0) + 1
                            seen.add(cm)
        # 4) bridge variants
        if bridge and not two_burst_only:
            more: set[CellMap] = set()
            for cm in seen:
                M = cm.data.copy()
                M[n - 1, n - 2] = 1
                cm2 = self._valid(M)
                if cm2 is not None:
                    more.add(cm2)
            seen.update(more)

        return [
            GeneratorResult(
                cell_map=cm,
                generator=self.name,
                params={
                    "mode": mode,
                    "odd_gap_only": odd_gap_only,
                    "bridge": bridge,
                    "two_burst": two_burst,
                    "two_burst_only": two_burst_only,
                },
            )
            for cm in seen
        ]


class TailJumpGenerator(Generator):
    """Ripple + up to ``max_extra`` short cells of span ``<= max_span``."""

    name = "tail_jump"

    def __init__(self, max_extra: int = 3, max_span: int = 2) -> None:
        self.max_extra = max_extra
        self.max_span = max_span

    def generate(self, n: int, **kwargs: object) -> list[GeneratorResult]:
        max_extra = cast(int, kwargs.get("max_extra", self.max_extra))
        max_span = cast(int, kwargs.get("max_span", self.max_span))
        cands = [
            (i, i - s)
            for i in range(2, n)
            for s in range(1, max_span + 1)
            if i - s >= 1
        ]
        base = generate_base_matrix(n)
        seen: set[CellMap] = set()
        for k in range(0, max_extra + 1):
            for combo in itertools.combinations(cands, k):
                M = base.copy()
                for i, j in combo:
                    M[i, j] = 1
                M = legalize_completion(M)
                if not valid_cascade(M):
                    continue
                cm = CellMap(n, M)
                if not cm.standard_is_zero_deficient:
                    continue
                seen.add(cm)
        return [
            GeneratorResult(
                cell_map=cm,
                generator=self.name,
                params={"max_extra": max_extra, "max_span": max_span},
            )
            for cm in seen
        ]


class TailFanoutGenerator(Generator):
    """Ripple + extra cells, filtered to honest (operation-graph) fan-out ≤ k.

    Generalizes the tail family to a bounded honest fan-out.  It enumerates
    circuits obtained from ripple by adding up to ``max_extra`` extra cells of
    span ≤ ``max_span``, and keeps those that are zero-deficient **and** whose
    operation-graph fan-out (``max_fanout``) is ≤ ``max_fanout``.

    Higher fan-out admits shallower circuits, so the covered depth range grows
    toward the Fibonacci bound as ``max_fanout`` increases:

      max_fanout = 1  →  ripple only, depth N−1
      max_fanout = 2  →  deep region, ≈ [N/2, N−1]
      max_fanout = 3,4  →  intermediate region, closer to d_min

    Unlike ``tail_burst``/``tail_jump`` (which keep fan-out small implicitly),
    the fan-out bound here is enforced explicitly and honestly against the
    ``CellMap``.
    """

    name = "tail_fanout"

    def __init__(self, max_fanout: int = 3, max_extra: int = 4, max_span: int = 3) -> None:
        if max_fanout < 1:
            raise ValueError(f"max_fanout must be >= 1, got {max_fanout}")
        self.max_fanout = max_fanout
        self.max_extra = max_extra
        self.max_span = max_span

    def generate(self, n: int, **kwargs: object) -> list[GeneratorResult]:
        fanout_limit = cast(int, kwargs.get("max_fanout", self.max_fanout))
        max_extra = cast(int, kwargs.get("max_extra", self.max_extra))
        max_span = cast(int, kwargs.get("max_span", self.max_span))
        if fanout_limit < 1:
            raise ValueError(f"max_fanout must be >= 1, got {fanout_limit}")

        cands = [
            (i, i - s)
            for i in range(2, n)
            for s in range(1, max_span + 1)
            if i - s >= 1
        ]
        base = generate_base_matrix(n)
        seen: set[CellMap] = set()
        for k in range(0, max_extra + 1):
            for combo in itertools.combinations(cands, k):
                M = base.copy()
                for i, j in combo:
                    M[i, j] = 1
                M = legalize_completion(M)
                if not valid_cascade(M):
                    continue
                cm = CellMap(n, M)
                if not cm.standard_is_zero_deficient:
                    continue
                if max_fanout(cm.data) > fanout_limit:
                    continue
                seen.add(cm)

        return [
            GeneratorResult(
                cell_map=cm,
                generator=self.name,
                params={
                    "max_fanout": fanout_limit,
                    "max_extra": max_extra,
                    "max_span": max_span,
                },
            )
            for cm in seen
        ]
