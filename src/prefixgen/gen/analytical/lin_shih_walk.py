"""Lin-Shih walk: from a persistent ZD base circuit to ripple.

Two classic constructions, unified:

* **Theorem 2 of Lin & Shih (1999)** — from a persistent optimal base
  ``B(k)`` of depth ``d``, repeated composition with ``S(2)`` gives ZD
  circuits at every depth ``d, d+1, …`` up to ripple.  Each step appends
  one line with a single cell ``(k, 0)``; width, depth and size each grow
  by one, so ``cells + standard_depth = 2n - 2`` is preserved.
* **Lin & Liu (1999)** — the same idea at *fixed* final width ``n``: for
  each target depth ``e > d(B(n))`` pick ``m < n`` with
  ``d(B(m)) + n - m = e`` and compose ``B(m) · S(n - m + 1)``.

In CellMap terms the serial composition ``B(m) · S(n2)`` is trivial:
the base matrix extended with ``n2 - 1`` rows, each carrying only the
column-0 cell (each new column-0 cell reads the previous row's prefix
through the cascade).  Fan-out of the walk is ``max(fo(base), 2)``: a
fan-out-2 base yields a fan-out-2 front, complementing the
unbounded-fan-out direct ``lin_shih`` front.
"""

from __future__ import annotations

from typing import Callable

import numpy as np

from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.analytical._utils import serial_compose
from prefixgen.gen.analytical.c2 import build_c2, c2_depth
from prefixgen.gen.analytical.h4 import build_h4, h4_depth
from prefixgen.gen.analytical.lin_shih import build_lin_shih, lin_shih_depth_range
from prefixgen.gen.analytical.snir import build_snir_matrix, snir_depth
from prefixgen.gen.analytical.we4 import build_we4, we4_depth
from prefixgen.gen.base import Generator

BaseBuilder = Callable[[int, int], np.ndarray | None]


def _sl_at(m: int, t: int) -> np.ndarray | None:
    """Build the Lin-Shih base circuit ``B(m)`` at standard depth ``t``."""
    try:
        lo, hi = lin_shih_depth_range(m)
    except NotImplementedError:
        return None
    if not lo <= t <= hi:
        return None
    try:
        return build_lin_shih(m, t)
    except (ValueError, NotImplementedError):
        return None


def _snir_at(m: int, t: int) -> np.ndarray | None:
    """Build Snir's ``SN(m)`` circuit at its minimum standard depth."""
    if m < 2:
        return None
    try:
        if t != snir_depth(m):
            return None
        return build_snir_matrix(m)
    except (ValueError, NotImplementedError):
        return None


def _single(build: Callable[[int], np.ndarray], depth_fn: Callable[[int], int]) -> BaseBuilder:
    """Adapter for base families that produce exactly one depth per width."""
    def _at(m: int, t: int) -> np.ndarray | None:
        try:
            if depth_fn(m) != t:
                return None
            return build(m)
        except (ValueError, NotImplementedError):
            return None

    return _at


_BASES: dict[str, BaseBuilder] = {
    "sl": _sl_at,
    "lin_shih": _sl_at,
    "c2": _single(build_c2, c2_depth),
    "snir": _snir_at,
    "h4": _single(build_h4, h4_depth),
    "we4": _single(build_we4, we4_depth),
}


def _resolve_base(base: str | CellMap) -> BaseBuilder:
    if isinstance(base, str):
        if base not in _BASES:
            raise ValueError(
                f"unknown walk base {base!r}; supported: {sorted(_BASES)}"
            )
        return _BASES[base]
    if isinstance(base, CellMap):
        def _at(m: int, t: int) -> np.ndarray | None:
            if m == base.n and t == base.standard_depth:
                return base.data
            return None

        return _at
    raise TypeError(f"base must be str or CellMap, got {type(base).__name__}")


class LinShihWalkGenerator(Generator):
    """Walk from a persistent ZD base circuit up to ripple.

    Parameters
    ----------
    base:
        ``"sl"``/``"lin_shih"`` (Lin-Shih SL at any supported depth),
        ``"snir"`` (Snir's minimum-depth SN circuit), ``"c2"``, ``"h4"``,
        ``"we4"``, or a ``CellMap``.  A ``CellMap`` base only supports
        ``fixed_width=False`` (the growing-width chain).
    fixed_width:
        ``True`` — Lin & Liu mode: one ZD point of width ``n`` per depth
        in ``(d(base(n)), n-1]`` via ``B(m) · S(n - m + 1)``.
        ``False`` — Theorem-2 chain: keep composing with ``S(2)`` until
        ``max_width``.  A base denser than ripple stays denser than ripple
        forever, so the chain does not terminate at ripple; ``max_width``
        bounds it.
    max_width:
        Stop width for ``fixed_width=False`` (default ``2*n``).
    """

    name = "lin_shih_walk"

    def __init__(
        self,
        base: str | CellMap = "sl",
        fixed_width: bool = True,
        max_width: int | None = None,
    ) -> None:
        self.base = base
        self.fixed_width = fixed_width
        self.max_width = max_width
        if isinstance(base, CellMap) and fixed_width:
            raise ValueError("CellMap base supports only fixed_width=False")

    def generate(self, n: int, **params: object) -> list[GeneratorResult]:
        if n <= 0:
            raise ValueError("n must be positive")
        if n == 1:
            return [
                GeneratorResult(
                    cell_map=CellMap(1, np.eye(1, dtype=np.uint8)),
                    generator=self.name,
                    params={"base": str(self.base), "mode": "base"},
                )
            ]

        # The sweep alias mechanism (GENERATOR_ALIASES) passes constructor
        # options such as base= through generate() params; honor them here.
        base = params.get("base", self.base)
        if not isinstance(base, str | CellMap):
            raise TypeError(f"base must be str or CellMap, got {type(base).__name__}")
        build_at = _resolve_base(base)

        # Find the shallowest supported base circuit at width n.
        M_base: np.ndarray | None = None
        d0: int | None = None
        for t in range(1, n):
            M_base = build_at(n, t)
            if M_base is not None:
                d0 = t
                break
        if M_base is None or d0 is None:
            raise RuntimeError(
                f"lin_shih_walk: base {base!r} has no circuit at n={n}"
            )

        results: list[GeneratorResult] = []

        def emit(M: np.ndarray, tag: str) -> None:
            cm = CellMap(len(M), M)
            if not cm.standard_is_zero_deficient:
                raise RuntimeError(
                    f"lin_shih_walk/{base}: non-ZD circuit at n={cm.n}, "
                    f"depth={cm.standard_depth}, cells={cm.cells}"
                )
            results.append(
                GeneratorResult(
                    cell_map=cm,
                    generator=self.name,
                    params={
                        "base": str(base),
                        "mode": tag,
                        "depth": cm.standard_depth,
                    },
                )
            )

        emit(M_base, "base")

        if self.fixed_width:
            # For each target depth e, find the widest prefix width m < n
            # such that the base can be built at depth e - (n - m).
            for e in range(d0 + 1, n):
                for m in range(n - 1, 1, -1):
                    target_base_depth = e - (n - m)
                    if target_base_depth < 1:
                        continue
                    M_m = build_at(m, target_base_depth)
                    if M_m is not None:
                        emit(serial_compose(M_m, n - m), f"d{e}")
                        break
        else:
            M = M_base
            stop = self.max_width if self.max_width is not None else 2 * n
            while len(M) < stop:
                M = serial_compose(M, 1)
                emit(M, "chain")

        return results
