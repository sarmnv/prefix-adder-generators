"""Core types: CellMap, PrefixOp, GeneratorResult."""

from __future__ import annotations

import hashlib
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from prefixgen.core.cell_map import compute_fanouts, compute_spans, update_level_map


@dataclass(frozen=True)
class CellMap:
    """Immutable lower-triangular NxN binary matrix representing a prefix network.

    Invariants:
      - diagonal == 1
      - column 0 == 1
      - upper triangle == 0
      - cells == number of off-diagonal 1s
      - depth == max value of the level map (levels include inputs)
      - ZD iff cells + depth == 2N - 1
      - standard_depth == depth - 1
    """

    n: int
    data: np.ndarray = field(repr=False)

    def __post_init__(self) -> None:
        if self.n < 1:
            raise ValueError(f"n must be positive, got {self.n}")
        if self.data.shape != (self.n, self.n):
            raise ValueError(f"data shape {self.data.shape} does not match n={self.n}")
        # Always copy the input matrix so external mutations cannot corrupt the
        # cached cells/depth/digest values.  Force uint8 for compact storage.
        object.__setattr__(self, "data", self.data.astype(np.uint8, copy=True))
        self.data.flags.writeable = False

        # Validate documented invariants.
        if not np.all(np.isin(self.data, [0, 1])):
            raise ValueError("CellMap data must be binary (0 or 1)")
        if not np.all(np.diag(self.data) == 1):
            raise ValueError("CellMap diagonal must be all 1s")
        if not np.all(self.data[:, 0] == 1):
            raise ValueError("CellMap column 0 must be all 1s")
        if not np.all(self.data[np.triu_indices(self.n, k=1)] == 0):
            raise ValueError("CellMap upper triangle must be all 0s")

        # Cache expensive computations via object.__setattr__ because the class
        # is frozen.
        cells = int(self.data.sum()) - self.n  # subtract diagonal
        object.__setattr__(self, "_cells", cells)

        level_map = update_level_map(self.data)
        depth = int(level_map.max())
        object.__setattr__(self, "_depth", depth)

        # Wiring proxies: horizontal spans of every cell (see compute_spans).
        # Per-row spans telescope to x, so only per-level / max aggregates
        # discriminate between networks; total span is n(n-1)/2 for all.
        spans = compute_spans(self.data)
        object.__setattr__(self, "_max_span", max(spans.values()) if spans else 0)
        per_level = [0] * depth
        for (x, y), span in spans.items():
            level = int(level_map[x, y]) - 1
            if span > per_level[level]:
                per_level[level] = span
        object.__setattr__(self, "_level_max_spans", tuple(per_level))
        # Fanout spread as a regularity proxy (factor 4 in the arch-factor
        # analysis, plan_arch_factor_validation.md).
        fanouts = compute_fanouts(self.data)
        object.__setattr__(self, "_fanout_std", float(np.std(list(fanouts.values()))))

        # Stable content digest for reproducible record keeping.  Python's
        # built-in hash() is salted per process, so it cannot be used for
        # persistent identifiers.
        digest = hashlib.sha256(self.data.tobytes()).hexdigest()
        object.__setattr__(self, "_digest", digest)
        object.__setattr__(self, "_hash", int(digest[:16], 16))

    @property
    def cells(self) -> int:
        """Number of computation cells (off-diagonal 1s)."""
        return self._cells  # type: ignore[attr-defined]

    @property
    def depth(self) -> int:
        """Prefixgen depth: levels include the input level."""
        return self._depth  # type: ignore[attr-defined]

    @property
    def digest(self) -> str:
        """Stable hexadecimal SHA-256 digest of the matrix contents."""
        return self._digest  # type: ignore[attr-defined]

    @property
    def standard_depth(self) -> int:
        """Literature depth: does not count the input level."""
        return self.depth - 1

    @property
    def is_zero_deficient(self) -> bool:
        """True when cells + depth == 2N - 1 (prefixgen notation)."""
        return self.cells + self.depth == 2 * self.n - 1

    @property
    def max_span(self) -> int:
        """Maximum horizontal span of any cell in column units."""
        return self._max_span  # type: ignore[attr-defined]

    @property
    def level_max_spans(self) -> tuple[int, ...]:
        """Maximum cell span per level, indexed by level - 1 (entry 0 is 0)."""
        return self._level_max_spans  # type: ignore[attr-defined]

    @property
    def fanout_std(self) -> float:
        """Population std of per-cell fanouts (regularity proxy)."""
        return self._fanout_std  # type: ignore[attr-defined]

    @property
    def standard_is_zero_deficient(self) -> bool:
        """True when cells + standard_depth == 2N - 2 (literature notation)."""
        return self.cells + self.standard_depth == 2 * self.n - 2

    def __hash__(self) -> int:
        return self._hash  # type: ignore[attr-defined]

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, CellMap):
            return NotImplemented
        if self.n != other.n:
            return False
        return np.array_equal(self.data, other.data)

    def copy(self) -> CellMap:
        """Return a copy with an independent data array."""
        return CellMap(self.n, self.data.copy())


class PrefixOp:
    """Description of a prefix operation (e.g. adder, comparator).

    This is intentionally lightweight: the new codebase keeps operation-specific
    Verilog emission in `prefixgen.rtl` and uses `PrefixOp` mainly for naming
    and cell semantics.
    """

    def __init__(self, name: str, *, has_cin: bool = False, has_cout: bool = True) -> None:
        self.name = name
        self.has_cin = has_cin
        self.has_cout = has_cout

    def __repr__(self) -> str:
        return f"PrefixOp({self.name!r}, has_cin={self.has_cin}, has_cout={self.has_cout})"


@dataclass(frozen=True)
class GeneratorResult:
    """Result returned by a Generator."""

    cell_map: CellMap
    generator: str
    params: dict[str, Any] = field(default_factory=dict)

    @property
    def cells(self) -> int:
        return self.cell_map.cells

    @property
    def depth(self) -> int:
        return self.cell_map.depth

    @property
    def standard_depth(self) -> int:
        return self.cell_map.standard_depth
