"""Pareto-front helpers and canonical record schema."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Iterable, TypeVar

from prefixgen.core.types import CellMap

T = TypeVar("T")


def filter_pareto(
    points: Iterable[T],
    key_fn: Callable[[T], tuple[int, int]],
) -> list[T]:
    """Return Pareto-optimal points minimizing (x, y).

    A point a dominates b iff a.x <= b.x and a.y <= b.y and at least one
    inequality is strict.
    """
    def _dominates(q: tuple[int, int], p: tuple[int, int]) -> bool:
        return q[0] <= p[0] and q[1] <= p[1] and (q[0] < p[0] or q[1] < p[1])

    pts = list(points)
    kept: list[T] = []
    for pt in pts:
        p = key_fn(pt)
        if any(_dominates(key_fn(qt), p) for qt in kept):
            continue
        kept = [qt for qt in kept if not _dominates(p, key_fn(qt))]
        kept.append(pt)
    kept.sort(key=key_fn)
    return kept


@dataclass(frozen=True)
class ParetoPoint:
    """A single point on the structural Pareto front."""

    cell_map: CellMap
    generator: str
    params: dict[str, Any] = field(default_factory=dict)
    aliases: list[str] = field(default_factory=list)

    @property
    def standard_depth(self) -> int:
        return self.cell_map.standard_depth

    @property
    def cells(self) -> int:
        return self.cell_map.cells

    @property
    def is_zero_deficient(self) -> bool:
        return self.cell_map.is_zero_deficient


class ParetoFront:
    """Maintains a Pareto-optimal set of (standard_depth, cells) points."""

    def __init__(self, points: Iterable[ParetoPoint] | None = None) -> None:
        self._points: list[ParetoPoint] = []
        if points is not None:
            for pt in points:
                self.add(pt)

    def add(self, point: ParetoPoint) -> bool:
        """Add a point. Returns True if it entered the front."""
        # Deduplicate by cell_map content: record the duplicate generator as an
        # alias instead of keeping a second point.
        for idx, p in enumerate(self._points):
            if p.cell_map == point.cell_map:
                aliases = list(p.aliases)
                aliases.append(point.generator)
                self._points[idx] = ParetoPoint(
                    p.cell_map, p.generator, p.params, aliases
                )
                return False
        new_points = [point]
        for p in self._points:
            if not any(
                q.cell_map.standard_depth <= p.cell_map.standard_depth
                and q.cell_map.cells <= p.cell_map.cells
                and (
                    q.cell_map.standard_depth < p.cell_map.standard_depth
                    or q.cell_map.cells < p.cell_map.cells
                )
                for q in new_points
            ):
                new_points.append(p)
        # Re-filter with the full set.
        self._points = filter_pareto(
            new_points,
            key_fn=lambda p: (p.cell_map.standard_depth, p.cell_map.cells),
        )
        return point in self._points

    @property
    def points(self) -> list[ParetoPoint]:
        return list(self._points)

    def __len__(self) -> int:
        return len(self._points)

    def __repr__(self) -> str:
        if not self._points:
            return "ParetoFront(empty)"
        lo = self._points[0].standard_depth
        hi = self._points[-1].standard_depth
        return f"ParetoFront({len(self._points)} points, depth range [{lo}, {hi}])"


@dataclass
class MappingMetrics:
    """Mapped metrics for a single PDK/tool combination."""

    mapper: str
    library: str | None = None
    area_um2: float | None = None
    delay_ps: float | None = None
    power_mw: float | None = None


@dataclass
class RunRecord:
    """Canonical record schema for one generated and optionally mapped point."""

    source: str
    name: str
    params: dict[str, Any]
    n: int
    op: str
    cell_map_hash: str
    cell_map: CellMap | None = None
    structural: dict[str, Any] = field(default_factory=dict)
    mappings: dict[str, MappingMetrics] = field(default_factory=dict)
    aliases: list[str] = field(default_factory=list)

    @classmethod
    def from_result(
        cls,
        result: Any,
        n: int,
        op: str,
        structural_metrics: dict[str, Any] | None = None,
    ) -> RunRecord:
        """Build a RunRecord from a GeneratorResult-like object."""
        return cls(
            source="generator",
            name=result.generator,
            params=dict(result.params),
            n=n,
            op=op,
            cell_map_hash=result.cell_map.digest,
            cell_map=result.cell_map,
            structural=structural_metrics or {},
        )
