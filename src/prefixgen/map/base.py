"""Mapper abstract base class and result types."""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Any

from prefixgen.core.types import CellMap, PrefixOp


@dataclass(frozen=True)
class MappingResult:
    """Result of mapping a CellMap through a technology model or tool flow."""

    mapper: str
    area_um2: float | None = None
    delay_ps: float | None = None
    power_mw: float | None = None
    cell_count: int | None = None
    standard_depth: int | None = None
    library: str | None = None
    tool: str | None = None
    log: str = ""
    error: str | None = None
    raw: dict[str, Any] = field(default_factory=dict)

    @classmethod
    def error_result(
        cls, mapper: str, message: str, raw: dict[str, Any] | None = None
    ) -> MappingResult:
        return cls(mapper=mapper, error=message, raw=raw or {})

    @property
    def is_ok(self) -> bool:
        return self.error is None


@dataclass
class MappingConfig:
    """Common configuration passed to mappers."""

    library: str | None = None
    pdk: str | None = None
    output_dir: str | None = None
    timeout: float = 300.0
    extra: dict[str, Any] = field(default_factory=dict)


class Mapper(ABC):
    """Abstract base class for technology mappers."""

    @property
    @abstractmethod
    def name(self) -> str:
        """Unique mapper name."""

    @abstractmethod
    def map(self, cell_map: CellMap, op: PrefixOp, config: MappingConfig) -> MappingResult:
        """Map ``cell_map`` and return a ``MappingResult``."""
