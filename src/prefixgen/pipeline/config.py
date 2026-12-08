"""Run pipeline configuration."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any


@dataclass
class RunConfig:
    """Configuration for a single generate-map-Pareto run."""

    n: int
    generators: list[str] = field(default_factory=list)
    mapper: str = "structural"
    op: str = "adder"
    output_dir: str | None = None
    plot: str | None = None
    emit_verilog: bool = False
    with_cin: bool = False
    with_cout: bool = True
    verify: bool = False
    generator_kwargs: dict[str, dict[str, Any]] = field(default_factory=dict)
    pdk: str | None = None
    lib: str | None = None
    timeout: float = 300.0
    extra: dict[str, Any] = field(default_factory=dict)
