"""Global mapper registry for the structural workflow."""

from __future__ import annotations

from typing import TypeVar

from prefixgen.map.base import Mapper
from prefixgen.map.structural import StructuralMapper

M = TypeVar("M", bound=Mapper)

MAPPER_REGISTRY: dict[str, Mapper] = {}


def register(mapper: M) -> M:
    """Register a mapper instance in the global registry."""
    if mapper.name in MAPPER_REGISTRY:
        raise ValueError(f"mapper {mapper.name!r} is already registered")
    MAPPER_REGISTRY[mapper.name] = mapper
    return mapper


def get(name: str) -> Mapper:
    """Resolve a mapper by name."""
    if name not in MAPPER_REGISTRY:
        available = ", ".join(sorted(MAPPER_REGISTRY))
        raise KeyError(f"unknown mapper {name!r}; available: {available}")
    return MAPPER_REGISTRY[name]


def list_mappers() -> list[str]:
    """Return sorted list of registered mapper names."""
    return sorted(MAPPER_REGISTRY)


register(StructuralMapper())
