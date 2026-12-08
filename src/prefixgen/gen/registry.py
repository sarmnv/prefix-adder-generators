"""Global generator registry."""

from __future__ import annotations

from typing import Callable, TypeVar

from prefixgen.gen.base import Generator

G = TypeVar("G", bound=Generator)

GLOBAL_REGISTRY: dict[str, Generator] = {}


def register(generator: G) -> G:
    """Register a generator instance in the global registry."""
    if generator.name in GLOBAL_REGISTRY:
        raise ValueError(f"generator {generator.name!r} is already registered")
    GLOBAL_REGISTRY[generator.name] = generator
    return generator


def register_fn(name: str) -> Callable[[G], G]:
    """Decorator factory to register a generator under a custom name."""

    def decorator(generator: G) -> G:
        if name in GLOBAL_REGISTRY:
            raise ValueError(f"generator {name!r} is already registered")
        GLOBAL_REGISTRY[name] = generator
        return generator

    return decorator


def get(name: str) -> Generator:
    """Resolve a generator by name."""
    if name not in GLOBAL_REGISTRY:
        available = ", ".join(sorted(GLOBAL_REGISTRY))
        raise KeyError(f"unknown generator {name!r}; available: {available}")
    return GLOBAL_REGISTRY[name]


def list_generators() -> list[str]:
    """Return sorted list of registered generator names."""
    return sorted(GLOBAL_REGISTRY)
