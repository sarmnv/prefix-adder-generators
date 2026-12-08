"""Generator abstract base class."""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import Any, List

from prefixgen.core.types import GeneratorResult


class Generator(ABC):
    """Abstract base class for prefix network generators."""

    @property
    @abstractmethod
    def name(self) -> str:
        """Unique generator name."""

    @abstractmethod
    def generate(self, n: int, **params: Any) -> List[GeneratorResult]:
        """Generate prefix networks for width ``n``.

        Returns a list of results so that generators may produce multiple
        points (e.g. a full Pareto front).
        """
