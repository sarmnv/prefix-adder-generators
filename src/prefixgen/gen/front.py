"""Front generators: combine multiple generators into a Pareto front."""

from __future__ import annotations

from prefixgen.core.pareto import ParetoFront, ParetoPoint
from prefixgen.core.types import GeneratorResult
from prefixgen.gen.base import Generator
from prefixgen.gen.parametric import list_generators as list_parametric
from prefixgen.gen.registry import get as get_generator


class AnalyticalFront(Generator):
    """Combine a configurable set of generators into a structural Pareto front.

    Defaults to all registered parametric generators.  In the future this will
    default to the deterministic ZD analytical families once they are ported.
    """

    name = "analytical_front"

    def __init__(self, generator_names: list[str] | None = None) -> None:
        if generator_names is None:
            generator_names = list_parametric()
        self._generator_names = generator_names

    def generate(self, n: int, **kwargs: object) -> list[GeneratorResult]:
        seen: set[int] = set()
        results: list[GeneratorResult] = []
        for name in self._generator_names:
            gen = get_generator(name)
            for r in gen.generate(n, **kwargs):
                h = hash(r.cell_map)
                if h in seen:
                    continue
                seen.add(h)
                results.append(r)
        return results


class CompleteFront(Generator):
    """Combine all classical parametric generators into a single front."""

    name = "complete_front"

    def generate(self, n: int, **kwargs: object) -> list[GeneratorResult]:
        return AnalyticalFront(list_parametric()).generate(n, **kwargs)


def build_pareto_front(results: list[GeneratorResult]) -> ParetoFront:
    """Build a structural Pareto front from generator results."""
    points = [
        ParetoPoint(cell_map=r.cell_map, generator=r.generator, params=r.params)
        for r in results
    ]
    return ParetoFront(points)
