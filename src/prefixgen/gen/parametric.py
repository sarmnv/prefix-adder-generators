"""Classical parametric prefix network generators."""

from __future__ import annotations

from typing import Callable, Dict, List, cast

import numpy as np

from prefixgen.core.cell_map import generate_base_matrix, legalize_completion
from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.base import Generator
from prefixgen.gen.registry import register


class ParametricGenerator(Generator):
    """A named parametric prefix topology generator."""

    def __init__(self, name: str, fn: Callable[[int], np.ndarray]) -> None:
        self._name = name
        self._fn = fn

    @property
    def name(self) -> str:
        return self._name

    def generate(self, n: int, **kwargs: object) -> List[GeneratorResult]:
        data = self._fn(n)
        cm = CellMap(n, data)
        return [GeneratorResult(cell_map=cm, generator=self._name)]


def _knowles(n: int, s: int) -> np.ndarray:
    """Knowles family: sparse Sklansky-like network with fan-in span ``s``."""
    M = generate_base_matrix(n)
    d = 1
    max_dist = min(s, n - 1)
    while d <= max_dist:
        for i in range(d, n):
            M[i, i - d] = 1
        d *= 2
    return legalize_completion(M)


def _han_carlson(n: int, k: int) -> np.ndarray:
    """Han-Carlson: Brent-Kung borders with ``k`` Sklansky-like stages inside.

    Construction:
      1. An initial Brent-Kung stage at odd rows (distance 1).
      2. ``k - 1`` Sklansky-style stages at all rows (distances 2, 4, ...).
      3. A final Brent-Kung stage at even rows (distance 1).

    ``legalize_completion`` fills the cascade dependencies, so the explicit
    reduction loop in older versions was redundant.  ``k = 1`` gives the
    sparsest network; ``k = ceil(log2(n))`` converges to Kogge-Stone.
    """
    total_stages = int(np.ceil(np.log2(n)))
    k = max(1, min(k, total_stages))
    M = generate_base_matrix(n)
    # 1) Initial BK stage: adjacent pairs at odd rows.
    for i in range(1, n, 2):
        M[i, i - 1] = 1
    # 2) Inner Sklansky stages at distances 2, 4, ..., 2^(k-2).
    for j in range(1, k):
        d = 1 << j
        for i in range(d, n):
            M[i, i - d] = 1
    # 3) Final BK stage: distribute to even rows.
    for i in range(2, n, 2):
        M[i, i - 1] = 1
    return legalize_completion(M)


def _ripple(n: int) -> np.ndarray:
    """Ripple-carry chain: minimum area, maximum delay."""
    return legalize_completion(generate_base_matrix(n))


def _ripple_tree(n: int) -> np.ndarray:
    """Ripple-tree: explicit nearest-neighbour connections."""
    M = generate_base_matrix(n)
    for i in range(1, n):
        M[i, i - 1] = 1
    return legalize_completion(M)


def _brent_kung(n: int) -> np.ndarray:
    """Brent-Kung: balanced low-fan-out network."""
    M = generate_base_matrix(n)
    t = 2
    while t < n:
        for i in range(t - 1, n, t):
            M[i, i - t + 1] = 1
        t <<= 1
    return legalize_completion(M)


def _sklansky(n: int) -> np.ndarray:
    """Sklansky: minimum-depth, high-fan-out network."""
    M = generate_base_matrix(n)
    for i in range(n):
        t, now, x = i, i, 1
        while t > 0:
            if t & 1:
                now -= x
                M[i, now] = 1
            t >>= 1
            x <<= 1
    return legalize_completion(M)


def _ladner_fischer(n: int, k: int) -> np.ndarray:
    """Ladner-Fischer with parameter ``k``."""
    total = int(np.ceil(np.log2(n)))
    k = max(0, min(k, total - 1))
    M = generate_base_matrix(n)
    for i in range(1, total - k + 1):
        d = 1 << (i - 1)
        skip = 1 << k
        for x in range(d, n):
            if ((x - d) // d) % 2 == 1 or (x // skip) % 2 == 1:
                M[x, x - d] = 1
    d = 1 << (total - k)
    for x in range(d, n):
        M[x, x - d] = 1
    return legalize_completion(M)


# ---------------------------------------------------------------------------
# Registry
# ---------------------------------------------------------------------------

PARAMETRIC_GENERATORS: Dict[str, ParametricGenerator] = {}


def _reg(name: str, fn: Callable[[int], np.ndarray]) -> None:
    gen = ParametricGenerator(name, fn)
    PARAMETRIC_GENERATORS[name] = gen
    register(gen)


_reg("ripple", _ripple)
_reg("ripple_tree", _ripple_tree)
_reg("kogge_stone", cast(Callable[[int], np.ndarray], lambda n: _knowles(n, n)))
_reg("brent_kung", _brent_kung)
_reg("sklansky", _sklansky)

for _s in [1, 2, 3, 4, 8, 12, 16, 24]:
    _reg(
        f"knowles_s{_s}",
        cast(Callable[[int], np.ndarray], lambda n, ss=_s: _knowles(n, ss)),
    )

for _k in range(1, 7):
    _reg(
        f"ladner_fischer_{_k}",
        cast(Callable[[int], np.ndarray], lambda n, kk=_k: _ladner_fischer(n, kk)),
    )

for _k in range(1, 8):
    _reg(
        f"han_carlson_{_k}",
        cast(Callable[[int], np.ndarray], lambda n, kk=_k: _han_carlson(n, kk)),
    )


def get_generator(name: str) -> ParametricGenerator:
    """Return a registered parametric generator by name."""
    if name not in PARAMETRIC_GENERATORS:
        available = ", ".join(sorted(PARAMETRIC_GENERATORS))
        raise KeyError(f"unknown parametric generator: {name}. Available: {available}")
    return PARAMETRIC_GENERATORS[name]


def list_generators() -> List[str]:
    """Return sorted list of registered parametric generator names."""
    return sorted(PARAMETRIC_GENERATORS)
