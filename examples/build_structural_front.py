"""Build combined and per-generator structural fronts."""

from pathlib import Path

from prefixgen.gen.front import build_pareto_front
from prefixgen.gen.registry import get
from prefixgen.plotting import plot_generator_fronts, plot_structural_front

N = 16
NAMES = ("brent_kung", "zhu", "truncated_bk_pruned", "gtbk_lin", "tail_burst")
OUT = Path("out/example_front")

results = []
for name in NAMES:
    results.extend(get(name).generate(N))

front = build_pareto_front(results)
plot_structural_front(front, path=OUT / "front.png")
plot_generator_fronts(results, path=OUT / "generator_fronts.png")

print(f"Generated {len(results)} records; combined front has {len(front)} points")
print(f"Figures written to {OUT}")
