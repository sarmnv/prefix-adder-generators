# prefixgen

[![CI](https://github.com/sarmnv/prefix-adder-generators/actions/workflows/ci.yml/badge.svg)](https://github.com/sarmnv/prefix-adder-generators/actions/workflows/ci.yml)

Constructive generation and structural exploration of parallel-prefix networks and Pareto fronts.

`prefixgen` represents a prefix network as a binary cascade matrix, generates topologies from classical and analytical families, computes structural metrics, builds Pareto fronts, and exports the results as JSON or Verilog. The structural workflow requires no EDA tools or technology libraries.

This is a self-contained library, not just an article reproduction package. Generation, structural-front construction, visualisation, and JSON and Verilog export can all be used independently of the paper.

The constructive generators and their evaluation are described in:

> Sergei Romanov, Dmitrii Minenkov, and Dmitrii Kaplun, “Constructive Generation of Technology-Mapped Area–Delay Pareto Fronts for Prefix Adders,” *DATE 2027*.

The optional analysis-level reproduction for this article is provided in [reproduction/date2027](reproduction/date2027/README.md).

## Features

- Classical topologies, including Brent–Kung, Sklansky, Kogge–Stone, Knowles, Ladner–Fischer, and Han–Carlson.
- Literature-based zero-deficient constructions, including Snir, Zhu, Lin–Shih, Sheeran–Parberry, C2, H4, and WE4.
- Constructive walks and tail families, including `truncated_bk_pruned`, `generalized_tbk_walk`, `gtbk_lin`, and `tail_burst`.
- A common generator registry and a common `CellMap` representation.
- Structural metrics: cell count, standard depth, maximum fan-out, validity, and zero deficiency.
- Structural Pareto fronts, JSON export, Verilog emission, and optional Matplotlib visualisation.

## Installation

Python 3.11 or newer is required.

```bash
git clone https://github.com/sarmnv/prefix-adder-generators.git
cd prefix-adder-generators
python3 -m pip install -e .
```

Install the plotting extra to save PNG or PDF figures:

```bash
python3 -m pip install -e ".[vis]"
```

## Quick start

List all available generators:

```bash
prefixgen --list-generators
```

Generate several families, build their structural Pareto front, save the records, and draw the front:

```bash
prefixgen --n 16 \
  --generators ripple,brent_kung,zhu,truncated_bk_pruned,gtbk_lin,tail_burst \
  --mapper structural \
  --output-dir out/N16 \
  --plot out/N16/front.pdf
```

The default mapper is `structural`. It uses cell count as the area coordinate and standard depth as the delay coordinate. No external tools are invoked.

The output directory contains:

- `summary.json` with the run configuration and point counts;
- `records.json` with every generated network and its structural metrics;
- `front.json` with the non-dominated points and their cascade matrices.

## Python API

```python
from prefixgen.gen.front import build_pareto_front
from prefixgen.gen.registry import get
from prefixgen.plotting import plot_structural_front

results = []
for name in ("brent_kung", "zhu", "truncated_bk_pruned", "gtbk_lin"):
    results.extend(get(name).generate(16))

front = build_pareto_front(results)
for point in front.points:
    print(point.generator, point.cells, point.standard_depth)

plot_structural_front(front, path="front.png")
```

Each generated result has a stable SHA-256 digest in `result.cell_map.digest`. The digest identifies the matrix independently of the generator that produced it.

## Generator parameters

Pass a JSON object with one parameter object per selected generator:

```bash
prefixgen --n 16 --generators zimmermann \
  --generator-kwargs '{"zimmermann":{"depth":10}}'
```

The same field is available in `RunConfig` as `generator_kwargs`. The supplied parameters are recorded in `summary.json`.

## Loading saved results

Load a previous run directly from its output directory:

```python
from prefixgen.serialization import load_front, load_records

records = load_records("out/N16")
front = load_front("out/N16")
```

Both functions also accept a direct path to `records.json` or `front.json`. Loading validates every matrix against its stored digest. The loaded results can be passed to `build_pareto_front` or the plotting functions. See `examples/load_results.py`.

## Visualisation

The `prefixgen.plotting` module provides reusable functions for:

- a combined structural Pareto front;
- per-generator points and fronts;
- a single cascade-matrix topology.

See `examples/` for complete scripts. Plotting is optional and is loaded only when requested.

## Verilog export

Emit Verilog for every point on the structural front:

```bash
prefixgen --n 16 \
  --generators ripple,brent_kung,sklansky \
  --mapper structural \
  --emit-verilog \
  --output-dir out/verilog
```

Modules are written to `out/verilog/rtl/`. Use `--with-cin` to include carry-in and `--no-with-cout` to omit carry-out. Functional simulation with Icarus Verilog is optional and is not needed for generation or export.

## Structural conventions

For a width-`N` network:

- `cells` is the number of prefix cells, including column zero;
- `standard_depth` excludes the input level;
- internally, `CellMap.depth` includes the input level, so `CellMap.depth == standard_depth + 1`;
- a valid zero-deficient network satisfies `cells + standard_depth == 2*N - 2`.

See [concepts and data formats](docs/concepts.md) and the [generator catalogue](docs/generators.md).

## Development

```bash
python3 -m pip install -e ".[vis,test,dev]"
python3 -m pytest -m "not slow"
ruff check src tests
mypy src
```

Tests that require external simulators or synthesis tools are marked `slow` or skipped when the tools are unavailable.

## Project scope

This initial version focuses on structural generation and exploration. EDA-based technology mapping is a planned optional component and is not required for any command shown above.

The DATE 2027 analysis can be checked from canonical saved results using [reproduction/date2027](reproduction/date2027/README.md). No EDA tools are required for this analysis-level reproduction.

## License

Distributed under the MIT License. See [LICENSE](LICENSE).
