# Concepts and data formats

## Cascade matrix

A width-`N` prefix network is stored as an `N × N` lower-triangular binary `CellMap`. The diagonal and column zero are always present. An off-diagonal one at `(i, j)` means that prefix `[0, i]` directly consumes prefix `[0, j]` as an operand.

`CellMap` validates the matrix shape and provides a stable SHA-256 digest of its contents. The digest is suitable for deduplication and comparison between generators.

## Metrics

- `cells`: number of prefix cells, including column zero.
- `depth`: internal cascade depth, including the input level.
- `standard_depth`: literature convention without the input level, equal to `depth - 1`.
- `max_fanout`: maximum number of consumers of a node, including primary inputs.
- `valid_cascade`: whether every cell's cascade operands are available.
- `standard_is_zero_deficient`: whether `cells + standard_depth == 2*N - 2`.

The distinction between `depth` and `standard_depth` is important when comparing results with the literature.

## Structural Pareto fronts

The structural objective minimises `(cells, standard_depth)`. A point is dominated if another point has no more cells and no greater standard depth and is strictly better in at least one coordinate.

`ParetoFront` removes dominated points and merges identical matrices. When several generators produce the same matrix, their names are retained as aliases.

## JSON output

A pipeline run with `--output-dir DIR` writes:

- `summary.json`: width, operation, mapper, generator names and parameters, total records, and front size;
- `records.json`: one record per generated result, including parameters, matrix, digest, and structural metrics;
- `front.json`: one record per non-dominated matrix, including generator aliases.

The JSON files contain actual matrix data. Use `prefixgen.serialization.load_records` or `load_front` to restore them as structural objects. Each stored digest is checked against the loaded matrix. No external database or EDA installation is needed.
