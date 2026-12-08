# Sparse Sklansky / reinforced sparse generators

> Scope: heuristic low-delay networks inspired by PrefixGPT pattern-mining results.

## Idea

The sparse generators start from a dense low-delay base (`sklansky` or `lin_dp`) and greedily remove non-trivial cells while preserving cascade validity, a target standard depth, and a fanout limit.  Cells whose removal would be undone by `legalize_completion` are skipped, so the result is always a valid prefix circuit.

The **reinforced** variant adds a second phase: after sparsification, it tries to add back selected short-span cells (by default the sub-diagonal `(i, i-1)`) if they preserve the constraints.  This often yields networks that are structurally closer to the mapped Pareto front than pure sparse Sklansky.

## Generators

| Name | Description |
|------|-------------|
| `sparse_sklansky` | Single sparse network from a dense base. |
| `sparse_sklansky_sweep` | Family obtained by sweeping base, target depth, and max fanout. |
| `sparse_reinforced` | Single network with sparsification + diagonal reinforcement. |
| `sparse_reinforced_sweep` | Family obtained by sweeping bases, depths, fanout limits, target sizes, and reinforcement sets. |

## Parameters

### `sparse_sklansky`

| Parameter | Default | Description |
|-----------|---------|-------------|
| `base` | `"sklansky"` | Base topology: `"sklansky"` or `"lin_dp"`. |
| `depth` | `⌈log₂ n⌉` | Target standard depth. |
| `max_fanout` | `n // 2` | Hard limit on max fanout. |
| `target_size` | `None` | Stop pruning when `cells <= target_size`. |
| `cost_fn` | `None` | Optional custom cost function. |

### `sparse_reinforced`

| Parameter | Default | Description |
|-----------|---------|-------------|
| `base` | `"lin_dp"` | Base topology: `"sklansky"` or `"lin_dp"`. |
| `depth` | `⌈log₂ n⌉` | Target standard depth. |
| `max_fanout` | `n // 2` | Hard limit on max fanout. |
| `target_size` | `None` | Stop pruning when size reaches this. |
| `reinforce_diagonals` | `[1]` | Span values `k` for which cells `(i, i-k)` are added. |

### `sparse_sklansky_sweep`

| Parameter | Default | Description |
|-----------|---------|-------------|
| `base` | `None` | Single base topology: `"sklansky"` or `"lin_dp"`.  Ignored if `bases` is given. |
| `bases` | `["lin_dp", "sklansky"]` | List of base topologies to sweep. |
| `depth` | `None` | Single target standard depth.  Ignored if `depths` is given. |
| `depths` | `range(⌈log₂ n⌉, ⌈log₂ n⌉ + 6)` | Target standard depths to sweep. |
| `max_fanout_values` | `range(max(4, n // 4), n // 2 + 1, max(2, n // 16))` | Fanout limits to sweep. |
| `target_size` | `None` | Stop pruning when size reaches this. |

## Properties

| Property | Value |
|----------|-------|
| N range | `n >= 2` |
| Points per `n` | 1 (`*_sweep` gives many) |
| Depth range | From near `⌈log₂ n⌉` up to the base depth |
| Zero-deficient? | Not guaranteed |
| Size | Depends on base, target depth, fanout limit, and pruning |
| Complexity | `O(n³)` in the worst case per generated point |
| Fan-out | Bounded by `max_fanout` (if feasible) |

## Implementation notes

- The pruner removes cells in decreasing order of a structural cost `fanout * span`.
- `legalize_completion` is called after each trial removal; if the cell reappears, the removal is rejected.
- `_sweep` variants deduplicate results by `CellMap` hash.

## Relationship to other methods

- Structurally related to `span_bounded` and `segmented`: all three are heuristic methods that start from a dense network and remove cells.
- Often produces low-delay points with fewer cells than `sklansky`, but without the ZD guarantee of `lin_dp`, `tbkp`, or `zhu`.
