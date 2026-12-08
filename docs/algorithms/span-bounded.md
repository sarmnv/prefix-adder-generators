# Span-bounded generator

> Scope: deterministic low-delay networks by pruning a dense classical seed to a target standard depth.

## Idea

The span-bounded generator takes any dense prefix network (e.g. `sklansky`) and greedily removes cells while preserving both cascade validity and a target `standard_depth`.  Varying the target depth produces a compact family of low-delay networks.  Different removal orders (`row_desc`, `row_asc`, `col_asc`, `col_desc`, `span_asc`, `span_desc`) give slightly different front shapes because ties are broken differently.

Unlike analytical ZD constructions, the generator does **not** guarantee zero-deficiency: after aggressive pruning some points may have `cells + standard_depth > 2n − 2`.  In practice, however, the method tends to stay close to the ZD frontier for seed topologies such as `sklansky` or `kogge_stone`.

## Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `depth`   | `⌈log₂ n⌉` | Target standard depth. |
| `seed`    | `sklansky` | Base topology: a registered parametric name, a `CellMap`, or an `np.ndarray`. |
| `order`   | `row_desc` | Cell removal order. |

## Properties

| Property | Value |
|----------|-------|
| N range | `n ≥ 2` |
| Points per `n` | 1 per `(depth, seed, order)` triple; a front is obtained by sweeping `depth` |
| Minimum standard depth | depends on the seed, typically `⌈log₂ n⌉` |
| Maximum standard depth | `n − 1` (ripple depth) |
| Zero-deficient? | Not guaranteed; depends on seed and depth |
| Size at depth `d` | depends on seed and pruning order |
| Complexity | `O(n³)` worst case for the greedy pruning pass; linear in output size for construction |
| Fan-out | depends on the seed and the remaining cells |

## Implementation notes

- Pruning is implemented in `prefixgen.core.prune` with cascade-aware validity checks.
- The API interprets `depth` as `standard_depth`.  Internally the pruner works in prefixgen levels (inputs are level 1), so `target_depth + 1` is passed to the low-level routine.
- If the requested depth is infeasible for the chosen seed/order, the generator returns an empty list (no fallback).

## Relationship to other methods

- Structurally similar to `sparse_sklansky`-style heuristics, but uses a generic cascade-aware pruner rather than seed-specific rules.
- Usually dominated by ZD analytical methods such as `tbkp`, `lin_dp`, and `zhu` on the structural Pareto front, but provides a simple way to generate families from arbitrary seeds.
