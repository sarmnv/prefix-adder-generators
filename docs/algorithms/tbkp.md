# `truncated_bk_pruned` (TBKP)

> Scope: deterministic ZD-front generator based on chain-bottom removal from a pruned Brent–Kung seed.

## Paper

TBKP is an empirical/constructional method derived from the Brent–Kung family.
There is no single canonical paper for the exact pruning walk; the seed is the
classical Brent–Kung network (R. P. Brent and H. T. Kung, “A regular layout for
parallel adders”, *IEEE Trans. Comput.*, C-31(3), 260–264, 1982), and the
chain-bottom ZD walk was developed inside prefixgen as a deterministic way to
cover the whole ZD front.

## What it does

`TruncatedBKPrunedGenerator` produces a family of **zero-deficiency (ZD)**
prefix networks for a given width `N`. Starting from a pruned Brent–Kung seed,
it repeatedly removes the bottom cell of a column chain. Each successful
removal increases depth by exactly one and decreases the cell count by one, so
the ZD invariant

```
standard_depth + cells = 2N - 2
```

is preserved. The result is one ZD network for every depth from the shallowest
TBK base depth down to `N - 1` (ripple).

For `N = 64` the generator yields 54 points, standard depths `10..63`.

## Quick usage

```python
from prefixgen.gen.registry import get

gen = get("truncated_bk_pruned")
for r in gen.generate(64):
    print(r.standard_depth, r.cells, r.cell_map.standard_is_zero_deficient)
```

CLI:

```bash
PYTHONPATH=src python3 -m prefixgen.cli.main \
  --n 64 --generators truncated_bk_pruned --mapper structural
```

## Algorithm

### 1. Seed construction

1. Generate the classical Brent–Kung matrix for width `N`.
2. Apply sparse cascade-aware pruning while preserving depth. After pruning the
   seed is usually already ZD.
3. Build `row_sources` (sorted source columns per row) and `col_rows` (rows
   using each source column).
4. Extract non-trivial **column chains**: for each column `col` a triple
   `(start, end, length)` of consecutive rows that use `col` as a source.

### 2. Chain-bottom walk

At each step the candidate set is the set of bottom cells of all non-trivial
chains, i.e. pairs `(end, col)`. The candidates are sorted by `(end, col)` and
tried in order:

```text
for (x, y) in candidates:
    trial-remove (x, y)
    update row_sources, col_rows, chains
    new_depth = sparse_depth(row_sources)
    if new_depth == depth + 1 and (cells - 1) + new_depth == 2N - 1:
        commit the removal
        record the new ZD point
        break
    else:
        revert
```

Because only the bottom cell of a chain is removed, the cascade condition
below it is not broken, and the cell count drops by exactly one. If the removal
also raises the global depth by exactly one, the topology stays on the ZD line.

### 3. Correctness arguments

The chain-bottom rule only removes bottom cells of column chains, so every
removal is *clean*. Hence each successful step lowers `cells` by one. The walk
stays correct as long as at each intermediate matrix there exists at least one
bottom cell whose removal raises the global depth by **exactly** one — a
ZD-step.

Empirically, for all checked widths (`N = 4..128`):

- row `N-1` is at the global maximum level at every step;
- row `N-1` level increases by exactly one each step;
- the lowest cell critical for row `N-1` is a bottom cell and a valid ZD-step;
- TBKP reaches ripple without getting stuck.

A fully combinatorial proof from the BK construction is still open; the method
is treated as a verified constructive heuristic.

## Parameters

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `fanout_aware` | `bool` | `False` | Among the first few ZD-preserving candidates, choose the one with the smallest predicted `max_fanout`. |

## Complexity

| Step | Cost | Note |
|------|------|------|
| Build raw Brent–Kung | `O(N²)` | once |
| Sparse pruning | `O(C)` | `C = Θ(N log N)` cells |
| One walk step | `O(C)` | candidate sort + sparse depth trials |
| Whole walk | `O(N² log N)` worst-case | `O(N)` steps |
| Memory | `O(N²)` | dense `CellMap` output |

Empirical scaling is closer to `N^3` for large `N` because of longer chains and
more failed trials.

## Coverage

TBKP covers the whole ZD front from the pruned-BK base depth down to ripple:

| N | points | min standard depth | max standard depth |
|---|-------:|-------------------:|-------------------:|
| 16 | 10 | 6 | 15 |
| 32 | 24 | 8 | 31 |
| 64 | 54 | 10 | 63 |

The minimum depth is approximately `2·⌈log₂ N⌉ - 2`. The theoretical Fibonacci
lower bound is `d_Fib(N) ≈ log_φ N` (`φ ≈ 1.618`), so TBKP does **not** reach
the absolute minimum depth; the gap is 1–4 depths for `N ≤ 1024`. Closing it
would require a different base family, not a refinement of BK pruning.

## Properties

| Property | Value |
|----------|-------|
| N range | `N >= 1` |
| Points per `N` | multiple (full ZD front) |
| Standard depth range | `≈ 2·⌈log₂ N⌉ - 2` .. `N - 1` |
| Zero-deficient? | Yes (all returned points) |
| Fan-out | 2 in the duplication-node (paper) model; operation-graph `max_fanout` = 2…3 (measured); optional fanout-aware tie-breaking |

## See also

- `docs/algorithms/snir.md` — Snir's `P' ∘ S` family, another ZD front builder.
- `docs/algorithms/lin-dp.md` — Lin-DP, covers the low-depth region where TBKP stops.
