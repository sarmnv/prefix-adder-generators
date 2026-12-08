# `gtbk_lin` / `generalized_tbk_walk`

> Scope: low-delay / knee region of the ZD front by combining Lin-DP seeds
> with the Generalized-TBK walk.

## Idea

`generalized_tbk_walk` is a version of the TBKP chain-bottom walk:

1. Start from any legal prefix seed (classical parametric or exact-optimal).
2. Repeatedly remove the bottom cell of a column chain.
3. Accept a removal only if it keeps the cascade valid and grows the depth
   by exactly one.
4. Emit every matrix visited along the way (all of them are ZD).

The ZD deficit is invariant under accepted steps (depth +1, cells −1), so
the walk stays exactly on the ZD front; there is no deficit budget. An
earlier version of the generator exposed a `budgets` parameter for temporary
deficit, but it was dead code — the emitted ZD set was identical for any
budget (verified empirically at N=48: 568 matrices for both `[0]` and
`[0, 1, 2, 3]`), so it was removed.

Because the seed can be chosen freely, the walk can explore regions that TBKP
(from Brent–Kung only) does not reach.  In particular, size-optimal Lin-DP
seeds give a powerful starting point: `GTBKLinGenerator` runs the walk from
several Lin-DP paper depths and collects the ZD points found along the way.

## `generalized_tbk_walk`

Registered name: `generalized_tbk_walk`

Parameters:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `seed_topology` | `str` or `list[str]` | `"brent_kung"` | Parametric seed generator(s). |
| `orders` | `list[str]` | all orders incl. random | Cell removal orderings. |
| `n_random_trials` | `int` | `3` | Trials for the `"random"` order. |

## `gtbk_lin`

Registered name: `gtbk_lin`

Parameters:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `orders` | `list[str]` | `["row_desc", "col_desc", "span_desc"]` | Removal orderings. |
| `paper_depth_range` | `int` | `8` | Number of Lin-DP paper depths to use as seeds. |

The generator calls the Lin-DP solver (`solve_p1`) for depths
``ceil(log2 n) .. ceil(log2 n) + paper_depth_range - 1``, prunes each seed,
and runs the Generalized-TBK walk.

## Properties

| Property | Value |
|----------|-------|
| N range | `N >= 2` (limited by Lin-DP solver practical range) |
| Points per `N` | multiple |
| Zero-deficient? | Yes (only ZD points are emitted) |
| Fan-out | 2 by construction |

## Implementation notes

- Sparse source lists are used so that each walk step costs ``O(cells)``.
- Pruning before the walk removes redundant cells while preserving the seed
  depth.
- Duplicate matrices across seeds/orders are removed via `CellMap`
  hashing.

## See also

- `docs/algorithms/tbkp.md` — deterministic TBKP walk from Brent–Kung.
- `docs/algorithms/lin-dp.md` — size-optimal Lin-DP solver used as the seed.
