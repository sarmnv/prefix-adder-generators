# Segmented / blocked prefix generator

> Scope: heuristic low-delay / high-cell families by composing dense parametric blocks.

## Idea

The segmented generator partitions the width `N` into contiguous blocks, fills each block with a parametric network (`brent_kung`, `sklansky`, `kogge_stone`, ...), and connects neighbouring blocks either serially or through a single bridge cell.  After the blocks are wired together, `legalize_completion` fills in any missing cascade dependencies.

Because the generator keeps all produced matrices (not only zero-deficient ones), it covers the low-delay / high-cell region where dense segmented structures sometimes outperform strictly ZD families.

## Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `max_parts` | `⌈log₂ N⌉` | Maximum number of contiguous blocks. |
| `min_block_size` | `2` (`1` for `N < 8`) | Smallest allowed block size. |
| `intra_styles` | `["brent_kung", "sklansky", "kogge_stone"]` | Parametric generators used inside blocks. |
| `inter_styles` | `["serial", "bridge"]` | How adjacent blocks are combined. |
| `filter_mode` | `"pareto"` | `"pareto"`, `"best_per_depth"`, or `"none"`. |
| `require_block_size` | `None` | Keep only partitions containing a block of this size. |
| `max_fanout` | `None` | Discard matrices whose max fanout exceeds this value. |
| `lowdelay` | `False` | Use the curated low-delay partition set (small head blocks + large tail block `>= ceil(N/3)`), Sklansky/Brent-Kung intra, bridge inter, and `filter_mode="none"`.  This reproduces the historical `segmented_lowdelay` variant. |

## Properties

| Property | Value |
|----------|-------|
| N range | `n ≥ 2` |
| Points per `n` | Many (filtered by `filter_mode`) |
| Depth range | From near `⌈log₂ n⌉` up to `n − 1` |
| Zero-deficient? | Not guaranteed; the generator intentionally keeps non-ZD points |
| Size | Depends on partition, intra-style and inter-style |
| Complexity | `O(P · C_intra)` where `P` is the number of partitions and `C_intra` the cost of the chosen parametric generators |
| Fan-out | Depends on intra-style and inter-style; can be bounded with `max_fanout` |

## Implementation notes

- Partitions are built from powers of two, Fibonacci numbers, and `n // 2`, filtered by `min_block_size`.
- `serial` inter-block wiring connects every cell of the next block to the previous block prefix; `bridge` connects only the last cell.
- `filter_mode="pareto"` returns the structural Pareto front (minimizing depth and cells).
- `filter_mode="best_per_depth"` returns the smallest-cell matrix for each standard depth.

## Relationship to other methods

- `BlockedBKGenerator` in the old codebase used the same block idea but then ran a ZD-preserving walk; the refactored `segmented` generator is purely structural and keeps non-ZD points.
- Often dominated by ZD analytical methods such as `tbkp`, `lin_dp`, and `zhu` on the structural Pareto front, but useful for exploring the low-delay / high-cell region and for sanity-checking fanout-bounded trade-offs.
