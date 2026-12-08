# Zimmermann — non-heuristic prefix synthesis

> Scope: depth-constrained size optimization via compress/expand transforms.

## Paper

Reto Zimmermann, **"Non-Heuristic Optimization and Synthesis of Parallel-Prefix Adders"**,  
*Proc. Int. Workshop on Logic and Architecture Synthesis (IWLAS'96)*, Grenoble, France, Dec. 1996, pp. 123–132.

The same algorithm is described in Section 6.4 of the dissertation  
*Binary Adder Architectures for Cell-Based VLSI and their Synthesis* (ETH Zürich, No. 12480, 1997).

## Idea

For a given width `n` and target depth `D`, the algorithm builds a prefix graph that is size-optimal or near-size-optimal under the depth constraint. It works in four stages:

1. **Serial-prefix start** — one black node per column along the diagonal (depth `n − 1`, size `n − 1`).
2. **Compression** — apply depth-decreasing transforms and up-shifts from LSB to MSB until no node can be moved higher. For uniform profiles this produces the fastest structure (Sklansky-like, depth `⌈log₂ n⌉`).
3. **Depth-controlled expansion** — from MSB to LSB, undo compression steps wherever doing so does not violate the per-column depth bound. This reduces size while keeping depth `≤ D`.
4. **Final up-shift** — move every node as far up as possible without transforms, leaving the graph structure unchanged but producing a cleaner drawing.

## Coordinate convention

The internal grid uses the same convention as the paper and the original Java applet:

- Columns `i = 0 … n − 1`, `0` is the LSB.
- Rows `r = 0 …`, `0` is the input row (top), depth increases downward.
- `node[i][r] = j` means: the black node at column `i`, row `r` has its **remote** predecessor in column `j`, row `r − 1`.
- The **local** predecessor is always in column `i`, row `r − 1`.

A remote predecessor `j` with `r − 1 == 0` is simply input `x_j`.

## Properties

| Property | Value |
|----------|-------|
| N range | `n >= 2` |
| Points per `n` | 1 per requested depth |
| Depth range | `⌈log₂ n⌉ <= D <= n − 1` |
| Zero-deficient? | Not always; exact for `D >= 2·⌈log₂ n⌉ − 3` and for `D = n − 1`; near-optimal (sometimes +1/+2 cells, occasionally more) at smaller depths |
| Complexity | `O(n · D)` time, `O(n · D)` memory |
| Fan-out | Unbounded by default; can be constrained via `max_nodes_per_column` / `max_nodes_per_row` |

### Uniform profile size behaviour

| Depth range | Size behaviour |
|-------------|----------------|
| `D = n − 1` | Serial prefix: size `n − 1`, ZD. |
| `2·⌈log₂ n⌉ − 3 <= D < n − 1` | Linear size/depth trade-off; all structures are ZD (`size + D = 2n − 2`). |
| `⌈log₂ n⌉ <= D < 2·⌈log₂ n⌉ − 3` | Exponential trade-off; algorithm is near-optimal. Not guaranteed to hit the ZD lower bound. |
| `D = ⌈log₂ n⌉` | Minimum-depth Sklansky-like structure. |

For `n = 32` the generator reproduces the sizes reported in Fig. 6.8 of the dissertation:

| `D` | size |
|-----|------|
| 5 | 74 |
| 6 | 59 |
| 7 | 55 |
| 8 | 54 |
| 12 | 50 |

The ZD lower bound for these depths is `2n − 2 − D`: 57, 58, 59, 60, 64. So only `D = 7` is exactly ZD in this table; the algorithm is suboptimal at the fastest depths.

## Implementation notes

- `PrefixGraph.node[i, r]` stores the remote predecessor column (`-1` = white).
- Conversion to `CellMap` walks each node's remote-predecessor chain to recover the prefix start, then calls `legalize_completion` and validates that the topological depth matches the grid depth.
- The refactored generator uses parameter name `depth` (standard literature depth), not `paper_depth`.

## Verification

The generator is verified for structural validity (`valid_cascade`) and for depth/cell counts against the reference values from Zimmermann's dissertation for `n <= 64`.

## Relationship to other methods

- Zimmermann covers the full depth range `⌈log₂ n⌉ … n − 1` in one run per depth.
- Unlike Zhu, it does **not** reach the Fibonacci (minimum ZD) depth bound at the fast end.
- For most practical depths (`D >= 2·⌈log₂ n⌉ − 3`) it produces the same ZD front as Snir/LYD/Zhu.
