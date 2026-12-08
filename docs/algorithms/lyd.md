# LYD — Lakshmivarahan–Yang–Dhall depth-size optimal prefix circuits

> Scope: single ZD construction for `n >= 9`, composed of four blocks `CR(n1) · Q(n2) · S(n3) · W(n4)`.

## Paper

S. Lakshmivarahan, C. M. Yang, S. K. Dhall, **“On a new class of optimal parallel prefix circuits with (size + depth) = 2n − 2 and ⌈log n⌉ ≤ depth ≤ (2⌈log n⌉ − 3)”**,  
*Proc. Int. Conf. on Parallel Processing (ICPP)*, St. Charles, IL, 1987, pp. 58–65.

See also Chapter 6.4 of S. Lakshmivarahan, S. K. Dhall, **Parallel Computing Using the Prefix Problem**, Oxford University Press, 1994.

## Idea

LYD(`n`) is a zero-deficient prefix circuit with unbounded fan-out. It improves on Snir's minimum depth (`2·⌈lg n⌉ − 2`) to roughly `2·⌈lg n⌉ − 6..−3` by replacing Snir's serial tail with a more efficient **checkpoint tree** `Q`.

The circuit consists of four parts:

1. **`CR(n1)`** — Snir's compressed layered circuit (the same `_layered_nodes` used by Snir and Lin-Shih). It produces the full prefix `1:n1` at level `t1 = ⌈lg n1⌉` using `2·n1 − ⌈lg n1⌉ − 2` cells.
2. **`Q(n2)`** — a checkpoint tree plus a fill level. With `tq` levels, `n2 = tq(tq+1)/2 + 1`. The checkpoints are at positions `pos_k = 1 + k(k−1)/2`. The tree has `tq²` nodes; the fill level completes every non-checkpoint line from the nearest checkpoint.
3. **`S(n3)`** — a serial tail (present only when `n3 > 0`).
4. **`W(n4)`** — a W-like block: a serial chain building blocks `(n0+1):j` plus `n4` fill nodes fed by `1:n0`, where `n0 = n1 + n2 + n3`.

The overall standard depth is `d = max(t1, tq) + 2 + n3`.

## Parameter selection

The paper gives:

- **Case II (9 ≤ n < 64):** explicit tables, implemented directly.
- **Case I (n ≥ 64):** a threshold-based algorithm. For `k = ⌈lg n⌉`, several candidate depths `d ∈ {2k−6, 2k−5, 2k−4, 2k−3}` are tried from shallowest to deepest; the first valid split `(n1, n2, n3, n4)` is used.

## Properties

| Property | Value |
|----------|-------|
| N range | `n >= 9` |
| Points per `n` | 1 |
| Standard depth | `lyd_split(n).d` (≈ `2·⌈lg n⌉ − 6..−3` for large `n`) |
| Zero-deficient? | Yes (`cells + standard_depth == 2n − 2`) |
| Complexity | `O(n²)` to build `CR(n1)` and `Q(n2)`; overall linear in output size |
| Fan-out | **Unbounded**, `O(log n)` — same caveat as Snir |

## Implementation notes

- Reuses `layered_nodes` and `nodes_to_cellmap` from the shared analytical utilities.
- The `Q` tree is constructed recursively from its definition in Section 6.4.1.
- A special **merge case** occurs when `tq = t1 + 1` (only in Case-II tables): the top node of the `Q` tree and the top link from `CR` are merged into a single combiner, preserving the zero-deficiency invariant.
- Verification checks: valid cascade, exact algorithmic depth, and ZD invariant.

## Relationship to other methods

- Uses the same `CR`/layered-circuit building block as Snir and Lin-Shih.
- Like Snir, LYD has unbounded fan-out and is dominated after mapping by fan-out-bounded methods (H4, WE4, SU4, C2) and often by Lin-Shih.
- It is historically interesting as an early construction that pushed the minimum depth below Snir's bound.
