# Zhu — `Z(d)` and `ZX(n, d)` zero-deficiency prefix circuits

> Scope: maximum-width `Z(d)` and arbitrary-width `ZX(n, d)` constructions from Zhu, Cheng & Graham (2006).

## Paper

Haikun Zhu, Chung-Kuan Cheng, Ronald Graham, **“On the construction of zero-deficiency parallel prefix circuits with minimum depth”**,  
*ACM Trans. Des. Autom. Electron. Syst.*, 11(2), 387–409 (2006).  
DOI: `10.1145/1142155.1142162`

## Idea

The paper constructs prefix circuits that meet the lower bound `cells + depth = 2n − 2` (zero-deficiency) and achieve the **minimum possible depth** for that width — the Fibonacci bound.

Two related constructions:

1. **`Z(d)`** — maximum-width circuit for a given paper depth `d`:
   ```
   N_Z(d) = F(d + 3) − 1
   cells  = 2 · N_Z(d) − d − 2
   ```
   where `F` is the Fibonacci sequence.

2. **`ZX(n, d)`** — arbitrary width `n` and depth `d >= d_min(n)`, where `d_min(n)` is the minimum ZD depth from Theorem 4.1.

The circuit is built recursively from blocks `TA^k(t)`, each consisting of:
- `T^k(t)` — a fan-in tree whose root `y[hi:lo]` sits at level `t`;
- `A^k(t)` — a fan-out tree whose root is the shared block input `Y_i` (not a cell);
- one boundary cell `Y_{i+N} = T_root ∘ Y_i` at level `t + 1`.

Neighbouring blocks share the boundary cell: it becomes the input node of the next block, which is exactly what preserves zero-deficiency.

## Detailed construction

### Lower bound (Theorem 4.1)

For every ZD prefix circuit of width `n` and depth `d`:

```
d >= d_min(n),   d_min(n) = min{t : F(t) >= n + 1} - 3
```

Asymptotically `d_min(n) = log_phi(n) + O(1) ~ 1.44 * lg n` — well below the
`~2 * lg n` reachable by Snir/Lin-Shih-type constructions. Below `d_min(n)` a
zero-deficient circuit does not exist at all; circuits in
`[ceil(log2 n), d_min(n))` exist only with a positive deficiency.

### `Z(d)` — maximum width for a given depth

`Z(d)` is built recursively from blocks `TA^k(t)`:

- `T^k(t)` — fan-in tree, root `y[hi:lo]` at level `t`
  (recursion `T^k(t) = T^{k-1}(t-1) + T^k(t-1)`, both sub-roots at level `t-1`
  combined by the root cell; base `T^1(t)` is the serial diagonal chain);
- `A^k(t)` — fan-out tree rooted at the **block input node** `Y_i` (not a
  cell): a shared-node broadcast of the boundary prefix to all `A`-cells;
- one boundary cell `Y_{i+N} = T_root ∘ Y_i` at level `t + 1`.

Blocks are concatenated in increasing-`i` order so that the boundary cell of
block `B` is the input node of block `B+1`; a single base cell
`Y_2 = x_2 ∘ x_1` seeds the chain. The double use of one cell per boundary is
exactly what preserves `cells + depth = 2n - 2`.

### `ZX(n, d)` — arbitrary width (Algorithm 4)

`Z(d)` alone yields one ZD point per depth and only on the Fibonacci widths
`n = F(d+3) - 1 = {2, 4, 7, 12, 20, 33, 54, 88, ...}`. Algorithm 4 extends the
construction to arbitrary `n >= d_min`:

1. pick `t0` such that `(n - t0, d - t0)` lies on the `d_min` curve
   (geometrically: shift along the 45° line to the `d_min` curve, Fig. 15 of
   the paper);
2. build `Z(d - t0)` and truncate it to width `n - t0`;
3. append a serial prefix chain of length `t0`.

A feasible `t0` always exists exactly when `d >= d_min(n)`, so for a fixed
width `n` the algorithm covers the whole theoretically reachable depth range

```
d_min(n) <= d <= n - 1
```

with one ZD point per depth, and is the **first construction to reach the
Fibonacci bound for arbitrary `n`**. It does **not** generate *all* ZD
circuits at a given depth (enumeration shows many per depth, `#ZD(N) ~ 2.7^N`
overall) — one canonical point per depth.

### Implementation caveats (from the refactored codebase)

- Algorithm 4 in the paper contains typos: `ZGen(d - d0)` should read
  `ZGen(d - t0)`, and *"truncating the t0 most significant columns"* should
  read *"truncate to width `n - t0`"*. The implementation uses the corrected
  reading.
- The choice of `t0` is not specified in the paper ("Find t0"). When several
  values are feasible the implementation picks the **largest** `t0` (shorter
  truncation, less post-processing).
- For a minority of `(n, d)` pairs the raw construction needs the paper's
  *"small adjustments on the new most significant columns"*. The
  implementation repairs the two failure modes locally: a redundant boundary
  cell (+1 cell) is removed by rewriting the affected output, and a shallow
  serial chain is deepened via `y[i:1] = y[i:k] ∘ y[k-1:1]` on existing
  nodes. Verified exactly ZD for all feasible `(n, d)` with `n <= 100`.
- Overlap / wire schedule is realised structurally (shared DAG nodes instead
  of extra cells), so topological depth equals the paper depth `d`.

## Properties

| Property | Value |
|----------|-------|
| N range | `n >= 2` |
| Points per `n` | 1 by default (minimum ZD depth); any feasible depth can be requested via `depth` parameter |
| Standard depth | `d_min(n)` by default; `d_min(n) = min{t : F(t) >= n + 1} − 3` |
| Zero-deficient? | Yes (both `Z(d)` and `ZX(n, d)`) |
| Complexity | `O(n²)` to build the DAG; linear in output size |
| Fan-out | unbounded (`O(log n)`) — the `A`-tree is a shared-node broadcast |

## Implementation notes

- The implementation builds an explicit prefix DAG and then converts it to a `CellMap` by setting `M[a-1, b-1] = 1` for every computation node `y[a:b]`.
- The paper's overlap / wire schedule is realised **structurally**: wires are shared DAG nodes, not extra cells. Therefore the topological depth of the DAG equals the paper depth `d` and the cell count equals the ZD target.
- `ZX(n, d)` follows Algorithm 4: find `t0` such that `(n − t0, d − t0)` lies on the `d_min` curve, build `Z(d − t0)`, truncate to width `n − t0`, and append a serial chain of length `t0`. A local post-processor repairs the minority of cases where the raw construction needs the paper's *“small adjustments”*.
- The default generator uses the minimum ZD depth for the requested `n`.

## Relationship to other methods

- Zhu reaches the Fibonacci bound (`d_min`), which is the theoretical minimum depth for any ZD prefix circuit.
- For most widths, `d_min(n)` is strictly less than Snir's minimum depth `2·⌈lg n⌉ − 2` and LYD's depth, so Zhu dominates them at the fast end of the Pareto front.
- Like Snir and LYD, the construction has **unbounded** fan-out (`O(log n)`): the `A`-tree broadcasts the block-boundary carry to many `A`-cells via shared nodes (no duplication nodes).

## Verification

The implementation is verified for all feasible `(n, d)` pairs with `n <= 100`: the DAG has the exact ZD cell count and the topological depth equals the requested paper depth.
