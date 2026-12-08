# Snir — `SN(n)` depth-size optimal prefix circuits

> Scope: foundational zero-deficiency construction, Theorem 8 split into cases (a)/(b), relationship to later Lin-family work.

## Paper

Marc Snir, **“Depth-size trade-offs for parallel prefix computation”**,  
*Journal of Algorithms*, 7(2), 185–201 (1986).  
DOI: `10.1016/0196-6774(86)90003-9`

## Idea

Snir proves the lower bound `depth + size ≥ 2n − 2` for prefix circuits and constructs **zero-deficient** circuits `SN(n)` that meet it for every depth in

```
max(2·⌈lg n⌉ − 2, ⌈lg n⌉) ≤ t ≤ n − 1
```

The construction reuses one skeleton: a compressed layered circuit `P'(n1)` followed by a serial tail `S(n2)`:

```
SN(n) = P'(n1) ∘ S(n2)
```

For depths larger than the minimum, case (a) inductively appends a 2-input serial stage:

```
G(n, t) = G(n − 1, t − 1) ∘ S(2)
```

This is exactly the same induction later used by Lin–Shih, so in the refactored codebase `snir` serves as a natural base for `lin_shih_walk`.

## Construction details (Theorem 8)

### Case (b) — minimum depth `t = 2·⌈lg n⌉ − 2`

Let `k = ⌈lg n⌉ − 1`.

```
if 2^k < n < 2^k + k:        n1 = n − k,       n2 = k + 1
if 2^k + k ≤ n ≤ 2^(k+1):    n1 = n + 1 − k,   n2 = k
```

Rationale: the last prefix `1:n1` of `P'(n1)` is available at level `⌈lg n1⌉`; the serial tail adds `n2 − 1` levels, exactly matching the target depth `t`. The total size is `2n − 2 − t`, so the circuit is zero-deficient.

### Case (a) — greater depths

Append a 2-input serial stage and recurse. In the refactored codebase this is handled by the generic `lin_shih_walk` mechanism rather than by `snir` itself.

## Properties

| Property | Value |
|----------|-------|
| N range | `n ≥ 2` |
| Points per `n` | 1 (registered generator); the full Snir walk `[2·⌈lg n⌉ − 2, n − 1]` is available via `lin_shih_walk(base="snir")` |
| Minimum standard depth | `2·⌈lg n⌉ − 2` |
| Maximum standard depth | `n − 1` |
| Zero-deficient? | Yes (for every depth in the range) |
| Size at depth `t` | `2n − 2 − t` |
| Complexity | `O(n²)` to build `P'(n1)`; overall linear in output size |
| Fan-out | **Unbounded**, `O(lg n)` (measured max fan-out ≈ `⌈lg n⌉`). This is the explicit caveat in Snir’s paper and the motivation for later fan-out-bounded work (H4, WE4, SU4, C2). |

## Implementation notes

- `P'(n1)` is implemented as the layered-circuit builder shared with `lin_shih`.
- The generator emits a single `CellMap` for the minimum-depth point.
- Verification checks: valid cascade, exact depth `2·⌈lg n⌉ − 2`, and ZD invariant `cells + standard_depth == 2n − 2`.

## Relationship to other methods

- `lin_shih` uses the same `P' ∘ S` skeleton but with a better split `(n1, n2)`, lowering the minimum depth from `2·⌈lg n⌉ − 2` to `2·⌈lg n⌉ − 5..−3`. Example: `SN(16) = P'(14) ∘ S(3)` (depth 6) vs `SL(16) = P'(15) ∘ S(2)` (depth 5).
- `h4`, `we4`, `su4`, `c2` address Snir’s unbounded fan-out problem.

## Why it matters for the front

After mapping, Snir points are usually dominated by `lin_shih` and other constructions. However, `snir` is kept as a registered generator because:

1. It is the simplest self-contained ZD construction with a closed-form depth/size formula.
2. It is the historical predecessor of the entire Lin-family line.
3. It provides a clean regression base: any fan-out-bounded method should dominate or match it structurally.
