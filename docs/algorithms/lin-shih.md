# Lin-Shih — depth-size optimal ZD prefix circuits

> Scope: Yen-Chun Lin / Shih construction; exact ZD circuits for every depth in `[d(SL(n)), n-1]`.

## Paper

Yen-Chun Lin, Jing-Yang Jou, Cheng-Jiun Shih,
**"Optimal Synthesis of Fast Feed-Forward Parallel-Prefix Adders"**,  
*Journal of Supercomputing*, 1999.

## Idea

Lin-Shih prove that ZD prefix circuits exist for every standard depth in `[d(SL(n)), n-1]` when `n >= 12` and give explicit constructions:

- `P(n)` — Snir's layered prefix circuit, compressed to `P'(n)` by merging duplication nodes. In prefixgen's explicit-cascade model the compression is implicit via ASAP level assignment.
- `SL(n) = P'(n1) ∘ S(n2)` — Theorem 1, with `(n1, n2)` from a case analysis.
- Greater depths — Theorem 2: `C(k, t) = C(k-1, t-1) ∘ S(2)` by induction. The base cases `n = 12, depth 5..10` (given only as Figure 7 in the paper) are hardcoded in the `_BASE_12` table; no exact solver is involved.

## Properties

| Property | Value |
|----------|-------|
| N range | `n >= 12`; raises `NotImplementedError` for `n < 12` (use the `roy` exact solver for small widths) |
| Points per `n` | 1 per requested `depth` |
| Standard depth range | `[d(SL(n)), n-1]` |
| Zero-deficient? | Yes |
| Complexity | `O(n²)` construction |
| Fan-out | unbounded (`O(log n)`), same as Snir |

## API

Registered name: `lin_shih`

```python
from prefixgen.gen.registry import get

gen = get("lin_shih")

# Minimum Lin-Shih depth
result = gen.generate(32)[0]

# Specific depth
result = gen.generate(32, depth=8)[0]
```

## Depth formulas

- `d(P'(n))` = `2·⌈log₂ n⌉ − 3` or `2·⌈log₂ n⌉ − 4` (compressed layered circuit).
- `d(SL(n))` = `2·⌈log₂ n⌉ − 3`, `−4`, or `−5` depending on `n`.

## Implementation notes

- `_layered_nodes` builds Snir's `P(n)` using the `g_k` sets from Section 2.
- `_choose_sl_parts` selects `(n1, n2)` per Theorem 1.
- `_build_direct` implements the recursive Theorem-2 construction.
- The base cases `n = 12` (depths 5..10) are hardcoded from Figure 7 (`_BASE_12`); no exact solver is used anywhere in this generator.

## Verification

The emitted circuits are verified to be valid cascades, zero-deficient, and of exactly the requested standard depth.

## Relationship to other methods

- Lin-Shih lowers the minimum depth relative to Snir (`d(SL(n)) <= 2⌈log n⌉-5` vs Snir's `2⌈log n⌉-2`) and covers every depth in `[d(SL(n)), n-1]`; both are ZD with unbounded fan-out.
- Unlike Lin-DP (Shiju Lin), this is **Yen-Chun Lin / Shih** and always produces ZD circuits.
