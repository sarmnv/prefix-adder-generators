# `we4`

> Scope: depth-size optimal ZD prefix circuits with fan-out 4, smaller depth
> than H4 in many ranges.

## Paper

Yen-Chun Lin, Jun-Wei Hsiao,
**"A new approach to constructing optimal parallel prefix circuits with
small depth"**,  
*Journal of Parallel and Distributed Computing*, 64(1), 97–107 (2004).  
DOI: `10.1016/j.jpdc.2003.09.004`.

## Idea

WE4 is composed from:

* `Q(n)` — Snir's layered circuit (same node set as H4).
* `W(n)` and `S(2)` — small blocks from the H4 paper.
* `WL(t)` — SOPC block of size `3·2^(t−3)+1`, depth `2t−3`, built from
  `WL(5)` by **Algorithm A**.
* `WV(t)` — SOPC block of size `9·2^(t−5)+1`, depth `2t−4`, built from
  `WV(5)` by **Algorithm B**.
* `WG(t) = WL(t) • WL(t−1) • … • WL(5) • W(4)`.

The subtle part of Algorithm A/B is that the added seam node `v_A` must be
processed while the composition seam still holds the block `2:n1`.  The
implementation stores level tags with every node and processes them in paper
level order, so `v_A` is placed exactly right.

## Properties

| Property | Value |
|----------|-------|
| N range | `n >= 21` |
| Points per `N` | 1 |
| Standard depth | Theorem 10 (e.g. 6 for 21–28, 7 for 29–46, then grows as `2t−6..2t−3`) |
| Zero-deficient? | Yes |
| Fan-out | 4 in the duplication-node model; operation-graph fanout ≤ 4 |
| Complexity | `O(n)` nodes, `O(n²)` CellMap construction |

## API

Registered name: `we4`

```python
from prefixgen.gen.registry import get

gen = get("we4")
result = gen.generate(32)[0]
```

## Implementation notes

- `_build_wl` / `_build_wv` implement Algorithms A and B recursively.
- `_wg_nodes` composes the `WG(t)` chain.
- `_we4_split` selects one of ten case decompositions from Section 5.
- The printed Case 10 exponent (`21·2^(t−5)`) is corrected to
  `21·2^(t−6)` so that the input count matches `n`.

## Verification

Every emitted circuit is checked against a valid cascade, the ZD invariant,
and the exact paper depth.
