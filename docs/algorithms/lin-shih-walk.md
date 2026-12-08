# `lin_shih_walk`

> Scope: walk from a persistent zero-deficient base circuit to ripple by serial
> composition.

## Paper

Yen-Chun Lin, Jing-Yang Jou, Cheng-Jiun Shih,
**"Optimal Synthesis of Fast Feed-Forward Parallel-Prefix Adders"**,  
*Journal of Supercomputing*, 1999.

The fixed-width variant is the construction used by Lin & Liu for
area-delay trade-off exploration of prefix adders.

## Idea

`lin_shih_walk` starts from a *persistent* ZD base circuit `B(k)` and builds a
chain of ZD circuits by serial composition `B(m) · S(r)`:

* **Theorem 2 of Lin & Shih** — repeated composition with `S(2)` increases
  width, depth and size by one at every step.  Starting from `B(n)` at depth
  `d`, the chain produces one ZD point per depth `d, d+1, …`.
* **Fixed-width mode** — for a target final width `n` and depth `e`, choose a
  prefix width `m < n` such that `d(B(m)) + (n - m) = e` and compose
  `B(m) · S(n - m + 1)`.  This yields one ZD point per depth from the base
  depth up to `n - 1` (ripple).

In CellMap terms serial composition is just appending rows that carry only the
column-0 cell: each new row reads the previous row's prefix through the cascade.

## Supported bases

| Base | Description | Status |
|------|-------------|--------|
| `"sl"` / `"lin_shih"` | Lin-Shih direct construction at any supported depth | implemented |
| `"snir"` | Snir's minimum-depth `SN(m)` circuit | implemented |
| `"c2"` | Fan-out-2 minimum-depth ZD circuit | implemented |
| `"h4"` | Fan-out-4 minimum-depth ZD circuit | implemented |
| `"we4"` | Fan-out-4 minimum-depth ZD circuit | implemented |
| `CellMap` | Any persistent ZD circuit | implemented (chain mode only) |

## API

Registered name: `lin_shih_walk`

```python
from prefixgen.gen.registry import get

# Fixed-width front from Lin-Shih base
gen = get("lin_shih_walk")
results = gen.generate(32, base="sl", fixed_width=True)

# Chain from Snir's minimum-depth circuit
gen = get("lin_shih_walk")
results = gen.generate(32, base="snir", fixed_width=False)
```

Parameters:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `base` | `str` or `CellMap` | `"sl"` | Base circuit family or explicit matrix. |
| `fixed_width` | `bool` | `True` | `True` — one point per depth at width `n`; `False` — growing-width chain. |
| `max_width` | `int` or `None` | `2*n` | Stop width for `fixed_width=False`. |

## Properties

| Property | Value |
|----------|-------|
| N range | limited by the chosen base; `"sl"` requires `n >= 12` |
| Points per `N` | `n - d(B(n))` in fixed-width mode; bounded by `max_width` in chain mode |
| Standard depth range | `[d(B(n)), n - 1]` in fixed-width mode |
| Zero-deficient? | Yes (verified for every emitted point) |
| Fan-out | `max(fan_out(base), 2)`; fan-out-2 bases give a fan-out-2 front |

## Implementation notes

- `_sl_at` and `_snir_at` are small adapters over the direct constructors in
  `lin_shih.py` and `snir.py`.
- `serial_compose` from `prefixgen.gen.analytical._utils` performs the
  `B(m) · S(r)` extension.
- `base` may be passed either to the constructor or via `generate()`
  parameters (the experiment sweep aliases `lin_shih_walk_c2/h4/we4` rely on
  the latter mechanism).

## Effect of the base choice

The base is *not* a seed: the walk itself is deterministic, but the reachable
set depends on which base widths/depths exist. Measured point counts
(fixed-width mode):

| Base | N=24 | N=32 | N=48 | N=64 |
|------|------|------|------|------|
| `"sl"` | 17 | 25 | 39 | 55 |
| `"snir"` | 16 | 24 | 38 | 54 |
| `"c2"` | 16 | 23 | 38 | 53 |
| `"h4"` | 9 | 16 | 31 | 46 |
| `"we4"` | 4 | 11 | 26 | 42 |

Pairwise the sets are mostly disjoint: `sl` ∩ `c2` is only the 4 deepest
points, `h4`/`we4` ∩ `sl` is empty at every checked width, while `snir` ⊂
`sl` (nearly — Snir's circuit coincides with the shallowest Lin-Shih base
step). Note `"we4"` exists only for `n >= 21` and produces few points, since
its canonical depth is large and the walk has a short way to ripple.

Historical caveat: sweeps recorded before the `generate(base=...)` plumbing
was fixed contain `lin_shih_walk_c2/h4/we4` as exact duplicates of the `sl`
run — the alias kwargs were silently dropped, so all variants used the
default base. After the fix each alias yields its own (distinct) set.

## See also

- `docs/algorithms/lin-shih.md` — direct Lin-Shih construction used as the
  default base.
- `docs/algorithms/snir.md` — Snir's `SN(n)` circuit used as a fan-out
  unbounded base.
