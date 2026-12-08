# Sheeran–Parberry `Slices(f)` construction

> Scope: fan-out-constrained depth-size-optimal (DSO) construction; currently `f = 2` implemented, `f > 2` still open.

## Paper

Mary Sheeran and Ian Parberry,
**“A new approach to the design of optimal parallel prefix circuits”**,
Technical Report 2006:1, Chalmers University of Technology, 2006.

## What is constructed

For a given depth `d`, `Slices(2, d)` is a DSO prefix circuit with the largest
possible number of inputs among all fan-out-2 DSO circuits of that depth. Its
width is

```
M(2, d) = 1 + sum_{k=0}^{d-1} 2^{min(k, d-k-1)}
```

which gives the sequence
`2, 3, 5, 7, 11, 15, 23, 31, 47, 63, 95, 127, ...`.

The circuit is built by composing `d` *slices*. Slice `k` has
`2^{min(k, d-k-1)}` new input lines and consists of

* a balanced binary *top tree* that reduces the new inputs,
* a single *waist* operator that combines the incoming prefix (the slice
  source) with the total of the new inputs, and
* a matching *bottom tree* that fans the source to the intermediate outputs of
  the slice.

Top and bottom trees have the same shape, so every slice is waist-size-optimal
with waist one (WSO1). Composing the slices gives a DSO circuit of depth `d`.

## Cropping to an arbitrary width

Usually the required width `N` is not exactly `M(2, d)`. A maximal circuit can
be *cropped* by replacing matching top/bottom subtrees with single wires. The
implementation does this implicitly by reducing the widths of individual
slices from right to left while keeping at least one new line per slice. Each
removed pair eliminates the same number of wires and operators, so the DSO
identity `cells + standard_depth == 2N - 2` is preserved.

For a requested width `N` the generator first chooses the smallest depth `d`
such that `M(2, d) >= N`, then crops the maximal `Slices(2, d)` to exactly `N`
inputs.

## Fan-out caveat

The Sheeran–Parberry paper counts duplication nodes when measuring fan-out.
`prefixgen` stores only operation nodes in the `CellMap`, so the raw structural
fan-out (`prefixgen.core.cell_map.max_fanout`) can be larger than 2. The
construction is valid once explicit duplication buffers are inserted as binary
buffer trees; see `estimated_buffer_cells`.

## Usage

```python
from prefixgen.gen.registry import get

# Shallowest realisable depth only (default).
g = get("sheeran_parberry")
for r in g.generate(64):
    print(r.params["depth"], r.cell_map.standard_depth, r.cell_map.cells)

# All depths that admit a fan-out-2 DSO circuit for N=64.
for r in g.generate(64, depths="all"):
    assert r.cell_map.standard_is_zero_deficient
```

CLI:

```bash
PYTHONPATH=src python -m prefixgen.cli.main --n 32 \
  --generators sheeran_parberry --mapper structural
```

## Properties

| Property | Value |
|----------|-------|
| N range | `n >= 2` |
| Points per `n` | 1 (`depths="min"`) or every depth in `[d_min, n - 1]` (`depths="all"`) |
| Minimum standard depth | smallest `d` with `M(2, d) >= n` |
| Maximum standard depth | `n - 1` |
| Zero-deficient? | Yes (for every returned depth) |
| Size at depth `t` | `2n - 2 - t` |
| Fan-out | 2 counting duplication nodes (see caveat above) |

## Tests

`tests/test_sheeran_parberry.py` checks:

* every produced `CellMap` passes `valid_cascade`,
* every result is zero-deficient with `cells == 2N - 2 - standard_depth`,
* the reported `params["depth"]` equals `standard_depth`,
* the full depth range is produced in `depths="all"` mode,
* the maximal widths `M(2, d)` match the paper formula,
* on-sequence widths realise exactly the corresponding depth.

## Why fan-out `f > 2` is not implemented yet

The paper describes the construction for any `f >= 2`, but the fan-out-2 code
does **not** generalise by simply changing a constant. The blockers, recorded
from the original development notes:

* **Maximal widths `M(f, d)`.** The paper gives a closed recurrence for the
  maximum number of inputs at depth `d` and fan-out `f`. Known values:
  `f=3: 2, 4, 6, 10, 16, 24, 38, 58, 88, 136, ...`;
  `f=4: 2, 4, 7, 11, 18, 29, 46, 72, 114, 179, ...`.
  The per-slice widths of `Slices(f, d)` must sum to `M(f, d) - 1`, but they
  are not given by the naive slice-width recurrence (an early prototype summed
  to `73` for `f=4, d=9` instead of the correct `114`).
* **Two recursive constructions.** A slice is built differently depending on
  whether `f > t + 1` (Figure 12, reproduces the Zhu et al. construction) or
  `f <= t + 1` (Figure 14, slice' built from `f` smaller blocks). Both need a
  recursive DAG builder that maintains the matching between top and bottom
  trees; the independent top/bottom-tree approach used for `f = 2` does not
  work for `f > 2`.
* **Cropping.** For `f = 2` cropping replaces matching binary subtrees with
  wires; for `f > 2` the top/bottom subtrees have different shapes, so a
  cropping step must track fan-out at every level of the bottom tree.

A suggested plan: derive the correct per-slice widths (verified against the
known `M(f, d)` tables), implement `build_slice(f, b, t)` recursively with the
two cases, assemble `Slices(f, d)`, add cropping, register a `fanout=`
parameter, and validate against `M(f, d)`, ZD, structural depth, and the
duplication-buffer model.

## Current status

Only `f = 2` is implemented, registered as `sheeran_parberry`, and covered by
`tests/test_sheeran_parberry.py`. More sophisticated cropping strategies
(e.g. cropping from the middle to shorten the longest waist wire) are not
implemented yet.
