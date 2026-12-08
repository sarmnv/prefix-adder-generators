# Classical parametric families

> Scope: named classical prefix networks used as reference points and for the low-delay corner of the Pareto front.

All generators live in `prefixgen.gen.parametric` and are registered both in `PARAMETRIC_GENERATORS` and in the global generator registry.

## Quick reference

| Name | ZD? | `standard_depth` (typical) | Notes |
|------|-----|----------------------------|-------|
| `ripple` | Yes | `N - 1` | Minimum cells, maximum delay. |
| `ripple_tree` | No | varies | Explicit nearest-neighbour tree; different structural point than `ripple`. |
| `brent_kung` | No | `2·⌈log₂ N⌉ - 1` | Balanced, low fan-out. |
| `sklansky` | No | `⌈log₂ N⌉` | Minimum depth for power-of-two `N`, high fan-out. |
| `kogge_stone` | No | `⌈log₂ N⌉` | Maximum cells, lowest delay. |
| `knowles_s{s}` | No | between BK and Sklansky | Interpolates by fan-in span `s`. |
| `ladner_fischer_{k}` | No | varies | LF with parameter `k = 1..6`. |
| `han_carlson_{k}` | No | varies | HC with parameter `k = 1..7`; `k=1` is sparse, large `k` converges to Kogge-Stone. |

## Ripple-carry chains

### `ripple`

The canonical ripple-carry prefix network. Each output `i` depends only on output `i-1` and input `i`.

```
cells = N - 1
standard_depth = N - 1
```

It is zero-deficient (`cells + standard_depth = 2N - 2`).

### `ripple_tree`

Explicit nearest-neighbour construction. Unlike `ripple`, the matrix is seeded with `M[i, i-1] = 1` for all rows before legalization. This produces a different structural point with more cells and lower depth.

For `N = 16`:

```
ripple:       cells=15, standard_depth=15
ripple_tree:  cells=29, standard_depth=8
```

## Brent–Kung

### `brent_kung`

Balanced family with low fan-out. The construction alternates between "up-sweep" and "down-sweep" stages.

For power-of-two `N`:

```
standard_depth = 2·log₂ N - 1
cells = 2N - 2 - log₂ N
```

## Sklansky

### `sklansky`

Minimum-depth conditional-sum style network. Every output connects to all required previous powers-of-two positions, resulting in high fan-out.

For power-of-two `N`:

```
standard_depth = log₂ N
cells = (N/2)·log₂ N
```

## Kogge–Stone

### `kogge_stone`

Densest low-delay network. It is equivalent to `knowles_s{s}` with `s = N`, i.e. every row uses the full fan-in span at every power-of-two distance.

```
standard_depth ≈ log₂ N
cells ≈ N·log₂ N - N + 1
```

## Knowles

### `knowles_s{s}`

Knowles family parameterized by fan-in span `s ∈ {1, 2, 3, 4, 8, 12, 16, 24}`. At stage distance `d = 1, 2, 4, ...` a row `i` connects to column `i - d` only if `d ≤ s`. This creates a spectrum between sparse (BK-like) and dense (Kogge-Stone-like) networks.

Special cases:

- `s = 1` → sparse tree similar to `han_carlson_1` / `ripple_tree`.
- `s ≥ N` → Kogge-Stone.

## Ladner–Fischer

### `ladner_fischer_{k}`

Ladner–Fischer with parameter `k = 1..6`. The family interpolates between Brent–Kung and Sklansky by controlling how many initial stages are fully connected.

## Han–Carlson

### `han_carlson_{k}`

Han–Carlson with parameter `k = 1..7`. The first `k` stages are Sklansky-style (distance-doubling), followed by a Brent-Kung reduction.

Extremes:

- `k = 1` → sparse network, large depth, few cells.
- large `k` → converges to Kogge-Stone.

## Usage

```python
from prefixgen.gen.parametric import PARAMETRIC_GENERATORS

cm = PARAMETRIC_GENERATORS["brent_kung"].generate(32)[0].cell_map
print(cm.standard_depth, cm.cells)
```

CLI:

```bash
prefixgen --n 32 --generators brent_kung,sklansky,kogge_stone --mapper structural
```
