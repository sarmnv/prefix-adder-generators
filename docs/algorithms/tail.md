# `tail_burst` / `tail_jump` / `tail_fanout`

> Scope: high-delay / low-area (tail) region of the ZD front.

## Idea

Mapped Pareto-front analysis of enumerated ZD networks shows that the useful
tail structures are **ripple plus a few short local jumps** (span 1–2), not
long single-skip bridges.  Short jumps keep wires short after placement, which
gives better area-delay trade-offs in the deepest part of the front than
generic ZD families.

Two generators capture this region:

- `tail_burst` — ripple with suffix bursts in one or two rows and optional
  last-carry bridge;
- `tail_jump` — ripple with up to `max_extra` cells of span `<= max_span`.

`tail_fanout` (see below) generalizes the same construction with an explicit,
honestly enforced operation-graph fan-out bound.

## `tail_burst`

Registered name: `tail_burst`

Parameters:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `mode` | `str` | `"full"` | `"burst"` — suffix bursts only; `"full"` — also two-row pairs and bridge. |
| `odd_gap_only` | `bool` | `False` | Two-row pairs restricted to odd row gaps. |
| `bridge` | `bool` | `True` | Add the `(N-1, N-2)` last-carry bridge. |
| `two_burst` | `bool` | `True` | Add two suffix bursts in two different rows. |
| `two_burst_per_depth` | `int` | `3` | Limit two-burst variants per depth. |
| `two_burst_only` | `bool` | `False` | Skip single-burst and bridge sections; generate only the two-row burst family.  This reproduces the historical `tail_2burst` variant. |

### Parameter sweep analysis (N=16)

Full combinatorial sweep of all 16 `tail_burst` parameter combinations
(`mode` × `odd_gap_only` × `bridge` × `two_burst`) was run for N=16.

**`odd_gap_only` is a dead parameter.** Burst-mode pairs and full-mode pairs
produce identical point sets (36 pts for burst / 102 pts for full regardless
of `odd_gap`). For N=16, restricting to odd row gaps changes nothing.

**`two_burst` is essential for depth coverage.** Without it, depth range is
10–15 (6 levels); with it, the range extends to 8–15 (8 levels). The shallow
depths 8–9 are unreachable without two-row bursts. Adds only 14–30
structural points.

**`bridge` adds moderate value.** Adds 29–73 structural points, extending
Pareto front coverage by 1–4 mapped Pareto points on Nangate45. On ASAP7
it adds 0 mapped Pareto points.

**`mode="full"` is largely redundant.** Full mode adds 63–100 structural
points (two-row adjacent pairs), but these contribute at most 0–2 additional
mapped Pareto points. On ASAP7: zero. On Nangate45: at most 2 extra points
on the abc_dch mapped front.

#### Recommended configurations

| Use case | Config | Struct pts | Depth | asap7 mapped | nangate45 mapped |
|----------|--------|-----------|-------|--------------|------------------|
| **Minimal** (fast, good) | `burst, two_burst` | 53 | 8–15 | 5/5 | 7/8 |
| Balanced | `burst, bridge, two_burst` | 95 | 8–15 | 5/5 | 7/8 |
| Full coverage | `full, bridge, two_burst` | 189 | 8–15 | 5/5 | 8/8 |

The minimal config (`B__t`: mode=burst, bridge=False, two_burst=True)
generates 53 points, covers the full depth range, and captures 5/5 mapped
Pareto points on ASAP7 and 7/8 on Nangate45. The only missing Nangate45
point requires full mode + bridge (F_bt, 189 pts) — a 3.5× increase for
1 additional point.

#### Efficiency (generation-to-Pareto ratio)

All 189 unique matrices lie on the joint structural Pareto front (100%
efficiency for every config). After technology mapping, only 2–8 points
survive on the mapped Pareto front per PDK/mapper combination:

| Config | asap7/abc_map | asap7/abc_dch | asap7/yosys | nangate45/abc_dch |
|--------|---------------|---------------|-------------|-------------------|
| B___ (36) | 4/5 | 4/4 | 3/3 | 5/8 |
| **B__t (53)** | **5/5** | **4/4** | **3/3** | **7/8** |
| B_bt (95) | 5/5 | 4/4 | 3/3 | 7/8 |
| F_bt (189) | 5/5 | 4/4 | 3/3 | 8/8 |

PDK dependence (N=16):

- **ASAP7**: `mode="burst"` is usually enough.
- **Nangate45**: `mode="full"` (and often `odd_gap_only=True`) is required.

### Parameter sweep analysis (N=24)

Same full sweep as N=16, 530 unique matrices from 16 configs. Key findings:

**Same patterns hold at N=24:**
- `odd_gap_only` remains a dead parameter — B≡BO, F≡FO for every setting.
- `two_burst` extends depth from 16–23 to 12–23 (7 more levels).
- `bridge` adds 76–245 structural points.

**Mapped Pareto contribution (N=24):**

| Config | struct pts | asap7/abc_map | asap7/abc_dch | asap7/yosys | nangate45/abc_dch | nangate45/abc_map | nangate45/yosys |
|--------|-----------|---------------|---------------|-------------|-------------------|-------------------|-----------------|
| B___ (85) | 0/7 | 4/7 | 0/8 | 2/11 | 1/8 | 0/7 |
| **B__t (114)** | **3/7** | **6/7** | **2/8** | **5/11** | **5/8** | **2/7** |
| B_bt (212) | 7/7 | 7/7 | **8/8** | 9/11 | 6/8 | **7/7** |
| F_bt (530) | 7/7 | 7/7 | **8/8** | **11/11** | **8/8** | **7/7** |
| FObt (365) | 7/7 | 7/7 | **8/8** | 10/11 | 6/8 | **7/7** |

**ASAP7/abc_map at N=24:**
- `B__t` captures 3/7 (43%) — same ratio as N=16.
- `B_bt` and `F_bt` capture all 7 — bridge needed for full coverage.

**ASAP7/yosys at N=24:**
- `B_bt` captures 8/8 (100%) — bridge + two_burst covers the full front.

**Nangate45/abc_dch at N=24:**
- `B__t` captures 5/11 (45%) — burst-only is surprisingly competitive.
- `F_bt` captures all 11 — full mode + bridge needed for complete coverage.
- `FObt` captures 10/11 — odd_gap full is nearly complete.

**Nangate45/yosys at N=24:**
- `B_bt` captures 7/7 (100%) — same as asap7/yosys.

**Yosys works at N=24** with the tmp-dir cleanup fix (223 GB /tmp accumulation resolved).

## `tail_jump`

Registered name: `tail_jump`

Parameters:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `max_extra` | `int` | `3` | Maximum number of short cells added to ripple. |
| `max_span` | `int` | `2` | Maximum span of each added cell. |

## `tail_fanout`

Registered name: `tail_fanout`

Generalization of the tail construction to an **explicit honest fan-out
bound**.  Enumerates ripple + up to `max_extra` extra cells of span
`<= max_span` and keeps only matrices that are zero-deficient **and** whose
operation-graph fan-out (`max_fanout`, including primary-input diagonals) is
`<= max_fanout`.  Unlike the other tail generators, where a small fan-out is a
side effect of the enumeration, here the bound is enforced against the final
`CellMap`.

Higher fan-out admits shallower circuits, so increasing `max_fanout` extends
the covered depth range toward the Fibonacci bound `d_min` (measured,
`max_extra=4`, `max_span=3`):

| N (`d_min`) | k=1 | k=2 | k=3 | k=4 |
|-------------|-----|-----|-----|-----|
| 8 (4)       | 7   | 4   | 4   | 4   |
| 12 (4)      | 11  | 6   | 5   | 4   |
| 16 (5)      | 15  | 9   | 7   | 6   |

Cells are minimum depth reached; the upper end is always `N-1` (ripple).

Parameters:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `max_fanout` | `int` | `3` | Honest operation-graph fan-out bound (1 = ripple only). |
| `max_extra` | `int` | `4` | Maximum number of cells added to ripple. |
| `max_span` | `int` | `3` | Maximum span of each added cell. |

Complexity is the same order as `tail_jump`: `O(N^(max_extra+2))`; practical
for small/medium `N` with modest `max_extra`.

## Properties

| Property | Value |
|----------|-------|
| N range | `N >= 2` (all three generators) |
| Points per `N` | multiple (`tail_burst`/`tail_jump`/`tail_fanout`) |
| Standard depth range | high-delay tail, up to `N - 1`; `tail_fanout` extends down toward `d_min` as `max_fanout` grows |
| Zero-deficient? | Yes (only ZD matrices are kept) |
| Fan-out | `tail_burst`: 2 (honest); `tail_jump`: up to 3 in practice; `tail_fanout`: `<= max_fanout`, enforced |

## Implementation notes

- Both generators start from the ripple matrix and add cells.
- `legalize_completion` fills cascade dependencies, then `valid_cascade` and
  the ZD invariant filter out invalid matrices.
- Duplicate matrices are removed via `CellMap` hashing.

## See also

- `docs/algorithms/tbkp.md` — TBKP covers the same structural ZD curve but
  uses a deterministic BK-pruning walk.
- `docs/algorithms/lin-shih.md` — another depth-size optimal family that
  overlaps with the tail region.
