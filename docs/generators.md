# Generator catalogue

All generators implement the same interface: `generate(n, **params)` returns a list of `GeneratorResult` objects containing a `CellMap`, the generator name, and parameters. Use `prefixgen --list-generators` for the exact names available in the installed version.

## Classical parametric families

| Name | Description |
|------|-------------|
| `ripple` | Minimum-cell serial prefix chain. |
| `ripple_tree` | Alternative nearest-neighbour tree. |
| `brent_kung` | Balanced low-fan-out construction. |
| `sklansky` | Minimum-depth, high-fan-out construction. |
| `kogge_stone` | Dense low-depth construction. |
| `knowles_s{s}` | Knowles variants for `s` in 1, 2, 3, 4, 8, 12, 16, 24. |
| `ladner_fischer_{k}` | Ladner–Fischer variants for `k = 1..6`. |
| `han_carlson_{k}` | Han–Carlson variants for `k = 1..7`. |

See [classical families](algorithms/classical.md).

## Literature-based analytical families

| Name | Description |
|------|-------------|
| `snir` | Snir construction and its depth sweep. |
| `zhu` | Zhu–Cheng–Graham zero-deficient constructions. |
| `lin_dp` | Depth-constrained dynamic programming. |
| `lin_shih` | Direct Lin–Shih construction. |
| `lin_shih_walk` | Serial-composition walk from a persistent ZD base. |
| `lyd` | Lakshmivarahan–Yang–Dhall construction. |
| `roy` | Exact small-width solver. |
| `sheeran_parberry` | Fan-out-bounded full ZD front. |
| `c2`, `h4`, `we4` | Fan-out-bounded depth–size constructions. |
| `zimmermann` | Compression/expansion construction. |

`lin_shih` and `zimmermann` require a target standard depth. Width restrictions apply to several analytical families: `h4` requires `N >= 15`, `we4` requires `N >= 21`, `lyd` requires `N >= 9`, and the default Lin–Shih walk base requires `N >= 12`. The linked algorithm notes document these constraints and family-specific parameters.

## Walks, tails, and experimental families

| Name | Description |
|------|-------------|
| `truncated_bk_pruned` | Pruned Brent–Kung seed followed by a deterministic ZD walk. |
| `generalized_tbk_walk` | Chain-bottom walk with configurable seeds and removal orders. |
| `gtbk_lin` | Generalized walk seeded by Lin–DP networks. |
| `tail_burst` | Ripple-based suffix bursts and local jumps. |
| `tail_jump` | Sparse ripple modifications with bounded jumps. |
| `tail_fanout` | Tail construction with explicit fan-out control. |
| `span_bounded` | Pruning of dense seeds to a target depth. |
| `segmented` | Segmented compositions of parametric blocks. |
| `sparse_sklansky`, `sparse_reinforced` | Heuristic sparse low-depth families and sweeps. |
| `hub_net`, `hub_net_sweep` | Hub-based low-depth families. |

Algorithm notes for the main walk and tail families are in [GTBK](algorithms/gtbk.md), [TBKP](algorithms/tbkp.md), and [tail](algorithms/tail.md).

## Aggregate generators

- `analytical_front` combines a configurable set of generators.
- `complete_front` combines the classical parametric generators.

For most scripts it is simpler to call the desired generators directly and pass their combined results to `build_pareto_front`.
