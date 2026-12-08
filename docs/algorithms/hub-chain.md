# Hub-net generator

> Scope: heuristic low-delay networks inspired by PrefixGPT delay-reward mapped Pareto points.

## Idea

The hub-net generator places a small set of "hub" columns in the prefix matrix. Every row connects to column 0, the first hub, and (depending on the mode) the nearest hub below it, all hubs below it, or a short chain of rows between two neighbouring hubs.  The pattern was observed in delay-optimised PrefixGPT sweeps and provides a simple way to generate low-delay networks with irregular but controlled fanout.

## Generators

| Name | Description |
|------|-------------|
| `hub_net` | Single network for a given hub set and mode. |
| `hub_net_sweep` | Family obtained by sweeping hub counts and modes. |

## Parameters

### `hub_net`

| Parameter | Default | Description |
|-----------|---------|-------------|
| `hubs` | geometric (`step = max(2, n // 8)`) | Explicit list of hub column indices. |
| `mode` | `"nearest"` | `"nearest"`, `"all"`, or `"segment"`. |

### `hub_net_sweep`

| Parameter | Default | Description |
|-----------|---------|-------------|
| `hub_counts` | `[2, 3, 4, 6, 8]` | Number of hubs to try. |
| `modes` | `["nearest", "all", "segment"]` | Modes to try. |

The historical `hub_chain` variant corresponds to `hub_net_sweep` with
`hub_counts=[2, 3, 4, 5, 6, 8, 10, 12, 16]` and
`modes=["nearest", "all", "segment"]`. |

## Modes

- `"nearest"`: each row connects to column 0, the first hub, and the nearest hub below it.
- `"all"`: each row connects to column 0 and all hubs below it.
- `"segment"`: hub rows connect to column 0 and the first hub; rows between hubs additionally chain to the previous row when it lies between the same two hubs.

## Properties

| Property | Value |
|----------|-------|
| N range | `n >= 2` |
| Points per `n` | 1 (`hub_net_sweep` gives many) |
| Depth range | From near `⌈log₂ n⌉` up to `O(log n)` |
| Zero-deficient? | Not guaranteed |
| Size | Depends on hub count and mode |
| Complexity | `O(n · k)` for `k` hubs |
| Fan-out | Can be high at hub columns, especially in `"all"` mode |

## Implementation notes

- Column 0 and the diagonal are always present.
- `legalize_completion` fills any missing cascade dependencies after the hub wiring is placed.
- `hub_net_sweep` deduplicates results by `CellMap` hash.

## Relationship to other methods

- Similar in spirit to `sparse_sklansky` and `segmented`: a heuristic structural family that does not guarantee ZD.
- Hub columns act like a coarse global broadcast tree, while `segmented` uses contiguous blocks and `sparse_sklansky` uses greedy cell removal.
