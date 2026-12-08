# Roy — exact prefix synthesis by bottom-up enumeration

> Scope: exact/strongly-pruned point solver for small widths.

## Paper

Debasri Roy, S. Choudhury, S. Puri, and P. Pan,
**"Towards Optimal Performance-area Trade-off in Adders by Synthesis of Parallel Prefix Structures"**,  
*IEEE Trans. Comput.-Aided Des. Integr. Circuits Syst.*, 2014 (also DAC 2013).

## Idea

Build prefix graphs incrementally from width 1 to `n`. At each width, enumerate all valid extensions of the surviving candidates, and keep only those whose cell count is within `delta` of the current minimum. Branches exceeding the target depth are pruned immediately.

The `delta` window (default 3) is the paper's dynamic-size pruning heuristic; it makes the search practical while usually retaining the optimal solution.

## Properties

| Property | Value |
|----------|-------|
| N range | `n >= 1`; practical for `n <= 8` full front, single points up to `n ≈ 10–12` |
| Points per `n` | 1 per requested `depth` |
| Standard depth range | `⌈log₂ n⌉ <= D <= n − 1` |
| Zero-deficient? | The returned circuit is the smallest found within `delta`; often ZD, but not guaranteed if `delta` prunes the true optimum |
| Complexity | exponential; controlled by `delta` |
| Fan-out | 2 |

## API

Registered name: `roy`

```python
from prefixgen.gen.registry import get

gen = get("roy")
result = gen.generate(8, depth=4)[0]
```

Parameters:
- `depth`: target standard depth. Defaults to `⌈log₂ n⌉`.
- `delta`: pruning window (default 3).

## Implementation notes

- Internal sparse representation: bitmask `masks` per row plus a dict of cell levels.
- `_enumerate_extensions` performs DFS over valid predecessor sets for the next row.
- The final matrix is reconstructed only once for the best candidate.

## Relationship to other methods

- Roy is an exact/strongly-pruned point solver for small `n`.
- For `n > 12` use analytical constructions (Zhu, Snir, LYD, Lin-Shih, etc.).
