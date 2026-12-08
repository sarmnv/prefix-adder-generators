# Lin-DP — size-optimal depth-constrained prefix circuits

> Scope: Lin et al. (DAC 2024) exact DP for `P1(N, D)`; self-contained solver, no external dependencies.

## Paper

Shiju Lin, Bin Jiang, Wai-Shing Sheng, Evangeline F. Y. Young,
**"Size-Optimized Depth-Constrained Large Parallel Prefix Circuits"**,  
*Proc. ACM/IEEE Design Automation Conference (DAC)*, 2024.

## Idea

Lin et al. solve **Problem P1(N, D)**: for a fixed width `N` and standard depth `D`, build a prefix circuit of minimum size.

Key ideas:
- Introduce auxiliary problem **AP1(n, d, [p₀,…,pₘ])**:
  - `m` fully-connected inputs with strictly decreasing depths `p₀ > p₁ > … > pₘ ≥ d`;
  - add the minimum number of cells to compute `x_{m+1,m+n}` at depth `d` and all `x_{1,t}` (`t ∈ [m+1, m+n-1]`) at depth `p₀`.
- **Divide-and-conquer**: choose split point `i` and index `j`, then recurse on left and right subproblems.
- **Dynamic programming** with memoisation on state `(n, d, tuple(p))`.
- The algorithm minimises size under a depth bound; it does **not** require zero-deficiency and may return non-ZD circuits when that gives smaller size.

## Properties

| Property | Value |
|----------|-------|
| N range | `n >= 2` |
| Points per `n` | 1 by default (single `depth`); front sweep via `front=True` |
| Standard depth range | `⌈log₂ n⌉ <= D <= n − 1` |
| Zero-deficient? | Not required; size-optimal under depth bound, may be non-ZD |
| Complexity | `O(N⁴ log N)` time, `O(N³)` memory for `D ≤ 2·⌈log₂ N⌉`; faster near minimum depth |
| Fan-out | Unbounded |

## API

Registered name: `lin_dp`

```python
from prefixgen.gen.registry import get

gen = get("lin_dp")

# Single depth
results = gen.generate(32, depth=7)

# Front up to n // 4 (default limit for performance)
results = gen.generate(32, front=True)

# Front with custom upper bound
results = gen.generate(32, front=True, max_depth=12)
```

Depth is always in **standard literature notation** (operator levels, input level not counted). The generator exposes only standard depth on input and output.

## Verification

Values match Table 1 of the paper:

| N | standard depth | paper size (Table 1) | our size | ZD? |
|---|----------------|----------------------|----------|-----|
| 32 | 6 | 56 | 56 | yes |
| 64 | 7 | 125 | 125 | no |
| 64 | 8 | 118 | 118 | yes |
| 128 | 8 | 272 | 272 | no |
| 128 | 9 | 245 | 245 | yes |

## Implementation notes

- `LinSolver` implements the DP for AP1 / P1.
- `depth_xjm`, `valid_j`, `enumerate_j` encode the fully-connected subproblem constraints.
- `_reconstruct_global` rebuilds the circuit in **global** bit indices so that cells from different subproblems do not duplicate or disappear.
- `lin_to_cellmap` converts paper cells `x_{a,b}` to `CellMap` entries `M[b-1, a-1] = 1`.
- The refactored generator is self-contained; it does **not** import from `final_verification/`.

## Performance

Typical single-point runtimes on Python 3.12 (one core):

| N | depth | time | cache states |
|---|-------|------|--------------|
| 16 | 4–15 | ≈ 0.1–0.7 s | up to 131k |
| 32 | 5–11 | ≈ 0.02–0.8 s | up to 90k |
| 64 | 6–13 | ≈ 0.1–37 s | up to 2M |
| 128 | 8 | ≈ 2 s | 62k |

For this reason `front=True` defaults to `max_depth = n // 4`.

## Relationship to other methods

- Lin-DP is **size-optimal** for the given depth bound, so it dominates or matches every other generator at every depth it can solve.
- For small `N` (16, 24) it coincides with `knee` / `gap2` / Zhu.
- For `N ≥ 32` it sometimes improves the knee-zone by 1–5 cells over `knee`.
- Unlike Zhu, it does not target the Fibonacci minimum depth specifically; it solves the more general `P1(N, D)`.
