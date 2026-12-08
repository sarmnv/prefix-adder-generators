"""Canonical DAG implementation of the Zhu-Cheng-Graham Z(d) / ZX(n, d) circuits.

This module implements the zero-deficiency constructions from
"Constructing Zero-deficiency Parallel Prefix Circuits of Minimum Depth"
(Zhu, Cheng, Graham, ACM TODAES 2006):

- ``Z(d)`` (Algorithm 3): maximum-width circuit for a given paper depth ``d``.
- ``ZX(n, d)`` (Algorithm 4): circuit of arbitrary width ``n`` and paper depth
  ``d >= d_min(n)``.

The key property of this implementation is that the paper's *overlap / wire
schedule* is realised **structurally**: connections that the paper draws as
wires (placeholders) are shared DAG nodes, not extra computation cells.  As a
consequence the topological depth of the DAG equals the paper depth ``d`` and
the cell count is exactly the zero-deficiency value ``2N - d - 2``.  The DAG
maps node-for-node onto a prefixgen ``CellMap`` (``M[a-1][b-1] = 1`` per node
``y[a:b]``), giving a valid zero-deficient ``CellMap``.

Coordinate convention (matching the paper's drawings):

- Rows are counted from the top; row 0 is the primary-input row.
- Larger row numbers are later in time (level increases downward).
- Columns are counted right-to-left; column 1 is the least significant prefix
  ``Y_1``.

Structure of ``TA^k(t)``:

- The ``T``-tree occupies rows ``0 .. t``; its root ``y[hi:lo]`` sits at row
  ``t``.
- The ``A``-tree occupies rows ``t .. t + k``; its root is the block input
  ``Y_i`` (a shared node, not a cell) at row ``t``.
- One boundary cell ``Y_{i+N} = T_root ∘ Y_i`` sits at row ``t + 1``.
- Total block depth is ``k + t``.

Between neighbouring blocks the boundary cell of the less significant block is
the input node of the next one (one shared node per boundary), which is exactly
what makes the whole ``Z(d)`` zero-deficiency.
"""
from __future__ import annotations

from collections import deque
from functools import lru_cache

Node = tuple[int, int, int]
"""Node (a, b, level): partial prefix y[a:b] (1-based inclusive) at drawing row."""

Dag = dict[Node, tuple[Node, Node]]
"""node -> (hi_child, lo_child); hi_child is the more significant operand."""


@lru_cache(maxsize=None)
def _N(k: int, t: int) -> int:
    """Width of T^k(t) / A^k(t): sum_{i=0}^k C(t, i)."""
    if k < 0 or t < 0:
        return 0
    if k == 0:
        return 1
    if k >= t:
        return 1 << t
    total = 0
    c = 1
    for i in range(k + 1):
        total += c
        c = c * (t - i) // (i + 1)
    return total


def fib(n: int) -> int:
    a, b = 1, 1
    for _ in range(n - 1):
        a, b = b, a + b
    return a


# ---------------------------------------------------------------------------
# T^k(t) tree: fan-in, root at level t
# ---------------------------------------------------------------------------


def _t_tree(
    k: int, t: int, hi: int, lo: int, dag: Dag
) -> tuple[Node, dict[int, Node]]:
    """Build T^k(t) covering columns ``lo .. hi`` (``hi`` most significant).

    The root ``y[hi:lo]`` is placed at level ``t``.  Returns ``(root, deepest)``
    where ``deepest[col]`` is the deepest ``T``-prefix node available in column
    ``col`` (its own input bit ``x_col`` if the column holds no ``T`` cell).
    """
    deepest: dict[int, Node] = {}

    def note(col: int, node: Node) -> None:
        if col not in deepest or node[2] > deepest[col][2]:
            deepest[col] = node

    def rec(kk: int, tt: int, hi_: int, lo_: int, level: int) -> Node:
        if kk == 1:
            prev = (lo_, lo_, 0)
            deepest[lo_] = prev
            for col in range(lo_ + 1, hi_ + 1):
                node = (col, lo_, col - lo_)
                dag[node] = ((col, col, 0), prev)
                note(col, node)
                prev = node
            return prev
        w = _N(kk - 1, tt - 1)
        left = rec(kk - 1, tt - 1, hi_, hi_ - w + 1, level - 1)
        if kk == tt:
            right = rec(kk - 1, kk - 1, hi_ - w, lo_, level - 1)
        else:
            right = rec(kk, tt - 1, hi_ - w, lo_, level - 1)
        root = (hi_, lo_, level)
        dag[root] = (left, right)
        note(hi_, root)
        return root

    root = rec(k, t, hi, lo, t)
    for col in range(lo, hi + 1):
        if col not in deepest:
            deepest[col] = (col, col, 0)
    return root, deepest


# ---------------------------------------------------------------------------
# A^k(t) tree: fan-out, root is the shared block input (not a cell)
# ---------------------------------------------------------------------------


def _a_tree(
    k: int,
    t: int,
    offset: int,
    ext_input: Node,
    root_level: int,
    dag: Dag,
    deepest: dict[int, Node],
    cells: dict[int, Node],
) -> None:
    """Build the A^k(t) fan-out tree per Figure 7(b).

    ``offset`` is the block input column ``i``.  ``ext_input`` is the block
    input node ``Y_i`` sitting at ``root_level`` (= ``t``).  Each A-cell at
    Figure-7(b) column ``c`` becomes a node ``(offset + c - 1, 1, level)`` that
    combines the deepest ``T``-prefix of its own column with its A-tree parent.
    Produces outputs at columns ``offset + 1 .. offset + N(k, t) - 1``; the most
    significant output is added separately as the boundary cell.
    """

    def place(kk: int, tt: int, c_fig: int, level: int, parent: Node) -> None:
        col = offset + c_fig - 1
        node = (col, 1, root_level + level - 1)
        dag[node] = (deepest[col], parent)
        cells[col] = node
        ck, ct, cc = kk, tt, c_fig
        while ck > 1:
            if ck == ct:
                w = _N(ck - 1, ck - 1)
                place(ck - 1, ck - 1, cc + w, level + 1, node)
                ck, ct = ck - 1, ck - 1
            else:
                w = _N(ck, ct - 1)
                place(ck - 1, ct - 1, cc + w, level + 1, node)
                ct -= 1
        for j in range(1, ct + 1):
            col2 = offset + (cc + j) - 1
            node2 = (col2, 1, root_level + level)
            dag[node2] = (deepest[col2], node)
            cells[col2] = node2

    ck, ct, cc = k, t, 1
    while ck > 1:
        if ck == ct:
            w = _N(ck - 1, ck - 1)
            place(ck - 1, ck - 1, cc + w, 2, ext_input)
            ck, ct = ck - 1, ck - 1
        else:
            w = _N(ck, ct - 1)
            place(ck - 1, ct - 1, cc + w, 2, ext_input)
            ct -= 1
    for j in range(1, ct + 1):
        col2 = offset + (cc + j) - 1
        node2 = (col2, 1, root_level + 1)
        dag[node2] = (deepest[col2], ext_input)
        cells[col2] = node2


# ---------------------------------------------------------------------------
# TA^k(t) block
# ---------------------------------------------------------------------------


def _ta_block(
    k: int, t: int, i: int, ext_input: Node, dag: Dag, cells: dict[int, Node]
) -> Node:
    """Build TA^k(t) with input column ``i``.

    ``ext_input`` is the block input node ``Y_i`` (a cell produced by the
    previous block or the base).  Adds the boundary cell
    ``Y_{i+N} = T_root ∘ Y_i`` at level ``t + 1`` and returns it.
    """
    t_root, deepest = _t_tree(k, t, i + _N(k, t), i + 1, dag)
    _a_tree(k, t, i, ext_input, t, dag, deepest, cells)
    boundary = (i + _N(k, t), 1, t + 1)
    dag[boundary] = (t_root, ext_input)
    cells[i + _N(k, t)] = boundary
    return boundary


# ---------------------------------------------------------------------------
# Z(d)
# ---------------------------------------------------------------------------


def _blocks_of(d: int) -> list[tuple[int, int]]:
    """TA blocks of Z(d) in increasing-i concatenation order.

    ``TA^i(i)`` for ``1 <= i <= floor(d/2)`` followed by ``TA^{d-i}(i)`` for
    ``floor(d/2) < i <= d - 1``.
    """
    blocks = [(i, i) for i in range(1, d // 2 + 1)]
    blocks += [(d - i, i) for i in range(d // 2 + 1, d)]
    return blocks


def _z_d(paper_depth: int) -> tuple[Dag, list[Node]]:
    """Build Z(d) with the correct ZD cell count and topological depth ``d``."""
    d = paper_depth
    dag: Dag = {}
    cells: dict[int, Node] = {}

    # Base: Y_1 = x_1 (input, level 0); Y_2 = x_2 ∘ x_1 at level 1.
    base = (2, 1, 1)
    dag[base] = ((2, 2, 0), (1, 1, 0))
    cells[2] = base

    prev = base
    i_col = 2  # input column of the first block TA^1(1)
    for k, t in _blocks_of(d):
        prev = _ta_block(k, t, i_col, prev, dag, cells)
        i_col += _N(k, t)

    outputs = [(1, 1, 0)] + [cells[c] for c in range(2, i_col + 1)]
    return dag, outputs


# ---------------------------------------------------------------------------
# Metrics
# ---------------------------------------------------------------------------


def dag_size(dag: Dag) -> int:
    return len(dag)


def assigned_depth(dag: Dag, outputs: list[Node]) -> int:
    """Maximum assigned drawing row (paper depth)."""
    all_nodes: set[Node] = set()
    stack = list(outputs)
    while stack:
        n = stack.pop()
        if n in all_nodes:
            continue
        all_nodes.add(n)
        if n in dag:
            stack.extend(dag[n])
    return max(n[2] for n in all_nodes) if all_nodes else 0


def topological_depth(dag: Dag, outputs: list[Node]) -> int:
    """Longest path treating every edge as a computation (prefixgen style)."""
    levels = _topo_levels(dag, outputs)
    return max(levels.values()) if levels else 0


def reachable_nodes(dag: Dag, outputs: list[Node]) -> set[Node]:
    """All nodes reachable from the final outputs (inputs included)."""
    seen: set[Node] = set()
    stack = list(outputs)
    while stack:
        n = stack.pop()
        if n in seen:
            continue
        seen.add(n)
        if n in dag:
            stack.extend(dag[n])
    return seen


def _topo_levels(dag: Dag, outputs: list[Node]) -> dict[Node, int]:
    """Longest-path level for every reachable node (iterative, no recursion)."""
    reach = reachable_nodes(dag, outputs)
    children_of: dict[Node, list[Node]] = {node: [] for node in reach}
    parents_of: dict[Node, list[Node]] = {node: [] for node in reach}
    for node in reach:
        if node in dag:
            left, right = dag[node]
            children_of[node] = [left, right]
            parents_of[left].append(node)
            parents_of[right].append(node)

    remaining = {node: len(children) for node, children in children_of.items()}
    queue: deque[Node] = deque(node for node in reach if remaining[node] == 0)
    levels: dict[Node, int] = {node: node[2] for node in queue}

    while queue:
        node = queue.popleft()
        for parent in parents_of[node]:
            remaining[parent] -= 1
            if remaining[parent] == 0:
                left, right = children_of[parent]
                levels[parent] = 1 + max(levels[left], levels[right])
                queue.append(parent)

    return levels


# ---------------------------------------------------------------------------
# Algorithm 4: ZX(n, d) for arbitrary width/depth pairs
# ---------------------------------------------------------------------------


@lru_cache(maxsize=None)
def max_zd_width(paper_depth: int) -> int:
    """Maximum width achievable at paper depth ``paper_depth``: N_Z(d) = F(d+3)-1."""
    return fib(paper_depth + 3) - 1


@lru_cache(maxsize=None)
def min_zd_depth(n: int) -> int:
    """Minimum paper depth for an n-input zero-deficiency prefix circuit.

    Theorem 4.1: d_min(n) = min{t : F(t) >= n + 1} - 3.
    """
    if n <= 1:
        return 0
    target = n + 1
    t = 1
    a, b = 1, 1
    while b < target:
        a, b = b, a + b
        t += 1
    # At exit b = F(t+1) >= target and F(t) < target, so min{t:F(t)>=target} = t+1.
    return t - 2


def _find_t0(n: int, d: int) -> int:
    """Find the serial depth t0 from Algorithm 4.

    We need (n - t0, d - t0) to lie on the d_min curve, i.e.
    ``d - t0 == d_min(n - t0)``.  Algorithm 4 says "Find t0" without
    specifying which one when several choices exist; the largest feasible
    t0 is preferred here because it shortens (or eliminates) the truncation
    of ``Z(d - t0)`` and avoids the paper's unformalised *small
    adjustments* in many cases.
    """
    for t0 in range(d, -1, -1):
        n_sub = n - t0
        d_sub = d - t0
        if n_sub < 1 or d_sub < 0:
            continue
        if n_sub == 1:
            if d_sub == 0:
                return t0
            continue
        if d_sub == min_zd_depth(n_sub):
            return t0
    raise ValueError(
        f"No feasible t0 for (n={n}, d={d}); need d >= d_min(n)={min_zd_depth(n)}"
    )


def _truncate_dag(
    dag: Dag, outputs: list[Node], new_width: int
) -> tuple[Dag, list[Node]]:
    """Keep only the ``new_width`` least significant outputs and reachable nodes."""
    new_outputs = outputs[:new_width]
    reach = reachable_nodes(dag, new_outputs)
    new_dag = {k: v for k, v in dag.items() if k in reach}
    return new_dag, new_outputs


def _exact_adjust(
    dag: Dag, outputs: list[Node], paper_depth: int
) -> tuple[Dag, list[Node]]:
    """Post-process a truncated ``ZX(n, d)`` DAG to restore the ZD invariant.

    Algorithm 4 truncates ``Z(d - t0)`` to width ``n - t0`` and appends a serial
    chain.  At some width/depth pairs the truncation leaves the most significant
    output(s) below the level required to reach ``paper_depth`` at the MSB, or it
    keeps a redundant boundary cell.  This routine repairs those cases by
    rewriting an output ``y[i:1]`` as ``y[i:k] ∘ y[k-1:1]`` using existing nodes,
    deleting the now-redundant old output node, and pruning unreachable nodes.
    """
    n = len(outputs)

    while True:
        levels = _topo_levels(dag, outputs)
        interval_map: dict[tuple[int, int], Node] = {
            (node[0], node[1]): node for node in levels
        }
        changed = False
        # Walk from the MSB back to Y_2; later outputs must already be deep
        # enough, so fixing an earlier output cannot break them.
        for idx in range(n - 1, 0, -1):
            i = idx + 1
            target = paper_depth - (n - i)
            old = outputs[idx]
            cur = levels[old]
            if cur >= target:
                continue
            best: tuple[int, Node, Node] | None = None
            # Find a decomposition y[i:1] = y[i:k] ∘ y[k-1:1] that is deep enough
            # but does not exceed the requested paper depth.
            for k in range(2, i + 1):
                hi = interval_map.get((i, k))
                lo = interval_map.get((k - 1, 1))
                if hi is None or lo is None:
                    continue
                if hi is old or lo is old:
                    continue
                new_level = 1 + max(levels[hi], levels[lo])
                if new_level > paper_depth:
                    continue
                if new_level >= target:
                    if best is None or new_level < best[0]:
                        best = (new_level, hi, lo)
                        if new_level == target:
                            break
            if best is None:
                continue
            new_level, hi, lo = best
            new: Node = (i, 1, new_level)
            new_dag: Dag = {}
            for node, (left, right) in dag.items():
                if node is old:
                    continue
                if left is old:
                    left = new
                if right is old:
                    right = new
                new_dag[node] = (left, right)
            new_dag[new] = (hi, lo)
            dag.clear()
            dag.update(new_dag)
            outputs[idx] = new
            # Prune anything that became unreachable; this keeps the cell count
            # at the ZD target when the rewritten output made one node redundant.
            reach = reachable_nodes(dag, outputs)
            for node in list(dag.keys()):
                if node not in reach:
                    del dag[node]
            changed = True
            break
        if not changed:
            break
    return dag, outputs


def build_zx(n: int, paper_depth: int) -> tuple[Dag, list[Node]]:
    """Build ZX(n, d) using Algorithm 4.

    Returns a functionally correct prefix DAG of width ``n`` and paper depth
    ``paper_depth``.  If ``paper_depth < d_min(n)`` a ``ValueError`` is raised.

    The implementation applies the paper's Algorithm 4 literally and then runs
    a local post-processing step (``_exact_adjust``) that repairs the small
    number of cases where truncation leaves the MSB too shallow or keeps a
    redundant boundary cell.  The returned DAG is exact zero-deficiency for all
    tested feasible ``(n, d)`` pairs.
    """
    if paper_depth < min_zd_depth(n):
        raise ValueError(
            f"ZX({n}, {paper_depth}) is infeasible: minimum ZD depth is "
            f"{min_zd_depth(n)}"
        )
    if paper_depth > n - 1:
        raise ValueError(
            f"ZX({n}, {paper_depth}) is infeasible: maximum depth for an "
            f"n-input prefix network is {n - 1} (ripple carry)"
        )

    t0 = _find_t0(n, paper_depth)
    n_sub = n - t0
    d_sub = paper_depth - t0

    dag, outputs = _z_d(d_sub)

    # Degenerate / full-width cases.
    if n_sub <= 1:
        # Whole circuit is a serial prefix chain of length n - 1.
        dag = {}
        outputs = [(1, 1, 0)]
        prev = outputs[0]
        for j in range(2, n + 1):
            node = (j, 1, j - 1)
            dag[node] = ((j, j, 0), prev)
            outputs.append(node)
            prev = node
        return dag, outputs

    # Truncate Z(d_sub) to width n_sub (keep reachable nodes).
    if n_sub < len(outputs):
        dag, outputs = _truncate_dag(dag, outputs, n_sub)

    # Append a t0-input serial prefix chain at levels d_sub+1 .. d_sub+t0.
    prev = outputs[-1]
    for j in range(1, t0 + 1):
        idx = n_sub + j
        node = (idx, 1, d_sub + j)
        dag[node] = ((idx, idx, 0), prev)
        outputs.append(node)
        prev = node

    # Repair the handful of cases where the raw Algorithm 4 construction is not
    # yet zero-deficiency (MSB too shallow or a redundant boundary cell).
    dag, outputs = _exact_adjust(dag, outputs, paper_depth)

    return dag, outputs


# Public aliases for a cleaner API.
build_z_d = _z_d


def verify_z_d(paper_depth: int) -> tuple[int, int, int, bool]:
    """Return (width, paper_depth, size, is_zd) for Z(paper_depth).

    ``is_zd`` requires both the exact ZD cell count ``2N - d - 2`` and a
    topological depth equal to the paper depth ``d``.
    """
    dag, outputs = _z_d(paper_depth)
    width = len(outputs)
    size = dag_size(dag)
    depth_ok = topological_depth(dag, outputs) == paper_depth
    is_zd = (size + paper_depth == 2 * width - 2) and depth_ok
    return width, paper_depth, size, is_zd


def verify_zx(n: int, paper_depth: int) -> tuple[int, int, int, int, bool]:
    """Return (width, paper_depth, size, expected_size, is_zd) for ZX(n, paper_depth)."""
    dag, outputs = build_zx(n, paper_depth)
    width = len(outputs)
    size = dag_size(dag)
    exp_size = 2 * width - paper_depth - 2
    depth_ok = topological_depth(dag, outputs) == paper_depth
    return width, paper_depth, size, exp_size, (size == exp_size) and depth_ok


def main() -> None:
    print("Zhu Z(d) diagnostics (canonical structural implementation)")
    print("=" * 64)
    print(f"{'d':>3} {'width':>6} {'exp':>6} {'size':>6} {'exp_s':>6} "
          f"{'paper_d':>8} {'topo_d':>7} {'ZD':>4}")
    print("-" * 64)
    for d in range(1, 13):
        dag, outputs = _z_d(d)
        width = len(outputs)
        exp_w = fib(d + 3) - 1
        size = dag_size(dag)
        exp_s = 2 * width - 2 - d
        paper_d = assigned_depth(dag, outputs)
        topo_d = topological_depth(dag, outputs)
        zd = (size == exp_s) and (topo_d == d)
        print(
            f"{d:>3} {width:>6} {exp_w:>6} {size:>6} {exp_s:>6} "
            f"{paper_d:>8} {topo_d:>7} {'YES' if zd else 'no':>4}"
        )


if __name__ == "__main__":
    main()
