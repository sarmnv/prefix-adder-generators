"""Matrix helpers for prefix networks."""

from __future__ import annotations

from typing import Dict, Tuple

import numpy as np


def generate_base_matrix(n: int) -> np.ndarray:
    """Return an NxN identity matrix with column 0 set to 1."""
    M = np.eye(n, dtype=np.uint8)
    M[:, 0] = 1
    return M


def legalize_completion(cell_map: np.ndarray) -> np.ndarray:
    """Fill in cascade dependencies so that every cell has its required inputs.

    For each row x, scan source columns from right to left. When a source y is
    found, ensure that the cell at (last_y - 1, y) exists, where last_y is the
    previous source column (or x itself for the first source).
    """
    M = cell_map.copy()
    n = len(M)
    for x in range(n - 1, 0, -1):
        last_y = x
        for y in range(x - 1, -1, -1):
            if M[x, y] == 1:
                M[last_y - 1, y] = 1
                last_y = y
    return M


def update_level_map(cell_map: np.ndarray) -> np.ndarray:
    """Compute the level map for a valid lower-triangular prefix matrix.

    Levels are 1-based: primary inputs are at level 1.
    """
    n = len(cell_map)
    levels = np.zeros((n, n), dtype=int)
    levels[0, 0] = 1
    for x in range(1, n):
        levels[x, x] = 1
        last_y = x
        srcs = np.where(cell_map[x, :x] == 1)[0]
        for y in reversed(srcs):
            levels[x, y] = max(levels[x, last_y], levels[last_y - 1, y]) + 1
            last_y = y
    return levels


def valid_cascade(cell_map: np.ndarray) -> bool:
    """Check that every cell's cascade dependency exists.

    For each cell M[i, j] (j != 0), verify that M[last_y - 1, j] == 1,
    where last_y is the previous cell in row i (or i itself if first).
    """
    n = len(cell_map)
    for i in range(n - 1, 0, -1):
        last_y = i
        srcs = np.where(cell_map[i, :i] == 1)[0]
        for j in reversed(srcs):
            if j != 0 and cell_map[last_y - 1, j] == 0:
                return False
            last_y = j
    return True


def compute_fanouts(cell_map: np.ndarray) -> Dict[Tuple[int, int], int]:
    """Return the operation-graph fanout for each node ``(x, y)``.

    Each cell reads two inputs (see the Verilog emission loop): the cell to its
    left in the same row and the cascade cell below it.  Diagonal entries are
    primary inputs and are counted like any other consumed node.
    """
    n = len(cell_map)
    fanout: Dict[Tuple[int, int], int] = {(x, y): 0 for x in range(n) for y in range(x + 1)}

    def _inc(x: int, y: int) -> None:
        key = (x, y)
        fanout[key] = fanout.get(key, 0) + 1

    for x in range(1, n):
        last_y = x
        srcs = np.where(cell_map[x, :x] == 1)[0]
        for y in reversed(srcs):
            _inc(x, last_y)
            _inc(last_y - 1, y)
            last_y = y

    return fanout


def fanout_matrix(cell_map: np.ndarray) -> np.ndarray:
    """Return an NxN matrix with the fanout count of each cell."""
    n = len(cell_map)
    fanout = np.zeros((n, n), dtype=int)
    counts = compute_fanouts(cell_map)
    for (x, y), count in counts.items():
        fanout[x, y] = count
    return fanout


def max_fanout(cell_map: np.ndarray) -> int:
    """Return the maximum fanout of any cell."""
    counts = compute_fanouts(cell_map)
    return max(counts.values()) if counts else 0


def fanout_histogram(cell_map: np.ndarray) -> Dict[int, int]:
    """Return the fanout distribution over all nodes of the operation graph.

    Keys are fanout values, values are the number of nodes with that fanout.
    Nodes are the diagonal entries (primary inputs, level 0 in the paper model)
    plus the off-diagonal cells, matching the ``max_fanout`` definition used
    throughout prefixgen.  Fanout-0 nodes are graph outputs not consumed inside
    the prefix graph (e.g. the final carry-out) and appear under key 0.
    """
    counts = compute_fanouts(cell_map)
    hist: Dict[int, int] = {}
    n = len(cell_map)
    nodes = [(x, x) for x in range(n)]
    nodes += [(x, y) for x in range(1, n) for y in range(x) if cell_map[x, y]]
    for node in nodes:
        count = counts.get(node, 0)
        hist[count] = hist.get(count, 0) + 1
    return dict(sorted(hist.items()))


def cells_per_column(cell_map: np.ndarray) -> Tuple[int, ...]:
    """Number of off-diagonal cells per column, indexed by column.

    Column ``y`` holds the cells combining prefixes that end at bit ``y``
    (cell ``(x, y)`` covers the range ``y..x``).  Column 0 is the output
    column: by the CellMap convention every row ``x >= 1`` ends with a cell
    at ``(x, 0)``, so it always holds exactly ``n - 1`` cells and is excluded
    from the tuple (including it would degenerate every metric to ``n - 1``).
    Dense remaining columns mean many prefix operators competing for the
    same bit slice — the analogue of Zimmermann's ``#max`` bound and a proxy
    for local wiring congestion / layout irregularity.
    """
    n = len(cell_map)
    return tuple(
        int(sum(1 for x in range(y + 1, n) if cell_map[x, y]))
        for y in range(1, n)
    )


def max_cells_per_column(cell_map: np.ndarray) -> int:
    """Maximum number of off-diagonal cells in any non-output column.

    See :func:`cells_per_column` for the column model and the exclusion of
    the output column 0.
    """
    counts = cells_per_column(cell_map)
    return max(counts) if counts else 0


def _buffer_tree_nodes(leaves: int, max_outdegree: int) -> int:
    """Buffer cells needed so that a source node driving ``leaves`` sinks
    has fan-out <= ``max_outdegree`` on every net, buffers included.

    The source node acts as the tree root (it is not a buffer).  A full
    ``t``-ary tree with ``i`` internal nodes has ``(t - 1) * i + 1`` leaves;
    with the root given, buffers = ``ceil((leaves - 1) / (t - 1)) - 1``,
    i.e. zero for ``leaves <= t``.
    """
    if max_outdegree < 2:
        raise ValueError("max_outdegree must be >= 2")
    if leaves <= max_outdegree:
        return 0
    return -(-(leaves - 1) // (max_outdegree - 1)) - 1


def _buffer_tree_extra_levels(leaves: int, max_outdegree: int) -> int:
    """Extra logic levels a buffer tree adds below a node driving ``leaves``
    sinks (the direct source->sink edge is already counted in the level map,
    so only levels beyond the first count)."""
    if leaves <= max_outdegree:
        return 0
    if max_outdegree < 2:
        raise ValueError("max_outdegree must be >= 2")
    height, capacity = 1, max_outdegree
    while capacity < leaves:
        capacity *= max_outdegree
        height += 1
    return height - 1


def estimated_buffer_cells(cell_map: np.ndarray, target_fanout: int = 2) -> int:
    """Estimate duplication (buffer) cells needed to bound every net fan-out.

    For each node with fanout ``f > target_fanout`` assume a balanced buffer
    tree in which buffer outputs also respect the bound (duplication-node
    model, cf. docs/dev/fanout-duplication-model.md).  Returns the total
    number of inserted buffer cells over all nodes.
    """
    if target_fanout < 2:
        raise ValueError("target_fanout must be >= 2")
    return sum(
        _buffer_tree_nodes(c, target_fanout)
        for c in compute_fanouts(cell_map).values()
    )


def buffered_depth(cell_map: np.ndarray, target_fanout: int = 2) -> int:
    """Depth after inserting balanced repeater trees for high-fanout nets.

    A node with fanout ``f > target_fanout`` pushes its sinks down by the
    extra levels of its buffer tree (the direct edge is already counted by
    ``update_level_map``).  Levels follow its convention (primary inputs at
    level 1, i.e. the returned depth includes the input level).
    """
    if target_fanout < 2:
        raise ValueError("target_fanout must be >= 2")
    levels = update_level_map(cell_map)
    counts = compute_fanouts(cell_map)
    depth = int(levels.max())
    for (x, y), count in counts.items():
        extra = _buffer_tree_extra_levels(count, target_fanout)
        if extra:
            depth = max(depth, int(levels[x, y]) + 1 + extra)
    return depth


def compute_spans(cell_map: np.ndarray) -> Dict[Tuple[int, int], int]:
    """Return the horizontal span (in column units) of each cell ``(x, y)``.

    A cell reads the cell to its left in the same row (column ``last_y``) and
    the cascade cell below it (row ``last_y - 1``).  Its horizontal connection
    runs from column ``last_y`` to column ``y``, so the span is ``last_y - y``.
    Spans are a structural proxy for wiring length / wiring tracks (Harris,
    "A taxonomy of parallel prefix networks", 2003): wider spans mean longer
    horizontal routes and more routing pressure.

    Note: per row the spans telescope (``x - y_k + y_k - y_{k-1} + ... + y_2
    - y_1 = x - y_1 = x``, since column 0 always holds a cell), so the *sum*
    of all spans is the constant ``n(n-1)/2`` for every network of size n.
    Use per-level or maximum aggregates to discriminate between networks.
    """
    n = len(cell_map)
    spans: Dict[Tuple[int, int], int] = {}
    for x in range(1, n):
        last_y = x
        srcs = np.where(cell_map[x, :x] == 1)[0]
        for y in reversed(srcs):
            spans[(x, y)] = int(last_y - y)
            last_y = y
    return spans


def max_span(cell_map: np.ndarray) -> int:
    """Return the maximum horizontal span of any cell (0 when there are no cells)."""
    spans = compute_spans(cell_map)
    return max(spans.values()) if spans else 0


def level_max_spans(cell_map: np.ndarray) -> Tuple[int, ...]:
    """Return the maximum cell span per level, indexed by level - 1.

    Primary inputs live at level 1 and have no cells, so entry 0 is always 0.
    """
    levels = update_level_map(cell_map)
    spans = compute_spans(cell_map)
    depth = int(levels.max())
    per_level = [0] * depth
    for (x, y), span in spans.items():
        level = levels[x, y] - 1
        if span > per_level[level]:
            per_level[level] = span
    return tuple(per_level)
