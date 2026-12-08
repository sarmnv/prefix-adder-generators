"""Zimmermann 1996 non-heuristic synthesis of parallel-prefix adders.

Reimplementation of the compress/expand algorithm from:

    R. Zimmermann, "Non-Heuristic Optimization and Synthesis of Parallel-Prefix
    Adders", Proc. Int. Workshop on Logic and Architecture Synthesis (IWLAS'96),
    Grenoble, France, Dec. 1996, pp. 123-132.

The same algorithm is described in Section 6.4 of Zimmermann's dissertation
*Binary Adder Architectures for Cell-Based VLSI and their Synthesis*
(Diss. ETH No. 12480, 1997).
"""
from __future__ import annotations

import math
import sys
from typing import Sequence, cast

import numpy as np

from prefixgen.core.cell_map import legalize_completion, update_level_map
from prefixgen.core.types import CellMap, GeneratorResult
from prefixgen.gen.base import Generator


class PrefixGraph:
    """Grid-based prefix graph used by Zimmermann's compress/expand algorithm.

    Coordinates follow the paper/applet convention:
    - column ``i`` in ``[0, n-1]``, 0 = LSB.
    - row ``r`` in ``[0, ...]``, 0 = inputs (top), depth increases downward.
    - ``node[i][r]`` is the *remote* predecessor column of the black node
      at ``(i, r)``, or ``-1`` if the cell is white.

    The local predecessor of a node is always in the same column ``i`` at
    row ``r-1`` (input ``x_i`` if ``r-1 == 0`` and no node sits there).
    """

    def __init__(
        self,
        n: int,
        rmin: Sequence[int] | None = None,
        rmax: Sequence[int] | None = None,
        max_nodes_per_column: int = 0,
        max_nodes_per_row: int = 0,
    ) -> None:
        self.n = n
        self.max_nodes_per_column = max_nodes_per_column
        self.max_nodes_per_row = max_nodes_per_row

        # Height is n for serial prefix (depth n-1) plus a safety margin.
        self.height = max(n, max(rmax) + 2 if rmax else n) + 2

        self.node = np.full((n, self.height), -1, dtype=np.int32)
        self.rnob = np.zeros(n, dtype=np.int32)  # black nodes per column
        self.rnol = np.zeros(self.height, dtype=np.int32)  # black nodes per row
        self.rlen = np.zeros(n, dtype=np.int32)  # bottommost occupied row

        if rmin is None:
            self.rmin = np.zeros(n, dtype=np.int32)
        else:
            self.rmin = np.asarray(rmin, dtype=np.int32)
            if len(self.rmin) != n:
                raise ValueError("rmin length must equal n")

        if rmax is None:
            self.rmax = np.full(n, self.height - 1, dtype=np.int32)
        else:
            self.rmax = np.asarray(rmax, dtype=np.int32)
            if len(self.rmax) != n:
                raise ValueError("rmax length must equal n")
            if np.any(self.rmax < self.rmin):
                raise ValueError("rmax must be >= rmin for every column")

    # ------------------------------------------------------------------
    # Serial-prefix start (one black node per column along the diagonal)
    # ------------------------------------------------------------------
    def serial_graph(self) -> None:
        """Reset to the serial-prefix graph."""
        self.node[:, :] = -1
        self.rnob[:] = 0
        self.rnol[:] = 0
        self.rlen[:] = 0

        row = int(self.rmin[0])
        for i in range(1, self.n):
            row = max(int(self.rmin[i]), row) + 1
            self.node[i, row] = i - 1
            self.rnob[i] = 1
            self.rnol[row] += 1
            self.rlen[i] = row
        self.rlen[0] = int(self.rmin[0])

    # ------------------------------------------------------------------
    # Compression (depth-decreasing transforms + up-shifts)
    # ------------------------------------------------------------------
    def compress_column(self, i: int, row: int, first: bool, transform: bool) -> bool:  # noqa: ARG002
        """Return True iff a black node can be placed at (i, row)."""
        # Bound on nodes per column/row
        if self.max_nodes_per_column and self.rnob[i] > self.max_nodes_per_column:
            return False
        if self.max_nodes_per_row and self.rnol[row] > self.max_nodes_per_row:
            return False

        # Top of column -> stop
        if row <= int(self.rmin[i]) + 1:
            return self.node[i, row] == -1

        i1 = int(self.node[i, row])

        # White node -> try to fill from below
        if i1 == -1:
            self.compress_column(i, row - 1, False, transform)
            return True

        i2 = int(self.node[i1, row - 1])

        # Single black node: predecessor cell (i1, row-1) is white
        if i2 == -1:
            # Predecessor at top of its column -> cannot shift up
            if row - 1 <= int(self.rmin[i1]):
                self.compress_column(i, row - 1, False, transform)
                return False
            # Cell (i, row-1) occupied and cannot be freed -> cannot shift up
            if self.node[i, row - 1] != -1 and not self.compress_column(
                i, row - 1, False, transform
            ):
                return False
            # Row row-1 full -> cannot shift up
            if self.max_nodes_per_row and not (
                self.rnol[row - 1] < self.max_nodes_per_row
            ):
                return False
            # Up-shift
            self.node[i, row - 1] = i1
            self.node[i, row] = -1
            self.rnol[row] -= 1
            self.rnol[row - 1] += 1
            self.compress_column(i, row - 1, False, transform)
            return True

        # Series of two black nodes -> depth-decreasing transform
        if transform:
            if self.node[i, row - 1] != -1 and not self.compress_column(
                i, row - 1, False, transform
            ):
                return False

            # Tentatively shift current node up to (i, row-1)
            self.node[i, row - 1] = i1
            self.rnob[i] += 1
            self.rnol[row - 1] += 1

            # Try to move it further up; if successful, (i, row-1) is free.
            if self.compress_column(i, row - 1, True, transform):
                # Complete factorization: new node at (i, row-1) takes
                # predecessor's predecessor (i2) at row row-2.
                self.node[i, row - 1] = i2
                self.rnol[row] -= 1
                self.rnol[row - 1] += 1
                self.node[i, row] = -1
                return True

            # Undo tentative shift
            self.node[i, row - 1] = -1
            self.rnob[i] -= 1
            self.rnol[row - 1] -= 1
            return False

        # No transform allowed -> just recurse below
        self.compress_column(i, row - 1, False, transform)
        return False

    def compress_graph(self, transform: bool = True) -> None:
        for i in range(self.n):
            self.compress_column(i, int(self.rlen[i]), True, transform)
        self._fixup()

    # ------------------------------------------------------------------
    # Expansion (size-decreasing transforms + down-shifts)
    # ------------------------------------------------------------------
    def expand_column(self, i: int, row: int, first: bool, transform: bool) -> bool:  # noqa: ARG002
        """Return True iff a black node can be placed at (i, row)."""
        # Bottom of allowed region for this column -> stop
        if row >= int(self.rmax[i]):
            return False

        # Look for successors of node (i, row): a node at column s > i, row row+1
        # whose remote predecessor is i.
        s = i + 1
        while s < self.n and self.node[s, row + 1] != i:
            s += 1

        # White node -> try to fill from above
        if self.node[i, row] == -1:
            self.expand_column(i, row + 1, False, transform)
            return True

        # Black node with successors -> cannot expand
        if s < self.n:
            self.expand_column(i, row + 1, False, transform)
            return False

        # White node below -> down-shift
        if self.node[i, row + 1] == -1:
            self.node[i, row + 1] = int(self.node[i, row])
            self.node[i, row] = -1
            self.rnol[row] -= 1
            self.rnol[row + 1] += 1
            self.expand_column(i, row + 1, False, transform)
            return True

        # Factorized node: (i, row) and (i, row+1) share the same remote pred
        if (
            transform
            and self.node[int(self.node[i, row]), row + 1] == self.node[i, row + 1]
        ):
            i1 = int(self.node[i, row])
            i2 = int(self.node[i, row + 1])
            self.node[i, row + 1] = i1
            self.rnol[row + 1] += 1

            if self.expand_column(i, row + 1, True, transform):
                self.node[i, row] = -1
                self.rnob[i] -= 1
                self.rnol[row] -= 1
                self.rnol[row + 1] -= 1
                return True

            self.node[i, row + 1] = i2
            self.rnol[row + 1] -= 1
            return False

        # Cannot expand
        self.expand_column(i, row + 1, False, transform)
        return False

    def expand_graph(self, transform: bool = True) -> None:
        for i in range(self.n - 1, -1, -1):
            self.expand_column(i, int(self.rmin[i]), True, transform)
        self._fixup()

    # ------------------------------------------------------------------
    # Conversion to CellMap
    # ------------------------------------------------------------------
    def to_cellmap(self) -> CellMap:
        """Convert the prefix graph to a prefixgen CellMap.

        ``node[i][row] = j`` means the black node at column ``i`` computes a
        prefix whose remote half ends at column ``j``.  The start of the
        prefix is obtained by walking to the remote predecessor recursively
        until an input (row 0) is reached.
        """
        data = np.eye(self.n, dtype=np.uint8)
        data[:, 0] = 1

        # start[i][row] = start position of the prefix computed at (i, row).
        start = np.full((self.n, self.height), -1, dtype=np.int32)
        for i in range(self.n):
            start[i, 0] = i  # input x_i represents prefix [i:i]

        for row in range(1, self.height):
            for i in range(self.n):
                j = int(self.node[i, row])
                if j == -1:
                    continue
                if start[j, row - 1] == -1:
                    raise RuntimeError(
                        f"inconsistent prefix graph: node({i},{row}) depends on "
                        f"uncomputed predecessor ({j},{row - 1})"
                    )
                start[i, row] = int(start[j, row - 1])
                s = int(start[i, row])
                if s < 0 or s > i:
                    raise RuntimeError(
                        f"invalid prefix start {s} for node({i},{row})"
                    )
                data[i, s] = 1

        data = legalize_completion(data)
        depth = int(update_level_map(data).max())
        # The grid depth must match the CellMap depth (standard_depth = grid depth).
        if depth != self._grid_depth() + 1:
            raise RuntimeError(
                f"depth mismatch: grid depth {self._grid_depth()} vs "
                f"CellMap depth {depth - 1}"
            )
        return CellMap(self.n, data)

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------
    def _grid_depth(self) -> int:
        """Maximum row index containing a black node."""
        for row in range(self.height - 1, -1, -1):
            if self.rnol[row] > 0:
                return row
        return 0

    def _fixup(self) -> None:
        """Recompute rlen, rnob, rnol from the grid."""
        self.rnob[:] = 0
        self.rnol[:] = 0
        self.rlen[:] = 0
        for i in range(self.n):
            bottom = int(self.rmin[i])
            for row in range(self.height - 1, -1, -1):
                if self.node[i, row] != -1:
                    bottom = row
                    break
            self.rlen[i] = bottom
            for row in range(self.height):
                if self.node[i, row] != -1:
                    self.rnob[i] += 1
                    self.rnol[row] += 1


class ZimmermannGenerator(Generator):
    """Zimmermann 1996 non-heuristic synthesis of parallel-prefix adders.

    Builds a size-optimal (or near-size-optimal) prefix graph for a given target
    depth by compressing a serial-prefix graph and then expanding it under a
    per-column depth constraint.

    Parameters
    ----------
    depth:
        Target depth in standard literature notation (operator levels,
        i.e. maximum row index in Zimmermann's grid).  Must satisfy
        ``ceil(log2 n) <= depth <= n - 1``.
    top_margins, bottom_margins:
        Optional per-column top/bottom margins (``rmin`` / ``rmax``) for
        non-uniform arrival/departure profiles.  If omitted, a uniform
        profile is assumed: ``rmin[i] = 0``, ``rmax[i] = depth``.
    max_nodes_per_column:
        Bound on the number of black nodes per column (``#b_max`` in the
        paper).  0 means unbounded.
    max_nodes_per_row:
        Bound on the number of black nodes per row.  0 means unbounded.
    """

    name = "zimmermann"

    def __init__(
        self,
        depth: int | None = None,
        top_margins: Sequence[int] | None = None,
        bottom_margins: Sequence[int] | None = None,
        max_nodes_per_column: int = 0,
        max_nodes_per_row: int = 0,
    ) -> None:
        self._depth = depth
        self.top_margins = top_margins
        self.bottom_margins = bottom_margins
        self.max_nodes_per_column = max_nodes_per_column
        self.max_nodes_per_row = max_nodes_per_row

    def _min_depth(self, n: int) -> int:
        return int(math.ceil(math.log2(n))) if n > 1 else 0

    def generate(self, n: int, **params: object) -> list[GeneratorResult]:
        depth = params.get("depth", self._depth)
        if depth is None:
            raise ValueError("zimmermann generator requires a target depth")
        paper_depth = cast(int, depth)

        min_depth = self._min_depth(n)
        if not (min_depth <= paper_depth <= n - 1):
            raise ValueError(
                f"depth={paper_depth} out of range for n={n}: "
                f"[{min_depth}, {n - 1}]"
            )

        top = params.get("top_margins", self.top_margins)
        bottom = params.get("bottom_margins", self.bottom_margins)
        if bottom is None:
            bottom = [paper_depth] * n
        if top is None:
            top = [0] * n

        graph = PrefixGraph(
            n,
            rmin=cast(Sequence[int] | None, top),
            rmax=cast(Sequence[int] | None, bottom),
            max_nodes_per_column=cast(
                int, params.get("max_nodes_per_column", self.max_nodes_per_column)
            ),
            max_nodes_per_row=cast(
                int, params.get("max_nodes_per_row", self.max_nodes_per_row)
            ),
        )

        # Synthesis pipeline from the paper/applet:
        # 1. serial prefix
        # 2. compress (all depth-decreasing transforms)
        # 3. expand under depth constraint
        # 4. final up-shift without transforms
        # compress_column recurses over rows (depth O(n)), so the default
        # recursion limit (1000) is exceeded for n >= ~1000.
        old_limit = sys.getrecursionlimit()
        sys.setrecursionlimit(max(old_limit, 8 * n + 1000))
        try:
            graph.serial_graph()
            graph.compress_graph(transform=True)
            graph.expand_graph(transform=True)
            graph.compress_graph(transform=False)
        finally:
            sys.setrecursionlimit(old_limit)

        cell_map = graph.to_cellmap()
        return [
            GeneratorResult(
                cell_map=cell_map,
                generator=self.name,
                params={
                    "depth": paper_depth,
                    "top_margins": list(cast(Sequence[int], top)),
                    "bottom_margins": list(cast(Sequence[int], bottom)),
                    "max_nodes_per_column": self.max_nodes_per_column,
                    "max_nodes_per_row": self.max_nodes_per_row,
                },
            )
        ]
