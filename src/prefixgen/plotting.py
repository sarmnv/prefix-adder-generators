"""Optional visualisation helpers for prefix networks and structural fronts."""

from __future__ import annotations

import zlib
from pathlib import Path
from typing import TYPE_CHECKING, Any, Iterable

from prefixgen.core.pareto import ParetoFront, filter_pareto
from prefixgen.core.types import CellMap, GeneratorResult

if TYPE_CHECKING:
    from matplotlib.axes import Axes

_PALETTE = (
    "#1f77b4",
    "#ff7f0e",
    "#2ca02c",
    "#d62728",
    "#9467bd",
    "#8c564b",
    "#e377c2",
    "#7f7f7f",
    "#bcbd22",
    "#17becf",
)


def _require_pyplot() -> Any:
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise RuntimeError("matplotlib is required for plotting; install prefixgen[vis]") from exc
    return plt


def _get_axes(ax: Axes | None) -> Axes:
    if ax is not None:
        return ax
    plt = _require_pyplot()
    _, new_ax = plt.subplots(figsize=(8, 6))
    return new_ax


def _save(ax: Axes, path: str | Path | None) -> Axes:
    if path is None:
        return ax
    output = Path(path)
    output.parent.mkdir(parents=True, exist_ok=True)
    plt = _require_pyplot()
    from matplotlib.figure import Figure

    figure = ax.figure
    if not isinstance(figure, Figure):
        raise TypeError("plotting requires an Axes attached to a Figure")
    with plt.rc_context({"pdf.fonttype": 42, "ps.fonttype": 42}):
        figure.savefig(output, bbox_inches="tight")
    return ax


def _generator_color(name: str) -> str:
    return _PALETTE[zlib.crc32(name.encode("utf-8")) % len(_PALETTE)]


def plot_structural_front(
    front: ParetoFront,
    *,
    ax: Axes | None = None,
    path: str | Path | None = None,
    title: str | None = None,
    annotate: bool = False,
) -> Axes:
    """Plot a structural front with cell count and standard depth coordinates."""
    ax = _get_axes(ax)
    points = front.points
    by_coordinates: dict[tuple[int, int], list[str]] = {}
    for point in points:
        by_coordinates.setdefault((point.cells, point.standard_depth), []).append(
            point.generator
        )
    coordinates = sorted(by_coordinates)
    if points:
        ax.scatter(
            [cells for cells, _ in coordinates],
            [depth for _, depth in coordinates],
            s=55,
            color="#1f77b4",
            zorder=3,
        )
        if annotate:
            for cells, depth in coordinates:
                names = sorted(set(by_coordinates[(cells, depth)]))
                label = names[0] if len(names) == 1 else f"{names[0]} +{len(names) - 1}"
                ax.annotate(
                    label,
                    (cells, depth),
                    fontsize=7,
                    xytext=(4, 4),
                    textcoords="offset points",
                )
        default_title = f"Structural Pareto front (N={points[0].cell_map.n})"
    else:
        default_title = "Structural Pareto front (empty)"
    ax.set_xlabel("Cells")
    ax.set_ylabel("Standard depth")
    ax.set_title(title or default_title)
    ax.grid(True, linestyle="--", alpha=0.4)
    return _save(ax, path)


def plot_generator_fronts(
    results: Iterable[GeneratorResult],
    *,
    ax: Axes | None = None,
    path: str | Path | None = None,
    title: str | None = None,
    show_all_points: bool = True,
) -> Axes:
    """Plot generated points and a separate structural Pareto front per generator."""
    ax = _get_axes(ax)
    groups: dict[str, dict[str, GeneratorResult]] = {}
    for result in results:
        groups.setdefault(result.generator, {})[result.cell_map.digest] = result

    for name in sorted(groups):
        unique = list(groups[name].values())
        color = _generator_color(name)
        if show_all_points:
            ax.scatter(
                [r.cell_map.cells for r in unique],
                [r.cell_map.standard_depth for r in unique],
                s=14,
                alpha=0.2,
                color=color,
            )
        front = filter_pareto(
            unique,
            key_fn=lambda r: (r.cell_map.cells, r.cell_map.standard_depth),
        )
        coordinates = sorted(
            {(r.cell_map.cells, r.cell_map.standard_depth) for r in front}
        )
        ax.plot(
            [cells for cells, _ in coordinates],
            [depth for _, depth in coordinates],
            marker="o",
            markersize=3,
            linewidth=1.2,
            color=color,
            label=name,
        )

    ax.set_xlabel("Cells")
    ax.set_ylabel("Standard depth")
    ax.set_title(title or "Structural Pareto fronts by generator")
    ax.grid(True, linestyle="--", alpha=0.4)
    if groups:
        ax.legend(fontsize=8)
    return _save(ax, path)


def plot_cell_map(
    cell_map: CellMap,
    *,
    ax: Axes | None = None,
    path: str | Path | None = None,
    title: str | None = None,
) -> Axes:
    """Plot the lower-triangular cascade matrix of one prefix network."""
    ax = _get_axes(ax)
    ax.imshow(
        cell_map.data,
        origin="upper",
        interpolation="nearest",
        cmap="Blues",
        vmin=0,
        vmax=1,
    )
    if cell_map.n > 32:
        from matplotlib.ticker import MaxNLocator

        ax.xaxis.set_major_locator(MaxNLocator(integer=True))
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
    else:
        ax.set_xticks(range(cell_map.n))
        ax.set_yticks(range(cell_map.n))
    ax.set_xlabel("Source column")
    ax.set_ylabel("Prefix row")
    ax.set_title(
        title
        or (
            f"Prefix network N={cell_map.n}, cells={cell_map.cells}, "
            f"standard depth={cell_map.standard_depth}"
        )
    )
    return _save(ax, path)
