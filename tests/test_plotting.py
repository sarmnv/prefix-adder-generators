"""Smoke tests for optional structural visualisation."""

from __future__ import annotations

from pathlib import Path

import pytest

matplotlib = pytest.importorskip("matplotlib")
matplotlib.use("Agg")

from prefixgen.gen.front import build_pareto_front  # noqa: E402
from prefixgen.gen.registry import get  # noqa: E402
from prefixgen.pipeline.config import RunConfig  # noqa: E402
from prefixgen.pipeline.pipeline import Pipeline  # noqa: E402
from prefixgen.plotting import (  # noqa: E402
    plot_cell_map,
    plot_generator_fronts,
    plot_structural_front,
)


def _results():
    results = []
    for name in ("brent_kung", "truncated_bk_pruned", "gtbk_lin"):
        results.extend(get(name).generate(16))
    return results


def test_structural_front_png_and_pdf(tmp_path: Path) -> None:
    results = _results()
    front = build_pareto_front(results)
    png = tmp_path / "front.png"
    pdf = tmp_path / "front.pdf"

    ax = plot_structural_front(front, path=png)
    plot_structural_front(front, path=pdf)

    unique_coordinates = {(p.cells, p.standard_depth) for p in front.points}
    assert len(ax.collections[0].get_offsets()) == len(unique_coordinates)
    assert png.read_bytes().startswith(b"\x89PNG")
    assert pdf.read_bytes().startswith(b"%PDF")


def test_generator_fronts_plot(tmp_path: Path) -> None:
    results = _results()
    output = tmp_path / "generators.png"
    ax = plot_generator_fronts(results, path=output)
    assert len(ax.lines) == 3
    assert output.stat().st_size > 0


def test_cell_map_plot(tmp_path: Path) -> None:
    cm = get("truncated_bk_pruned").generate(16)[0].cell_map
    output = tmp_path / "matrix.png"
    ax = plot_cell_map(cm, path=output)
    assert len(ax.images) == 1
    assert output.stat().st_size > 0



def test_pipeline_saves_json_and_plot(tmp_path: Path) -> None:
    output = tmp_path / "run"
    config = RunConfig(
        n=8,
        generators=["brent_kung", "truncated_bk_pruned"],
        output_dir=str(output),
        plot=str(tmp_path / "pipeline.pdf"),
    )
    Pipeline(config).run()

    assert (output / "summary.json").is_file()
    assert (output / "records.json").is_file()
    assert (output / "front.json").is_file()
    assert (tmp_path / "pipeline.pdf").read_bytes().startswith(b"%PDF")
