"""Tests for DSE pipeline."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

from prefixgen.core.types import CellMap
from prefixgen.map.base import Mapper, MappingConfig, MappingResult
from prefixgen.map.registry import MAPPER_REGISTRY, register
from prefixgen.pipeline.config import RunConfig
from prefixgen.pipeline.pipeline import Pipeline


def test_pipeline_structural_mapper() -> None:
    config = RunConfig(n=16, generators=["brent_kung", "sklansky", "ripple"], mapper="structural")
    summary = Pipeline(config).run()
    assert summary["n"] == 16
    assert summary["mapper"] == "structural"
    assert len(summary["records"]) == 3
    assert len(summary["front"]) == 3


def test_save_writes_json_files(tmp_path: Path) -> None:
    """Pipeline._save writes summary, records, and front JSON files."""
    out = tmp_path / "run"
    config = RunConfig(
        n=8,
        op="adder",
        mapper="structural",
        generators=["brent_kung", "ripple"],
        output_dir=str(out),
    )
    summary = Pipeline(config).run()

    assert (out / "summary.json").exists()
    assert (out / "records.json").exists()
    assert (out / "front.json").exists()

    meta = json.loads((out / "summary.json").read_text())
    assert meta["n"] == 8
    assert meta["mapper"] == "structural"
    assert meta["generators"] == ["brent_kung", "ripple"]
    assert meta["total_records"] == len(summary["records"])
    assert meta["front_size"] == len(summary["front"])

    records = json.loads((out / "records.json").read_text())
    assert len(records) == len(summary["records"])
    for rec, src in zip(records, summary["records"]):
        assert rec["cell_map_hash"] == src.cell_map_hash
        assert rec["cell_map"] is not None
        assert rec["cell_map"]["n"] == src.cell_map.n
        loaded = CellMap(
            rec["cell_map"]["n"], np.asarray(rec["cell_map"]["data"], dtype=np.uint8)
        )
        assert loaded.digest == rec["cell_map_hash"]

    front = json.loads((out / "front.json").read_text())
    assert len(front) == len(summary["front"])
    for pt, src in zip(front, summary["front"].points):
        assert pt["cell_map_hash"] == src.cell_map.digest


def test_mapping_config_receives_timeout_and_extra(tmp_path: Path) -> None:
    """Pipeline passes RunConfig.timeout and RunConfig.extra to the mapper."""
    captured: list[MappingConfig] = []

    class CapturingMapper(Mapper):
        @property
        def name(self) -> str:
            return "capturing"

        def map(self, cell_map, op, config):
            captured.append(config)
            return MappingResult(mapper="capturing", area_um2=1.0)

    register(CapturingMapper())
    try:
        config = RunConfig(
            n=4,
            generators=["ripple"],
            mapper="capturing",
            output_dir=str(tmp_path),
            timeout=42.0,
            extra={"foo": "bar", "library": "unit"},
        )
        Pipeline(config).run()
    finally:
        del MAPPER_REGISTRY["capturing"]

    assert len(captured) == 1
    assert captured[0].timeout == 42.0
    assert captured[0].extra == {"foo": "bar", "library": "unit"}



def test_pipeline_is_repeatable() -> None:
    def run() -> list[tuple[str, dict, str]]:
        config = RunConfig(n=16, generators=["truncated_bk_pruned", "gtbk_lin"])
        summary = Pipeline(config).run()
        return [(r.name, r.params, r.cell_map_hash) for r in summary["records"]]

    assert run() == run()
