"""Tests for loading saved pipeline JSON."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from prefixgen.pipeline.config import RunConfig
from prefixgen.pipeline.pipeline import Pipeline
from prefixgen.serialization import load_front, load_records


def _run(output: Path) -> dict:
    config = RunConfig(
        n=8,
        generators=["ripple", "ripple", "truncated_bk_pruned"],
        output_dir=str(output),
    )
    return Pipeline(config).run()


def test_load_records_and_front(tmp_path: Path) -> None:
    summary = _run(tmp_path)
    records = load_records(tmp_path)
    front = load_front(tmp_path)

    assert [r.cell_map.digest for r in records] == [
        r.cell_map_hash for r in summary["records"]
    ]
    assert [p.cell_map.digest for p in front.points] == [
        p.cell_map.digest for p in summary["front"].points
    ]
    assert [p.aliases for p in front.points] == [
        p.aliases for p in summary["front"].points
    ]

    records_from_file = load_records(tmp_path / "records.json")
    front_from_file = load_front(tmp_path / "front.json")
    assert [r.cell_map.digest for r in records_from_file] == [
        r.cell_map.digest for r in records
    ]
    assert len(front_from_file) == len(front)


def test_load_rejects_digest_mismatch(tmp_path: Path) -> None:
    _run(tmp_path)
    path = tmp_path / "records.json"
    payload = json.loads(path.read_text())
    payload[0]["cell_map_hash"] = "0" * 64
    path.write_text(json.dumps(payload))

    with pytest.raises(ValueError, match="digest mismatch"):
        load_records(path)
