"""Load saved pipeline records as structural objects."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from prefixgen.core.pareto import ParetoFront, ParetoPoint
from prefixgen.core.types import CellMap, GeneratorResult


def _resolve(path: str | Path, filename: str) -> Path:
    source = Path(path)
    return source / filename if source.is_dir() else source


def _load_list(path: Path) -> list[dict[str, Any]]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(payload, list):
        raise ValueError(f"expected a JSON list in {path}")
    return payload


def _cell_map(payload: dict[str, Any], expected_digest: str) -> CellMap:
    cell_map = CellMap(
        int(payload["n"]),
        np.asarray(payload["data"], dtype=np.uint8),
    )
    if cell_map.digest != expected_digest:
        raise ValueError(
            f"cell map digest mismatch: stored {expected_digest}, computed {cell_map.digest}"
        )
    return cell_map


def load_records(path: str | Path) -> list[GeneratorResult]:
    """Load ``records.json`` or a pipeline output directory as generator results."""
    source = _resolve(path, "records.json")
    results = []
    for record in _load_list(source):
        results.append(
            GeneratorResult(
                cell_map=_cell_map(record["cell_map"], record["cell_map_hash"]),
                generator=record["name"],
                params=dict(record.get("params") or {}),
            )
        )
    return results


def load_front(path: str | Path) -> ParetoFront:
    """Load ``front.json`` or a pipeline output directory as a Pareto front."""
    source = _resolve(path, "front.json")
    points = []
    for record in _load_list(source):
        points.append(
            ParetoPoint(
                cell_map=_cell_map(record["cell_map"], record["cell_map_hash"]),
                generator=record["generator"],
                params=dict(record.get("params") or {}),
                aliases=list(record.get("aliases", [])),
            )
        )
    return ParetoFront(points)
