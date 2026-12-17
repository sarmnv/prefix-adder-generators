"""Export compact canonical DATE datasets from a prefixgen working tree."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path
from typing import Any

REPRO_ROOT = Path(__file__).resolve().parents[1]
MAPPING_FIELDS = (
    "area_um2",
    "delay_ps",
    "power_mw",
    "library",
    "tool",
    "is_ok",
    "wirelength_um",
    "buffer_count",
    "inverter_count",
    "verify_ok",
)
RECORD_FIELDS = (
    "digest",
    "generator",
    "name",
    "n",
    "params",
    "structural",
    "class",
    "subclass",
    "shared_digest",
)
BK_WIDTHS = (4, 8, 12, 16, 24, 32, 48, 64, 96, 128, 160, 256)


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _source_info(source_root: Path, relative: Path) -> dict[str, str]:
    data = (source_root / relative).read_bytes()
    return {"path": relative.as_posix(), "sha256": _sha256(data)}


def _compact_mapping(mapping: dict[str, Any]) -> dict[str, Any]:
    result = {key: mapping[key] for key in MAPPING_FIELDS if key in mapping}
    if result.get("library"):
        result["library"] = Path(result["library"]).name
    return result


def compact_records(records: list[dict[str, Any]]) -> list[dict[str, Any]]:
    result = []
    for record in records:
        compact = {key: record[key] for key in RECORD_FIELDS if key in record}
        compact["mappings"] = {
            pdk: {
                flow: _compact_mapping(mapping)
                for flow, mapping in flows.items()
            }
            for pdk, flows in record.get("mappings", {}).items()
        }
        result.append(compact)
    return result


def _write_gzip(path: Path, payload: Any) -> dict[str, Any]:
    raw = json.dumps(
        payload, ensure_ascii=False, separators=(",", ":"), sort_keys=True
    ).encode("utf-8")
    packed = gzip.compress(raw, compresslevel=9, mtime=0)
    path.write_bytes(packed)
    return {"sha256": _sha256(packed), "bytes": len(packed)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=REPRO_ROOT / "data")
    args = parser.parse_args()
    source_root = args.source_root.resolve()
    output_dir = args.output_dir
    output_dir.mkdir(parents=True, exist_ok=True)

    manifest: dict[str, Any] = {"schema_version": 1, "files": {}}

    def export(name: str, source: Path, payload: list[dict[str, Any]]) -> None:
        info = _write_gzip(output_dir / name, payload)
        info["records"] = len(payload)
        info["source"] = _source_info(source_root, source)
        manifest["files"][name] = info
        print(f"{name}: {len(payload)} records, {info['bytes']} bytes")

    for n in (16, 24, 32, 48):
        relative = Path(f"experiments/front_comparison/data_N{n}.json")
        records = json.loads((source_root / relative).read_text())
        export(f"front_N{n}.json.gz", relative, compact_records(records))

    for n in (64, 128):
        relative = Path(f"experiments/mapping_comparison/out_N{n}/records.json")
        records = json.loads((source_root / relative).read_text())
        export(f"constructive_N{n}.json.gz", relative, compact_records(records))

    bk_payload = {}
    bk_sources = []
    for n in BK_WIDTHS:
        relative = Path(f"experiments/bk_recipe/out_N{n}/records.json")
        records = json.loads((source_root / relative).read_text())
        bk_payload[str(n)] = compact_records(records)
        bk_sources.append(_source_info(source_root, relative))
    info = _write_gzip(output_dir / "bk_recipe.json.gz", bk_payload)
    info["records"] = sum(len(rows) for rows in bk_payload.values())
    info["sources"] = bk_sources
    manifest["files"]["bk_recipe.json.gz"] = info
    print(f"bk_recipe.json.gz: {info['records']} records, {info['bytes']} bytes")

    (output_dir / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
