"""Load the compact canonical DATE 2027 datasets."""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path
from typing import Any

REPRO_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = REPRO_ROOT / "data"
OUT_DIR = REPRO_ROOT / "out"


def load_front_records(n: int) -> list[dict[str, Any]]:
    path = DATA_DIR / f"front_N{n}.json.gz"
    with gzip.open(path, "rt", encoding="utf-8") as source:
        return json.load(source)


def load_constructive_records(n: int) -> list[dict[str, Any]]:
    path = DATA_DIR / f"constructive_N{n}.json.gz"
    with gzip.open(path, "rt", encoding="utf-8") as source:
        return json.load(source)


def load_bk_records() -> dict[str, list[dict[str, Any]]]:
    with gzip.open(DATA_DIR / "bk_recipe.json.gz", "rt", encoding="utf-8") as source:
        return json.load(source)


def ensure_out() -> Path:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    return OUT_DIR



def validate_manifest() -> int:
    manifest = json.loads((DATA_DIR / "manifest.json").read_text(encoding="utf-8"))
    files = manifest["files"]
    for name, info in files.items():
        data = (DATA_DIR / name).read_bytes()
        actual = hashlib.sha256(data).hexdigest()
        if actual != info["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {name}")
        if len(data) != info["bytes"]:
            raise ValueError(f"size mismatch for {name}")
    return len(files)
