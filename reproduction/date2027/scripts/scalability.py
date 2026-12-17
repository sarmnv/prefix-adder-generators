"""Check the N=64 and rank-subset N=128 post-route class coverage."""

from __future__ import annotations

import json

from classes import class_of
from data_io import OUT_DIR, load_constructive_records
from metrics import _covers, _front, _round_pt
from scope import EXCLUDED_GENERATORS

EXPECTED = {
    64: {
        "asap7": {"classical": 0.0, "derived": 31 / 37, "zd_constructive": 6 / 37},
        "nangate45": {
            "classical": 1 / 53,
            "derived": 51 / 53,
            "zd_constructive": 3 / 53,
        },
    },
    128: {
        "asap7": {"classical": 0.0, "derived": 1.0, "zd_constructive": 0.0},
        "nangate45": {"classical": 0.0, "derived": 1.0, "zd_constructive": 0.0},
    },
}


def analyze(n: int, pdk: str) -> dict:
    rows = [
        r for r in load_constructive_records(n)
        if r["generator"] not in EXCLUDED_GENERATORS
    ]
    per_class = {}
    mapped_records = 0
    for row in rows:
        mapping = row.get("mappings", {}).get(pdk, {}).get("openroad_full_abc_dch")
        if not mapping or not mapping.get("is_ok"):
            continue
        if mapping.get("area_um2") is None or mapping.get("delay_ps") is None:
            continue
        mapped_records += 1
        cls = class_of(row["generator"])
        per_class.setdefault(cls, set()).add(
            _round_pt(mapping["area_um2"], mapping["delay_ps"])
        )
    union = _front(set().union(*per_class.values()))
    coverage = {}
    for cls, points in sorted(per_class.items()):
        front = _front(points)
        coverage[cls] = sum(_covers(front, a, d) for a, d in union) / len(union)
    return {
        "n": n,
        "pdk": pdk,
        "mapped_records": mapped_records,
        "union_front_points": len(union),
        "coverage": coverage,
    }


def main() -> None:
    results = []
    failures = []
    for n in (64, 128):
        for pdk in ("asap7", "nangate45"):
            result = analyze(n, pdk)
            results.append(result)
            for cls, expected in EXPECTED[n][pdk].items():
                actual = result["coverage"].get(cls)
                if actual is None or abs(actual - expected) > 1e-12:
                    failures.append(
                        f"N={n} {pdk} {cls}: got {actual}, expected {expected}"
                    )
            print(
                f"N={n} {pdk}: {result['mapped_records']} mapped records, "
                f"union={result['union_front_points']}, coverage={result['coverage']}"
            )
    (OUT_DIR / "scalability.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8"
    )
    if failures:
        raise RuntimeError("Scalability mismatch: " + "; ".join(failures))
    print("Scalability checks passed")


if __name__ == "__main__":
    main()
