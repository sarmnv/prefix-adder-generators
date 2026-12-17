"""Reproduce the Brent–Kung replacement summary from archived mappings."""

from __future__ import annotations

import json

from data_io import OUT_DIR, load_bk_records

FLOWS = (
    "abc_map",
    "abc_dch",
    "yosys",
    "mockturtle",
    "openroad_full",
    "openroad_full_abc",
    "openroad_full_abc_dch",
    "openroad_full_mockturtle",
)
EXPECTED = {
    4: (3, 13, 0),
    8: (8, 0, 8),
    12: (13, 0, 3),
    16: (14, 0, 2),
    24: (13, 0, 3),
    32: (13, 0, 3),
    48: (13, 0, 3),
    64: (14, 0, 2),
    96: (13, 0, 3),
    128: (13, 0, 3),
    160: (11, 0, 5),
    256: (9, 0, 7),
}


def _mapping(record: dict, pdk: str, flow: str) -> dict | None:
    mapping = record.get("mappings", {}).get(pdk, {}).get(flow)
    if not mapping or not mapping.get("is_ok"):
        return None
    if mapping.get("area_um2") is None or mapping.get("delay_ps") is None:
        return None
    return mapping


def main() -> None:
    datasets = load_bk_records()
    summaries = []
    failures = []
    for n, expected in EXPECTED.items():
        records = datasets[str(n)]
        bk = next(r for r in records if r["generator"] == "brent_kung")
        recipe = [r for r in records if r["generator"] != "brent_kung"]
        stat = {"dominates": 0, "equal": 0, "no_domination": 0, "skipped": 0}
        for pdk in ("asap7", "nangate45"):
            for flow in FLOWS:
                base = _mapping(bk, pdk, flow)
                if base is None:
                    stat["skipped"] += 1
                    continue
                candidates = [
                    _mapping(r, pdk, flow) for r in recipe
                ]
                candidates = [m for m in candidates if m is not None]
                if not candidates:
                    stat["skipped"] += 1
                    continue
                ba, bd = base["area_um2"], base["delay_ps"]
                dominates = any(
                    m["area_um2"] <= ba
                    and m["delay_ps"] <= bd
                    and (m["area_um2"] < ba or m["delay_ps"] < bd)
                    for m in candidates
                )
                equal = any(
                    abs(m["area_um2"] - ba) < 1e-9
                    and abs(m["delay_ps"] - bd) < 1e-9
                    for m in candidates
                )
                if dominates:
                    stat["dominates"] += 1
                elif equal:
                    stat["equal"] += 1
                else:
                    stat["no_domination"] += 1
        actual = (stat["dominates"], stat["equal"], stat["no_domination"])
        if actual != expected:
            failures.append(f"N={n}: got {actual}, expected {expected}")
        summaries.append({"n": n, **stat})
        print(
            f"N={n}: dominates={stat['dominates']}, equal={stat['equal']}, "
            f"no_domination={stat['no_domination']}, skipped={stat['skipped']}"
        )

    (OUT_DIR / "bk_recipe_summary.json").write_text(
        json.dumps(summaries, indent=2) + "\n", encoding="utf-8"
    )
    if failures:
        raise RuntimeError("BK recipe mismatch: " + "; ".join(failures))
    print("BK recipe checks passed")


if __name__ == "__main__":
    main()
