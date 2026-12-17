"""Front-quality metrics per (N, pdk, flow, class).

Metrics:
  - n_front: Pareto-front size of the class (unique rounded points);
  - coverage: fraction of the union front (all classes) covered by the class
    (has a point no worse in both coordinates, small relative tolerance);
  - exclusive: union-front points covered only by this class;
  - hv_full: exact 2D hypervolume vs ref = 1.05 * nadir(union front);
  - hv_zd: same but every point clipped into the ZD-range box spanned by
    zd_constructive + derived points (answers "what if we restrict to the
    ZD-relevant range").

Note: hv_zd uses a different reference box (the ZD-range extremes, not
1.05 * nadir of the union front), so hv_zd and hv_full are NOT comparable
across columns; compare hv_full against hv_full and hv_zd against hv_zd
only. In some cells hv_zd exceeds hv_full — expected, not a bug.
  - best_area / best_delay / best_adp.

Usage:
    PYTHONPATH=src python3 reproduction/date2027/scripts/metrics.py
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path
from typing import Any

EXP_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(EXP_DIR))

from data_io import ensure_out, load_front_records  # noqa: E402

from prefixgen.core.pareto import filter_pareto  # noqa: E402

OUT_DIR = ensure_out()  # noqa: E402

FLOWS = (
    "abc_map", "abc_dch", "yosys",
    "openroad_full", "openroad_full_abc", "openroad_full_abc_dch",
    "openroad_full_mockturtle",
)
PDKS = ("asap7", "nangate45")
WIDTHS = (16, 24, 32, 48)

AREA_ROUND = 0.01   # um^2
DELAY_ROUND = 0.1   # ps
TOL = 1e-6


def _round_pt(area: float, delay: float) -> tuple[float, float]:
    return (round(area / AREA_ROUND) * AREA_ROUND,
            round(delay / DELAY_ROUND) * DELAY_ROUND)


def _front(points: set[tuple[float, float]]) -> list[tuple[float, float]]:
    return filter_pareto(sorted(points), key_fn=lambda p: (p[0], p[1]))


def _covers(front: list[tuple[float, float]], area: float, delay: float) -> bool:
    return any(a <= area * (1 + TOL) and d <= delay * (1 + TOL)
               for a, d in front)


def _hypervolume(front: list[tuple[float, float]], ref: tuple[float, float]) -> float:
    """Exact 2D hypervolume for a minimisation front and a reference point."""
    hv = 0.0
    prev_delay = ref[1]
    for area, delay in front:  # sorted by area asc, delay desc along front
        width = ref[0] - area
        height = prev_delay - delay
        if width > 0 and height > 0:
            hv += width * height
        prev_delay = min(prev_delay, delay)
    return hv


def _clip(points: set[tuple[float, float]], box: tuple[float, float, float, float]) \
        -> set[tuple[float, float]]:
    a_min, d_min, a_max, d_max = box
    return {(min(max(a, a_min), a_max), min(max(d, d_min), d_max))
            for a, d in points}


def compute(n: int, group_key: str = "class") -> list[dict[str, Any]]:
    rows = load_front_records(n)
    out: list[dict[str, Any]] = []

    for pdk in PDKS:
        for flow in FLOWS:
            # unique rounded mapped points per group
            per_group: dict[str, set[tuple[float, float]]] = {}
            for r in rows:
                m = r.get("mappings", {}).get(pdk, {}).get(flow)
                if not m or not m.get("is_ok"):
                    continue
                if m.get("area_um2") is None or m.get("delay_ps") is None:
                    continue
                g = r[group_key]
                per_group.setdefault(g, set()).add(
                    _round_pt(m["area_um2"], m["delay_ps"]))

            if not per_group:
                continue
            groups = sorted(per_group)
            union_points: set[tuple[float, float]] = set().union(
                *per_group.values())
            union_front = _front(union_points)
            ref = (1.05 * max(a for a, _ in union_front),
                   1.05 * max(d for _, d in union_front))

            zd_groups = [g for g in groups
                         if g in ("zd_constructive", "derived")
                         or g.startswith("derived/")]
            zd_points = set().union(*(per_group[g] for g in zd_groups)) \
                if zd_groups else set()
            if zd_points:
                zd_front = _front(zd_points)
                box = (min(a for a, _ in zd_front), min(d for _, d in zd_front),
                       max(a for a, _ in zd_front), max(d for _, d in zd_front))
            else:
                box = (0.0, 0.0, ref[0], ref[1])

            fronts = {g: _front(per_group[g]) for g in groups}
            for g in groups:
                pts = per_group[g]
                front = fronts[g]
                cov = sum(1 for a, d in union_front if _covers(front, a, d))
                excl = sum(
                    1 for a, d in union_front
                    if _covers(front, a, d)
                    and sum(1 for g2 in groups if _covers(fronts[g2], a, d)) == 1
                )
                areas = [a for a, _ in pts]
                delays = [d for _, d in pts]
                adp = [a * d for a, d in pts]
                out.append(
                    {
                        "n": n, "pdk": pdk, "flow": flow, "group": g,
                        "n_points": len(pts),
                        "n_front": len(front),
                        "coverage": cov / len(union_front),
                        "exclusive": excl,
                        "hv_full": _hypervolume(front, ref),
                        "hv_zd": _hypervolume(_front(_clip(pts, box)),
                                              (box[2], box[3])),
                        "best_area": min(areas),
                        "best_delay": min(delays),
                        "best_adp": min(adp),
                    }
                )
    return out


def _write(rows: list[dict[str, Any]], name: str) -> None:
    with open(OUT_DIR / f"{name}.json", "w") as f:
        json.dump(rows, f, indent=1)
    cols = ["n", "pdk", "flow", "group", "n_points", "n_front", "coverage",
            "exclusive", "hv_full", "hv_zd", "best_area", "best_delay", "best_adp"]
    with open(OUT_DIR / f"{name}_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT_DIR / f'{name}.json'} and {name}_summary.csv")


def main() -> None:
    for group_key, name in (("class", "metrics"), ("subclass", "metrics_subclass")):
        all_rows: list[dict[str, Any]] = []
        for n in WIDTHS:
            rows = compute(n, group_key)
            all_rows.extend(rows)
            print(f"[{group_key}] N={n}: {len(rows)} metric rows")
        _write(all_rows, name)


if __name__ == "__main__":
    main()
