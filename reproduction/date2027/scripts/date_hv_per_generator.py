"""Per-generator front metrics for the DATE 2027 experimental section.

Flow: openroad_full_abc_dch on asap7 + nangate45, N in {16, 24, 32, 48, 64}.
Widths 16-48 use front_N{n}.json.gz (records carry class/subclass); N=64 uses
constructive_N64.json.gz and is classified with classes.py.
The small derived families listed in scope.EXCLUDED_GENERATORS are filtered out
for every width.

Conventions (identical to metrics.py / hv_subclass.py):
  - points rounded with mc._round_pt before any front operation;
  - union front over ALL classes, ref = 1.05 * nadir(union front);
  - solo_hv = hv(generator front) / hv(union front);
  - coverage = fraction of union-front points covered (small relative tol);
  - exclusive = union-front points covered only by this group.

Outputs:
  - date_hv_generators.csv: per (n, pdk, generator): n_nets, solo_hv,
    coverage, exclusive. Values are stored full-precision (no rounding);
  - markdown tables on stdout: class coverage for all N, top generators at
    N=48 (top-15 by solo_hv + every search generator);
  - sentinel checks against published numbers (metrics_summary.csv coverage,
    hv_subclass.py derived-subclass solo shares) printed at the end.

Usage:
    PYTHONPATH=src python3 reproduction/date2027/scripts/date_hv_per_generator.py
"""

from __future__ import annotations

import csv
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any

EXP_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(EXP_DIR))

import metrics as mc  # noqa: E402  (shared _round_pt / _front / _hypervolume / _covers)
from classes import class_of, family_of, subclass_of  # noqa: E402
from data_io import (  # noqa: E402
    ensure_out,
    load_constructive_records,
    load_front_records,
)
from scope import EXCLUDED_GENERATORS  # noqa: E402

OUT_DIR = ensure_out()  # noqa: E402

FLOW = "openroad_full_abc_dch"
PDKS = ("asap7", "nangate45")
WIDTHS = (16, 24, 32, 48, 64)

CLASS_ORDER = ("classical", "zd_constructive", "derived", "search")
CLASS_LABEL = {
    "classical": "Classical",
    "zd_constructive": "ZD constructive",
    "derived": "Derived (ours)",
    "search": "Search (PrefixGPT)",
}

_ROWS_CACHE: dict[int, list[dict[str, Any]]] = {}
_ANALYSIS_CACHE: dict[tuple[int, str], dict[str, Any]] = {}


def load_records(n: int) -> list[dict[str, Any]]:
    """Records for width n, with class/subclass always filled in.

    The N=64 dump has no class fields, so it is classified here. All widths use
    the same EXCLUDED_GENERATORS filter.
    """
    if n in _ROWS_CACHE:
        return _ROWS_CACHE[n]
    if n == 64:
        rows = load_constructive_records(64)
        for r in rows:
            gen = r["generator"]
            cls = class_of(gen)
            r["class"] = cls
            r["subclass"] = subclass_of(family_of(gen), cls, gen)
    else:
        rows = load_front_records(n)
    rows = [r for r in rows
            if (r.get("generator") or r.get("name")) not in EXCLUDED_GENERATORS]
    _ROWS_CACHE[n] = rows
    return rows


def analyze(n: int, pdk: str, flow: str = FLOW) -> dict[str, Any]:
    """Per-generator and per-class front stats for one (n, pdk, flow)."""
    key = (n, pdk, flow)
    if key in _ANALYSIS_CACHE:
        return _ANALYSIS_CACHE[key]

    per_gen: dict[str, dict[str, Any]] = {}
    for r in load_records(n):
        m = r.get("mappings", {}).get(pdk, {}).get(flow)
        if not m or not m.get("is_ok"):
            continue
        if m.get("area_um2") is None or m.get("delay_ps") is None:
            continue
        gen = r["generator"]
        e = per_gen.setdefault(
            gen, {"points": set(), "digests": set(),
                  "class": r["class"], "subclass": r["subclass"]})
        e["points"].add(mc._round_pt(m["area_um2"], m["delay_ps"]))
        e["digests"].add(r["digest"])

    gens = sorted(per_gen)
    union_points: set[tuple[float, float]] = set().union(
        *(per_gen[g]["points"] for g in gens))
    union_front = mc._front(union_points)
    ref = (1.05 * max(a for a, _ in union_front),
           1.05 * max(d for _, d in union_front))
    hv_union = mc._hypervolume(union_front, ref)

    gen_fronts = {g: mc._front(per_gen[g]["points"]) for g in gens}
    gen_rows = []
    for g in gens:
        front = gen_fronts[g]
        cov = sum(1 for a, d in union_front if mc._covers(front, a, d))
        excl = sum(
            1 for a, d in union_front
            if mc._covers(front, a, d)
            and sum(1 for g2 in gens if mc._covers(gen_fronts[g2], a, d)) == 1
        )
        gen_rows.append({
            "n": n, "pdk": pdk, "flow": flow, "generator": g,
            "class": per_gen[g]["class"], "subclass": per_gen[g]["subclass"],
            "n_nets": len(per_gen[g]["digests"]),
            "n_points": len(per_gen[g]["points"]),
            "solo_hv": mc._hypervolume(front, ref) / hv_union,
            "coverage": cov / len(union_front),
            "exclusive": excl,
            "front": front,
        })

    classes = sorted({per_gen[g]["class"] for g in gens},
                     key=CLASS_ORDER.index)
    cls_points: dict[str, set[tuple[float, float]]] = {}
    for g in gens:
        cls_points.setdefault(per_gen[g]["class"], set()).update(
            per_gen[g]["points"])
    cls_fronts = {c: mc._front(pts) for c, pts in cls_points.items()}
    cls_rows = []
    for c in classes:
        front = cls_fronts[c]
        cov = sum(1 for a, d in union_front if mc._covers(front, a, d))
        excl = sum(
            1 for a, d in union_front
            if mc._covers(front, a, d)
            and sum(1 for c2 in classes if mc._covers(cls_fronts[c2], a, d)) == 1
        )
        cls_rows.append({
            "n": n, "pdk": pdk, "flow": flow, "class": c,
            "n_points": len(cls_points[c]),
            "n_front": len(front),
            "coverage": cov / len(union_front),
            "exclusive": excl,
            "hv_full": mc._hypervolume(front, ref),
            "front": front,
        })

    out = {
        "n": n, "pdk": pdk, "flow": flow,
        "union_front": union_front, "ref": ref, "hv_union": hv_union,
        "gens": gen_rows, "classes": cls_rows,
    }
    _ANALYSIS_CACHE[key] = out
    return out


def derived_subclass_shares(n: int, pdk: str, flow: str = FLOW) -> dict[str, float]:
    """Solo HV share of each derived subclass vs the derived-only union front.

    Same convention as hv_subclass.py (union = derived classes only).
    """
    per_sub: dict[str, set[tuple[float, float]]] = defaultdict(set)
    for r in load_records(n):
        if r["class"] != "derived":
            continue
        m = r.get("mappings", {}).get(pdk, {}).get(flow)
        if not m or not m.get("is_ok"):
            continue
        if m.get("area_um2") is None or m.get("delay_ps") is None:
            continue
        per_sub[r["subclass"]].add(mc._round_pt(m["area_um2"], m["delay_ps"]))
    if not per_sub:
        return {}
    union_front = mc._front(set().union(*per_sub.values()))
    ref = (1.05 * max(a for a, _ in union_front),
           1.05 * max(d for _, d in union_front))
    hv_union = mc._hypervolume(union_front, ref)
    return {s: mc._hypervolume(mc._front(p), ref) / hv_union
            for s, p in per_sub.items()}


# --------------------------------------------------------------------------
# output helpers
# --------------------------------------------------------------------------

def write_csv(all_gen_rows: list[dict[str, Any]]) -> Path:
    path = OUT_DIR / "date_hv_generators.csv"
    cols = ["n", "pdk", "flow", "generator", "class", "subclass",
            "n_nets", "solo_hv", "coverage", "exclusive"]
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for r in all_gen_rows:
            w.writerow({c: r[c] for c in cols})
    return path


def print_class_tables() -> None:
    for pdk in PDKS:
        print(f"\n#### Coverage of the union front by class — {pdk}, {FLOW}\n")
        print("| class | " + " | ".join(f"N={n}" for n in WIDTHS) + " |")
        print("|---|" + "---|" * len(WIDTHS))
        for c in CLASS_ORDER:
            cells = []
            for n in WIDTHS:
                row = next((r for r in analyze(n, pdk)["classes"]
                            if r["class"] == c), None)
                cells.append(f"{row['coverage']:.4f}" if row else "—")
            print(f"| {CLASS_LABEL[c]} | " + " | ".join(cells) + " |")
        print("\nExclusive union-front points by class "
              f"— {pdk}, {FLOW}\n")
        print("| class | " + " | ".join(f"N={n}" for n in WIDTHS) + " |")
        print("|---|" + "---|" * len(WIDTHS))
        for c in CLASS_ORDER:
            cells = []
            for n in WIDTHS:
                row = next((r for r in analyze(n, pdk)["classes"]
                            if r["class"] == c), None)
                cells.append(f"{row['exclusive']}" if row else "—")
            print(f"| {CLASS_LABEL[c]} | " + " | ".join(cells) + " |")
        print("\n_N=64 has no PrefixGPT data: search stops at N=48._\n")


def print_n48_generator_tables(top_k: int = 15) -> None:
    for pdk in PDKS:
        rows = analyze(48, pdk)["gens"]
        rows = [r for r in rows if r["n_points"] > 0]
        by_hv = sorted(rows, key=lambda r: r["solo_hv"], reverse=True)
        sel = by_hv[:top_k]
        for r in rows:
            if r["class"] == "search" and r not in sel:
                sel.append(r)
        sel = sorted(sel, key=lambda r: r["solo_hv"], reverse=True)
        print(f"\n#### N=48, {pdk}, {FLOW} — top-{top_k} generators by solo HV "
              f"+ all search generators\n")
        print("| generator | class | subclass | #nets | solo HV | coverage | exclusive |")
        print("|---|---|---|---|---|---|---|")
        for r in sel:
            print(f"| {r['generator']} | {r['class']} | {r['subclass']} "
                  f"| {r['n_nets']} | {r['solo_hv']:.4f} "
                  f"| {r['coverage']:.4f} | {r['exclusive']} |")
        best_pg = max((r for r in rows if r["class"] == "search"),
                      key=lambda r: r["solo_hv"], default=None)
        if best_pg:
            print(f"\nbest search generator ({pdk}): {best_pg['generator']} "
                  f"solo_hv={best_pg['solo_hv']:.4f} #nets={best_pg['n_nets']}")
        # full per-generator numbers go to stdout for the paper text
        print("\n<details><summary>all generators with ≥1 mapped point</summary>\n")
        print("| generator | class | #nets | solo HV |")
        print("|---|---|---|---|")
        for r in sorted(rows, key=lambda r: r["solo_hv"], reverse=True):
            print(f"| {r['generator']} | {r['class']} | {r['n_nets']} "
                  f"| {r['solo_hv']:.4f} |")
        print("\n</details>")


# --------------------------------------------------------------------------
# sentinels
# --------------------------------------------------------------------------

def check_sentinels() -> bool:
    ok = True

    def fail(msg: str) -> None:
        nonlocal ok
        ok = False
        print(f"  FAIL  {msg}")

    def good(msg: str) -> None:
        print(f"  ok    {msg}")

    print("\n## Sentinel checks\n")

    # 1. derived-subclass solo shares vs derived union (informational).
    # Pre-fix the derived basket excluded span_bounded / lin_shih_walk*, so
    # the published gtbk [0.89, 0.99] / tail [0.62, 0.82] ranges no longer
    # apply; the shares are printed for tracking only.
    print("1. derived-subclass solo HV share vs derived union "
          "(informational; basket now includes span_bounded + lin_shih_walk*):\n")
    print("| N | pdk | gtbk | tail |")
    print("|---|---|---|---|")
    for n in WIDTHS[:4]:
        for pdk in PDKS:
            shares = derived_subclass_shares(n, pdk)
            g, t = shares.get("derived/gtbk"), shares.get("derived/tail")
            print(f"| {n} | {pdk} | {g:.4f} | {t:.4f} |")
    good("gtbk / tail shares printed (no hard range after reclassification)")

    # 2. exact cross-check of class coverage against metrics_summary.csv
    print("\n2. class coverage vs metrics_summary.csv "
          "(must match exactly):\n")
    summary = {}
    with open(OUT_DIR / "metrics_summary.csv") as f:
        for row in csv.DictReader(f):
            if row["flow"] != FLOW:
                continue
            summary[(int(row["n"]), row["pdk"], row["group"])] = row
    for n in WIDTHS[:4]:
        for pdk in PDKS:
            for c in ("classical", "zd_constructive", "derived", "search"):
                ref_row = summary.get((n, pdk, c))
                mine = next((r for r in analyze(n, pdk)["classes"]
                             if r["class"] == c), None)
                if ref_row is None or mine is None:
                    fail(f"missing row for n={n} {pdk} {c}")
                    continue
                if (abs(mine["coverage"] - float(ref_row["coverage"])) > 1e-12
                        or mine["exclusive"] != int(ref_row["exclusive"])):
                    fail(f"n={n} {pdk} {c}: mine cov={mine['coverage']} "
                         f"excl={mine['exclusive']} vs csv "
                         f"cov={ref_row['coverage']} excl={ref_row['exclusive']}")
    if ok:
        good("coverage/exclusive identical to metrics_summary.csv for "
             "N=16..48, both PDKs, all 4 classes")

    # 3. headline numbers with the final paper basket (hub/sparse/segmented/
    # span_bounded/tail_2burst/tail_jump excluded, scope.EXCLUDED_GENERATORS;
    # generic prefixgpt runs excluded — search = honest
    # PrefixGPT only). Union fronts (post-route, openroad_full_abc_dch):
    # asap7 N=16 26, N=48 57, N=64 37; ng45 N=16 33, N=48 56, N=64 53.
    # Reference values: post-FULL-remap facts (2026-09-20), tol 0.005.
    print("\n3. headline coverage numbers vs measured run-7 reference (±0.005):\n")
    ref48 = {  # (pdk, class): (lo, hi) allowed coverage at N=48
        ("asap7", "derived"): (42 / 57 - 0.005, 42 / 57 + 0.005),
        ("nangate45", "derived"): (0.8750 - 0.005, 0.8750 + 0.005),
        ("asap7", "zd_constructive"): (4 / 57 - 0.005, 4 / 57 + 0.005),
        ("nangate45", "zd_constructive"): (0.0536 - 0.005, 0.0536 + 0.005),
    }
    for (pdk, cls), (lo, hi) in ref48.items():
        got = next(r for r in analyze(48, pdk)["classes"]
                   if r["class"] == cls)["coverage"]
        if lo - 1e-9 <= got <= hi + 1e-9:
            good(f"{cls} N=48 {pdk}: {got:.4f} in [{lo:.4f}, {hi:.4f}]")
        else:
            fail(f"{cls} N=48 {pdk}: {got:.4f} outside [{lo:.4f}, {hi:.4f}]")
    # N=64 cells (asap7 union=37: zd 6/37, derived 31/37; ng45 union=53:
    # zd 3/53, derived 51/53)
    print("\n   N=64 cells (asap7 union=37: zd 6/37=0.1622, derived 31/37=0.8378; "
          "ng45 union=53: zd 3/53=0.0566, derived 51/53=0.9623):")
    ref64 = {  # (pdk, class): (lo, hi) allowed coverage at N=64
        ("asap7", "zd_constructive"): (6 / 37 - 0.005, 6 / 37 + 0.005),
        ("asap7", "derived"): (31 / 37 - 0.005, 31 / 37 + 0.005),
        ("nangate45", "zd_constructive"): (3 / 53 - 0.005, 3 / 53 + 0.005),
        ("nangate45", "derived"): (51 / 53 - 0.005, 51 / 53 + 0.005),
    }
    for pdk in PDKS:
        for cls in ("zd_constructive", "derived"):
            got = next((r for r in analyze(64, pdk)["classes"]
                        if r["class"] == cls), None)
            if got is None:
                continue
            lo, hi = ref64[(pdk, cls)]
            if lo - 1e-9 <= got["coverage"] <= hi + 1e-9:
                good(f"{cls} N=64 {pdk}: {got['coverage']:.4f} in [{lo:.4f}, {hi:.4f}]")
            else:
                fail(f"{cls} N=64 {pdk}: {got['coverage']:.4f} outside "
                     f"[{lo:.4f}, {hi:.4f}]")
    zd64 = next(r for r in analyze(64, "asap7")["classes"]
                if r["class"] == "zd_constructive")["coverage"]
    if abs(zd64 - 6 / 37) <= 1e-9:
        good("zd_constructive N=64 asap7 == 6/37 exactly "
             "(the 6 literature-covered points survived the exclusions)")
    else:
        fail(f"zd_constructive N=64 asap7: {zd64:.6f}, expected exactly 6/37")
    # N=16 facts: on 2026-09-19 the asap7 openroad_full_abc_dch mapping of
    # experiments/mapping_comparison/out_N16 was re-run on the FULL_RVT_TT
    # library (previously SIMPLE_RVT_FF; archive: out_N16_asap7pnr_SIMPLE_RVT_
    # FF_2025-08/, see mapping_comparison/README-LIBRARIES.md), and on
    # 2026-09-20 the honest-reward records (experiments/prefixgpt_comparison/
    # map_N16R) followed. The asap7 N=16 union front is now 26 pts (ng45
    # untouched at 33); search covers it almost entirely.
    ref16 = {
        ("asap7", "search"): 24 / 26,
        ("nangate45", "search"): 18 / 33,
        ("asap7", "derived"): 2 / 26,
        ("nangate45", "derived"): 17 / 33,
        ("asap7", "classical"): 1 / 26,
        ("nangate45", "classical"): 1 / 33,
        ("asap7", "zd_constructive"): 0 / 26,
        ("nangate45", "zd_constructive"): 1 / 33,
    }
    print("\n   N=16 cells (post-remap facts, ±0.005):")
    for (pdk, cls), want in ref16.items():
        got = next(r for r in analyze(16, pdk)["classes"]
                   if r["class"] == cls)["coverage"]
        if abs(got - want) <= 0.005 + 1e-9:
            good(f"{cls} N=16 {pdk}: {got:.4f} ≈ {want:.4f}")
        else:
            fail(f"{cls} N=16 {pdk}: {got:.4f}, expected ≈ {want:.4f}")

    print(f"\n{'ALL SENTINELS PASSED' if ok else 'SENTINEL FAILURES — investigate'}")
    return ok


def main() -> None:
    all_gen_rows: list[dict[str, Any]] = []
    for n in WIDTHS:
        for pdk in PDKS:
            a = analyze(n, pdk)
            print(f"N={n} {pdk}: union front {len(a['union_front'])} pts, "
                  f"{len(a['gens'])} generators, "
                  f"{sum(r['n_nets'] for r in a['gens'])} gen-net rows, "
                  f"hv_union={a['hv_union']:.6g}")
            all_gen_rows.extend(a["gens"])

    path = write_csv(all_gen_rows)
    print(f"\nwrote {path}")

    print_class_tables()
    print_n48_generator_tables()
    if not check_sentinels():
        raise RuntimeError("DATE 2027 sentinel checks failed")


if __name__ == "__main__":
    main()
