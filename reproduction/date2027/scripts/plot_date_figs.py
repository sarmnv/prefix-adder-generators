"""DATE 2027 figures: Pareto fronts, class coverage vs N, solo-HV vs #networks.

Three vector PDFs sized for a single IEEE column (~88 mm), fonts >= 8 pt:

  - date_fig_fronts_N{32,48}.pdf: class Pareto fronts at one width,
    openroad_full_abc_dch, stacked panels (asap7 / nangate45), log-log
    axes; classical networks are black markers (no connecting line) drawn
    on top of the other classes, with the named topologies (ripple,
    brent-kung, sklansky, kogge-stone, plus on-front non-coincident
    others) annotated at their mapped points;
  - date_fig_coverage_vs_N.pdf: class coverage of the union front vs width
    (N=16..64; PrefixGPT has no N=64 data, the search line stops at N=48);
  - date_fig_hv_vs_nnets.pdf: per-generator solo-HV share vs number of unique
    networks at N=48, both PDKs (colour = class, marker = PDK).

Data and conventions come from date_hv_per_generator (same rounding, same
reference point, same helpers from metrics.py).

Usage:
    PYTHONPATH=src python3 reproduction/date2027/scripts/plot_date_figs.py
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FuncFormatter  # noqa: E402

EXP_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(EXP_DIR))

import date_hv_per_generator as dh  # noqa: E402
import metrics as mc  # noqa: E402  (shared _front)
from data_io import ensure_out  # noqa: E402

ANALYSIS_DIR = ensure_out()  # noqa: E402
OUT_DIR = ANALYSIS_DIR / "figures"  # noqa: E402
OUT_DIR.mkdir(parents=True, exist_ok=True)  # noqa: E402

COL_W = 88 / 25.4  # IEEE column width, mm -> in

CLASS_COLOR = {
    "classical": "#7f7f7f",
    "zd_constructive": "#1f77b4",
    "derived": "#d62728",
    "search": "#2ca02c",
}
CLASS_MARKER = {
    "classical": "o",
    "zd_constructive": "s",
    "derived": "^",
    "search": "D",
}
CLASS_LABEL = dh.CLASS_LABEL
PDK_LABEL = {"asap7": "ASAP-7", "nangate45": "Nangate 45"}
PDK_MARKER = {"asap7": "o", "nangate45": "^"}

plt.rcParams.update({
    "font.size": 8.5,
    "axes.labelsize": 8.5,
    "axes.titlesize": 9,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.fontsize": 8,
    "lines.linewidth": 1.1,
    "lines.markersize": 3.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})


def _plain_log_axis(ax: plt.Axes, minor: bool = False) -> None:
    """Log axes with plain-number major ticks; minor=True labels every minor."""
    def fmt(v: float, _: int) -> str:
        return f"{v:g}"

    def fmt_minor(v: float, _: int) -> str:
        return f"{v:g}" if minor else ""

    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_formatter(FuncFormatter(fmt))
        axis.set_minor_formatter(FuncFormatter(fmt_minor))


def _class_legend() -> list[Line2D]:
    handles = [
        Line2D([], [], color="black", marker=CLASS_MARKER["classical"],
               linestyle="none", label=CLASS_LABEL["classical"]),
    ]
    handles += [
        Line2D([], [], color=CLASS_COLOR[c], marker=CLASS_MARKER[c],
               linestyle="-", label=CLASS_LABEL[c])
        for c in ("zd_constructive", "derived", "search")
    ]
    return handles


# --------------------------------------------------------------------------
# fig 1: class fronts at a given width (generated for N=32 and N=48)
# --------------------------------------------------------------------------

# Classical topologies that must always be labelled on the panels.
NAMED_CLASSICAL = {
    "ripple": "ripple",
    "brent_kung": "brent-kung",
    "sklansky": "sklansky",
    "kogge_stone": "KS",
}


def _classical_label_points(n: int, pdk: str) -> list[tuple[str, tuple[float, float]]]:
    """(label, point) pairs for the on-figure classical annotations.

    The named four always appear; any other classical topology is added
    only when it is non-dominated within the classical class and its mapped
    point does not coincide with an already-labelled one (e.g. at N=48
    knowles_s1 / ripple_tree coincide with han_carlson_1 and are skipped).
    """
    analysis = dh.analyze(n, pdk)
    cls_front = set(next(r["front"] for r in analysis["classes"]
                         if r["class"] == "classical"))
    gens = {r["generator"]: sorted(r["front"]) for r in analysis["gens"]
            if r["class"] == "classical" and r["front"]}
    labels: list[tuple[str, tuple[float, float]]] = []
    taken: list[tuple[float, float]] = []

    def distinct(p: tuple[float, float]) -> bool:
        return all(abs(p[0] - q[0]) > 1e-9 or abs(p[1] - q[1]) > 1e-9
                   for q in taken)

    for gen, name in NAMED_CLASSICAL.items():
        for p in gens.get(gen, []):
            if distinct(p):
                labels.append((name, p))
                taken.append(p)
    for gen in sorted(gens):
        if gen in NAMED_CLASSICAL:
            continue
        for p in gens[gen]:
            if p in cls_front and distinct(p):
                labels.append((gen.replace("_", "-"), p))
                taken.append(p)
    return labels


def _place_label(ax: plt.Axes, fig: plt.Figure, text: str,
                 xy: tuple[float, float], placed: list) -> None:
    """Annotate xy with text at the first offset whose box stays inside the
    axes and does not overlap an already-placed label."""
    renderer = fig.canvas.get_renderer()
    candidates = [(14, 4), (14, -4), (-14, 4), (-14, -4),
                  (16, 10), (16, -10), (-16, 10), (-16, -10),
                  (0, 12), (0, -12), (28, 0), (-28, 0),
                  (28, 9), (-28, 9), (28, -9), (-28, -9),
                  (-16, 16), (-16, -16), (16, 16), (16, -16),
                  (-42, 4), (-42, -4), (0, 18), (0, -18)]

    def make_ann(dx: float, dy: float):
        return ax.annotate(
            text, xy=xy, xytext=(dx, dy), textcoords="offset points",
            fontsize=7, color="#111111",
            ha="left" if dx >= 0 else "right", va="center",
            arrowprops=dict(arrowstyle="-", linewidth=0.55, color="#888888",
                            shrinkA=1, shrinkB=1))

    # pass 1: inside the axes and no overlap; pass 2: inside the axes only
    for require_clear in (True, False):
        for dx, dy in candidates:
            ann = make_ann(dx, dy)
            fig.canvas.draw()
            bb = ann.get_window_extent(renderer=renderer)
            axbb = ax.get_window_extent(renderer=renderer)
            inside = (bb.x0 >= axbb.x0 and bb.y0 >= axbb.y0
                      and bb.x1 <= axbb.x1 and bb.y1 <= axbb.y1)
            clear = all(not bb.overlaps(p) for p in placed)
            if inside and (clear or not require_clear):
                placed.append(bb)
                return
            ann.remove()
    # fallback: first candidate even if it overflows
    ann = make_ann(*candidates[0])
    fig.canvas.draw()
    placed.append(ann.get_window_extent(renderer=renderer))


def fig_fronts_n(n: int) -> Path:
    fig, axes = plt.subplots(2, 1, figsize=(COL_W, 4.2))
    fig.tight_layout(rect=(0.035, 0.13, 1, 0.94))
    fig.suptitle(f"$N = {n}$", fontsize=9)
    for ax, (pdk, tag) in zip(axes, (("asap7", "(a)"), ("nangate45", "(b)"))):
        analysis = dh.analyze(n, pdk)
        for c in ("zd_constructive", "derived", "search"):
            row = next(r for r in analysis["classes"] if r["class"] == c)
            front = sorted(row["front"])
            ax.plot([p[0] for p in front], [p[1] for p in front],
                    color=CLASS_COLOR[c], marker=CLASS_MARKER[c],
                    label=CLASS_LABEL[c], zorder=2)
        # classical: black markers only, no connecting line, on top
        cls_pts = sorted({p for r in analysis["gens"]
                          if r["class"] == "classical" and r["front"]
                          for p in r["front"]})
        ax.plot([p[0] for p in cls_pts], [p[1] for p in cls_pts],
                marker=CLASS_MARKER["classical"], color="black",
                linestyle="none", markersize=3.5,
                label=CLASS_LABEL["classical"], zorder=5)
        all_pts = cls_pts + list(analysis["union_front"])
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(min(p[0] for p in all_pts) * 0.90,
                    max(p[0] for p in all_pts) * 1.10)
        ax.set_ylim(min(p[1] for p in all_pts) * 0.93,
                    max(p[1] for p in all_pts) * 1.07)
        _plain_log_axis(ax, minor=True)
        placed: list = []
        for name, p in _classical_label_points(n, pdk):
            _place_label(ax, fig, name, p, placed)
        ax.grid(True, which="major", alpha=0.25, linewidth=0.5)
        ax.set_title(f"{tag} {PDK_LABEL[pdk]}")
        ax.set_ylabel("Delay (ps)")
    axes[0].tick_params(labelbottom=False)
    axes[1].set_xlabel("Area (µm²)")
    fig.legend(handles=_class_legend(), loc="lower center",
               bbox_to_anchor=(0.5, 0.0), ncol=2, frameon=False)
    out = OUT_DIR / f"date_fig_fronts_N{n}.pdf"
    fig.savefig(out)
    plt.close(fig)
    return out


# --------------------------------------------------------------------------
# fig 1b: method fronts at a given width — the four derived families drawn
# separately, all known ZD constructions pooled, search pooled
# --------------------------------------------------------------------------

FAMILY_STYLE = {
    "generalized_tbk_walk": ("gtbk_walk", "#d62728", "o"),
    "gtbk_lin": ("gtbk_lin", "#ff7f0e", "o"),
    "tail_burst": ("tail_burst", "#8c564b", "o"),
    "truncated_bk_pruned": ("TBKP", "#e377c2", "o"),
}


def fig_methods_n(n: int) -> Path:
    fig, axes = plt.subplots(2, 1, figsize=(COL_W, 4.2))
    fig.tight_layout(rect=(0.035, 0.21, 1, 0.94))
    fig.suptitle(f"$N = {n}$", fontsize=9)
    for ax, (pdk, tag) in zip(axes, (("asap7", "(a)"), ("nangate45", "(b)"))):
        analysis = dh.analyze(n, pdk)
        for gen, (label, color, marker) in FAMILY_STYLE.items():
            pts = {p for r in analysis["gens"]
                   if r["generator"] == gen and r["front"] for p in r["front"]}
            if not pts:
                continue
            front = sorted(mc._front(pts))
            ax.plot([p[0] for p in front], [p[1] for p in front],
                    color=color, marker=marker, markersize=2.8, label=label,
                    zorder=3)
        for c, color, marker in (("zd_constructive", "#1f77b4", "o"),
                                 ("search", "#2ca02c", "o")):
            row = next(r for r in analysis["classes"] if r["class"] == c)
            front = sorted(row["front"])
            ax.plot([p[0] for p in front], [p[1] for p in front],
                    color=color, marker=marker, markersize=2.8,
                    label=CLASS_LABEL[c], zorder=2)
        all_pts = list(analysis["union_front"])
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(min(p[0] for p in all_pts) * 0.90,
                    max(p[0] for p in all_pts) * 1.10)
        ax.set_ylim(min(p[1] for p in all_pts) * 0.93,
                    max(p[1] for p in all_pts) * 1.07)
        _plain_log_axis(ax, minor=True)
        # on the x axis skip minor labels at mantissas 8/9: they collide
        # with the neighbouring decade label in the wide Nangate45 range
        import math

        def fmt_minor_x(v: float, _: int) -> str:
            mant = v / 10 ** math.floor(math.log10(v))
            return f"{v:g}" if 2 <= round(mant) <= 7 else ""

        ax.xaxis.set_minor_formatter(FuncFormatter(fmt_minor_x))
        ax.grid(True, which="major", alpha=0.25, linewidth=0.5)
        ax.set_title(f"{tag} {PDK_LABEL[pdk]}")
        ax.set_ylabel("Delay (ps)")
    axes[0].tick_params(labelbottom=False)
    axes[1].set_xlabel("Area (µm²)")
    handles = [
        Line2D([], [], color=c, marker=m, linestyle="-", markersize=3.5,
               label=label)
        for _, (label, c, m) in FAMILY_STYLE.items()
    ]
    handles += [
        Line2D([], [], color="#1f77b4", marker="o", linestyle="-",
               markersize=3.5, label=CLASS_LABEL["zd_constructive"]),
        Line2D([], [], color="#2ca02c", marker="o", linestyle="-",
               markersize=3.5, label=CLASS_LABEL["search"]),
    ]
    fig.legend(handles=handles, loc="lower center",
               bbox_to_anchor=(0.5, 0.0), ncol=2, frameon=False)
    out = OUT_DIR / f"date_fig_methods_N{n}.pdf"
    fig.savefig(out)
    plt.close(fig)
    return out


# --------------------------------------------------------------------------
# fig 2: class coverage vs N
# --------------------------------------------------------------------------

def fig_coverage_vs_n() -> Path:
    fig, axes = plt.subplots(2, 1, figsize=(COL_W, 4.2))
    fig.tight_layout(rect=(0.07, 0.16, 1, 0.98))
    for ax, (pdk, tag) in zip(axes, (("asap7", "(a)"), ("nangate45", "(b)"))):
        for c in ("classical", "zd_constructive", "derived", "search"):
            xs, ys = [], []
            for n in dh.WIDTHS:
                row = next((r for r in dh.analyze(n, pdk)["classes"]
                            if r["class"] == c), None)
                if row is None:
                    continue  # no search data at N=64 — line stops at 48
                xs.append(n)
                ys.append(row["coverage"])
            ax.plot(xs, ys, color=CLASS_COLOR[c], marker=CLASS_MARKER[c],
                    label=CLASS_LABEL[c])
        ax.grid(True, axis="y", alpha=0.3, linewidth=0.5)
        ax.set_title(f"{tag} {PDK_LABEL[pdk]}")
        ax.set_ylabel("Front coverage")
        ax.set_ylim(-0.03, 1.03)
        ax.set_xlim(12, 70)
        ax.set_xticks(list(dh.WIDTHS))
        last_search = next(r for r in dh.analyze(48, pdk)["classes"]
                           if r["class"] == "search")["coverage"]
        ax.annotate("no PrefixGPT\nN=64 data",
                    xy=(48, last_search), xytext=(59.5, last_search + 0.14),
                    fontsize=8, ha="center",
                    arrowprops=dict(arrowstyle="-", linewidth=0.6,
                                    color=CLASS_COLOR["search"]))
    axes[0].tick_params(labelbottom=False)
    axes[1].set_xlabel("Adder width N (bits)")
    fig.legend(handles=_class_legend(), loc="lower center",
               bbox_to_anchor=(0.5, 0.0), ncol=2, frameon=False)
    out = OUT_DIR / "date_fig_coverage_vs_N.pdf"
    fig.savefig(out)
    plt.close(fig)
    return out


# --------------------------------------------------------------------------
# fig 3: solo HV vs #unique networks, N=48
# --------------------------------------------------------------------------

def fig_hv_vs_nnets() -> Path:
    rows = []
    with open(ANALYSIS_DIR / "date_hv_generators.csv") as f:
        for r in csv.DictReader(f):
            if int(r["n"]) == 48:
                rows.append(r)
    pt = {(r["generator"], r["pdk"]): (float(r["n_nets"]),
                                       float(r["solo_hv"]))
          for r in rows}

    fig, ax = plt.subplots(figsize=(COL_W, 4.4))
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    for r in rows:
        cls, pdk = r["class"], r["pdk"]
        ax.plot(float(r["n_nets"]), float(r["solo_hv"]),
                marker=PDK_MARKER[pdk], color=CLASS_COLOR[cls],
                markersize=4.5 if pdk == "asap7" else 5.5,
                markerfacecolor="none" if pdk == "nangate45" else CLASS_COLOR[cls],
                markeredgewidth=1.0, linestyle="none", alpha=0.85)
    ax.set_xscale("log")
    _plain_log_axis(ax)
    ax.grid(True, axis="y", alpha=0.3, linewidth=0.5)
    ax.set_xlabel("Unique networks per generator (#)")
    ax.set_ylabel("Solo HV share")
    ax.set_xlim(0.8, 7000)
    ax.set_ylim(-0.08, 1.18)

    arrow = dict(arrowstyle="-", linewidth=0.6, color="#999999",
                 shrinkA=1, shrinkB=3)

    def ann(text: str, gen: str, pdk: str, xt: float, yt: float,
            ha: str = "left") -> None:
        x, y = pt[(gen, pdk)]
        ax.annotate(text, xy=(x, y), xytext=(xt, yt), ha=ha, fontsize=8,
                    color="#333333", arrowprops=arrow)

    # left/top rows (ASAP-7 instances)
    ann("generalized_tbk_walk", "generalized_tbk_walk", "asap7", 1.0, 1.14)
    ann("gtbk_lin", "gtbk_lin", "asap7", 1.0, 1.085)
    ann("truncated_bk_pruned", "truncated_bk_pruned", "asap7", 1.0, 1.03)
    ann("best [asap7]: prefixgpt_nangate45_abc_dch_adp",
        "prefixgpt_nangate45_abc_dch_adp", "asap7", 1.0, 0.975)
    ann("brent_kung", "brent_kung", "asap7", 1.8, 0.70)
    ann("kogge_stone", "kogge_stone", "asap7", 2.5, 0.075)  # both PDKs at (1, 0)

    # ZD-constructive cluster, labelled from the empty middle-right zone
    ann("zhu", "zhu", "asap7", 170, 0.955)
    ann("lin_shih /\nlin_shih_walk*", "lin_shih", "asap7", 170, 0.895)
    ann("zimmermann", "zimmermann", "asap7", 70, 0.82)
    ann("snir", "snir", "asap7", 60, 0.74)

    # bottom-left two-row label (best Nangate 45 search generator)
    ann("best search [nangate45]:\nprefixgpt_asap7_abc_dch_adp",
        "prefixgpt_asap7_abc_dch_adp", "nangate45", 2.0, 0.36)

    # right-side row
    ann("tail_burst [n45]", "tail_burst", "nangate45", 6500, 0.70, "right")

    class_handles = [
        Line2D([], [], marker="o", color=CLASS_COLOR[c], linestyle="none",
               label=CLASS_LABEL[c])
        for c in ("classical", "zd_constructive", "derived", "search")
    ]
    pdk_handles = [
        Line2D([], [], marker=PDK_MARKER[p], color="#555555", linestyle="none",
               markersize=6,
               markerfacecolor="none" if p == "nangate45" else "#555555",
               label=PDK_LABEL[p])
        for p in dh.PDKS
    ]
    leg1 = ax.legend(handles=class_handles, loc="lower center",
                     bbox_to_anchor=(0.60, 0.035), frameon=False,
                     handletextpad=0.2, borderaxespad=0.0)
    ax.add_artist(leg1)
    ax.legend(handles=pdk_handles, loc="lower center", frameon=False,
              bbox_to_anchor=(0.60, 0.30), handletextpad=0.2,
              borderaxespad=0.0, ncol=2, columnspacing=0.8)
    out = OUT_DIR / "date_fig_hv_vs_nnets.pdf"
    fig.savefig(out)
    plt.close(fig)
    return out


def main() -> None:
    for fn in (lambda: fig_fronts_n(32), lambda: fig_fronts_n(48),
               lambda: fig_methods_n(32), lambda: fig_methods_n(48),
               fig_coverage_vs_n, fig_hv_vs_nnets):
        print(f"wrote {fn()}")


if __name__ == "__main__":
    main()
