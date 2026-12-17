"""Recompute the DATE 2027 analysis and figures from canonical saved results."""

from __future__ import annotations

import sys
from pathlib import Path

REPRO_ROOT = Path(__file__).resolve().parent
REPO_ROOT = REPRO_ROOT.parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))
sys.path.insert(0, str(REPRO_ROOT / "scripts"))

import bk_recipe  # noqa: E402
import date_hv_per_generator  # noqa: E402
import metrics  # noqa: E402
import plot_date_figs  # noqa: E402
import scalability  # noqa: E402
from data_io import OUT_DIR, validate_manifest  # noqa: E402

EXPECTED_FIGURES = {
    "date_fig_fronts_N32.pdf",
    "date_fig_fronts_N48.pdf",
    "date_fig_methods_N32.pdf",
    "date_fig_methods_N48.pdf",
    "date_fig_coverage_vs_N.pdf",
    "date_fig_hv_vs_nnets.pdf",
}


def main() -> None:
    count = validate_manifest()
    print(f"Validated {count} canonical data files")

    metrics.main()
    date_hv_per_generator.main()
    bk_recipe.main()
    scalability.main()
    plot_date_figs.main()

    figure_dir = OUT_DIR / "figures"
    for name in EXPECTED_FIGURES:
        path = figure_dir / name
        if not path.is_file() or not path.read_bytes().startswith(b"%PDF"):
            raise RuntimeError(f"missing or invalid figure: {path}")
    print(f"Reproduction complete. Results written to {OUT_DIR}")


if __name__ == "__main__":
    main()
