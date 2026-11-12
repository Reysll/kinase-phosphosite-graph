"""Experiment 2 (CoPheeMap) figures, drawn from saved outputs only.

    .venv312/Scripts/python -m thesis.figures.make_figures_exp2

No graph is built and no embedding is fitted. Sources:
  3.2  outputs_v3/figures/cophos_distribution.png (copied as drawn)
  3.3  outputs_v3/graph/copheemap_* through thesis.analysis.copheemap_audit
  4.3  the eigenvalues returned by the spectral solver on the CoPheeMap cancer
       graph, saved by scripts/copheemap/smoke_v4.py in outputs_v4/smoke/smoke_stats.json
  5.x  the Experiment 2 result figures (added with Chapter V)
make_figures.py calls these functions for the same figure numbers.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path("thesis/figures")
INK, MUTED, GREY, ACCENT, BLUE = "#2b2b2b", "#6b7280", "#a3a8ae", "#c2410c", "#1f5fa8"


def _style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=8)


def fig_3_2_cophos() -> None:
    """Co-phosphorylation r distribution, Normal and Tumor (CoPheeMap)."""
    shutil.copyfile("outputs_v3/figures/cophos_distribution.png", OUT / "fig_3_2_cophos.png")


def fig_3_3_components() -> None:
    """Component sizes of the CoPheeMap embedding graphs."""
    from thesis.analysis.copheemap_audit import main

    main()


def fig_4_3_spectrum() -> None:
    """Lowest eigenvalues returned by the solver, CoPheeMap cancer graph."""
    d = json.loads(Path("outputs_v4/smoke/smoke_stats.json").read_text())
    vals = np.array(d["eigenvalues"]["v3"], dtype=float)
    comps = int(d["stats"]["v3_components"])
    x = np.arange(1, len(vals) + 1)
    near = vals < 1e-6
    fig, ax = plt.subplots(figsize=(6.4, 3.6), dpi=200)
    ax.axvspan(
        0.5,
        comps + 0.5,
        color="#f3e3d8",
        zorder=0,
        label=f"dropped by the repair ({comps}, one per component)",
    )
    ax.scatter(
        x[near],
        np.maximum(vals[near], 1e-9),
        s=16,
        color=ACCENT,
        zorder=3,
        label=f"numerically zero ({int(near.sum())})",
    )
    ax.scatter(x[~near], vals[~near], s=16, color=BLUE, zorder=3, label="non-zero")
    ax.set_yscale("log")
    ax.set_xlabel("eigenvalue index, smallest first")
    ax.set_ylabel("eigenvalue (zeros drawn at 1e-9)")
    _style(ax)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "fig_4_3_spectrum.png")
    plt.close(fig)
    pd.DataFrame({"index": x, "eigenvalue": vals}).to_csv(OUT / "fig_4_3_spectrum.csv", index=False)


FIGS = {"3_2": fig_3_2_cophos, "3_3": fig_3_3_components, "4_3": fig_4_3_spectrum}


def main() -> None:
    for k, f in FIGS.items():
        f()
        print(f"figure {k}")


if __name__ == "__main__":
    main()
