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


def fig_5_5_pct_improved() -> None:
    """Percentage of sites improved per kinase, the three Experiment 2 models."""
    r = pd.read_csv("outputs_v5/kinase_report.csv", index_col=0)
    v3 = pd.read_csv("outputs_v3/paired/paired_kinases.csv", index_col=0)["pct_improved"]
    series = [
        ("embedding-feature model", v3.reindex(r.index), GREY),
        ("motif-augmented model", r["v4_pct_improved"], BLUE),
        ("pair-only model", r["v5_pct_improved"], ACCENT),
    ]
    fig, axes = plt.subplots(3, 1, figsize=(6.4, 5.2), dpi=200, sharex=True)
    bins = np.arange(0, 102.5, 2.5)
    rows = []
    for ax, (name, x, c) in zip(axes, series):
        x = x.dropna()
        ext = int(((x <= 5) | (x >= 95)).sum())
        ax.hist(x, bins=bins, color=c, edgecolor="white", linewidth=0.4)
        ax.set_title(f"{name}: {ext} of {len(x)} kinases at 5% or less, or 95% or more", fontsize=8, loc="left", color=INK)
        ax.set_ylabel("kinases", fontsize=8)
        _style(ax)
        rows += [{"model": name, "kinase": k, "pct_improved": v} for k, v in x.items()]
    axes[-1].set_xlabel("sites where the kinase ranks better in the cancer graph (%)", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "fig_5_5_pct_improved.png")
    plt.close(fig)
    pd.DataFrame(rows).to_csv(OUT / "fig_5_5_pct_improved.csv", index=False)


def fig_5_6_margins() -> None:
    """Pair-only model: absolute median shift against the largest of 50 null shifts."""
    r = pd.read_csv("outputs_v5/kinase_report.csv", index_col=0)
    x = r["v5_paired_median_null_max"]
    y = r["v5_paired_median"].abs()
    cand = r["v5_paired_median_candidate"].astype(bool)
    degen = r["v5_paired_median_degenerate_null"].astype(bool)
    beat = r["v5_paired_median_beats_all"].astype(bool) & ~cand & ~degen
    other = ~cand & ~degen & ~beat
    fig, ax = plt.subplots(figsize=(6.0, 4.4), dpi=200)
    lim = float(max(x.max(), y.max())) * 1.3
    ax.plot([0, lim], [0, lim], color=MUTED, lw=0.8, ls=(0, (4, 3)), zorder=1, label="real shift = null maximum")
    jit = np.random.default_rng(0).uniform(-0.15, 0.15, len(r))
    ax.scatter(x[other] + jit[other], y[other] + jit[other], s=9, color=GREY, label=f"does not beat every null ({int(other.sum())})", zorder=2)
    ax.scatter(x[degen] + jit[degen], y[degen] + jit[degen], s=16, marker="x", color=BLUE, label=f"degenerate null, held out ({int(degen.sum())})", zorder=3)
    ax.scatter(x[beat] + jit[beat], y[beat] + jit[beat], s=16, marker="D", color=INK, label=f"beats every null, fails Holm ({int(beat.sum())})", zorder=3)
    ax.scatter(x[cand] + jit[cand], y[cand] + jit[cand], s=18, color=ACCENT, label=f"candidate ({int(cand.sum())})", zorder=4)
    ax.set_xscale("symlog", linthresh=2)
    ax.set_yscale("symlog", linthresh=2)
    ax.set_xlim(-0.5, lim)
    ax.set_ylim(-0.5, lim)
    ax.set_xlabel("largest absolute median shift over 50 nulls (ranks)")
    ax.set_ylabel("absolute real median shift (ranks)")
    _style(ax)
    ax.legend(frameon=False, fontsize=7.5, loc="upper left")
    fig.tight_layout()
    fig.savefig(OUT / "fig_5_6_margins.png")
    plt.close(fig)
    pd.DataFrame({"null_max": x, "abs_median_shift": y, "candidate": cand, "degenerate_null": degen}).to_csv(OUT / "fig_5_6_margins.csv")


def fig_5_7_activity() -> None:
    """Kinase activity from curated and from motif-predicted substrates.

    Redrawn from outputs_v3/kinase_report.csv by the same plotting code that
    drew outputs_v3/figures/activity_v1_v2.png, with the axis labels naming the
    two substrate sets; the data and the layout are unchanged.
    """
    from scripts.copheemap.activity_figure_v3 import main as draw

    draw(OUT / "fig_5_7_activity.png")


FIGS = {"3_2": fig_3_2_cophos, "3_3": fig_3_3_components, "4_3": fig_4_3_spectrum,
    "5_5": fig_5_5_pct_improved,
    "5_6": fig_5_6_margins,
    "5_7": fig_5_7_activity,
}


def main() -> None:
    for k, f in FIGS.items():
        f()
        print(f"figure {k}")


if __name__ == "__main__":
    main()
