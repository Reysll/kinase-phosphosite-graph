"""Thesis version of the activity v1 vs v2 scatter.

    .venv312/Scripts/python -m scripts.copheemap.activity_figure_v3

Reads outputs_v3/kinase_report.csv (act_v1_z, act_v2_z, from kinase_report_v3)
and redraws outputs_v3/figures/activity_v1_v2.png: dashed lines at
z = +-1.96 on both axes, labels only on the 8 direction flips with the
largest |v2 z|, set in two staggered columns with leader lines so no labels
overlap, and the caption computed from the data.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPORT = Path("outputs_v3/kinase_report.csv")
FIG = Path("outputs_v3/figures/activity_v1_v2.png")
Z = 1.96
N_LABEL = 8


def _spread(y: np.ndarray, gap: float) -> np.ndarray:
    """Label heights in the order given, at least `gap` apart, as close to y as possible."""
    out = y.astype(float).copy()
    for i in range(1, len(out)):
        out[i] = max(out[i], out[i - 1] + gap)
    return out - max(0.0, (out[-1] - y[-1]) / 2) if len(out) else out


def main(fig_path: Path = FIG) -> None:
    r = pd.read_csv(REPORT, index_col=0).dropna(subset=["act_v1_z", "act_v2_z"])
    x, y = r["act_v1_z"], r["act_v2_z"]
    flip = np.sign(x) != np.sign(y)
    n_small = int((flip & (x.abs() < Z)).sum())
    caption = (
        f"{int(flip.sum())} of {len(r)} kinases change direction; "
        f"{n_small} of those have |curated-substrate z| < 1.96."
    )

    ink, muted, grey, accent = "#2b2b2b", "#6b7280", "#a3a8ae", "#c2410c"
    fig, ax = plt.subplots(figsize=(7.2, 6.4), dpi=200)
    for v in (-Z, Z):
        ax.axvline(v, color=muted, lw=0.8, ls=(0, (4, 3)), zorder=0)
        ax.axhline(v, color=muted, lw=0.8, ls=(0, (4, 3)), zorder=0)
    ax.axhline(0, color="#d9d9d9", lw=0.8, zorder=0)
    ax.axvline(0, color="#d9d9d9", lw=0.8, zorder=0)
    ax.scatter(
        x[~flip],
        y[~flip],
        s=22,
        color=grey,
        edgecolor="white",
        lw=0.6,
        zorder=2,
        label=f"same direction ({int((~flip).sum())})",
    )
    ax.scatter(
        x[flip],
        y[flip],
        s=24,
        color=accent,
        edgecolor="white",
        lw=0.6,
        zorder=3,
        label=f"direction changes ({int(flip.sum())})",
    )

    lab = r.loc[flip].assign(a=y[flip].abs()).sort_values("a", ascending=False).head(N_LABEL)
    xmin, xmax = x.min(), x.max()
    for sign, lx, ha in ((1, xmin - 0.3, "right"), (-1, 2.6, "left")):
        g = lab.loc[np.sign(lab["act_v2_z"]) == sign].sort_values("act_v2_z")
        ly = _spread(g["act_v2_z"].to_numpy(), 1.1)
        for (k, row), yy in zip(g.iterrows(), ly):
            ax.annotate(
                k,
                xy=(row["act_v1_z"], row["act_v2_z"]),
                xytext=(lx, yy),
                textcoords="data",
                ha=ha,
                va="center",
                fontsize=8,
                color=ink,
                arrowprops=dict(arrowstyle="-", color=muted, lw=0.6, shrinkA=2, shrinkB=3),
            )
    ax.set_xlim(min(xmin, -Z) - 3.2, max(xmax, Z) + 0.6)
    ax.set_xlabel("activity from curated substrates, PhosphoSitePlus (KSEA z)", color=ink)
    ax.set_ylabel("activity from motif-predicted substrates, percentile >= 90 (KSEA z)", color=ink)
    ax.tick_params(colors=muted)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(muted)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.text(0.5, 0.01, caption, ha="center", va="bottom", fontsize=9, color=ink)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    fig.savefig(fig_path)
    plt.close(fig)
    print(caption)
    print(f"labelled: {', '.join(lab.index)}")


if __name__ == "__main__":
    main()
