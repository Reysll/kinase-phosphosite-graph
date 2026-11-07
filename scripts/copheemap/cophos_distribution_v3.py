"""Distribution of all pairwise co-phosphorylation r, Normal and Tumor.

    .venv312/Scripts/python -m scripts.copheemap.cophos_distribution_v3

Same site matrices and same Pearson r as the graph builder
(src.graph.build_copheemap_network, src.graph.blockwise_corr): pairwise-
complete r over shared samples, at least 6 shared samples, upper triangle.
r is computed block by block and only histogram counts are kept (2,000 bins of
width 0.001 on [-1, 1]), so the 85 million values are never held.

Cut-offs drawn:
  p98, the graph rule: r >= 98th percentile of positive r, r <= 2nd percentile
       of negative r (values from outputs_v3/edge_rules/edge_rule_table.txt);
  p80, the old rule, the same definition at 80 / 20, read from the
       histogram (accurate to the bin width, 0.001).

Writes outputs_v3/figures/cophos_distribution.png (300 dpi) and
cophos_distribution_bins.csv.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import src.graph.build_copheemap_network as bc
from scripts.copheemap.diffsites_v3 import MIN_IDENTIFIED, site_rows
from src.graph.blockwise_corr import _block, _prepare

OUT = Path("outputs_v3/figures")
EDGES = np.linspace(-1.0, 1.0, 2001)
MIN_COMMON = 6
BLOCK = 512
P98 = {"Normal": (0.476, -0.414), "Tumor": (0.428, -0.372)}
COLOURS = {"Normal": "#2b6cb0", "Tumor": "#c05621"}


def histogram(mat: pd.DataFrame) -> np.ndarray:
    z, m, z2 = _prepare(mat)
    n = len(z)
    cols = np.arange(n)
    counts = np.zeros(len(EDGES) - 1, dtype=np.int64)
    for s in range(0, n, BLOCK):
        e = min(s + BLOCK, n)
        r, _ = _block(z, m, z2, s, e, MIN_COMMON)
        v = r[cols[None, :] > np.arange(s, e)[:, None]]
        counts += np.histogram(v[~np.isnan(v)], bins=EDGES)[0]
    return counts


def percentile_from_bins(counts: np.ndarray, sign: int, q: float) -> float:
    """q-th percentile of the positive (sign 1) or negative (-1) r, from bins."""
    mid = (EDGES[:-1] + EDGES[1:]) / 2
    sel = mid > 0 if sign > 0 else mid < 0
    c, edges_hi = counts[sel], EDGES[1:][sel]
    cum = np.cumsum(c) / c.sum()
    return float(edges_hi[np.searchsorted(cum, q / 100)])


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    sites = site_rows()
    counts = {}
    for cond in ("Normal", "Tumor"):
        mat = bc._condition_matrix(bc.FILTERED / f"phospho_{cond}.tsv.gz", sites, MIN_IDENTIFIED)
        counts[cond] = histogram(mat)
        print(f"{cond}: {mat.shape[0]:,} sites, {counts[cond].sum():,} pairs", flush=True)

    df = pd.DataFrame({"r_low": EDGES[:-1], "r_high": EDGES[1:]})
    for cond, c in counts.items():
        df[f"count_{cond.lower()}"] = c
    df.to_csv(OUT / "cophos_distribution_bins.csv", index=False)

    lines = ["cut-offs (from bins, width 0.001)"]
    p80 = {}
    for cond, c in counts.items():
        p80[cond] = (percentile_from_bins(c, 1, 80), percentile_from_bins(c, -1, 20))
        chk = (percentile_from_bins(c, 1, 98), percentile_from_bins(c, -1, 2))
        lines.append(
            f"  {cond}: pairs {c.sum():,}, positive {c[EDGES[:-1] >= 0].sum():,}; "
            f"p80 r >= {p80[cond][0]:.3f} / <= {p80[cond][1]:.3f}; "
            f"p98 from bins {chk[0]:.3f} / {chk[1]:.3f} (table {P98[cond][0]} / {P98[cond][1]})"
        )
    (OUT / "cophos_distribution_cutoffs.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))

    fig, ax = plt.subplots(figsize=(8, 4.8))
    mid = (EDGES[:-1] + EDGES[1:]) / 2
    for cond, c in counts.items():
        dens = c / c.sum() / 0.001
        ax.plot(
            mid, dens, color=COLOURS[cond], lw=1.4, label=f"{cond} ({c.sum() / 1e6:.1f}M pairs)"
        )
        for v in P98[cond]:
            ax.axvline(v, color=COLOURS[cond], ls="--", lw=1)
        for v in p80[cond]:
            ax.axvline(v, color=COLOURS[cond], ls=":", lw=1)
    ax.plot([], [], color="grey", ls="--", label="p98 cut-offs (graph)")
    ax.plot([], [], color="grey", ls=":", label="p80 cut-offs (old rule)")
    ax.set_xlim(-1, 1)
    ax.set_xlabel("Pearson r between two phosphosites (at least 6 shared samples)")
    ax.set_ylabel("density")
    ax.set_title("Co-phosphorylation, all site pairs, CoPheeMap HCC")
    ax.legend(frameon=False, fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(OUT / "cophos_distribution.png", dpi=300)
    print(f"wrote {OUT / 'cophos_distribution.png'}")


if __name__ == "__main__":
    main()
