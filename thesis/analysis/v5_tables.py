"""Tables of the final model (v5) for the thesis and the slides, read from saved outputs.

    .venv312/Scripts/python -m thesis.analysis.v5_tables

Reads outputs_v5/kinase_report.csv (one row per Test 2 kinase: the v5 paired
shift and its null rule, the v4 and v3 columns, RokaiXplorer, expression and
activity v1/v2 columns) and outputs_v5/after_v5/focus_sites_v5.csv. Runs
nothing. Writes thesis/analysis/out/v5_candidates.csv (the 23 candidates, by
margin), v5_focus_sites.csv and v5_tables.txt (the numbers quoted in the text).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

REPORT = Path("outputs_v5/kinase_report.csv")
FOCUS = Path("outputs_v5/after_v5/focus_sites_v5.csv")
OUT = Path("thesis/analysis/out")

COLS = {
    "v5_paired_median": "median_d",
    "v5_paired_mean": "mean_d",
    "v5_pct_improved": "pct_sites_improved",
    "v5_paired_median_null_max": "null_max",
    "v5_paired_median_margin": "margin",
    "v5_paired_median_holm_z": "holm_z",
    "stratum": "stratum",
    "catalytic": "catalytic",
    "test2": "test2",
    "n_psp_substrates": "n_psp_substrates",
    "motif_has_matrix": "motif_matrix",
    "rokai2_zscore": "rokai_z_minsubs2",
    "rokai1_zscore": "rokai_z_minsubs1",
    "protein_log2fc": "protein_log2fc",
    "protein_bh": "protein_bh",
    "rna_log2fc": "rna_log2fc",
    "rna_bh": "rna_bh",
    "act_v1_z": "activity_v1_z",
    "act_v2_z": "activity_v2_z",
    "v3_paired_candidate": "v3_candidate",
    "v4_paired_median_candidate": "v4_candidate",
}


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    r = pd.read_csv(REPORT, index_col=0)
    c = r.loc[r["v5_paired_median_candidate"].astype(bool), list(COLS)].rename(columns=COLS)
    c = c.assign(_a=c["median_d"].abs()).sort_values(["margin", "_a"], ascending=False).drop(columns="_a")
    c.index.name = "kinase"
    c.to_csv(OUT / "v5_candidates.csv")
    f = pd.read_csv(FOCUS)
    f.to_csv(OUT / "v5_focus_sites.csv", index=False)

    L = [f"v5 candidates: {len(c)}"]
    L.append(f"  gained in tumor (median d < 0): {int((c['median_d'] < 0).sum())}")
    L.append(
        f"  catalytic yes: {int((c['catalytic'] == 'yes').sum())}; no: {', '.join(c.index[c['catalytic'] != 'yes'])}"
    )
    L.append(f"  margin range {c['margin'].min():.0f} to {c['margin'].max():.0f}")
    L.append(f"  Test 2: " + ", ".join(f"{k} {v}" for k, v in c["test2"].value_counts().items()))
    L.append(f"  with a Kinase Library matrix: {int(c['motif_matrix'].astype(bool).sum())}")
    for col, lab in (
        ("rokai_z_minsubs2", "RokaiXplorer minsubs 2"),
        ("rokai_z_minsubs1", "RokaiXplorer minsubs 1"),
    ):
        s = c[col].dropna()
        agree = int((np.sign(s) == -np.sign(c.loc[s.index, "median_d"])).sum())
        L.append(
            f"  scored by {lab}: {len(s)}; up {int((s > 0).sum())}, down {int((s < 0).sum())}; "
            f"direction agrees with the shift (gain and up, or loss and down): {agree}"
        )
    pb = c["protein_bh"].dropna()
    L.append(f"  protein measured {len(pb)}, BH < 0.05 {int((pb < 0.05).sum())}")
    rb = c["rna_bh"].dropna()
    L.append(f"  RNA measured {len(rb)}, BH < 0.05 {int((rb < 0.05).sum())}")
    a = c[["activity_v1_z", "activity_v2_z"]].dropna()
    L.append(
        f"  activity v1 and v2 both scored {len(a)}; direction changes {int((np.sign(a['activity_v1_z']) != np.sign(a['activity_v2_z'])).sum())}"
    )
    L.append(
        f"  also v3 candidate: {', '.join(c.index[c['v3_candidate'].astype(bool)]) or 'none'}; also v4: {', '.join(c.index[c['v4_candidate'].astype(bool)]) or 'none'}"
    )
    L.append("")
    L.append(c.round(3).to_string())
    (OUT / "v5_tables.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
