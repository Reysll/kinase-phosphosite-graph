"""Kinase activity v1 vs v2, focus sites and the per-kinase report.

    .venv312/Scripts/python -m scripts.copheemap.kinase_report_v3

Run after paired_v3 (with and without --motif), kinase_expression_v3 and
kinlib_score. No rerun of any model.

Activity (step 6). One method for both: every measured site's log2FC (Tumor
vs Normal, outputs_v3/diffsites/diffsites_all.csv) is z-scored over all
measured sites; a kinase's score is the mean z of its substrates times
sqrt(m), the KSEA z-score, with a two-sided normal p and BH. At least 2
substrates (RokaiXplorer minsubs 2).
  v1: substrates = its PhosphoSitePlus sites among the measured sites
      (phosphorylates edges of the CoPheeMap graph)
  v2: substrates = measured sites where its motif percentile >= 90
Writes outputs_v3/figures/activity_v1_v2.png (top 10 discordant labelled:
the largest |rank v1 - rank v2| among kinases scored by both).

Focus sites (step 7): log2FC and BH, PSP kinases, our top 10 in healthy and
in cancer (strict ranks, real run), every listed kinase's rank in both graphs
and its motif percentile. outputs_v3/focus_sites.csv.

Report (step 8): outputs_v3/kinase_report.csv, one row per Test 2 kinase.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from scripts.copheemap.paired_v3 import CACHE, axes

DIFF = Path("outputs_v3/diffsites/diffsites_all.csv")
EDGES = Path("outputs_v3/graph/copheemap_edges.csv.gz")
MOTIF = Path("outputs_v3/kinlib/motif_percentile_ours.csv.gz")
HOLM = Path("outputs_v3/strict50/holm/test3/test3_v3_kinases.csv")
PAIRED = Path("outputs_v3/paired/paired_kinases.csv")
PMOTIF = Path("outputs_v3/paired_motif/paired_motif_kinases.csv")
EXPR = Path("outputs_v3/kinase_expression/kinase_expression.csv")
FIG = Path("outputs_v3/figures/activity_v1_v2.png")
OUT = Path("outputs_v3")
FOCUS = [
    "SITE:NPM1-S254",
    "SITE:NPM1-T199",
    "SITE:NPM1-S70",
    "SITE:SQSTM1-T269",
    "SITE:SQSTM1-S272",
    "SITE:TOP2A-S1106",
    "SITE:TPX2-S738",
    "SITE:MCM2-S139",
]
MIN_SUBS = 2
MOTIF_MIN = 90.0
_L: list[str] = []


def say(s: str = "") -> None:
    print(s)
    _L.append(s)


def bh(p: np.ndarray) -> np.ndarray:
    n = len(p)
    order = np.argsort(p)
    adj = np.minimum.accumulate((p[order] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(adj, 0, 1)
    return out


def ksea(subs: dict[str, set[str]], z: pd.Series, tag: str) -> pd.DataFrame:
    rows = {}
    for k, s in subs.items():
        s = [x for x in s if x in z.index]
        if len(s) >= MIN_SUBS:
            rows[k] = {f"{tag}_n_subs": len(s), f"{tag}_z": z[s].mean() * np.sqrt(len(s))}
    df = pd.DataFrame.from_dict(rows, orient="index")
    df[f"{tag}_p"] = 2 * stats.norm.sf(df[f"{tag}_z"].abs())
    df[f"{tag}_bh"] = bh(df[f"{tag}_p"].to_numpy())
    return df


def activity(kin: pd.Index, psp: pd.DataFrame, motif: pd.DataFrame) -> pd.DataFrame:
    d = pd.read_csv(DIFF).set_index("site_node_id")["log2fc"]
    z = (d - d.mean()) / d.std(ddof=1)
    v1 = {k: set(g) for k, g in psp.groupby("source")["target"]}
    v2 = {k: set(motif.index[motif[k] >= MOTIF_MIN]) for k in motif.columns}
    act = ksea({k: v1.get(k, set()) for k in kin}, z, "act_v1").join(
        ksea({k: v2.get(k, set()) for k in kin}, z, "act_v2"), how="outer"
    )
    both = act.dropna(subset=["act_v1_z", "act_v2_z"]).copy()
    rho = stats.spearmanr(both["act_v1_z"], both["act_v2_z"])[0]
    flip = np.sign(both["act_v1_z"]) != np.sign(both["act_v2_z"])
    both["discord"] = (both["act_v1_z"].rank() - both["act_v2_z"].rank()).abs()
    say("6. Kinase activity, KSEA z (mean substrate z of log2FC x sqrt(m)), >= 2 substrates")
    say(
        f"   v1 (PSP substrates measured): {int(act['act_v1_z'].notna().sum())} kinases scored, "
        f"BH < 0.05 {int((act['act_v1_bh'] < 0.05).sum())}"
    )
    say(
        f"   v2 (motif percentile >= 90): {int(act['act_v2_z'].notna().sum())} kinases scored, "
        f"BH < 0.05 {int((act['act_v2_bh'] < 0.05).sum())}; median substrates "
        f"{act['act_v2_n_subs'].median():.0f}"
    )
    say(
        f"   both: {len(both)}; Spearman {rho:.3f}; flip direction {int(flip.sum())}; "
        f"flip with both BH < 0.05 {int((flip & (both['act_v1_bh'] < 0.05) & (both['act_v2_bh'] < 0.05)).sum())}"
    )
    top = both.sort_values("discord", ascending=False).head(10)
    say(f"   top 10 discordant: {', '.join(i.split(':')[1] for i in top.index)}")

    fig, ax = plt.subplots(figsize=(7, 6), dpi=150)
    ink, grey, accent = "#2b2b2b", "#9aa0a6", "#c2410c"
    ax.axhline(0, color="#d0d0d0", lw=0.8, zorder=0)
    ax.axvline(0, color="#d0d0d0", lw=0.8, zorder=0)
    ax.scatter(
        both.loc[~flip, "act_v1_z"],
        both.loc[~flip, "act_v2_z"],
        s=22,
        color=grey,
        edgecolor="white",
        lw=0.6,
        label=f"same direction ({int((~flip).sum())})",
    )
    ax.scatter(
        both.loc[flip, "act_v1_z"],
        both.loc[flip, "act_v2_z"],
        s=22,
        color=accent,
        edgecolor="white",
        lw=0.6,
        label=f"direction flips ({int(flip.sum())})",
    )
    for k, r in top.iterrows():
        ax.annotate(
            k.split(":")[1],
            (r["act_v1_z"], r["act_v2_z"]),
            xytext=(4, 4),
            textcoords="offset points",
            fontsize=8,
            color=ink,
        )
    ax.set_xlabel("activity v1: PhosphoSitePlus substrates (KSEA z)", color=ink)
    ax.set_ylabel("activity v2: motif percentile >= 90 substrates (KSEA z)", color=ink)
    ax.set_title(
        f"Kinase activity, tumor vs normal: {len(both)} kinases, Spearman {rho:.2f}",
        fontsize=10,
        color=ink,
        loc="left",
    )
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="best")
    FIG.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(FIG)
    plt.close(fig)
    act["act_flip"] = flip.reindex(act.index)
    return act


def focus(sites: pd.Index, kin: pd.Index, psp: pd.DataFrame, motif: pd.DataFrame) -> pd.DataFrame:
    h, c = np.load(CACHE / "real_healthy.npy"), np.load(CACHE / "real_cancer.npy")
    d = pd.read_csv(DIFF).set_index("site_node_id")
    allk = set(
        pd.read_csv(EDGES, usecols=["source", "relation"]).query("relation == 'phosphorylates'")[
            "source"
        ]
    )
    rows = []
    for s in FOCUS:
        i = sites.get_loc(s)
        known = sorted(psp.loc[psp["target"] == s, "source"])
        top_h = [kin[j] for j in np.argsort(h[i])[:10]]
        top_c = [kin[j] for j in np.argsort(c[i])[:10]]
        for role, ks in (("PSP known", known), ("top10 healthy", top_h), ("top10 cancer", top_c)):
            for k in ks:
                inn = k in kin
                rows.append(
                    {
                        "site": s[5:],
                        "site_log2fc": d.at[s, "log2fc"],
                        "site_bh": d.at[s, "bh"],
                        "list": role,
                        "kinase": k.split(":")[1],
                        "in_test2": inn,
                        "rank_healthy": int(h[i, kin.get_loc(k)]) if inn else np.nan,
                        "rank_cancer": int(c[i, kin.get_loc(k)]) if inn else np.nan,
                        "motif_percentile": motif.at[s, k]
                        if (s in motif.index and k in motif.columns)
                        else np.nan,
                    }
                )
    f = pd.DataFrame(rows)
    f.to_csv(OUT / "focus_sites.csv", index=False)
    say("")
    say("7. Focus sites (strict ranks of 299; motif percentile blank = no matrix or no window)")
    for s, g in f.groupby("site", sort=False):
        kn = g[g["list"] == "PSP known"]
        say(
            f"   {s:<13} log2FC {g['site_log2fc'].iat[0]:+.2f} BH {g['site_bh'].iat[0]:.1e}; PSP: "
            + (
                ", ".join(
                    f"{r.kinase} {('%d->%d' % (r.rank_healthy, r.rank_cancer)) if r.in_test2 else 'not Test 2'}"
                    f" m{r.motif_percentile:.0f}"
                    if pd.notna(r.motif_percentile)
                    else f"{r.kinase} {('%d->%d' % (r.rank_healthy, r.rank_cancer)) if r.in_test2 else 'not Test 2'}"
                    for r in kn.itertuples()
                )
                or "none"
            )
        )
        tc = g[g["list"] == "top10 cancer"]
        say(
            f"   {'':<13} top 3 cancer: "
            + ", ".join(
                f"{r.kinase} m{r.motif_percentile:.0f}"
                if pd.notna(r.motif_percentile)
                else f"{r.kinase} m-"
                for r in tc.head(3).itertuples()
            )
        )
    return f


def main() -> None:
    sites, kin = axes()
    e = pd.read_csv(EDGES, usecols=["source", "target", "relation"])
    psp = e.loc[(e["relation"] == "phosphorylates") & e["target"].isin(sites), ["source", "target"]]
    motif = pd.read_csv(MOTIF, index_col=0)
    say("Kinase report, strict set (299 Test 2 kinases, 13,051 measured sites)")
    say("Generated by scripts/copheemap/kinase_report_v3.py")
    say("")
    act = activity(kin, psp, motif)
    focus(sites, kin, psp, motif)

    # ---- 8. per-kinase report ---------------------------------------------
    gene = lambda idx: idx.str.split(":").str[1]
    act.index = gene(act.index)
    k = pd.read_csv(HOLM, index_col=0)
    p = pd.read_csv(PAIRED, index_col=0)
    pm = pd.read_csv(PMOTIF, index_col=0)
    ex = pd.read_csv(EXPR, index_col=0)
    mcols = motif.reindex(columns=kin)
    mot = pd.DataFrame(
        {
            "motif_has_matrix": mcols.notna().any().to_numpy(),
            "motif_sites_ge90": (mcols >= MOTIF_MIN).sum().to_numpy(),
            "motif_median_percentile": mcols.median().to_numpy(),
        },
        index=gene(kin),
    )
    base = [
        "stratum",
        "catalytic",
        "test2",
        "n_psp_substrates",
        "delta_all",
        "abs_delta_all",
        "null_max_all",
        "excess_all",
        "beats_all_nulls_all",
        "p_z",
        "holm_z",
        "is_candidate",
        "seed_abs_delta",
    ] + [c for c in k.columns if c.startswith("rokai")]
    rep = k[base].rename(
        columns={
            "delta_all": "unpaired_delta",
            "abs_delta_all": "unpaired_abs_delta",
            "null_max_all": "unpaired_null_max",
            "excess_all": "unpaired_margin",
            "beats_all_nulls_all": "unpaired_beats_all_nulls",
            "p_z": "unpaired_p_z",
            "holm_z": "unpaired_holm_z",
            "is_candidate": "unpaired_candidate",
        }
    )
    pcols = [
        c
        for c in p.columns
        if c
        not in (
            "stratum",
            "catalytic",
            "test2",
            "unpaired_delta",
            "unpaired_delta_check",
            "excess_all",
            "unpaired_candidate",
        )
    ]
    rep = rep.join(p[pcols])
    mcol = ["n_sites", "paired_median", "paired_mean", "pct_improved"] + [
        c for c in pm.columns if c.startswith("paired_median_")
    ]
    rep = rep.join(pm[mcol].add_prefix("motif90_"))
    rep = rep.join(mot).join(ex).join(act)
    rep.index.name = "kinase"
    rep = rep.sort_values(["paired_median_candidate", "paired_median_margin"], ascending=False)
    rep.to_csv(OUT / "kinase_report.csv")

    a, b, m = (
        rep["unpaired_candidate"],
        rep["paired_median_candidate"],
        rep["motif90_paired_median_candidate"],
    )
    say("")
    say("Overlaps: unpaired 74 / paired / motif-filtered paired")
    say(
        f"   paired {int(b.sum())}, motif {int(m.sum())}; paired & motif {int((b & m).sum())}; "
        f"all three {int((a & b & m).sum())}; motif not paired: {', '.join(rep.index[m & ~b]) or 'none'}"
    )
    say(
        f"   paired candidates with a motif matrix {int((b & rep['motif_has_matrix']).sum())} of {int(b.sum())}"
    )
    say(f"8. wrote {OUT / 'kinase_report.csv'} ({len(rep)} rows, {rep.shape[1]} columns)")
    (OUT / "kinase_report.txt").write_text("\n".join(_L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
