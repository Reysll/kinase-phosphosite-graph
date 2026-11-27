"""Candidate kinase-substrate pairs from the Experiment 2 pair-only cancer ranks.

    .venv312/Scripts/python -m scripts.copheemap.candidate_pairs_v5

New script. Nothing it reads is written back, and no existing script changes.

Filters, in this order, over the 299 strict kinases scored at the 13,051
measured sites of outputs_v5/rank_shift/ranks_cancer_healthy_vs_cancer.csv.gz:

  1. the pair is not one of the 14,596 known PhosphoSitePlus associations
  2. the site is one of the 1,854 differential sites (BH < 0.05, |log2FC| >= 1)
  3. the Kinase Library percentile is present, not imputed, and at least 90
  4. the cancer rank is 10 or better

The count left after each filter is reported. Filter 3 reads the percentile
matrix directly, so a pair is dropped when the site is absent from the matrix,
when the kinase has no matrix, or when that cell is empty. The model itself
fills a missing cell with 0.5 and flags it, and that fill is never treated as
a percentile here.

"Kinase group": the repository holds no kinome group classification (AGC, CMGC
and the rest), so the group reported is the annotation stratum of
outputs_v5/kinase_report.csv (poor, average or rich on the PhosphoSitePlus
substrate count), with the Kinase Library serine/threonine against tyrosine
split beside it.

Writes outputs_v5/pairs/{candidate_pairs.csv, candidate_pairs_report.txt}.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from src_prediction.core.graph_loader import load_graph
from src_prediction.runners.run_rank_shift import _positive_edges
from src_prediction.runners.run_rank_shift_v5 import EDGES, FILTERS, MOTIF, NODES

RANKS = Path("outputs_v5/rank_shift")
CANCER = RANKS / "ranks_cancer_healthy_vs_cancer.csv.gz"
HEALTHY = RANKS / "ranks_healthy_healthy_vs_cancer.csv.gz"
DIFF = Path("outputs_v3/diffsites/diffsites_all.csv")
REPORT = Path("outputs_v5/kinase_report.csv")
KINLIB = Path("outputs_v3/kinlib/kinlib_mapping.csv")
OUT = Path("outputs_v5/pairs")
RANK_CUT = 10
MOTIF_CUT = 90.0
TOP_N = 15

_L: list[str] = []


def say(s: str = "") -> None:
    print(s, flush=True)
    _L.append(s)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    g = load_graph(NODES, EDGES, label="v3")
    pos = _positive_edges(g.edges)
    known = set(map(tuple, pos[["kinase_node_id", "site_node_id"]].to_numpy()))
    f = pd.read_csv(FILTERS)
    strict = f.loc[f["protein_or_phospho"].astype(bool), "node_id"].astype(str).tolist()
    diff = pd.read_csv(DIFF)
    diff_sites = diff.loc[diff["differential"], ["site_node_id", "log2fc", "bh", "direction"]]
    rep = pd.read_csv(REPORT).set_index("kinase")
    cand23 = set(rep.index[rep["v5_paired_median_candidate"].astype(bool)])
    lib = pd.read_csv(KINLIB).dropna(subset=["node_id"])
    lib = lib.drop_duplicates("node_id").set_index("node_id")["library"]
    motif = pd.read_csv(MOTIF, index_col=0)

    say("CANDIDATE KINASE-SUBSTRATE PAIRS, EXPERIMENT 2 PAIR-ONLY CANCER RANKS")
    say("=" * 78)
    say()
    say(f"ranks         : {CANCER}")
    say(f"known pairs   : {len(known):,}")
    say(f"differential  : {len(diff_sites):,} sites, BH < 0.05 and |log2FC| >= 1")
    say(f"motif matrix  : {MOTIF}")
    say(
        f"cutoffs       : percentile >= {MOTIF_CUT:.0f}, present not imputed; cancer rank <= {RANK_CUT}"
    )
    say()

    c = pd.read_csv(CANCER)
    say("FILTERS")
    say("-" * 78)
    say(
        f"scored pairs, {c['kinase_node_id'].nunique()} kinases x {c['site_node_id'].nunique():,} sites : {len(c):,}"
    )

    c = c.loc[[(k, s) not in known for k, s in zip(c["kinase_node_id"], c["site_node_id"])]]
    say(f"1. not a known association                        : {len(c):,}")

    c = c.merge(diff_sites, on="site_node_id", how="inner")
    say(f"2. at a differential site                         : {len(c):,}")

    msite = {s: i for i, s in enumerate(motif.index)}
    mkin = {k: j for j, k in enumerate(motif.columns)}
    mv = motif.to_numpy(dtype=float)
    i = c["site_node_id"].map(msite)
    j = c["kinase_node_id"].map(mkin)
    ok = i.notna() & j.notna()
    pct = pd.Series(float("nan"), index=c.index)
    pct.loc[ok] = mv[i[ok].to_numpy(dtype=int), j[ok].to_numpy(dtype=int)]
    c["motif_percentile"] = pct
    c = c.loc[c["motif_percentile"].notna() & (c["motif_percentile"] >= MOTIF_CUT)]
    say(f"3. motif percentile present and >= {MOTIF_CUT:.0f}            : {len(c):,}")

    sel = c.loc[c["rank_in_site"] <= RANK_CUT].copy()
    say(f"4. cancer rank <= {RANK_CUT}                               : {len(sel):,}")
    say()

    h = pd.read_csv(HEALTHY, usecols=["kinase_node_id", "site_node_id", "rank_in_site"])
    h = h.rename(columns={"rank_in_site": "healthy_rank"})
    sel = sel.merge(h, on=["kinase_node_id", "site_node_id"], how="left")
    sel["kinase"] = sel["kinase_node_id"].str.replace("PROTEIN:", "", regex=False)
    sel["site"] = sel["site_node_id"].str.replace("SITE:", "", regex=False)
    sel["protein"] = sel["site"].str.rsplit("-", n=1).str[0]
    sel["kinase_stratum"] = sel["kinase"].map(rep["stratum"])
    sel["kinlib_library"] = sel["kinase_node_id"].map(lib)
    sel["is_1_of_23_candidates"] = sel["kinase"].isin(cand23)
    sel = sel.rename(
        columns={"rank_in_site": "cancer_rank", "log2fc": "site_log2fc", "bh": "site_bh"}
    )
    sel["rank_change_healthy_to_cancer"] = sel["cancer_rank"] - sel["healthy_rank"]
    cols = [
        "kinase",
        "site",
        "protein",
        "kinase_stratum",
        "kinlib_library",
        "cancer_rank",
        "healthy_rank",
        "rank_change_healthy_to_cancer",
        "motif_percentile",
        "site_log2fc",
        "site_bh",
        "direction",
        "is_1_of_23_candidates",
        "kinase_node_id",
        "site_node_id",
        "score",
    ]
    sel = (
        sel[cols]
        .sort_values(["cancer_rank", "motif_percentile"], ascending=[True, False])
        .reset_index(drop=True)
    )

    say("THE LIST")
    say("-" * 78)
    say(
        f"{len(sel):,} pairs: {sel['kinase'].nunique()} kinases at {sel['site'].nunique():,} sites "
        f"on {sel['protein'].nunique():,} proteins. {int(sel['is_1_of_23_candidates'].sum()):,} pairs "
        f"belong to one of the 23 candidate kinases."
    )
    say(
        f"site direction: {int((sel['direction'] == 'up').sum()):,} up in tumor, "
        f"{int((sel['direction'] == 'down').sum()):,} down."
    )
    say(f"strata: {sel['kinase_stratum'].value_counts().to_dict()}")
    say(
        f"Selectivity: a site keeps at most {RANK_CUT} pairs, so the {sel['site'].nunique():,} listed "
        f"sites admit at most {RANK_CUT * sel['site'].nunique():,} pairs and "
        f"{len(sel):,} of them pass. The list is a screen, not a shortlist."
    )
    say()
    show = [
        "kinase",
        "site",
        "kinase_stratum",
        "cancer_rank",
        "healthy_rank",
        "motif_percentile",
        "site_log2fc",
        "site_bh",
        "is_1_of_23_candidates",
    ]
    say(f"Top {TOP_N} by cancer rank, then motif percentile:")
    say(sel.head(TOP_N)[show].to_string(index=False))
    say()

    say("CHECKS")
    say("-" * 78)
    vk = sel["kinase"].value_counts()
    say(f"pairs per kinase, top 10: {vk.head(10).to_dict()}")
    say(
        f"  the most frequent kinase holds {int(vk.iloc[0]):,} of {len(sel):,} pairs "
        f"({100 * vk.iloc[0] / len(sel):.1f}%); the top 3 hold "
        f"{100 * vk.head(3).sum() / len(sel):.1f}%."
    )
    vp = sel["protein"].value_counts()
    say(f"pairs per protein, top 10: {vp.head(10).to_dict()}")
    say(
        f"  the most frequent protein holds {int(vp.iloc[0]):,} of {len(sel):,} pairs "
        f"({100 * vp.iloc[0] / len(sel):.1f}%)."
    )
    no_matrix = [k for k in strict if k not in mkin]
    say(
        f"kinases with no Kinase Library matrix: {len(no_matrix)} of {len(strict)}, so filter 3 can "
        f"never pass for them."
    )
    cand_no_matrix = sorted(k for k in cand23 if "PROTEIN:" + k not in mkin)
    say(
        f"  of the 23 candidate kinases, {len(cand_no_matrix)} lack a matrix: "
        f"{', '.join(cand_no_matrix) if cand_no_matrix else 'none'}."
    )
    miss_site = len(set(diff_sites["site_node_id"]) - set(motif.index))
    say(f"differential sites absent from the matrix: {miss_site} of {len(diff_sites):,}.")
    say(
        f"at the rank cutoff: {int((sel['cancer_rank'] == RANK_CUT).sum()):,} pairs sit exactly at "
        f"rank {RANK_CUT}, so they would leave on any tightening."
    )
    say(
        f"ties at the motif cutoff: {int((sel['motif_percentile'] == MOTIF_CUT).sum()):,} pairs sit "
        f"exactly at percentile {MOTIF_CUT:.0f}."
    )
    full = pd.read_csv(CANCER, usecols=["site_node_id", "rank_in_site", "score"])
    edge = full.loc[
        full["site_node_id"].isin(set(sel["site_node_id"]))
        & full["rank_in_site"].isin([RANK_CUT, RANK_CUT + 1])
    ]
    w = edge.pivot(index="site_node_id", columns="rank_in_site", values="score")
    nties = int((w[RANK_CUT] == w[RANK_CUT + 1]).sum())
    say(
        f"score ties across the rank {RANK_CUT} boundary: {nties} of {len(w):,} listed sites have the "
        f"same score at rank {RANK_CUT} and {RANK_CUT + 1}, where the kinase node id decides."
    )
    say()

    sel.to_csv(OUT / "candidate_pairs.csv", index=False)
    say(f"Files: {OUT / 'candidate_pairs.csv'}, {OUT / 'candidate_pairs_report.txt'}")
    (OUT / "candidate_pairs_report.txt").write_text("\n".join(_L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
