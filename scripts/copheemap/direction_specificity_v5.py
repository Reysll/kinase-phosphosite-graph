"""Direction specificity and protein abundance for the shortlisted pairs.

    .venv312/Scripts/python -m scripts.copheemap.direction_specificity_v5

New script. scripts/copheemap/shortlist_pairs_v5.py, candidate_pairs_v5.py and
their outputs are not changed. outputs_v5/pairs/shortlist.csv is read and left
as it is, and the shortlist with the new columns is written to a new file,
shortlist_annotated.csv, so that no committed output changes under it.

1. Direction specificity. For each kinase in the shortlist, the pair shift
   (cancer rank minus healthy rank) is taken at every measured site and split
   into the 742 up sites, the 1,112 down sites and the remaining
   non-differential measured sites. Up sites are compared against down sites by
   a two-sided Mann-Whitney U test, Holm corrected over the kinases. A kinase
   is direction specific when that test is significant at Holm p < 0.05 AND the
   medians move the expected way: more negative at up sites for a kinase in the
   up group, more positive at down sites for a kinase in the down group. The
   test is two sided and the direction is checked separately, so a kinase whose
   shift separates the two site sets the wrong way is not counted.

2. Protein abundance. Each pair gets the log2FC of its site's protein from the
   CoPheeMap protein table, by the Welch test of
   scripts/copheemap/kinase_expression_v3.table, which is the test and the
   cohort of the site test: the coverage-filtered CoPheeMap tables, unpaired,
   at least 6 values per condition, log2FC = mean Tumor minus mean Normal.
   site_minus_protein is site_log2fc minus protein_log2fc, and
   protein_explained marks a pair whose protein is measured, moves the same way
   as the site, and leaves |site_minus_protein| below 1. Such a pair's site
   change is within one log2 unit of its protein's own change, so the site is
   not evidence of a change in phosphorylation.

3. Body table. Of the pairs that are direction specific and not protein
   explained, the top 15 up and the top 10 down by matching rank then motif
   percentile, at most 3 pairs per kinase within each group.

Writes outputs_v5/pairs/{shortlist_annotated.csv, shortlist_body.csv,
direction_specificity_report.txt}.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from scripts.copheemap.kinase_expression_v3 import table
from src_prediction.runners.run_rank_shift_v5 import NODES
from thesis.analysis.stat_tests import holm

RANKS = Path("outputs_v5/rank_shift")
CANCER = RANKS / "ranks_cancer_healthy_vs_cancer.csv.gz"
HEALTHY = RANKS / "ranks_healthy_healthy_vs_cancer.csv.gz"
DIFF = Path("outputs_v3/diffsites/diffsites_all.csv")
SHORT = Path("outputs_v5/pairs/shortlist.csv")
OUT = Path("outputs_v5/pairs")
ALPHA = 0.05
MAX_PER_KINASE = 3
TOP_UP, TOP_DOWN = 15, 10

_L: list[str] = []


def say(s: str = "") -> None:
    print(s, flush=True)
    _L.append(s)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    short = pd.read_csv(SHORT)
    kinases = sorted(short["kinase_node_id"].unique())
    group_of = short.drop_duplicates("kinase_node_id").set_index("kinase_node_id")[
        "direction_group"
    ]
    nodes = pd.read_csv(NODES)
    measured = set(
        nodes.loc[(nodes["node_type"] == "site") & (nodes["measured"] == 1), "node_id"].astype(str)
    )
    diff = pd.read_csv(DIFF)
    up = set(diff.loc[diff["differential"] & (diff["log2fc"] > 0), "site_node_id"])
    down = set(diff.loc[diff["differential"] & (diff["log2fc"] < 0), "site_node_id"])
    nondiff = measured - up - down

    say("DIRECTION SPECIFICITY AND PROTEIN ABUNDANCE")
    say("=" * 78)
    say()
    say(f"shortlist      : {SHORT}, {len(short):,} pairs, {len(kinases)} kinases")
    say(
        f"site sets      : {len(up):,} up, {len(down):,} down, {len(nondiff):,} non-differential, "
        f"{len(measured):,} measured in all"
    )
    say("shift          : cancer rank minus healthy rank, so negative is better in tumor")
    say()
    say("outputs_v5/pairs/shortlist.csv is read and left unchanged. The shortlist with")
    say("the new columns is written to shortlist_annotated.csv.")
    say()

    # 1. shift of each kinase at every measured site
    keep = set(kinases)
    c = pd.read_csv(CANCER, usecols=["kinase_node_id", "site_node_id", "rank_in_site"])
    c = c.loc[c["kinase_node_id"].isin(keep)].rename(columns={"rank_in_site": "cancer"})
    h = pd.read_csv(HEALTHY, usecols=["kinase_node_id", "site_node_id", "rank_in_site"])
    h = h.loc[h["kinase_node_id"].isin(keep)].rename(columns={"rank_in_site": "healthy"})
    sh = c.merge(h, on=["kinase_node_id", "site_node_id"])
    sh = sh.loc[sh["site_node_id"].isin(measured)]
    sh["shift"] = sh["cancer"] - sh["healthy"]
    sh["site_set"] = np.where(
        sh["site_node_id"].isin(up),
        "up",
        np.where(sh["site_node_id"].isin(down), "down", "nondiff"),
    )

    rows = []
    for k in kinases:
        g = sh.loc[sh["kinase_node_id"] == k]
        a = g.loc[g["site_set"] == "up", "shift"].to_numpy(dtype=float)
        b = g.loc[g["site_set"] == "down", "shift"].to_numpy(dtype=float)
        n = g.loc[g["site_set"] == "nondiff", "shift"].to_numpy(dtype=float)
        u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
        rows.append(
            {
                "kinase": k.replace("PROTEIN:", ""),
                "group": group_of[k],
                "n_up": len(a),
                "n_down": len(b),
                "n_nondiff": len(n),
                "median_shift_up": float(np.median(a)),
                "median_shift_down": float(np.median(b)),
                "median_shift_nondiff": float(np.median(n)),
                "mannwhitney_u": float(u),
                "p_value": float(p),
            }
        )
    ds = pd.DataFrame(rows)
    ds["p_holm"] = holm(ds["p_value"].tolist())
    expected = np.where(
        ds["group"] == "up in tumor",
        ds["median_shift_up"] < ds["median_shift_down"],
        ds["median_shift_down"] > ds["median_shift_up"],
    )
    ds["expected_direction"] = expected
    ds["direction_specific"] = (ds["p_holm"] < ALPHA) & ds["expected_direction"]
    ds = ds.sort_values(["group", "p_holm"]).reset_index(drop=True)

    say("1. DIRECTION SPECIFICITY, PER KINASE")
    say("-" * 78)
    say("Mann-Whitney U, two sided, up-site shifts against down-site shifts, Holm")
    say(f"over the {len(ds)} kinases. direction_specific needs Holm p < {ALPHA} and the")
    say("medians to move the expected way for the kinase's group.")
    say()
    cols = [
        "kinase",
        "group",
        "median_shift_up",
        "median_shift_down",
        "median_shift_nondiff",
        "p_value",
        "p_holm",
        "expected_direction",
        "direction_specific",
    ]
    say(ds[cols].to_string(index=False))
    say()
    say(
        f"direction specific: {int(ds['direction_specific'].sum())} of {len(ds)} kinases "
        f"({', '.join(ds.loc[ds['direction_specific'], 'kinase']) or 'none'})."
    )
    for g in ("up in tumor", "down in tumor"):
        sub = ds.loc[ds["group"] == g]
        say(
            f"  {g}: {int(sub['direction_specific'].sum())} of {len(sub)}, "
            f"{int(sub['expected_direction'].sum())} point the expected way and "
            f"{int((sub['p_holm'] < ALPHA).sum())} reach Holm p < {ALPHA}."
        )
    say()

    # 2. protein abundance
    prot = table("protein")
    ann = short.copy()
    ann["direction_specific"] = ann["kinase"].map(ds.set_index("kinase")["direction_specific"])
    node = "PROTEIN:" + ann["protein"]
    ann["protein_log2fc"] = node.map(prot["log2fc"]).to_numpy()
    ann["protein_bh"] = node.map(prot["bh"]).to_numpy()
    ann["site_minus_protein"] = ann["site_log2fc"] - ann["protein_log2fc"]
    same = np.sign(ann["protein_log2fc"]) == np.sign(ann["site_log2fc"])
    ann["protein_explained"] = (
        ann["protein_log2fc"].notna() & same & (ann["site_minus_protein"].abs() < 1)
    )

    say("2. PROTEIN ABUNDANCE")
    say("-" * 78)
    say("protein log2FC from the CoPheeMap protein table by the Welch test of")
    say("kinase_expression_v3.table, the cohort and the test of the site test.")
    say()
    miss = int(ann["protein_log2fc"].isna().sum())
    say(
        f"pairs with no protein measurement : {miss:,} of {len(ann):,} "
        f"({ann.loc[ann['protein_log2fc'].isna(), 'protein'].nunique()} proteins)"
    )
    say(f"pairs with a protein measurement  : {len(ann) - miss:,}")
    say(
        f"  protein moves the same way      : {int((ann['protein_log2fc'].notna() & same).sum()):,}"
    )
    say(f"  protein_explained               : {int(ann['protein_explained'].sum()):,}")
    say(
        f"  median |site minus protein|     : "
        f"{ann['site_minus_protein'].abs().median():.2f} log2 units"
    )
    for g in ("up in tumor", "down in tumor"):
        sub = ann.loc[ann["direction_group"] == g]
        say(
            f"  {g}: {int(sub['protein_explained'].sum())} of {len(sub)} explained, "
            f"{int(sub['protein_log2fc'].isna().sum())} unmeasured."
        )
    ann.to_csv(OUT / "shortlist_annotated.csv", index=False)
    say()

    # 3. the body table
    say("3. BODY TABLE")
    say("-" * 78)
    pool = ann.loc[ann["direction_specific"].fillna(False) & ~ann["protein_explained"]]
    say(
        f"pairs that are direction specific and not protein explained: {len(pool):,} of "
        f"{len(ann):,}."
    )
    picks = []
    for g, n in (("up in tumor", TOP_UP), ("down in tumor", TOP_DOWN)):
        sub = pool.loc[pool["direction_group"] == g].sort_values(
            ["matching_rank", "motif_percentile"], ascending=[True, False]
        )
        capped = sub.groupby("kinase", sort=False).head(MAX_PER_KINASE)
        take = capped.head(n)
        say(
            f"  {g}: {len(sub)} qualify, {len(capped)} after at most {MAX_PER_KINASE} per kinase, "
            f"{len(take)} taken of {n} asked."
        )
        if len(take) < n:
            say(f"    fewer than {n} available, so {len(take)} are written.")
        picks.append(take)
    body = pd.concat(picks, ignore_index=True)
    body.to_csv(OUT / "shortlist_body.csv", index=False)
    say()
    show = [
        "kinase",
        "site",
        "direction_group",
        "matching_rank",
        "cancer_rank",
        "healthy_rank",
        "motif_only_rank",
        "motif_percentile",
        "site_log2fc",
        "protein_log2fc",
        "site_minus_protein",
    ]
    say(f"{len(body)} pairs, {body['kinase'].nunique()} kinases:")
    say(body[show].to_string(index=False))
    say()
    say(
        f"Files: {OUT / 'shortlist_annotated.csv'}, {OUT / 'shortlist_body.csv'}, "
        f"{OUT / 'direction_specificity_report.txt'}"
    )
    ds.to_csv(OUT / "direction_specificity.csv", index=False)
    (OUT / "direction_specificity_report.txt").write_text("\n".join(_L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
