"""Motif-only check and a directional shortlist over the candidate pairs.

    .venv312/Scripts/python -m scripts.copheemap.shortlist_pairs_v5

New script. scripts/copheemap/candidate_pairs_v5.py and its outputs are not
changed, and this one only reads outputs_v5/pairs/candidate_pairs.csv.

1. Motif-only check. The same 299 strict kinases are ranked at each listed site
   by Kinase Library percentile alone, highest first, a missing percentile last,
   and the kinase node id breaking ties, which is the tie-break of
   inference_v5.score. A pair whose pair-only cancer rank is better than its
   motif-only rank is one the network moved up.

2. Shortlist. Of the 11,876 pairs, keep those where

   a) the kinase is one of the 9 candidates whose median paired shift is better
      in tumor and the site is up in tumor, or the kinase is one of the 14
      candidates worse in tumor and the site is down in tumor. The shift is
      v5_paired_median of outputs_v5/kinase_report.csv, computed as cancer rank
      minus healthy rank, so a negative median is better in tumor;
   b) the pair's own rank is better in the graph that matches its direction
      group, cancer better than healthy for the up group and healthy better
      than cancer for the down group;
   c) the network moved the pair up, so the cancer rank beats the motif-only
      rank.

   The count after each condition is reported for the up and the down group
   separately.

3. The shortlist is written to outputs_v5/pairs/shortlist.csv only when it holds
   between 10 and 60 pairs. Outside that range the counts are reported and
   nothing is written, and no other cutoff is tried.

PIK3C2A is one of the 14 candidates worse in tumor, and it is the one candidate
with no Kinase Library matrix, so no PIK3C2A pair can reach these lists at all.

Writes outputs_v5/pairs/{shortlist.csv, shortlist_report.txt}.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from src_prediction.runners.run_rank_shift_v5 import FILTERS, MOTIF

PAIRS = Path("outputs_v5/pairs/candidate_pairs.csv")
REPORT = Path("outputs_v5/kinase_report.csv")
OUT = Path("outputs_v5/pairs")
RANK_CUT = 10
LO, HI = 10, 60

_L: list[str] = []


def say(s: str = "") -> None:
    print(s, flush=True)
    _L.append(s)


def motif_only_ranks(sites: list[str], kinases: list[str], motif: pd.DataFrame) -> pd.DataFrame:
    """Rank `kinases` at each site by percentile, highest first, missing last."""
    cols = [k for k in kinases if k in motif.columns]
    ids = np.array(kinases)
    have = np.array([k in motif.columns for k in kinases])
    sub = motif.reindex(index=sites, columns=cols)
    rows = []
    for s in sites:
        pct = np.full(len(kinases), np.nan)
        pct[have] = sub.loc[s].to_numpy(dtype=float)
        missing = np.isnan(pct).astype(int)
        order = np.lexsort((ids, -np.nan_to_num(pct, nan=0.0), missing))
        rows.append(
            pd.DataFrame(
                {
                    "site_node_id": s,
                    "kinase_node_id": ids[order],
                    "motif_only_rank": np.arange(1, len(kinases) + 1),
                }
            )
        )
    return pd.concat(rows, ignore_index=True)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    sel = pd.read_csv(PAIRS)
    f = pd.read_csv(FILTERS)
    strict = f.loc[f["protein_or_phospho"].astype(bool), "node_id"].astype(str).tolist()
    rep = pd.read_csv(REPORT).set_index("kinase")
    cand = rep.loc[rep["v5_paired_median_candidate"].astype(bool), "v5_paired_median"]
    better = set(cand.index[cand < 0])
    worse = set(cand.index[cand > 0])
    motif = pd.read_csv(MOTIF, index_col=0)

    say("MOTIF-ONLY CHECK AND DIRECTIONAL SHORTLIST")
    say("=" * 78)
    say()
    say(f"input          : {PAIRS}, {len(sel):,} pairs")
    say(f"kinases ranked : {len(strict)} strict kinases, the set the model scores")
    say(
        f"candidates     : {len(better)} better in tumor, {len(worse)} worse, by v5_paired_median "
        f"(cancer rank minus healthy rank)"
    )
    say(f"  better in tumor : {', '.join(sorted(better))}")
    say(f"  worse in tumor  : {', '.join(sorted(worse))}")
    say()
    say("PIK3C2A is one of the 14 candidates worse in tumor and is the one candidate")
    say("with no Kinase Library matrix, so no PIK3C2A pair can appear in these lists.")
    say()

    # 1. motif-only ranking at the listed sites
    sites = sorted(sel["site_node_id"].unique())
    mo = motif_only_ranks(sites, strict, motif)
    sel = sel.merge(mo, on=["site_node_id", "kinase_node_id"], how="left")
    assert sel["motif_only_rank"].notna().all()
    sel["motif_only_rank"] = sel["motif_only_rank"].astype(int)
    sel["network_moved_up"] = sel["cancer_rank"] < sel["motif_only_rank"]

    say("1. MOTIF-ONLY CHECK")
    say("-" * 78)
    n = len(sel)
    top = int((sel["motif_only_rank"] <= RANK_CUT).sum())
    say(
        f"of the {n:,} pairs, {top:,} ({100 * top / n:.1f}%) are also rank {RANK_CUT} or better at "
        f"their site under motif alone."
    )
    say(
        f"the remaining {n - top:,} ({100 * (n - top) / n:.1f}%) reach the pair-only top {RANK_CUT} "
        f"without being a motif top {RANK_CUT}."
    )
    up = int(sel["network_moved_up"].sum())
    say(
        f"pairs whose pair-only cancer rank beats their motif-only rank, so the network "
        f"moved them up: {up:,} ({100 * up / n:.1f}%)."
    )
    say(
        f"  median motif-only rank {sel['motif_only_rank'].median():.0f}, median cancer rank "
        f"{sel['cancer_rank'].median():.0f}."
    )
    say(
        f"  ties: {int((sel['cancer_rank'] == sel['motif_only_rank']).sum()):,} pairs hold the same "
        f"rank under both."
    )
    say()

    # 2. the shortlist, condition by condition
    say("2. SHORTLIST, COUNT AFTER EACH CONDITION")
    say("-" * 78)
    groups = {
        "up": (better, "up", sel["cancer_rank"] < sel["healthy_rank"]),
        "down": (worse, "down", sel["healthy_rank"] < sel["cancer_rank"]),
    }
    kept = []
    rows = []
    for label, (kins, direction, cond_b) in groups.items():
        a = sel["kinase"].isin(kins) & (sel["direction"] == direction)
        ab = a & cond_b
        abc = ab & sel["network_moved_up"]
        rows.append(
            {
                "group": label,
                "kinases": len(kins),
                "a_kinase_and_direction": int(a.sum()),
                "b_also_rank_favours_group": int(ab.sum()),
                "c_also_network_moved_up": int(abc.sum()),
            }
        )
        g = sel.loc[abc].copy()
        g["direction_group"] = f"{label} in tumor"
        kept.append(g)
    counts = pd.DataFrame(rows)
    say(counts.to_string(index=False))
    short = pd.concat(kept, ignore_index=True)
    say()
    say(
        f"shortlist: {len(short):,} pairs, {int(counts['c_also_network_moved_up'].iloc[0]):,} up and "
        f"{int(counts['c_also_network_moved_up'].iloc[1]):,} down."
    )
    say()

    # 3. write only within the agreed range
    say("3. OUTCOME")
    say("-" * 78)
    if LO <= len(short) <= HI:
        cols = [
            "kinase",
            "site",
            "protein",
            "kinase_stratum",
            "kinlib_library",
            "direction_group",
            "cancer_rank",
            "healthy_rank",
            "rank_change_healthy_to_cancer",
            "motif_only_rank",
            "motif_percentile",
            "site_log2fc",
            "site_bh",
            "direction",
            "is_1_of_23_candidates",
            "kinase_node_id",
            "site_node_id",
            "score",
        ]
        short = (
            short[cols]
            .sort_values(
                ["direction_group", "cancer_rank", "motif_percentile"],
                ascending=[True, True, False],
            )
            .reset_index(drop=True)
        )
        short.to_csv(OUT / "shortlist.csv", index=False)
        say(f"{len(short):,} pairs is within {LO} to {HI}, so the shortlist is written to")
        say(f"{OUT / 'shortlist.csv'}.")
        say()
        say(
            f"{short['kinase'].nunique()} kinases at {short['site'].nunique()} sites on "
            f"{short['protein'].nunique()} proteins."
        )
        say(f"pairs per kinase: {short['kinase'].value_counts().to_dict()}")
        say()
        show = [
            "kinase",
            "site",
            "direction_group",
            "cancer_rank",
            "healthy_rank",
            "motif_only_rank",
            "motif_percentile",
            "site_log2fc",
            "site_bh",
        ]
        say(short[show].to_string(index=False))
    else:
        say(
            f"{len(short):,} pairs is outside {LO} to {HI}, so nothing is written and no other "
            f"cutoff is tried. The counts above are the result."
        )
    say()
    (OUT / "shortlist_report.txt").write_text("\n".join(_L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
