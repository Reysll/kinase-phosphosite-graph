"""Motif-only check and a directional shortlist over the Experiment 2 pair ranks.

    .venv312/Scripts/python -m scripts.copheemap.shortlist_pairs_v5

New script. scripts/copheemap/candidate_pairs_v5.py and its outputs are not
changed.

CORRECTED 2026-11-27. The first version drew both direction groups from
outputs_v5/pairs/candidate_pairs.csv, which is filtered on CANCER rank 10 or
better. That filter favours the up group by construction: a pair selected for
ranking well in cancer is already likely to rank better in cancer than in
healthy, which is condition (b) for that group, and its cancer rank is already
likely to beat its motif-only rank, which is condition (c). The down group was
asked the mirror questions about healthy while being drawn from a cancer-
selected pool, so its losses at (b) and (c) were partly an artefact of the
pool. Each group is now drawn from its own pool, built with the same three
filters as candidate_pairs_v5.py but cut on the rank of the graph that matches
the group:

  up group   not known, differential site, motif present and at least 90,
             CANCER rank 10 or better
  down group not known, differential site, motif present and at least 90,
             HEALTHY rank 10 or better

Condition (c) now compares each group's matching-graph rank against the
motif-only rank, cancer for the up group and healthy for the down group. The
up group's numbers are unchanged, since its pool is the one it already had,
and the up pool is asserted equal to candidate_pairs.csv as a check that the
filters here are the same ones.

The 10 to 60 gate of the first version is dropped, so the shortlist is written
whatever its size.

1. Motif-only check. The 299 strict kinases are ranked at each pooled site by
   Kinase Library percentile alone, highest first, a missing percentile last,
   and the kinase node id breaking ties, which is the tie-break of
   inference_v5.score. A pair whose matching-graph rank is better than its
   motif-only rank is one the network moved up.

2. Shortlist conditions, counted one at a time for each group:

   a) the kinase is one of the 9 candidates whose median paired shift is better
      in tumor and the site is up in tumor, or the kinase is one of the 14
      candidates worse in tumor and the site is down in tumor. The shift is
      v5_paired_median of outputs_v5/kinase_report.csv, computed as cancer rank
      minus healthy rank, so a negative median is better in tumor;
   b) the pair's own rank is better in the graph that matches its group, cancer
      better than healthy for the up group and healthy better than cancer for
      the down group;
   c) the network moved the pair up, so the matching-graph rank beats the
      motif-only rank.

PIK3C2A is one of the 14 candidates worse in tumor, and it is the one candidate
with no Kinase Library matrix, so no PIK3C2A pair can appear in either pool.

Writes outputs_v5/pairs/{shortlist.csv, shortlist_report_v2.txt}. The first
version's outputs_v5/pairs/shortlist_report.txt is left as it was committed.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from src_prediction.core.graph_loader import load_graph
from src_prediction.runners.run_rank_shift import _positive_edges
from src_prediction.runners.run_rank_shift_v5 import EDGES, FILTERS, MOTIF, NODES

RANKS = Path("outputs_v5/rank_shift")
CANCER = RANKS / "ranks_cancer_healthy_vs_cancer.csv.gz"
HEALTHY = RANKS / "ranks_healthy_healthy_vs_cancer.csv.gz"
DIFF = Path("outputs_v3/diffsites/diffsites_all.csv")
PAIRS = Path("outputs_v5/pairs/candidate_pairs.csv")
REPORT = Path("outputs_v5/kinase_report.csv")
KINLIB = Path("outputs_v3/kinlib/kinlib_mapping.csv")
OUT = Path("outputs_v5/pairs")
RANK_CUT = 10
MOTIF_CUT = 90.0

_L: list[str] = []


def say(s: str = "") -> None:
    print(s, flush=True)
    _L.append(s)


def build_pool(
    path: Path,
    label: str,
    known: set,
    diff_sites: pd.DataFrame,
    motif: pd.DataFrame,
) -> pd.DataFrame:
    """The filters of candidate_pairs_v5.py, cut on the rank of one graph."""
    c = pd.read_csv(path)
    say(f"{label} pool, from {path.name}")
    say(f"  scored pairs                                    : {len(c):,}")
    c = c.loc[[(k, s) not in known for k, s in zip(c["kinase_node_id"], c["site_node_id"])]]
    say(f"  1. not a known association                      : {len(c):,}")
    c = c.merge(diff_sites, on="site_node_id", how="inner")
    say(f"  2. at a differential site                       : {len(c):,}")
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
    say(f"  3. motif percentile present and >= {MOTIF_CUT:.0f}          : {len(c):,}")
    c = c.loc[c["rank_in_site"] <= RANK_CUT].copy()
    say(f"  4. {label} rank <= {RANK_CUT}                            : {len(c):,}")
    return c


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

    g = load_graph(NODES, EDGES, label="v3")
    known = set(map(tuple, _positive_edges(g.edges)[["kinase_node_id", "site_node_id"]].to_numpy()))
    f = pd.read_csv(FILTERS)
    strict = f.loc[f["protein_or_phospho"].astype(bool), "node_id"].astype(str).tolist()
    diff = pd.read_csv(DIFF)
    diff_sites = diff.loc[diff["differential"], ["site_node_id", "log2fc", "bh", "direction"]]
    rep = pd.read_csv(REPORT).set_index("kinase")
    cand = rep.loc[rep["v5_paired_median_candidate"].astype(bool), "v5_paired_median"]
    better = set(cand.index[cand < 0])
    worse = set(cand.index[cand > 0])
    lib = pd.read_csv(KINLIB).dropna(subset=["node_id"])
    lib = lib.drop_duplicates("node_id").set_index("node_id")["library"]
    motif = pd.read_csv(MOTIF, index_col=0)

    say("MOTIF-ONLY CHECK AND DIRECTIONAL SHORTLIST, CORRECTED")
    say("=" * 78)
    say()
    say("WHAT CHANGED AND WHY")
    say("-" * 78)
    say("The first version, committed as 1a92d9c with its report left in")
    say("outputs_v5/pairs/shortlist_report.txt, drew both direction groups from")
    say("candidate_pairs.csv, which is filtered on cancer rank 10 or better. That")
    say("filter favours the up group by construction. A pair picked for ranking well")
    say("in cancer is already likely to rank better in cancer than in healthy, which")
    say("is condition (b) for the up group, and its cancer rank is already likely to")
    say("beat its motif-only rank, which is condition (c). The down group was asked")
    say("the mirror questions about healthy while drawn from that cancer-selected")
    say("pool, so the 84% it lost at (b) was partly an artefact of the pool and not a")
    say("property of the down direction. Each group now has its own pool, cut on the")
    say("rank of the graph that matches it, and condition (c) compares that same")
    say("matching-graph rank against the motif-only rank. The 10 to 60 size gate is")
    say("dropped, so the shortlist is written whatever its size.")
    say()
    say(f"kinases ranked : {len(strict)} strict kinases, the set the model scores")
    say(
        f"candidates     : {len(better)} better in tumor, {len(worse)} worse, by v5_paired_median "
        f"(cancer rank minus healthy rank)"
    )
    say(f"  better in tumor : {', '.join(sorted(better))}")
    say(f"  worse in tumor  : {', '.join(sorted(worse))}")
    say()
    say("PIK3C2A is one of the 14 candidates worse in tumor and is the one candidate")
    say("with no Kinase Library matrix, so no PIK3C2A pair can appear in either pool.")
    say()

    say("THE TWO POOLS")
    say("-" * 78)
    up_pool = build_pool(CANCER, "cancer", known, diff_sites, motif)
    say()
    down_pool = build_pool(HEALTHY, "healthy", known, diff_sites, motif)
    say()
    prev = pd.read_csv(PAIRS)
    assert set(map(tuple, up_pool[["kinase_node_id", "site_node_id"]].to_numpy())) == set(
        map(tuple, prev[["kinase_node_id", "site_node_id"]].to_numpy())
    ), "the cancer pool no longer reproduces candidate_pairs.csv"
    say(f"The cancer pool reproduces the {len(prev):,} pairs of candidate_pairs.csv exactly.")
    both = len(
        set(map(tuple, up_pool[["kinase_node_id", "site_node_id"]].to_numpy()))
        & set(map(tuple, down_pool[["kinase_node_id", "site_node_id"]].to_numpy()))
    )
    say(f"The two pools share {both:,} pairs, which are top {RANK_CUT} in both graphs.")
    say()

    # the other graph's rank, then the motif-only rank, for each pool
    other = {
        "up": (HEALTHY, "healthy_rank", "cancer_rank", better, "up"),
        "down": (CANCER, "cancer_rank", "healthy_rank", worse, "down"),
    }
    pools = {"up": up_pool, "down": down_pool}
    sites = sorted(set(up_pool["site_node_id"]) | set(down_pool["site_node_id"]))
    mo = motif_only_ranks(sites, strict, motif)

    for grp, (opath, ocol, mcol, _, _) in other.items():
        p = pools[grp].rename(columns={"rank_in_site": mcol})
        o = pd.read_csv(opath, usecols=["kinase_node_id", "site_node_id", "rank_in_site"])
        p = p.merge(
            o.rename(columns={"rank_in_site": ocol}),
            on=["kinase_node_id", "site_node_id"],
            how="left",
        )
        p = p.merge(mo, on=["site_node_id", "kinase_node_id"], how="left")
        assert p["motif_only_rank"].notna().all() and p[ocol].notna().all()
        p["motif_only_rank"] = p["motif_only_rank"].astype(int)
        p["matching_rank"] = p[mcol]
        p["network_moved_up"] = p["matching_rank"] < p["motif_only_rank"]
        pools[grp] = p

    say("1. MOTIF-ONLY CHECK, EACH POOL")
    say("-" * 78)
    rows = []
    for grp, p in pools.items():
        n = len(p)
        rows.append(
            {
                "pool": f"{grp} ({'cancer' if grp == 'up' else 'healthy'} rank cut)",
                "pairs": n,
                "motif_top10": int((p["motif_only_rank"] <= RANK_CUT).sum()),
                "motif_top10_pct": round(100 * float((p["motif_only_rank"] <= RANK_CUT).mean()), 1),
                "network_moved_up": int(p["network_moved_up"].sum()),
                "network_moved_up_pct": round(100 * float(p["network_moved_up"].mean()), 1),
                "median_motif_only_rank": float(p["motif_only_rank"].median()),
                "median_matching_rank": float(p["matching_rank"].median()),
                "rank_equal": int((p["matching_rank"] == p["motif_only_rank"]).sum()),
            }
        )
    say(pd.DataFrame(rows).to_string(index=False))
    say()
    say("A pair is counted as moved up when its matching-graph rank beats its")
    say("motif-only rank, cancer for the up pool and healthy for the down pool.")
    say()

    say("2. SHORTLIST, COUNT AFTER EACH CONDITION")
    say("-" * 78)
    kept, rows = [], []
    for grp, p in pools.items():
        _, ocol, mcol, kins, direction = other[grp]
        p["kinase"] = p["kinase_node_id"].str.replace("PROTEIN:", "", regex=False)
        a = p["kinase"].isin(kins) & (p["direction"] == direction)
        ab = a & (p[mcol] < p[ocol])
        abc = ab & p["network_moved_up"]
        rows.append(
            {
                "group": grp,
                "pool_pairs": len(p),
                "candidate_kinases": len(kins),
                "a_kinase_and_direction": int(a.sum()),
                "b_also_rank_favours_group": int(ab.sum()),
                "c_also_network_moved_up": int(abc.sum()),
            }
        )
        q = p.loc[abc].copy()
        q["direction_group"] = f"{grp} in tumor"
        kept.append(q)
    counts = pd.DataFrame(rows)
    say(counts.to_string(index=False))
    say()
    for r in rows:
        if r["a_kinase_and_direction"]:
            say(
                f"{r['group']}: {r['b_also_rank_favours_group']} of {r['a_kinase_and_direction']} "
                f"survive (b), {100 * r['b_also_rank_favours_group'] / r['a_kinase_and_direction']:.0f}%, "
                f"and {r['c_also_network_moved_up']} survive (c), "
                f"{100 * r['c_also_network_moved_up'] / r['a_kinase_and_direction']:.0f}% of (a)."
            )
    say()

    short = pd.concat(kept, ignore_index=True)
    short["site"] = short["site_node_id"].str.replace("SITE:", "", regex=False)
    short["protein"] = short["site"].str.rsplit("-", n=1).str[0]
    short["kinase_stratum"] = short["kinase"].map(rep["stratum"])
    short["kinlib_library"] = short["kinase_node_id"].map(lib)
    short["is_1_of_23_candidates"] = True
    short = short.rename(columns={"log2fc": "site_log2fc", "bh": "site_bh"})
    short["rank_change_healthy_to_cancer"] = short["cancer_rank"] - short["healthy_rank"]
    cols = [
        "kinase",
        "site",
        "protein",
        "kinase_stratum",
        "kinlib_library",
        "direction_group",
        "matching_rank",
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
            ["direction_group", "matching_rank", "motif_percentile"],
            ascending=[True, True, False],
        )
        .reset_index(drop=True)
    )
    short.to_csv(OUT / "shortlist.csv", index=False)

    say("3. THE SHORTLIST")
    say("-" * 78)
    say(
        f"{len(short):,} pairs: {short['kinase'].nunique()} kinases at "
        f"{short['site'].nunique()} sites on {short['protein'].nunique()} proteins."
    )
    say("matching_rank is the cancer rank for the up group and the healthy rank for")
    say("the down group, and score is the score in that same graph.")
    say()
    show = [
        "kinase",
        "site",
        "matching_rank",
        "cancer_rank",
        "healthy_rank",
        "motif_only_rank",
        "motif_percentile",
        "site_log2fc",
        "site_bh",
    ]
    for grp, n in (("up in tumor", 15), ("down in tumor", 10)):
        sub = short.loc[short["direction_group"] == grp]
        say(f"{grp}, {len(sub):,} pairs, top {min(n, len(sub))} by matching rank then percentile:")
        say(sub.head(n)[show].to_string(index=False))
        say(f"pairs per kinase: {sub['kinase'].value_counts().to_dict()}")
        say()

    say(f"Files: {OUT / 'shortlist.csv'}, {OUT / 'shortlist_report_v2.txt'}")
    (OUT / "shortlist_report_v2.txt").write_text("\n".join(_L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
