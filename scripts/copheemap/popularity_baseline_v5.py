"""Popularity baseline for Experiment 2: rank the 299 kinases by substrate count.

    .venv312/Scripts/python -m scripts.copheemap.popularity_baseline_v5

New script. thesis/analysis/popularity_baseline.py (the Experiment 1 baseline)
and thesis/analysis/heldout_cv.py are not changed, and neither are their
outputs.

The baseline uses no graph and no embedding, so one ordering serves both the
healthy and the cancer condition. It is evaluated on exactly the evaluation set
of thesis/analysis/heldout_cv.py: the 1,407 PhosphoSitePlus pairs whose site is
measured and whose kinase is in the strict set of 299, split into the same five
folds (KFold, shuffle, seed 20261112). The fold assignment is rebuilt here and
asserted against thesis/analysis/out/heldout_cv_pairs.csv.gz, so a mismatch
stops the run instead of producing an incomparable number.

PARITY WITH THE PAIR-ONLY MODEL

(a) Counts. For fold k the model trains on every known pair except that fold's
    (inference_v5 is called with pos.loc[keep]). The baseline counts substrates
    on the same frame, so both sides lose the same labels. A kinase's count is
    its number of distinct sites in that frame.

(b) Candidate set. Both rank the same 299 strict kinases.

(c) Tie-break. inference_v5.score sorts by site, then score descending, then
    kinase node id ascending, and takes the running position, so every kinase
    gets a distinct rank and score ties are resolved alphabetically by node id.
    The baseline is ordered by count descending, then node id ascending, the
    same rule. Integer counts tie far more often than model scores do, so the
    report also states how large the tied block at the rank-10 boundary is.

(d) Rank rule. The pair-only held-out rank is the held-out kinase among all 299
    at its site, with no other kinase removed (heldout_cv.py, and section 17 of
    outputs_v3/RESULTS_SUMMARY.md). The requested rule, which removes the
    site's other known kinases before ranking, is the Experiment 1 adjusted
    rank and is NOT what the pair-only numbers use. Applying it to the baseline
    alone would compare two different rank definitions, so both are computed:
    baseline_rank follows the pair-only rule and carries the paired tests, and
    baseline_rank_adjusted follows the requested rule and is reported beside
    it. Matching the requested rule on both sides would need the pair-only
    folds rescored, which this script does not do.

Writes outputs_v5/baseline/{baseline_pairs.csv.gz, baseline_summary.csv,
baseline_tests.csv, baseline_report.txt}.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import KFold

from src_prediction.core.graph_loader import load_graph
from src_prediction.data_prep.truth_utils import build_site_to_true_kinases
from src_prediction.runners.run_rank_shift import _positive_edges
from src_prediction.runners.run_rank_shift_v5 import EDGES, FILTERS, NODES
from thesis.analysis.stat_tests import holm, paired_test

REPORT = Path("outputs_v5/kinase_report.csv")
PAIRONLY = Path("thesis/analysis/out/heldout_cv_pairs.csv.gz")
OUT = Path("outputs_v5/baseline")
SEED = 20261112
N_FOLDS = 5
STRATA = ("poor", "average", "rich")
RNG_SEED = 20261127
N_PERM = 200

_L: list[str] = []


def say(s: str = "") -> None:
    print(s, flush=True)
    _L.append(s)


def order_of(counts: dict, kinases: list[str]) -> np.ndarray:
    """The scored kinases, best first: count descending, node id ascending."""
    ids = np.array(kinases)
    c = np.array([float(counts.get(k, 0)) for k in kinases])
    return ids[np.lexsort((ids, -c))]


def metrics(r: pd.Series, label: str) -> dict:
    v = r.dropna().to_numpy(dtype=float)
    return {
        "group": label,
        "n": int(len(v)),
        "median_rank": float(np.median(v)),
        "top10_n": int((v <= 10).sum()),
        "top10_pct": round(100 * float((v <= 10).mean()), 1),
        "top20_n": int((v <= 20).sum()),
        "top20_pct": round(100 * float((v <= 20).mean()), 1),
        "mrr": round(float((1 / v).mean()), 4),
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    g = load_graph(NODES, EDGES, label="v3")
    nodes, edges = g.nodes, g.edges
    f = pd.read_csv(FILTERS)
    strict = f.loc[f["protein_or_phospho"].astype(bool), "node_id"].astype(str).tolist()
    measured = sorted(
        nodes.loc[(nodes["node_type"] == "site") & (nodes["measured"] == 1), "node_id"].astype(str)
    )
    pos = _positive_edges(edges)
    full_s2t = build_site_to_true_kinases(pos)
    strict_set = set(strict)

    # the evaluation set and folds of heldout_cv.py, rebuilt
    ev = pos.loc[pos["site_node_id"].isin(set(measured)) & pos["kinase_node_id"].isin(strict_set)]
    ev = ev.sort_values(["kinase_node_id", "site_node_id"]).reset_index(drop=True)
    ev["fold"] = -1
    for k, (_, te) in enumerate(KFold(N_FOLDS, shuffle=True, random_state=SEED).split(ev)):
        ev.loc[te, "fold"] = k
    strata = pd.read_csv(REPORT).set_index("kinase")["stratum"]
    ev["stratum"] = ev["kinase_node_id"].str.replace("PROTEIN:", "", regex=False).map(strata)

    po = pd.read_csv(PAIRONLY)
    po = po.loc[(po["feature_set"] == "v5") & (po["mode"] == "heldout")]
    chk = po.loc[po["graph"] == "healthy", ["kinase_node_id", "site_node_id", "fold"]]
    merged = ev.merge(chk, on=["kinase_node_id", "site_node_id"], how="outer", indicator=True)
    assert (merged["_merge"] == "both").all(), "evaluation set differs from heldout_cv"
    assert (merged["fold_x"] == merged["fold_y"]).all(), "fold assignment differs from heldout_cv"

    say("POPULARITY BASELINE, EXPERIMENT 2")
    say("=" * 78)
    say()
    say(f"known associations            : {len(pos):,}")
    say(f"scored kinases                : {len(strict)}")
    say(f"measured sites                : {len(measured):,}")
    say(
        f"evaluated pairs               : {len(ev):,} at {ev['site_node_id'].nunique():,} sites, "
        f"folds {ev['fold'].value_counts().sort_index().tolist()}"
    )
    say("fold assignment               : matches thesis/analysis/out/heldout_cv_pairs.csv.gz")
    say("ordering                      : substrate count descending, kinase node id ascending,")
    say("                                the tie-break of inference_v5.score")
    say("The baseline uses no graph, so one ordering serves healthy and cancer alike.")
    say()

    # one ordering per fold, then the rank of each held-out pair under it
    rows, tie_notes = [], []
    pos_tuples = list(map(tuple, pos[["kinase_node_id", "site_node_id"]].to_numpy()))
    for k in range(N_FOLDS):
        te = ev.loc[ev["fold"] == k]
        held = set(map(tuple, te[["kinase_node_id", "site_node_id"]].to_numpy()))
        train = pos.loc[[t not in held for t in pos_tuples]]
        counts = train.groupby("kinase_node_id").size().to_dict()
        order = order_of(counts, strict)
        rank_of = {kin: i + 1 for i, kin in enumerate(order)}
        cnt_at = [float(counts.get(kin, 0)) for kin in order]
        tie_notes.append(
            {
                "fold": k,
                "held_out_pairs": int(len(te)),
                "train_pairs": int(len(train)),
                "distinct_counts": len(set(cnt_at)),
                "count_at_rank_10": cnt_at[9],
                "kinases_sharing_it": int(sum(1 for c in cnt_at if c == cnt_at[9])),
                "kinases_with_zero": int(sum(1 for c in cnt_at if c == 0)),
            }
        )
        for r in te.itertuples(index=False):
            kin, site = str(r.kinase_node_id), str(r.site_node_id)
            mine = rank_of[kin]
            others = {x for x in full_s2t.get(site, []) if x != kin and x in strict_set}
            ahead = sum(1 for x in others if rank_of[x] < mine)
            rows.append(
                {
                    "kinase_node_id": kin,
                    "site_node_id": site,
                    "fold": k,
                    "stratum": r.stratum,
                    "train_substrate_count": float(counts.get(kin, 0)),
                    "baseline_rank": mine,
                    "baseline_rank_adjusted": mine - ahead,
                    "n_other_known_kinases": len(others),
                }
            )
    base = pd.DataFrame(rows)

    say("TIE STRUCTURE OF THE BASELINE, PER FOLD")
    say("-" * 78)
    say(pd.DataFrame(tie_notes).to_string(index=False))
    tied = 0
    for k in range(N_FOLDS):
        te = ev.loc[ev["fold"] == k]
        held = set(map(tuple, te[["kinase_node_id", "site_node_id"]].to_numpy()))
        train = pos.loc[[t not in held for t in pos_tuples]]
        counts = train.groupby("kinase_node_id").size().to_dict()
        c = pd.Series([float(counts.get(x, 0)) for x in strict], index=strict)
        shared = set(c.index[c.duplicated(keep=False)])
        tied += int(te["kinase_node_id"].isin(shared).sum())
    say(
        f"Evaluated pairs whose kinase shares its count with another kinase, so that "
        f"the node id decides: {tied} of {len(ev):,}."
    )
    say()

    # pair-only held-out ranks on the same pairs
    for gname in ("healthy", "cancer"):
        p = po.loc[po["graph"] == gname, ["kinase_node_id", "site_node_id", "rank_in_site"]]
        base = base.merge(
            p.rename(columns={"rank_in_site": f"paironly_rank_{gname}"}),
            on=["kinase_node_id", "site_node_id"],
            how="left",
        )
    assert len(base) == len(ev)
    assert base[["paironly_rank_healthy", "paironly_rank_cancer"]].notna().all().all()

    say("HELD-OUT RANK OF THE 1,407 PAIRS AMONG 299")
    say("-" * 78)
    say("baseline_rank uses the pair-only rule, all 299 ranked and no kinase removed.")
    say("baseline_rank_adjusted removes the site's other known kinases first.")
    say("The pair-only rows are the v5 held-out ranks of heldout_cv.py.")
    say()
    summ = []
    cols = [
        ("baseline_rank", "popularity baseline, both conditions"),
        ("baseline_rank_adjusted", "popularity baseline, other known kinases removed"),
        ("paironly_rank_healthy", "pair-only model, healthy"),
        ("paironly_rank_cancer", "pair-only model, cancer"),
    ]
    for col, label in cols:
        summ.append({"model": label, "column": col, **metrics(base[col], "all")})
        for st in STRATA:
            sub = base.loc[base["stratum"] == st]
            summ.append({"model": label, "column": col, **metrics(sub[col], st)})
    n = len(strict)
    rnd = np.arange(1, n + 1)
    summ.append(
        {
            "model": "random order, expected",
            "column": "-",
            "group": "all",
            "n": n,
            "median_rank": (n + 1) / 2,
            "top10_n": 10,
            "top10_pct": round(1000 / n, 1),
            "top20_n": 20,
            "top20_pct": round(2000 / n, 1),
            "mrr": round(float((1 / rnd).mean()), 4),
        }
    )
    summ = pd.DataFrame(summ)
    say(summ.to_string(index=False))
    say()
    nst = ev["stratum"].value_counts()
    say(
        f"The evaluated pairs are {nst.get('rich', 0):,} rich, {nst.get('average', 0)} average and "
        f"{nst.get('poor', 0)} poor, so the overall row is a rich-kinase number."
    )
    say("Read the strata with care. A kinase's stratum is cut on its PhosphoSitePlus")
    say("substrate count, which is the quantity the baseline ranks by, so the baseline")
    say("is near its best in rich and near its worst in poor by construction. The")
    say("comparison still answers whether the model adds anything over counting, but")
    say("the per-stratum split is not independent of the baseline.")
    say()

    # paired comparisons, baseline against the model on the same pairs
    say("PAIRED COMPARISON ON THE SAME HELD-OUT PAIRS")
    say("-" * 78)
    say("Wilcoxon signed rank, two sided, baseline_rank against the pair-only")
    say("held-out rank. A is the baseline and B is the model, so a positive median")
    say("difference and favours = pair-only mean the model ranks the true kinase")
    say("better. Holm across the eight tests.")
    say()
    tests = []
    for gname in ("healthy", "cancer"):
        for label in ("all",) + STRATA:
            sub = base if label == "all" else base.loc[base["stratum"] == label]
            a = sub["baseline_rank"].to_numpy(dtype=float)
            b = sub[f"paironly_rank_{gname}"].to_numpy(dtype=float)
            t = paired_test(a, b, "baseline", "pair-only")
            d = a - b
            tests.append(
                {
                    "graph": gname,
                    "group": label,
                    **t,
                    "model_wins": int((d > 0).sum()),
                    "baseline_wins": int((d < 0).sum()),
                }
            )
    tests = pd.DataFrame(tests)
    tests["p_holm"] = holm(tests["p_value"].tolist())
    tests["significant_holm_0.05"] = tests["p_holm"] < 0.05
    show = [
        "graph",
        "group",
        "n",
        "median_A",
        "median_B",
        "median_paired_diff",
        "rank_biserial",
        "model_wins",
        "baseline_wins",
        "n_ties",
        "p_value",
        "p_holm",
        "significant_holm_0.05",
        "favours",
    ]
    say(tests[show].to_string(index=False))
    say()

    # distinct kinases reaching a top 10 at any site, full data, all measured sites
    say("DISTINCT KINASES REACHING A TOP 10 AT ANY SITE")
    say("-" * 78)
    say(f"Over the {len(measured):,} measured sites, counts from all {len(pos):,} known")
    say("associations, the setting of the pair-only figures 261 and 267.")
    say()
    counts_all = pos.groupby("kinase_node_id").size().to_dict()
    order = order_of(counts_all, strict)
    top10 = ", ".join(x.split(":")[1] for x in order[:10])
    say(f"baseline, no kinase removed            : 10")
    say(f"  the fixed top 10                     : {top10}")
    seen: set[str] = set()
    for site in measured:
        known = {x for x in full_s2t.get(site, []) if x in strict_set}
        left = order[:10] if not known else [x for x in order if x not in known][:10]
        seen.update(left)
    say(f"baseline, site's known kinases removed : {len(seen)}")
    say("pair-only model, cancer                : 261")
    say("pair-only model, healthy               : 267")
    say()
    say("The baseline ordering is identical at every site, so its top 10 is one")
    say("fixed set of ten kinases. Removing each site's known kinases lets a few")
    say("more enter, and nothing else can.")
    say()

    # random-order sanity check
    say("SANITY CHECK, RANDOM ORDER")
    say("-" * 78)
    rng = np.random.default_rng(RNG_SEED)
    t10, t20, med, mrr = [], [], [], []
    for _ in range(N_PERM):
        r = rng.integers(1, n + 1, size=len(base))
        t10.append(100 * float((r <= 10).mean()))
        t20.append(100 * float((r <= 20).mean()))
        med.append(float(np.median(r)))
        mrr.append(float((1 / r).mean()))
    say(
        f"analytic       : top 10 {round(1000 / n, 1)}%, top 20 {round(2000 / n, 1)}%, "
        f"median {(n + 1) / 2}, MRR {round(float((1 / rnd).mean()), 4)}"
    )
    say(
        f"{N_PERM} draws of {len(base):,} : top 10 {np.mean(t10):.1f}%, top 20 {np.mean(t20):.1f}%, "
        f"median {np.mean(med):.1f}, MRR {np.mean(mrr):.4f}"
    )
    say(f"The 3.3% top 10 of heldout_cv_summary.txt is 10/{n}, and it reproduces.")
    say()

    base.to_csv(OUT / "baseline_pairs.csv.gz", index=False, compression="gzip")
    summ.to_csv(OUT / "baseline_summary.csv", index=False)
    tests.to_csv(OUT / "baseline_tests.csv", index=False)
    say(
        "Files: "
        + ", ".join(
            str(OUT / x)
            for x in (
                "baseline_pairs.csv.gz",
                "baseline_summary.csv",
                "baseline_tests.csv",
                "baseline_report.txt",
            )
        )
    )
    (OUT / "baseline_report.txt").write_text("\n".join(_L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
