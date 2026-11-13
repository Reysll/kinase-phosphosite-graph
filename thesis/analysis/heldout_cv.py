"""Held-out evaluation of the three Experiment 2 feature sets by 5-fold cross-validation.

    .venv312/Scripts/python -m thesis.analysis.heldout_cv

The known-pair numbers of RESULTS_SUMMARY sections 15 and 16 rank pairs that
were training labels. Here the evaluated pairs are the PhosphoSitePlus pairs
whose site is measured and whose kinase is one of the 299 strict kinases
(1,407 pairs). They are split into 5 folds by pair (KFold, shuffle, seed
20261112). For each fold every feature set is retrained without that fold's
pairs as positives, and the 299 strict kinases are ranked at the fold's sites.

- Embedding: one spectral embedding per graph (32 dimensions, seed 42,
  null-space repair), fitted with the phosphorylates edges removed, as in the
  runs. Only the labels change per fold, so the embedding is shared.
- Negatives: as in the runs, the first 50 training candidates per labelled site
  that are not known kinases of that site. "Known" uses the full PhosphoSitePlus
  table, so a held-out pair is hidden, never relabelled as a negative.
- Feature sets: v3 [K, S, |K-S|, K*S] (inference_v4, features="v3"),
  v4 [S, K, cos, motif, missing] (inference_v4, features="v4") and
  v5 [cos, motif, missing] (inference_v5, feature_set="a").
- Rank: the held-out kinase among all 299 at its site, no other kinase removed,
  the same definition as the training-recovery numbers, which are recomputed
  here (all pairs as labels) on the same 1,407 pairs as a check.

Writes thesis/analysis/out/heldout_cv_{pairs.csv.gz, summary.csv, summary.txt}.
"""

from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import KFold

from src.graph.rebuild_network import CANCER_RELATIONS, HEALTHY_RELATIONS
from src_prediction.core.graph_loader import load_graph
from src_prediction.data_prep.negative_sampling import sample_negative_pairs_for_site
from src_prediction.data_prep.truth_utils import build_site_to_true_kinases
from src_prediction.engine import inference_v4, inference_v5
from src_prediction.engine.inference_v4 import MotifLookup, fit_embedding
from src_prediction.runners.run_rank_shift import _positive_edges, _strategy
from src_prediction.runners.run_rank_shift_v5 import EDGES, FILTERS, MOTIF, NODES

OUT = Path("thesis/analysis/out")
REPORT = Path("outputs_v5/kinase_report.csv")
SEED = 20261112
N_FOLDS = 5
SETS = ("v3", "v4", "v5")
GRAPHS = {"healthy": HEALTHY_RELATIONS, "cancer": CANCER_RELATIONS}


def _patch_negatives(full_s2t: dict) -> None:
    """Negatives exclude every known kinase of the site, held out or not."""

    def neg(site, cands, _true, max_neg=None):
        return sample_negative_pairs_for_site(site, cands, set(full_s2t.get(site, [])), max_neg)

    inference_v4.sample_negative_pairs_for_site = neg
    inference_v5.sample_negative_pairs_for_site = neg


def _ranks(fs, emb, pos, train, strict, sites, motif) -> pd.DataFrame:
    if fs == "v5":
        r = inference_v5.score(emb, pos, train, strict, sites, motif, feature_set="a")[0]
    else:
        r = inference_v4.score(emb, pos, train, strict, sites, features=fs, motif=motif)[0]
    return r[["kinase_node_id", "site_node_id", "rank_in_site"]]


def _v3_negatives_ok(full_s2t: dict) -> None:
    """The v3 path builds negatives in leave_one_out._build_training_matrix from
    the s2t it is given; inference_v4 passes s2t built from the training
    positives, so patch build_site_to_true_kinases there to return the full table."""
    inference_v4.build_site_to_true_kinases = lambda _pos: full_s2t


def metrics(r: pd.Series) -> dict:
    r = r.dropna()
    return {
        "n": int(len(r)),
        "median_rank": float(r.median()),
        "top10_pct": round(100 * (r <= 10).mean(), 1),
        "top20_pct": round(100 * (r <= 20).mean(), 1),
        "mrr": round(float((1 / r).mean()), 4),
    }


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    g = load_graph(NODES, EDGES, label="v3")
    nodes, edges = g.nodes, g.edges
    train = nodes.loc[nodes["is_kinase"] == 1, "node_id"].astype(str).tolist()
    f = pd.read_csv(FILTERS)
    strict = f.loc[f["protein_or_phospho"].astype(bool), "node_id"].astype(str).tolist()
    measured = set(
        nodes.loc[(nodes["node_type"] == "site") & (nodes["measured"] == 1), "node_id"].astype(str)
    )
    pos = _positive_edges(edges)
    full_s2t = build_site_to_true_kinases(pos)
    _patch_negatives(full_s2t)
    _v3_negatives_ok(full_s2t)
    motif = MotifLookup(MOTIF)

    ev = pos.loc[pos["site_node_id"].isin(measured) & pos["kinase_node_id"].isin(set(strict))]
    ev = ev.sort_values(["kinase_node_id", "site_node_id"]).reset_index(drop=True)
    ev["fold"] = -1
    for k, (_, te) in enumerate(KFold(N_FOLDS, shuffle=True, random_state=SEED).split(ev)):
        ev.loc[te, "fold"] = k
    strata = pd.read_csv(REPORT).set_index("kinase")["stratum"]
    ev["stratum"] = ev["kinase_node_id"].str.replace("PROTEIN:", "", regex=False).map(strata)
    print(
        f"{len(ev):,} evaluated pairs at {ev['site_node_id'].nunique():,} sites; folds {ev['fold'].value_counts().sort_index().tolist()}"
    )

    rows = []
    for gname, rel in GRAPHS.items():
        t0 = time.time()
        emb = fit_embedding(edges, rel, _strategy(42, "spectral", (42,), True))
        all_sites = sorted(ev["site_node_id"].unique())
        for fs in SETS:
            # training recovery: every pair is a label, as in the runs
            r = _ranks(fs, emb, pos, train, strict, all_sites, motif)
            m = ev.merge(r, on=["kinase_node_id", "site_node_id"], how="left")
            rows.append(m.assign(graph=gname, feature_set=fs, mode="training"))
            for k in range(N_FOLDS):
                te = ev.loc[ev["fold"] == k]
                held = set(map(tuple, te[["kinase_node_id", "site_node_id"]].values))
                keep = [
                    t not in held
                    for t in map(tuple, pos[["kinase_node_id", "site_node_id"]].values)
                ]
                r = _ranks(
                    fs,
                    emb,
                    pos.loc[keep],
                    train,
                    strict,
                    sorted(te["site_node_id"].unique()),
                    motif,
                )
                m = te.merge(r, on=["kinase_node_id", "site_node_id"], how="left")
                rows.append(m.assign(graph=gname, feature_set=fs, mode="heldout"))
        print(f"=== {gname} done ({time.time() - t0:.0f}s)", flush=True)

    res = pd.concat(rows, ignore_index=True)
    res.to_csv(OUT / "heldout_cv_pairs.csv.gz", index=False)
    summ = []
    for (gname, fs, mode), grp in res.groupby(["graph", "feature_set", "mode"], sort=False):
        summ.append(
            {
                "graph": gname,
                "feature_set": fs,
                "mode": mode,
                "stratum": "all",
                **metrics(grp["rank_in_site"]),
            }
        )
        for st, sg in grp.groupby("stratum"):
            summ.append(
                {
                    "graph": gname,
                    "feature_set": fs,
                    "mode": mode,
                    "stratum": st,
                    **metrics(sg["rank_in_site"]),
                }
            )
    n = len(strict)
    rnd = np.arange(1, n + 1)
    base = {
        "graph": "any",
        "feature_set": "random",
        "mode": "expected",
        "stratum": "all",
        "n": n,
        "median_rank": (n + 1) / 2,
        "top10_pct": round(1000 / n, 1),
        "top20_pct": round(2000 / n, 1),
        "mrr": round(float((1 / rnd).mean()), 4),
    }
    summ = pd.DataFrame(summ + [base])
    summ.to_csv(OUT / "heldout_cv_summary.csv", index=False)
    txt = [
        f"5-fold CV by pair, seed {SEED}; {len(ev):,} PSP pairs (measured site, strict kinase); ranks among {n}",
        summ.to_string(index=False),
    ]
    (OUT / "heldout_cv_summary.txt").write_text("\n".join(txt) + "\n", encoding="utf-8")
    print("\n".join(txt))


if __name__ == "__main__":
    main()
