"""Smoke test of patches F (pathway nodes) and G (motif feature), cancer graph, 500 sites.

    .venv312/Scripts/python -m scripts.copheemap.smoke_v4

Sites: the eight focus sites plus 492 measured sites drawn with a fixed seed.
Kinases: the 299 Test 2 kinases are ranked; training uses all 435 candidates,
as every earlier run. Arms (spectral, 32 dimensions, seed 42, null-space repair on):

  old        the saved v3 strict cancer ranks (outputs_v3/paired/_cache)
  v3 check   v3 graph, old features, new engine: must equal "old"
  G only     v3 graph, motif features
  F only     pathway-node graph, old features
  F+G        pathway-node graph, motif features (the proposed model)

Reports, per arm: the cancer top 10 and the rank of each PSP kinase at the
focus sites, the median rank of every known (kinase, site) pair among the
500 sites, and the number of distinct kinases in the top 10 across the 500
sites. The eigenvalues of each spectral fit are recorded to check that the
null space (one zero per component) is what the repair drops.

Writes outputs_v4/smoke/.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import pandas as pd

import src_prediction.embeddings.embedding_strategy as es
from src.graph.build_copheemap_pathway_nodes import CANCER_RELATIONS_PW
from src.graph.rebuild_network import CANCER_RELATIONS
from src_prediction.core.graph_loader import load_graph
from src_prediction.engine.inference_v4 import MotifLookup, fit_embedding, score
from src.graph.build_copheemap_network import embedding_components
from src_prediction.runners.run_rank_shift import _positive_edges, _strategy

V3 = (
    Path("outputs_v3/graph/copheemap_nodes.csv.gz"),
    Path("outputs_v3/graph/copheemap_edges.csv.gz"),
)
V4 = (
    Path("outputs_v4/graph/copheemap_pw_nodes.csv.gz"),
    Path("outputs_v4/graph/copheemap_pw_edges.csv.gz"),
)
MOTIF = Path("outputs_v4/kinlib/motif_percentile_all.csv.gz")
FILTERS = Path("outputs_v3/kinase_filters/kinases_all.csv")
CACHE = Path("outputs_v3/paired/_cache")
OUT = Path("outputs_v4/smoke")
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
N_SITES, SEED = 500, 20261109
_EIG: list = []
_L: list[str] = []


def say(s: str = "") -> None:
    print(s, flush=True)
    _L.append(s)


def _eigsh(*a, **k):
    vals, vecs = _ORIG(*a, **k)
    _EIG.append(np.sort(vals))
    return vals, vecs


_ORIG = es.spla.eigsh
es.spla.eigsh = _eigsh


def old_ranks(sites: list[str]) -> pd.DataFrame:
    from scripts.copheemap.paired_v3 import axes

    ax_s, ax_k = axes()
    c = np.load(CACHE / "real_cancer.npy")
    i = ax_s.get_indexer(sites)
    df = pd.DataFrame(c[i], index=sites, columns=ax_k).stack().rename("rank_in_site").reset_index()
    df.columns = ["site_node_id", "kinase_node_id", "rank_in_site"]
    return df


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    f = pd.read_csv(FILTERS)
    strict = f.loc[f["protein_or_phospho"].astype(bool), "node_id"].astype(str).tolist()
    g3 = load_graph(*V3, label="v3")
    g4 = load_graph(*V4, label="v4")
    train = g3.nodes.loc[g3.nodes["is_kinase"] == 1, "node_id"].astype(str).tolist()
    assert train == g4.nodes.loc[g4.nodes["is_kinase"] == 1, "node_id"].astype(str).tolist()
    measured = sorted(
        g3.nodes.loc[(g3.nodes["node_type"] == "site") & (g3.nodes["measured"] == 1), "node_id"]
    )
    rng = np.random.default_rng(SEED)
    rest = sorted(set(measured) - set(FOCUS))
    sites = sorted(FOCUS + rng.choice(rest, size=N_SITES - len(FOCUS), replace=False).tolist())
    pos = _positive_edges(g3.edges)
    motif = MotifLookup(MOTIF)

    arms: dict[str, pd.DataFrame] = {"old": old_ranks(sites)}
    stats: dict = {}
    eig: dict = {}
    t_all = time.time()
    for gname, g, rel in (("v3", g3, CANCER_RELATIONS), ("v4", g4, CANCER_RELATIONS_PW)):
        t0 = time.time()
        emb = fit_embedding(g.edges, rel, _strategy(42, "spectral", (42,), True))
        eig[gname] = _EIG[-1][:40].round(8).tolist()
        stats[f"{gname}_components"] = embedding_components(g.edges, rel)["components"]
        stats[f"{gname}_embedding_s"] = round(time.time() - t0)
        for feats in ("v3", "v4"):
            name = {
                ("v3", "v3"): "v3 check",
                ("v3", "v4"): "G only",
                ("v4", "v3"): "F only",
                ("v4", "v4"): "F+G",
            }[(gname, feats)]
            t0 = time.time()
            r, st = score(emb, pos, train, strict, sites, features=feats, motif=motif)
            st["seconds"] = round(time.time() - t0)
            arms[name], stats[name] = r, st
            r.to_csv(OUT / f"ranks_{name.replace(' ', '_').replace('+', '')}.csv.gz", index=False)
    stats["total_s"] = round(time.time() - t_all)

    say("Smoke test, patches F and G, cancer graph, 500 sites (8 focus + 492 random measured)")
    say("Generated by scripts/copheemap/smoke_v4.py; ranks among the 299 Test 2 kinases")
    say("")
    ok = arms["v3 check"].merge(
        arms["old"], on=["site_node_id", "kinase_node_id"], suffixes=("", "_old")
    )
    say(
        f"v3 check vs saved v3 ranks: {int((ok['rank_in_site'] == ok['rank_in_site_old']).sum()):,} "
        f"of {len(ok):,} pairs identical"
    )
    for gname in ("v3", "v4"):
        e = np.array(eig[gname])
        comps = stats[f"{gname}_components"]
        nz = int((e < 1e-6).sum())
        say(
            f"{gname} spectrum: {comps} components, so the repair drops the {comps} smallest of the "
            f"returned eigenvalues; eigsh returned {nz} near zero (< 1e-6), so it also drops "
            f"{comps - nz} non-null vectors (eigenvalues {e[nz]:.3f} to {e[comps - 1]:.3f}); "
            f"first kept {e[comps]:.3f}"
        )
    st = stats["F+G"]
    say(
        f"motif feature: training pairs {st['train_pairs']:,}, without a motif score "
        f"{st['train_motif_missing']:,} ({st['train_motif_missing'] / st['train_pairs']:.1%}; positives "
        f"{st['train_pos_motif_missing']:,}); scored pairs {st['score_pairs']:,}, without "
        f"{st['score_motif_missing']:,} ({st['score_motif_missing'] / st['score_pairs']:.1%})"
    )
    say(
        f"F+G coefficients (standardised): {st['coef_tail']}; G only: {stats['G only']['coef_tail']}"
    )
    say(
        f"embedding time: v3 {stats['v3_embedding_s']} s, v4 {stats['v4_embedding_s']} s; "
        f"total {stats['total_s']} s"
    )
    say("")

    known = pos.loc[pos["site_node_id"].isin(sites) & pos["kinase_node_id"].isin(strict)]
    kp = set(map(tuple, known[["kinase_node_id", "site_node_id"]].values))
    say(
        f"{'arm':<10}{'distinct top-10':>17}{'known pairs':>13}{'median rank':>13}{'in top 10':>11}{'in top 20':>11}"
    )
    summary = {}
    for name, r in arms.items():
        top = r.loc[r["rank_in_site"] <= 10]
        kr = r.loc[
            [(k, s) in kp for k, s in zip(r["kinase_node_id"], r["site_node_id"])], "rank_in_site"
        ]
        summary[name] = (top["kinase_node_id"].nunique(), kr.median())
        say(
            f"{name:<10}{top['kinase_node_id'].nunique():>17}{len(kr):>13}{kr.median():>13.1f}"
            f"{int((kr <= 10).sum()):>11}{int((kr <= 20).sum()):>11}"
        )
    say("")
    g = lambda x: x.split(":")[1]
    for s in FOCUS:
        ks = sorted(pos.loc[pos["site_node_id"] == s, "kinase_node_id"])
        say(
            f"{s[5:]}  PSP: {', '.join(g(k) + ('' if k in strict else ' (not Test 2)') for k in ks) or 'none'}"
        )
        for name in ("old", "F only", "F+G"):
            r = (
                arms[name]
                .loc[arms[name]["site_node_id"] == s]
                .set_index("kinase_node_id")["rank_in_site"]
            )
            top = r.sort_values().index[:10]
            kn = ", ".join(f"{g(k)} {int(r[k])}" for k in ks if k in r.index)
            say(f"   {name:<7} top10: {', '.join(map(g, top))}")
            say(f"   {'':<7} known: {kn or '-'}")
    (OUT / "smoke_report.txt").write_text("\n".join(_L) + "\n", encoding="utf-8")
    (OUT / "smoke_stats.json").write_text(
        json.dumps({"stats": stats, "eigenvalues": eig}, indent=2, default=str)
    )


if __name__ == "__main__":
    main()
