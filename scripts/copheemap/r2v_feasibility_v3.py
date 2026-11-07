"""Residual2Vec feasibility on the CoPheeMap healthy graph. No nulls.

    .venv312/Scripts/python -m scripts.copheemap.r2v_feasibility_v3 --smoke 3000
    .venv312/Scripts/python -m scripts.copheemap.r2v_feasibility_v3 --sites 1000

The embedding graph is built exactly as Test 3 builds it (run_inference_all:
healthy relations, phosphorylates removed, undirected). Residual2Vec runs in
its own venv (C:/Users/chavy/r2v/venv) through scripts/copheemap/r2v_embed.py,
32 dimensions, configuration-model null. .venv312 is not touched.

--smoke N   embed only an N-node BFS subgraph, to check install, time and memory.
--sites N   embed the full graph, then score N randomly drawn sites on the
            healthy graph with the Test 3 model (logistic regression on pair
            features, no holdout) and compare with spectral on the same sites:
            Spearman of each kinase's median rank against its degree in the
            embedding graph (rank 1 is best, so a strong hub bias is close to -1).

Writes outputs_v3/r2v/.
"""

from __future__ import annotations

import argparse
import subprocess
import tempfile
import time
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from scipy import stats

from src.graph.rebuild_network import HEALTHY_RELATIONS
from src_prediction.core.graph_loader import load_graph
from src_prediction.embeddings.embedding_strategy import EmbeddingStrategy
from src_prediction.embeddings.embeddings import build_graph_from_edges
from src_prediction.engine.inference_all import run_inference_all
from src_prediction.engine.leave_one_out import _build_embedding_relations
from src_prediction.runners.run_rank_shift import _positive_edges

NODES = Path("outputs_v3/graph/copheemap_nodes.csv.gz")
EDGES = Path("outputs_v3/graph/copheemap_edges.csv.gz")
SPECTRAL = Path("outputs_v3/rank_shift/ranks_healthy_healthy_vs_cancer.csv.gz")
R2V_PY = Path("C:/Users/chavy/r2v/venv/Scripts/python.exe")
EMBED = Path("scripts/copheemap/r2v_embed.py")
OUT = Path("outputs_v3/r2v")
DIM = 32
SEED = 20261106


METHOD = "mf"


def embed(graph: nx.Graph, tag: str) -> tuple[dict[str, np.ndarray], str]:
    nodes = list(graph.nodes())
    idx = {v: k for k, v in enumerate(nodes)}
    e = np.array([(idx[a], idx[b]) for a, b in graph.edges()], dtype=np.int64)
    with tempfile.TemporaryDirectory() as td:
        src, dst = Path(td) / "g.npz", Path(td) / "emb.npy"
        np.savez(src, n=len(nodes), i=e[:, 0], j=e[:, 1])
        t0 = time.time()
        p = subprocess.run(
            [str(R2V_PY), "-I", str(EMBED), str(src), str(dst), str(DIM), METHOD],
            capture_output=True,
            text=True,
        )
        log = p.stdout + p.stderr
        log += f"\nwall time including load and save: {time.time() - t0:.1f} s\n"
        (OUT / f"r2v_{METHOD}_{tag}.log").write_text(log, encoding="utf-8")
        if p.returncode != 0:
            raise SystemExit(f"r2v failed (exit {p.returncode}); see {OUT / f'r2v_{tag}.log'}")
        emb = np.load(dst)
    print(log)
    return {v: emb[k] for k, v in enumerate(nodes)}, log


class R2VStrategy(EmbeddingStrategy):
    directed = False

    def fit(self, graph: nx.Graph) -> dict[str, np.ndarray]:
        self.graph = graph
        out, self.log = embed(graph, "full")
        return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--smoke", type=int, default=0)
    ap.add_argument("--sites", type=int, default=1000)
    ap.add_argument("--method", choices=("mf", "sgd"), default="mf")
    args = ap.parse_args()
    global METHOD
    METHOD = args.method
    OUT.mkdir(parents=True, exist_ok=True)

    g = load_graph(NODES, EDGES, label="copheemap")
    nodes, edges = g.nodes, g.edges

    if args.smoke:
        rel = _build_embedding_relations(edges, HEALTHY_RELATIONS)
        G = build_graph_from_edges(edges_df=edges, allowed_relations=rel, directed=False)
        start = max(G.degree, key=lambda x: x[1])[0]
        keep = list(nx.bfs_tree(G, start, depth_limit=None).nodes())[: args.smoke]
        sub = G.subgraph(keep).copy()
        print(f"smoke subgraph: {sub.number_of_nodes():,} nodes, {sub.number_of_edges():,} edges")
        embed(sub, f"smoke{args.smoke}")
        return

    kinases = nodes.loc[nodes["is_kinase"] == 1, ["node_id"]].astype(str)
    sites = sorted(nodes.loc[nodes["node_type"] == "site", "node_id"].astype(str))
    rng = np.random.default_rng(SEED)
    target = sorted(rng.choice(sites, size=min(args.sites, len(sites)), replace=False).tolist())

    strat = R2VStrategy()
    t0 = time.time()
    ranks = run_inference_all(
        graph_edges=edges,
        positive_edges=_positive_edges(edges),
        target_sites=target,
        candidate_kinases=kinases,
        embedding_strategy=strat,
        allowed_relations=HEALTHY_RELATIONS,
        mask_own_edges=False,
        site_chunk_size=500,
    )
    total = time.time() - t0
    ranks.to_csv(OUT / f"ranks_healthy_r2v_{METHOD}_sample.csv.gz", index=False)

    deg = dict(strat.graph.degree())
    spec = pd.concat(
        c.loc[c["site_node_id"].isin(set(target))]
        for c in pd.read_csv(
            SPECTRAL,
            usecols=["kinase_node_id", "site_node_id", "rank_in_site"],
            chunksize=2_000_000,
        )
    )
    L = [
        "Residual2Vec feasibility, CoPheeMap healthy graph",
        "Generated by scripts/copheemap/r2v_feasibility_v3.py",
        "",
    ]
    L.append(strat.log.strip())
    L.append(
        f"scoring {len(target):,} sites with the Test 3 model, total incl. embedding: {total / 60:.1f} min"
    )
    L.append("")
    L.append("Spearman of each kinase's median rank (over the sampled sites) with its degree:")
    for name, r in (("residual2vec", ranks), ("spectral", spec)):
        med = r.groupby("kinase_node_id")["rank_in_site"].median()
        d = med.index.map(lambda k: deg.get(k, 0))
        rho = stats.spearmanr(med.to_numpy(), np.asarray(d))[0]
        sd = r.groupby("kinase_node_id")["rank_in_site"].std().median()
        L.append(
            f"  {name:<13} rho = {rho:+.4f}   kinases {len(med)}   median within-kinase rank SD {sd:.1f}"
        )
    spec_all = (
        pd.read_csv(SPECTRAL, usecols=["kinase_node_id", "rank_in_site"])
        .groupby("kinase_node_id")["rank_in_site"]
        .median()
    )
    rho_all = stats.spearmanr(
        spec_all.to_numpy(), np.asarray(spec_all.index.map(lambda k: deg.get(k, 0)))
    )[0]
    L.append(f"  spectral, all 22,445 sites: rho = {rho_all:+.4f}")
    text = "\n".join(L)
    (OUT / f"r2v_feasibility_{METHOD}.txt").write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
