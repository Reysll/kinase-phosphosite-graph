"""Test 3 scoring with the motif feature (patch G), global model, no holdout.

New module; inference_all.py and leave_one_out.py are not changed.

Same design as run_inference_all(mask_own_edges=False): one embedding per
graph, one logistic regression trained on every known kinase-site edge plus
up to 50 negatives per labelled site (the same negatives, drawn from the same
candidate list in the same order), then every (kinase, site) pair scored.
Two differences, both options:

  score_kinases  the kinases that are scored and ranked can be a subset of the
                 training candidates (the 299 Test 2 kinases), so training is
                 the same as before and ranks among the subset equal the old
                 re-ranking of the full list.
  features       "v3": the old features [K, S, |K-S|, K*S] through the old
                 builders, unscaled (reproduces run_inference_all exactly).
                 "v4": [S, K, cos(S, K), motif, motif_missing], every column
                 standardised on the training matrix. motif is the Kinase
                 Library percentile / 100; a pair without one (kinase without
                 a matrix, or site without a window) gets 0.5, the middle of
                 the percentile scale, and motif_missing = 1.

Standardising matters for "v4": spectral coordinates are about 1/sqrt(N),
roughly 0.005, against 0 to 1 for the motif, and an L2-penalised regression
on raw columns would shrink the embedding terms away by scale alone.
"""

from __future__ import annotations

import time
from typing import Dict, List, Optional, Set

import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler

from src_prediction.data_prep.negative_sampling import sample_negative_pairs_for_site
from src_prediction.data_prep.truth_utils import build_site_to_true_kinases
from src_prediction.embeddings.embedding_strategy import EmbeddingStrategy
from src_prediction.embeddings.embeddings import build_graph_from_edges
from src_prediction.engine.inference_all import _fit_model
from src_prediction.engine.leave_one_out import (
    _build_embedding_relations,
    _build_scoring_cache,
    _build_training_matrix,
)

MOTIF_FILL = 0.5


class MotifLookup:
    """Kinase Library percentile for (kinase node id, site node id) pairs, NaN if none."""

    def __init__(self, path):
        m = pd.read_csv(path, index_col=0)
        self.site = {s: i for i, s in enumerate(m.index)}
        self.kin = {k: j for j, k in enumerate(m.columns)}
        self.values = m.to_numpy(dtype=float) / 100.0

    def get(self, kinases: List[str], sites: List[str]) -> np.ndarray:
        i = np.array([self.site.get(s, -1) for s in sites])
        j = np.array([self.kin.get(k, -1) for k in kinases])
        out = np.full(len(i), np.nan)
        ok = (i >= 0) & (j >= 0)
        out[ok] = self.values[i[ok], j[ok]]
        return out


def features_v4(
    kinases: List[str], sites: List[str], emb: Dict[str, np.ndarray], motif: MotifLookup
) -> np.ndarray:
    K = np.array([emb[k] for k in kinases])
    S = np.array([emb[s] for s in sites])
    cos = (K * S).sum(axis=1) / np.maximum(
        np.linalg.norm(K, axis=1) * np.linalg.norm(S, axis=1), 1e-12
    )
    m = motif.get(kinases, sites)
    miss = np.isnan(m)
    return np.hstack(
        [S, K, cos[:, None], np.where(miss, MOTIF_FILL, m)[:, None], miss[:, None].astype(float)]
    )


def fit_embedding(
    graph_edges: pd.DataFrame, allowed_relations: Optional[Set[str]], strategy: EmbeddingStrategy
) -> Dict[str, np.ndarray]:
    t0 = time.time()
    rel = _build_embedding_relations(graph_edges, allowed_relations)
    g = build_graph_from_edges(
        edges_df=graph_edges, allowed_relations=rel, directed=strategy.directed
    )
    print(f"[v4] embedding graph: {g.number_of_nodes():,} nodes, {g.number_of_edges():,} edges")
    emb = strategy.fit(g)
    print(f"[v4] embeddings: {len(emb):,} nodes ({time.time() - t0:.1f}s)")
    return emb


def score(
    embeddings: Dict[str, np.ndarray],
    positive_edges: pd.DataFrame,
    train_kinases: List[str],
    score_kinases: List[str],
    target_sites: List[str],
    features: str = "v4",
    motif: Optional[MotifLookup] = None,
    max_negatives_per_site: int = 50,
    site_chunk_size: int = 500,
) -> tuple[pd.DataFrame, dict]:
    """Ranks of score_kinases at target_sites; returns (long table, stats)."""
    t0 = time.time()
    s2t = build_site_to_true_kinases(positive_edges)
    stats: dict = {"features": features}
    if features == "v3":
        X, y, _ = _build_training_matrix(
            positive_edges, embeddings, train_kinases, s2t, max_negatives_per_site
        )
        scaler = None
    else:
        neg = [
            sample_negative_pairs_for_site(
                s, train_kinases, set(s2t.get(s, [])), max_negatives_per_site
            )
            for s in sorted(positive_edges["site_node_id"].astype(str).unique())
        ]
        pos = positive_edges[["kinase_node_id", "site_node_id"]].astype(str).assign(label=1)
        pairs = pd.concat([pos] + neg, ignore_index=True)
        ok = pairs["kinase_node_id"].isin(embeddings) & pairs["site_node_id"].isin(embeddings)
        pairs = pairs.loc[ok]
        X = features_v4(
            pairs["kinase_node_id"].tolist(), pairs["site_node_id"].tolist(), embeddings, motif
        )
        y = pairs["label"].to_numpy(dtype=int)
        stats["train_pairs"] = int(len(y))
        stats["train_motif_missing"] = int(X[:, -1].sum())
        stats["train_pos_motif_missing"] = int(X[y == 1, -1].sum())
        scaler = StandardScaler().fit(X)
        X = scaler.transform(X)
    model = _fit_model(X, y)
    stats["train_shape"] = list(X.shape)
    if features == "v4":
        names = ["cos", "motif", "motif_missing"]
        stats["coef_tail"] = dict(zip(names, np.round(model.coef_[0, -3:], 4).tolist()))
    print(f"[v4] trained on {X.shape[0]:,} x {X.shape[1]} ({time.time() - t0:.1f}s)")

    t0 = time.time()
    kins = [k for k in score_kinases if k in embeddings]
    rows, n_missing, n_pairs = [], 0, 0
    for start in range(0, len(target_sites), site_chunk_size):
        chunk = [s for s in target_sites[start : start + site_chunk_size] if s in embeddings]
        if not chunk:
            continue
        if features == "v3":
            cache = _build_scoring_cache(chunk, kins, embeddings)
            for s in chunk:
                Xs, ks = cache[s]
                rows.append(
                    pd.DataFrame(
                        {
                            "kinase_node_id": ks,
                            "site_node_id": s,
                            "score": model.predict_proba(Xs)[:, 1],
                        }
                    )
                )
        else:
            kk = kins * len(chunk)
            ss = [s for s in chunk for _ in kins]
            Xs = features_v4(kk, ss, embeddings, motif)
            n_missing += int(Xs[:, -1].sum())
            n_pairs += len(kk)
            rows.append(
                pd.DataFrame(
                    {
                        "kinase_node_id": kk,
                        "site_node_id": ss,
                        "score": model.predict_proba(scaler.transform(Xs))[:, 1],
                    }
                )
            )
    out = pd.concat(rows, ignore_index=True)
    if features == "v4":
        stats["score_pairs"], stats["score_motif_missing"] = n_pairs, n_missing
    true_pairs = set(
        map(tuple, positive_edges[["kinase_node_id", "site_node_id"]].astype(str).values)
    )
    out["is_true_kinase"] = [
        (k, s) in true_pairs for k, s in zip(out["kinase_node_id"], out["site_node_id"])
    ]
    out = out.sort_values(
        ["site_node_id", "score", "kinase_node_id"], ascending=[True, False, True]
    )
    out["rank_in_site"] = out.groupby("site_node_id").cumcount() + 1
    print(
        f"[v4] scored {out['site_node_id'].nunique():,} sites x {len(kins)} kinases ({time.time() - t0:.1f}s)"
    )
    return out.reset_index(drop=True), stats
