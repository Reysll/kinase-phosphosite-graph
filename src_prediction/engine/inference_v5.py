"""Test 3 scoring with a chosen subset of the v4 features.

New module; inference_v4.py is not changed. The full v4 matrix is
[S (d), K (d), cos, motif, motif_missing] (inference_v4.features_v4); a feature
set keeps some of those columns, standardised on the training matrix as in v4.

  v4  all columns (identical to inference_v4.score(features="v4"))
  a   [cos, motif, motif_missing]: no site-only or kinase-only embedding term
  b   [K, cos, motif, motif_missing]: the kinase embedding kept, the site one dropped

Within one site the site-only columns add the same value to every kinase, so
they cannot change a ranking; the kinase-only columns add the same value at
every site, so they give every site the same baseline order. Set "a" keeps
only the pair terms.

score() also returns the fitted model and scaler, so the logit can be split
into its parts (see logit_parts).
"""

from __future__ import annotations

import time
from typing import Dict, List

import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler

from src_prediction.data_prep.negative_sampling import sample_negative_pairs_for_site
from src_prediction.data_prep.truth_utils import build_site_to_true_kinases
from src_prediction.engine.inference_all import _fit_model
from src_prediction.engine.inference_v4 import MotifLookup, features_v4

FEATURE_SETS = ("v4", "a", "b")


def columns(feature_set: str, dim: int) -> np.ndarray:
    tail = np.arange(2 * dim, 2 * dim + 3)
    if feature_set == "v4":
        return np.arange(2 * dim + 3)
    if feature_set == "a":
        return tail
    if feature_set == "b":
        return np.concatenate([np.arange(dim, 2 * dim), tail])
    raise ValueError(feature_set)


def groups(feature_set: str, dim: int) -> Dict[str, np.ndarray]:
    """Positions, within the kept columns, of the site, kinase and pair terms."""
    kept = columns(feature_set, dim)
    return {
        "site": np.where(kept < dim)[0],
        "kinase": np.where((kept >= dim) & (kept < 2 * dim))[0],
        "pair": np.where(kept >= 2 * dim)[0],
    }


def score(
    embeddings: Dict[str, np.ndarray],
    positive_edges: pd.DataFrame,
    train_kinases: List[str],
    score_kinases: List[str],
    target_sites: List[str],
    motif: MotifLookup,
    feature_set: str = "a",
    max_negatives_per_site: int = 50,
    site_chunk_size: int = 500,
) -> tuple[pd.DataFrame, dict, object, StandardScaler]:
    """Ranks of score_kinases at target_sites; returns (long table, stats, model, scaler)."""
    t0 = time.time()
    dim = len(next(iter(embeddings.values())))
    cols = columns(feature_set, dim)
    s2t = build_site_to_true_kinases(positive_edges)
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
    )[:, cols]
    y = pairs["label"].to_numpy(dtype=int)
    scaler = StandardScaler().fit(X)
    model = _fit_model(scaler.transform(X), y)
    stats = {
        "feature_set": feature_set,
        "train_shape": list(X.shape),
        "coef_tail": dict(
            zip(["cos", "motif", "motif_missing"], np.round(model.coef_[0, -3:], 4).tolist())
        ),
        "train_s": round(time.time() - t0, 1),
    }
    print(f"[v5:{feature_set}] trained on {X.shape[0]:,} x {X.shape[1]} ({stats['train_s']}s)")

    kins = [k for k in score_kinases if k in embeddings]
    rows = []
    for start in range(0, len(target_sites), site_chunk_size):
        chunk = [s for s in target_sites[start : start + site_chunk_size] if s in embeddings]
        if not chunk:
            continue
        kk = kins * len(chunk)
        ss = [s for s in chunk for _ in kins]
        Xs = features_v4(kk, ss, embeddings, motif)[:, cols]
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
    return out.reset_index(drop=True), stats, model, scaler


def logit_parts(
    embeddings: Dict[str, np.ndarray],
    kinases: List[str],
    site: str,
    motif: MotifLookup,
    feature_set: str,
    model,
    scaler: StandardScaler,
) -> Dict[str, np.ndarray]:
    """Per-kinase contribution of the site, kinase and pair columns to the logit at one site."""
    dim = len(next(iter(embeddings.values())))
    Xs = scaler.transform(
        features_v4(kinases, [site] * len(kinases), embeddings, motif)[:, columns(feature_set, dim)]
    )
    w = model.coef_[0]
    return {g: Xs[:, ix] @ w[ix] for g, ix in groups(feature_set, dim).items()}
