"""Edge counts for candidate co-phosphorylation rules, without building edges.

    .venv312/Scripts/python -I scripts/copheemap/edge_rule_table.py

Reads the pooled-filter phospho tables and the UniProt site mapping
(preprocess_copheemap.py, map_sites_uniprot.py). Rows that land on the same
site node are averaged, as the graph builder does. For Normal and Tumor
separately, the full site-by-site Pearson matrix is computed blockwise with
pairwise-complete samples and at least --min-common shared samples, the same
definition as pandas DataFrame.corr(min_periods=...). It is held as float32
(0.7 GB per condition at ~13,000 sites); the list of all pairs is never built.

Rules:
  pXX    global percentile, as the current builder: positive edges at or
         above the XXth percentile of the positive correlations, negative at
         or below the (100-XX)th percentile of the negative ones
  topK   an edge is kept when it is among the K largest |r| of either endpoint

Per rule and condition the table gives the edge count, the |r| cut-off, the
sites with at least one edge, and the edges shared by Normal and Tumor (same
site pair, sign not compared). The table is written; edges are not.
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

F = Path("data/processed/copheemap/filtered")
OUT = Path("outputs_v3/edge_rules")
PCTS = (95.0, 97.0, 98.0, 99.0, 99.5)
TOPK = (25, 50, 100)
POP = np.array([bin(i).count("1") for i in range(256)], dtype=np.int64)


def site_matrix(filtered: Path, cond: str) -> pd.DataFrame:
    sites = pd.read_csv(
        filtered / "phospho_sites_uniprot.tsv.gz", sep="\t", usecols=["row_id", "site_node"]
    ).dropna(subset=["site_node"])
    x = pd.read_csv(filtered / f"phospho_{cond}.tsv.gz", sep="\t", index_col=0).loc[sites["row_id"]]
    x.index = sites["site_node"].to_numpy()
    return x.groupby(level=0, sort=True).mean()


def corr_blockwise(x: np.ndarray, min_common: int, block: int = 512) -> np.ndarray:
    """Pairwise-complete Pearson, NaN where fewer than min_common shared samples."""
    m = (~np.isnan(x)).astype(np.float64)
    x0 = np.nan_to_num(x)
    x2 = x0 * x0
    n = x.shape[0]
    r = np.empty((n, n), dtype=np.float32)
    for s in range(0, n, block):
        a, ma, a2 = x0[s : s + block], m[s : s + block], x2[s : s + block]
        cnt = ma @ m.T
        sx, sy = a @ m.T, ma @ x0.T
        sxx, syy, sxy = a2 @ m.T, ma @ x2.T, a @ x0.T
        with np.errstate(invalid="ignore", divide="ignore"):
            rb = (cnt * sxy - sx * sy) / np.sqrt((cnt * sxx - sx * sx) * (cnt * syy - sy * sy))
        rb[cnt < min_common] = np.nan
        r[s : s + block] = np.clip(rb, -1, 1)
    np.fill_diagonal(r, np.nan)
    return r


def rule_masks(r: np.ndarray, block: int = 512) -> tuple[dict, dict]:
    """Packed upper-triangle edge masks per rule, and each rule's cut-off text."""
    n = r.shape[0]
    pos, neg = [], []
    for i in range(n - 1):
        v = r[i, i + 1 :]
        v = v[~np.isnan(v)]
        pos.append(v[v > 0])
        neg.append(v[v < 0])
    pos, neg = np.concatenate(pos), np.concatenate(neg)
    pt = np.percentile(pos, PCTS)
    nt = np.percentile(neg, [100 - p for p in PCTS])
    n_valid = len(pos) + len(neg)
    del pos, neg

    a = np.abs(r)
    a[np.isnan(a)] = -1.0
    kth = {}
    for k in TOPK:
        # K-th largest |r| per site; a site with fewer valid pairs keeps them all
        kth[k] = -np.partition(-a, k - 1, axis=1)[:, k - 1]
        kth[k][kth[k] < 0] = 0.0

    rules = [f"p{p:g}" for p in PCTS] + [f"top{k}" for k in TOPK]
    packed = {q: [] for q in rules}
    deg = {q: np.zeros(n, dtype=np.int64) for q in rules}
    minabs = {q: np.inf for q in rules}
    cols = np.arange(n)
    for s in range(0, n, block):
        rb, ab = r[s : s + block], a[s : s + block]
        upper = cols[None, :] > np.arange(s, min(s + block, n))[:, None]
        valid = upper & (ab >= 0)
        for j, q in enumerate(rules):
            if q.startswith("p"):
                e = valid & ((rb >= pt[j]) | (rb <= nt[j]))
            else:
                k = int(q[3:])
                e = valid & ((ab >= kth[k][s : s + block, None]) | (ab >= kth[k][None, :]))
            packed[q].append(np.packbits(e, axis=1))
            deg[q][s : s + block] += e.sum(1)
            deg[q] += e.sum(0)
            if e.any():
                minabs[q] = min(minabs[q], float(ab[e].min()))
    cut = {}
    for j, p in enumerate(PCTS):
        cut[f"p{p:g}"] = "r >= %.3f or r <= %.3f" % (pt[j], nt[j])
    for k in TOPK:
        cut[f"top{k}"] = "|r| >= %.3f (median K-th |r| %.3f)" % (
            minabs[f"top{k}"],
            np.median(kth[k]),
        )
    masks = {q: np.concatenate(packed[q]) for q in rules}
    with_edge = {q: int((deg[q] > 0).sum()) for q in rules}
    return masks, {"cut": cut, "with_edge": with_edge, "n_valid": n_valid}


def popcount(b: np.ndarray) -> int:
    return int(POP[b].sum())


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--filtered", type=Path, default=F)
    ap.add_argument("--out-dir", type=Path, default=OUT)
    ap.add_argument("--min-common", type=int, default=6)
    args = ap.parse_args()

    res, nodes = {}, None
    for cond in ("Normal", "Tumor"):
        t0 = time.time()
        x = site_matrix(args.filtered, cond)
        nodes = x.index if nodes is None else nodes
        assert x.index.equals(nodes)
        r = corr_blockwise(x.to_numpy(dtype=np.float64), args.min_common)
        t_corr = time.time() - t0
        masks, info = rule_masks(r)
        del r
        res[cond] = (masks, info)
        print(
            "%s: %d sites, %d valid pairs, correlation %.0f s, rules %.0f s"
            % (cond, len(nodes), info["n_valid"], t_corr, time.time() - t0 - t_corr),
            flush=True,
        )

    n = len(nodes)
    rows = []
    for q in res["Normal"][0]:
        shared = popcount(res["Normal"][0][q] & res["Tumor"][0][q])
        en, et = popcount(res["Normal"][0][q]), popcount(res["Tumor"][0][q])
        for cond, e in (("Normal", en), ("Tumor", et)):
            info = res[cond][1]
            rows.append(
                {
                    "rule": q,
                    "graph": cond,
                    "edges": e,
                    "cutoff": info["cut"][q],
                    "sites_with_edge": info["with_edge"][q],
                    "sites": n,
                    "shared_edges": shared,
                    "jaccard": round(shared / (en + et - shared), 4),
                }
            )
    t = pd.DataFrame(rows)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    t.to_csv(args.out_dir / "edge_rule_table.csv", index=False)
    txt = t.to_string(index=False)
    head = "sites %d, pairs %d; valid (>= %d shared samples) Normal %d, Tumor %d\n\n" % (
        n,
        n * (n - 1) // 2,
        args.min_common,
        res["Normal"][1]["n_valid"],
        res["Tumor"][1]["n_valid"],
    )
    (args.out_dir / "edge_rule_table.txt").write_text(head + txt + "\n", encoding="utf-8")
    print(head + txt)


if __name__ == "__main__":
    main()
