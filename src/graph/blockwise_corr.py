"""Co-phosphorylation edges from a site x sample matrix, computed blockwise.

Replaces `liver_network._build_corr_edges_from_fc_matrix` for matrices too
large for it. That function builds the full pandas correlation matrix and then
stacks every pair with its string labels, which at 13,000 sites is 85 million
rows and does not fit in memory; it then computes `n_common` with one pandas
lookup per kept edge.

Here the matrix is never held. Rows are processed in blocks; for each block,
five matrix products give, for every pair, the number of shared samples and the
sums needed for Pearson r over exactly those samples. That is the same
pairwise-complete definition as pandas `DataFrame.corr(min_periods=...)`.
Two passes run over the blocks: the first collects what the rule needs to set
its cut-off, the second emits only the pairs that pass, with `n_common` read
from the same products.

Rules:

  percentile  positive edges at or above that percentile of the positive r,
              negative edges at or below (100 - percentile) of the negative r,
              over the upper triangle. The rule the existing builders use.
  top_k       an edge is kept when it is among the k largest |r| of either
              endpoint; its sign sets the relation.

Rows are centred and scaled before the products. Pearson r is unchanged by
that, and it keeps the sums well conditioned when the inputs are raw
intensities rather than logs.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

EDGE_COLUMNS = ["source", "target", "relation", "weight", "n_common"]


def _prepare(mat: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    x = mat.to_numpy(dtype=np.float64, copy=True)
    x[~np.isfinite(x)] = np.nan
    m = ~np.isnan(x)
    with np.errstate(invalid="ignore", divide="ignore"):
        mu = np.nanmean(x, axis=1, keepdims=True)
        sd = np.nanstd(x, axis=1, keepdims=True)
    sd[~(sd > 0)] = 1.0
    z = np.where(m, (x - mu) / sd, 0.0)
    return z, m.astype(np.float64), z * z


def _block(
    z: np.ndarray, m: np.ndarray, z2: np.ndarray, s: int, e: int, min_common: int
) -> tuple[np.ndarray, np.ndarray]:
    """Pearson r and shared-sample count for rows s:e against every row."""
    a, ma, a2 = z[s:e], m[s:e], z2[s:e]
    cnt = ma @ m.T
    sx, sy = a @ m.T, ma @ z.T
    vx = cnt * (a2 @ m.T) - sx * sx
    vy = cnt * (ma @ z2.T) - sy * sy
    cov = cnt * (a @ z.T) - sx * sy
    with np.errstate(invalid="ignore", divide="ignore"):
        r = cov / np.sqrt(vx * vy)
    # a zero variance over the shared samples, which pandas returns as NaN
    tiny = 1e-10 * np.maximum(cnt, 1.0) ** 2
    r[(cnt < min_common) | (vx <= tiny) | (vy <= tiny)] = np.nan
    np.clip(r, -1.0, 1.0, out=r)
    return r, cnt


def correlation_edges(
    mat: pd.DataFrame,
    pos_relation: str,
    neg_relation: str,
    min_common: int = 6,
    percentile: float | None = None,
    top_k: int | None = None,
    label: str = "",
    block: int = 512,
) -> pd.DataFrame:
    """Edges for one condition. Exactly one of percentile and top_k is given."""
    if (percentile is None) == (top_k is None):
        raise ValueError("give exactly one of percentile and top_k")
    n = mat.shape[0]
    if n < 2:
        return pd.DataFrame(columns=EDGE_COLUMNS)

    z, m, z2 = _prepare(mat)
    cols = np.arange(n)

    # pass 1: what the rule needs for its cut-off
    pos_parts, neg_parts = [], []
    kth = np.zeros(n)
    for s in range(0, n, block):
        e = min(s + block, n)
        r, _ = _block(z, m, z2, s, e, min_common)
        if percentile is not None:
            v = r[cols[None, :] > np.arange(s, e)[:, None]]
            v = v[~np.isnan(v)]
            pos_parts.append(v[v > 0])
            neg_parts.append(v[v < 0])
        else:
            a = np.abs(r)
            a[np.isnan(a)] = -1.0
            a[np.arange(e - s), np.arange(s, e)] = -1.0
            k = min(top_k, n - 1)
            kth[s:e] = -np.partition(-a, k - 1, axis=1)[:, k - 1]
    if percentile is not None:
        pos = np.concatenate(pos_parts)
        neg = np.concatenate(neg_parts)
        n_valid = len(pos) + len(neg)
        pos_t = np.percentile(pos, percentile) if len(pos) else np.inf
        neg_t = np.percentile(neg, 100 - percentile) if len(neg) else -np.inf
        del pos, neg, pos_parts, neg_parts
        rule = f"percentile {percentile:g}: r >= {pos_t:.6f} or r <= {neg_t:.6f}"
    else:
        # a site with fewer than k valid partners keeps all of them
        kth[kth < 0] = 0.0
        rule = f"top {top_k} per site by |r|, median k-th |r| {np.median(kth):.6f}"

    # pass 2: emit the pairs that pass
    out_i, out_j, out_w, out_c = [], [], [], []
    for s in range(0, n, block):
        e = min(s + block, n)
        r, cnt = _block(z, m, z2, s, e, min_common)
        valid = (cols[None, :] > np.arange(s, e)[:, None]) & ~np.isnan(r)
        if percentile is not None:
            keep = valid & ((r >= pos_t) | (r <= neg_t))
        else:
            a = np.abs(r)
            keep = valid & (r != 0) & ((a >= kth[s:e, None]) | (a >= kth[None, :]))
        bi, bj = np.nonzero(keep)
        out_i.append(bi + s)
        out_j.append(bj)
        out_w.append(r[bi, bj])
        out_c.append(cnt[bi, bj])
    i, j = np.concatenate(out_i), np.concatenate(out_j)
    w, c = np.concatenate(out_w), np.concatenate(out_c)

    positive = (w >= pos_t) if percentile is not None else (w > 0)
    idx = mat.index.to_numpy()
    out = pd.DataFrame(
        {
            "source": idx[i],
            "target": idx[j],
            "relation": np.where(positive, pos_relation, neg_relation),
            "weight": w,
            "n_common": np.rint(c).astype(np.int64),
        }
    )
    if label:
        print(f"  {label}: {n:,} sites, rule {rule}")
        if percentile is not None:
            print(f"  {label}: {n_valid:,} pairs with >= {min_common} shared samples")
        print(
            f"  {label}: {len(out):,} edges "
            f"({int(positive.sum()):,} positive, {int((~positive).sum()):,} negative)"
        )
    return out
