"""Residual2Vec embedding of an edge list. Runs in the separate r2v venv.

    C:/Users/chavy/r2v/venv/Scripts/python -I scripts/copheemap/r2v_embed.py IN.npz OUT.npy DIM [mf|mfi|sgd] [SEED]

IN.npz holds n (number of nodes) and the undirected edges as two index arrays
i, j. The embedding is residual2vec_matrix_factorization with no group
membership, i.e. the configuration-model null (r2v-config in the paper), window
length 10 and the package's default 1,000-block approximation.

mf  : the package as is. It stores the truncated residual matrix, which is
      about half full on the CoPheeMap graph and does not fit in memory.
mfi : the same matrix applied as an operator (mf_implicit), block assignment
      and randomized SVD seeded by SEED, alpha 0.5. Deterministic for a seed.
sgd : residual2vec_sgd with the package defaults (5 walks of length 40, one pass).

Prints the wall time and the peak working set of the process.
"""

import ctypes
import sys
import time
from ctypes import wintypes

import numpy as np
import residual2vec as rv
from scipy import sparse


class _PMC(ctypes.Structure):
    _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + [
        (n, ctypes.c_size_t)
        for n in (
            "PeakWorkingSetSize",
            "WorkingSetSize",
            "QuotaPeakPagedPoolUsage",
            "QuotaPagedPoolUsage",
            "QuotaPeakNonPagedPoolUsage",
            "QuotaNonPagedPoolUsage",
            "PagefileUsage",
            "PeakPagefileUsage",
        )
    ]


def peak_gib() -> float:
    c = _PMC()
    c.cb = ctypes.sizeof(c)
    k32, psapi = ctypes.WinDLL("kernel32"), ctypes.WinDLL("psapi")
    k32.GetCurrentProcess.restype = wintypes.HANDLE
    psapi.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(_PMC), wintypes.DWORD]
    psapi.GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(c), c.cb)
    return c.PeakWorkingSetSize / 2**30


def _blocks(A, K, seed):
    """The package's _find_blocks_by_sbm (SCORE: rSVD then spherical k-means), seeded."""
    import faiss
    from sklearn.decomposition import TruncatedSVD

    if K >= A.shape[0] - 1:
        return np.arange(A.shape[0])
    u = TruncatedSVD(n_components=K, algorithm="randomized", random_state=seed).fit(A)
    u = u.components_.T
    u = (u / np.maximum(1e-12, np.linalg.norm(u, axis=1))[:, None]).astype(np.float32)
    km = faiss.Kmeans(d=K, k=K, niter=1 if u.shape[0] / K < 10 else 10, spherical=True, seed=seed)
    km.train(u)
    return km.index.search(u, 1)[1].reshape(-1)


def residual_operator(A, g, T):
    """The truncated residual matrix of _truncated_residual_matrix (r2v-config), as products.

    Same quantities as the package, line for line, but R~ = H M^T + D is never formed:
    H (N x B) is the truncated block term h, M the node-to-block map, and D the sparse
    correction on the edges, max(0, h + S) - max(0, h) (SI 2.2, Algorithm 2).
    """
    from residual2vec import utils
    from residual2vec.residual2vec import _get_sbm_params

    N, lg = A.shape[0], utils.safe_log
    g0 = np.zeros(N, dtype=int)
    P, din = utils.row_normalize(A), np.asarray(A.sum(axis=0)).reshape(-1)
    Din, Psbm, node2g = _get_sbm_params(A, g)
    Din0, Psbm0, node2g0 = _get_sbm_params(A, g0)
    pair = np.unique(utils.pairing(g, g0), return_inverse=True)[1]
    M = utils.to_member_matrix(pair)
    Q = P @ node2g @ utils.matrix_sum_power(Psbm, T - 1)
    Q0 = node2g0 @ utils.matrix_sum_power(Psbm0, T)
    r, c, prc = sparse.find(P)
    S = lg(prc * Din[g[c]] + Q[r, g[c]] * din[c]) - lg(din[c]) - lg(Q[r, g[c]])
    h = lg(
        sparse.csr_matrix(Q) @ sparse.diags(1 / np.maximum(1e-32, Din))
    ) @ utils.to_member_matrix(pair, node_ids=g) - lg(
        sparse.csr_matrix(Q0) @ sparse.diags(1 / np.maximum(1e-32, Din0))
    ) @ utils.to_member_matrix(pair, node_ids=g0)
    h = np.asarray(h.toarray())
    H, hrc = np.maximum(h, 0), h[r, pair[c]]
    D = sparse.csr_matrix((np.maximum(0, hrc + S) - np.maximum(0, hrc), (r, c)), shape=(N, N))
    Mt, Dt = M.T.tocsr(), D.T.tocsr()
    return (lambda Z: H @ (Mt @ Z) + D @ Z), (lambda Z: M @ (H.T @ Z) + Dt @ Z)


def mf_implicit(A, dim, seed, T=10, B=1000, alpha=0.5, p=10, q=10):
    """residual2vec_matrix_factorization with R~ applied as an operator.

    The package's rSVD uses one power iteration without re-orthonormalising, which
    on this graph leaves the trailing singular vectors seed-dependent; q = 10
    re-orthonormalised iterations converge to the truncated SVD (Section 3.2).
    """
    mv, rmv = residual_operator(A, _blocks(A, min(A.shape[0], B), seed), T)
    orth = lambda X: np.linalg.qr(X, mode="reduced")[0]
    Z = mv(np.random.default_rng(seed).standard_normal((A.shape[0], dim + p)))
    for _ in range(q):
        Z = mv(orth(rmv(orth(Z))))
    Qm = np.linalg.qr(Z, mode="reduced")[0]
    UY, sv, _ = np.linalg.svd(rmv(Qm).T, full_matrices=False)
    o = np.argsort(np.abs(sv))[::-1][:dim]
    return (Qm @ UY[:, o]) * np.power(sv[o], alpha)


def main() -> None:
    src, dst, dim = sys.argv[1], sys.argv[2], int(sys.argv[3])
    method = sys.argv[4] if len(sys.argv) > 4 else "mf"
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 42
    import random

    import torch

    random.seed(seed)
    torch.manual_seed(seed)
    d = np.load(src)
    n, i, j = int(d["n"]), d["i"], d["j"]
    A = sparse.csr_matrix((np.ones(len(i)), (i, j)), shape=(n, n))
    A = ((A + A.T) > 0).astype(np.float64).tocsr()
    np.random.seed(seed)
    t0 = time.time()
    if method == "mfi":
        emb = mf_implicit(A, dim, seed)
        t1 = t2 = time.time()
    else:
        if method == "sgd":
            # configuration-model negative sampling, the package's defaults otherwise
            model = rv.residual2vec_sgd(rv.ConfigModelNodeSampler(), window_length=10)
        else:
            model = rv.residual2vec_matrix_factorization(window_length=10)
        model.fit(A)
        t1 = time.time()
        emb = model.transform(dim=dim)
        t2 = time.time()
    np.save(dst, emb.astype(np.float64))
    print(f"r2v ({method}): {n:,} nodes, {A.nnz // 2:,} edges, dim {dim}")
    print(f"r2v: fit {t1 - t0:.1f} s, transform {t2 - t1:.1f} s")
    print(f"r2v: peak working set {peak_gib():.2f} GiB")


if __name__ == "__main__":
    main()
