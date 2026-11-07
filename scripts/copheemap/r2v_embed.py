"""Residual2Vec embedding of an edge list. Runs in the separate r2v venv.

    C:/Users/chavy/r2v/venv/Scripts/python -I scripts/copheemap/r2v_embed.py IN.npz OUT.npy DIM [mf|sgd] [SEED]

IN.npz holds n (number of nodes) and the undirected edges as two index arrays
i, j. The embedding is residual2vec_matrix_factorization with no group
membership, i.e. the configuration-model null (r2v-config in the paper), window
length 10 and the package's default 1,000-block approximation.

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
