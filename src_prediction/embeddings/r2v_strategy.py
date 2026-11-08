"""Residual2Vec (configuration-model null) as an EmbeddingStrategy.

residual2vec needs torch, faiss and numba, which are not in .venv312, so the
embedding runs in its own venv: fit() writes the graph to a temporary edge
list, calls scripts/copheemap/r2v_embed.py with that venv's python, and reads
the vectors back. The venv is set by the R2V_PYTHON environment variable,
default C:/Users/chavy/r2v/venv/Scripts/python.exe.

method "sgd": residual2vec_sgd with ConfigModelNodeSampler, window 10, 5 walks
of length 40 per node, batch 256 (the 2026-11-06 feasibility settings).
method "mfi": the matrix factorization (r2v-config, window 10, 1,000-block
approximation, alpha 0.5) with the residual matrix applied as an operator; see
mf_implicit in scripts/copheemap/r2v_embed.py. Deterministic for a seed.
"""

from __future__ import annotations

import os
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Dict

import networkx as nx
import numpy as np

from src_prediction.embeddings.embedding_strategy import EmbeddingStrategy

R2V_PYTHON = Path(os.environ.get("R2V_PYTHON", "C:/Users/chavy/r2v/venv/Scripts/python.exe"))
EMBED_SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "copheemap" / "r2v_embed.py"


class Residual2VecStrategy(EmbeddingStrategy):
    directed = False

    def __init__(self, dimensions: int = 32, seed: int = 42, method: str = "sgd"):
        self.dimensions = dimensions
        self.seed = seed
        self.method = method

    def fit(self, graph: nx.Graph) -> Dict[str, np.ndarray]:
        if not R2V_PYTHON.exists():
            raise FileNotFoundError(f"residual2vec venv not found: {R2V_PYTHON}")
        nodes = list(graph.nodes())
        idx = {v: k for k, v in enumerate(nodes)}
        e = np.array([(idx[a], idx[b]) for a, b in graph.edges()], dtype=np.int64)
        with tempfile.TemporaryDirectory() as td:
            src, dst = Path(td) / "g.npz", Path(td) / "emb.npy"
            np.savez(src, n=len(nodes), i=e[:, 0], j=e[:, 1])
            t0 = time.time()
            p = subprocess.run(
                [
                    str(R2V_PYTHON),
                    "-I",
                    str(EMBED_SCRIPT),
                    str(src),
                    str(dst),
                    str(self.dimensions),
                    self.method,
                    str(self.seed),
                ],
                capture_output=True,
                text=True,
            )
            for line in p.stdout.splitlines():
                print(f"  {line}", flush=True)
            if p.returncode != 0:
                raise RuntimeError(
                    f"residual2vec failed (exit {p.returncode}):\n{p.stderr[-3000:]}"
                )
            emb = np.load(dst)
        print(
            f"  [r2v {self.method}] embedding {len(nodes):,} nodes in {time.time() - t0:.0f} s (seed {self.seed})"
        )
        return {v: emb[k] for k, v in enumerate(nodes)}
