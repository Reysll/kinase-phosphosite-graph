"""
Modular embedding strategies for the kinase-substrate LOO pipeline.

To swap node2vec for another graph embedding method, implement
EmbeddingStrategy.fit() and pass an instance to run_leave_one_out().

Current implementations
-----------------------
Node2VecStrategy     : fast DeepWalk (p=q=1) or biased node2vec walks
                       via the custom walk generator in embeddings.py
SpectralEmbeddingStrategy : normalized graph Laplacian eigenvectors (degree-
                       normalizing; addresses node2vec hub bias — Option 1)
SeedAveragedNode2VecStrategy : Node2Vec averaged over several seeds, after
                       aligning each run's basis (Test 3, 2026-11-03)
ConcatEmbeddingStrategy   : concatenates Node2Vec + Spectral vectors per node
                       (proposed to Dr. Ayati 2026-06-23, after confirming
                       spectral redistributes the hub bias per-category
                       rather than removing it)

Design note — SpectralEmbeddingStrategy vs. graph contrastive learning (GCL):
  Dr. Ayati suggested GCL with spectral filtering as the degree-normalizing
  option. We implement spectral embedding instead because it achieves the same
  degree-normalization goal with a closed-form solution (no neural network
  training loop, no extra hyperparameters). GCL can replace this via the ABC
  if needed — just implement EmbeddingStrategy.fit().
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Dict

import networkx as nx
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.linalg import orthogonal_procrustes


class EmbeddingStrategy(ABC):
    """
    Abstract base for graph embedding strategies.

    Every concrete strategy must implement fit(), which takes a NetworkX
    graph and returns a dict mapping node ID strings to embedding vectors.
    The LOO runner calls fit() exactly once (on the PSP-stripped graph)
    before the trial loop begins.
    """

    # Whether to build a DiGraph (True) or undirected Graph (False).
    # The LOO runner reads this before constructing the embedding graph.
    directed: bool = True

    @abstractmethod
    def fit(self, graph: nx.Graph) -> Dict[str, np.ndarray]:
        """
        Embed every node in *graph*.

        Parameters
        ----------
        graph : nx.Graph or nx.DiGraph

        Returns
        -------
        Dict[str, np.ndarray]
            node_id -> embedding vector (all same length)
        """
        ...


@dataclass
class Node2VecStrategy(EmbeddingStrategy):
    """
    Node2vec / DeepWalk embedding strategy.

    When p=1.0 and q=1.0 (default), uses the fast DeepWalk path that skips
    the O(nodes × avg_degree²) transition-probability precomputation.
    For p≠1 or q≠1, uses biased walks computed on-the-fly (still fast).

    Parameters match fit_node2vec_embeddings() in embeddings.py.
    """

    dimensions: int = 32
    walk_length: int = 10
    num_walks: int = 25
    workers: int = 8
    p: float = 1.0
    q: float = 1.0
    window: int = 5
    min_count: int = 1
    batch_words: int = 4
    seed: int = 42
    directed: bool = True

    def fit(self, graph: nx.Graph) -> Dict[str, np.ndarray]:
        # Local import avoids a circular dependency if embedding_strategy
        # is imported at the top of embeddings.py in the future.
        from src_prediction.embeddings.embeddings import fit_node2vec_embeddings

        return fit_node2vec_embeddings(
            graph=graph,
            dimensions=self.dimensions,
            walk_length=self.walk_length,
            num_walks=self.num_walks,
            workers=self.workers,
            p=self.p,
            q=self.q,
            window=self.window,
            min_count=self.min_count,
            batch_words=self.batch_words,
            seed=self.seed,
        )


@dataclass
class SpectralEmbeddingStrategy(EmbeddingStrategy):
    """
    Degree-normalized embedding via the normalized graph Laplacian.

    L_norm = I - D^{-1/2} A D^{-1/2}

    High-degree nodes are penalized by construction: each row/column of A is
    divided by sqrt(degree), so a kinase with 500 graph neighbors does not
    dominate the embedding space merely because of connectivity.

    This directly addresses the hub bias in Node2VecStrategy: ULK1/VRK2/VRK3
    monopolize top-1 predictions in node2vec because they appear in nearly every
    random walk. Spectral embeddings do not share this property.

    Implementation: scipy ARPACK eigsh on L_norm, requesting the `dimensions`
    eigenvectors corresponding to the smallest non-trivial eigenvalues.
    Typical runtime for the liver graph (~16 K nodes, ~2.1 M edges): 60-180 s.

    Design note — directed vs. undirected:
      directed=False here because the normalized Laplacian is only defined for
      symmetric adjacency matrices. The graph is symmetrized before building A.
      Node2VecStrategy uses directed=True; the LOO runner reads the `directed`
      attribute before constructing the embedding graph, so no manual override
      is needed.
    """

    dimensions: int = 32
    directed: bool = False  # must stay False — spectral embedding requires symmetric adjacency
    random_state: int = 42
    # Opt-in repair, measured 2026-11-03. Default False so every earlier result
    # reproduces unchanged.
    #
    # The normalized Laplacian of a graph with C connected components has a
    # C-dimensional null space, and any orthonormal basis of it is a valid
    # answer. Asking eigsh for exactly dimensions+1 = 33 vectors when C = 29
    # leaves it no room: it returns a different, poorly converged basis for
    # every starting vector, so the embedding is not reproducible across seeds.
    # Measured on the rebuilt healthy graph (19,358 nodes, C = 29), per-dimension
    # |corr| between seeds 42 and 7:
    #     k=33, drop 1 (default)      median 0.0009,  2/32 dims above 0.9
    #     k=C+33, drop 1              median 1.0000, 21/32
    #     k=C+33, drop all C          median 1.0000, 32/32
    # So the repair is both halves: give the solver a buffer, and discard one
    # null vector per component rather than exactly one. C is taken from the
    # graph, not from an eigenvalue threshold, because eigsh does not resolve
    # the degenerate eigenvalues to better than ~1e-6 even with the buffer.
    drop_null_space: bool = False

    def fit(self, graph: nx.Graph) -> Dict[str, np.ndarray]:
        nodes = list(graph.nodes())
        n = len(nodes)
        if n == 0:
            return {}

        node_to_idx = {nd: i for i, nd in enumerate(nodes)}

        # Build sparse symmetric adjacency (symmetrize directed edges)
        src_list, dst_list = [], []
        for u, v in graph.edges():
            i, j = node_to_idx[u], node_to_idx[v]
            src_list.extend([i, j])
            dst_list.extend([j, i])
        A = sp.csr_matrix(
            (np.ones(len(src_list), dtype=np.float32), (src_list, dst_list)),
            shape=(n, n),
        )
        # Binarize after symmetrization (removes duplicate self-loops)
        A = (A + A.T).sign().astype(np.float32)

        # Normalized Laplacian: L = I - D^{-1/2} A D^{-1/2}
        deg = np.asarray(A.sum(axis=1)).flatten()
        # Isolated nodes (deg=0): set d_inv_sqrt=1 so they get a non-NaN row.
        # Their eigenvector components will cluster near zero and not pollute
        # the informative eigenvectors.
        d_inv_sqrt = sp.diags(np.where(deg > 0, deg**-0.5, 1.0))
        L = sp.eye(n, format="csr") - d_inv_sqrt @ A @ d_inv_sqrt

        if self.drop_null_space:
            n_null = nx.number_connected_components(
                graph if not graph.is_directed() else graph.to_undirected()
            )
        else:
            n_null = 1
        # With the repair, ask for the null space plus the dimensions wanted so
        # the solver has room to converge. Without it, k stays exactly
        # dimensions+1: k itself changes the answer, so the default path must
        # keep the original value or every earlier result moves.
        k = min(
            (n_null + self.dimensions + 1) if self.drop_null_space else (self.dimensions + 1),
            n - 1,
        )
        rng = np.random.default_rng(self.random_state)
        eigenvalues, eigenvectors = spla.eigsh(L, k=k, which="SM", v0=rng.standard_normal(n))
        order = np.argsort(eigenvalues)[n_null : n_null + self.dimensions]
        coords = eigenvectors[:, order]  # (n, dimensions)

        return {str(nodes[i]): coords[i] for i in range(n)}


@dataclass
class SeedAveragedNode2VecStrategy(EmbeddingStrategy):
    """
    Node2Vec averaged over several seeds, each run aligned before averaging.

    A single node2vec fit is not reproducible across seeds, so Test 3 averages
    over seeds 42, 7 and 13. Averaging the raw vectors would be wrong: each fit
    lands in its own arbitrary orthogonal basis, because the objective is
    invariant to rotation, so a plain mean cancels structure instead of
    reinforcing it. Each run is therefore rotated onto the first seed's basis
    with an orthogonal Procrustes solution and only then averaged.

    This reduces seed variance; it does not remove it. The rotation is fitted
    on the nodes the runs share, so a node whose neighbourhood two runs
    disagree about stays disagreed about.
    """

    dimensions: int = 32
    seeds: tuple = (42, 7, 13)
    walk_length: int = 10
    num_walks: int = 25
    workers: int = 4
    batch_words: int = 10000
    directed: bool = True

    def fit(self, graph: nx.Graph) -> Dict[str, np.ndarray]:
        runs = [
            Node2VecStrategy(
                dimensions=self.dimensions,
                walk_length=self.walk_length,
                num_walks=self.num_walks,
                workers=self.workers,
                batch_words=self.batch_words,
                seed=seed,
            ).fit(graph)
            for seed in self.seeds
        ]

        nodes = sorted(set.intersection(*(set(r) for r in runs)))
        if not nodes:
            return {}

        base = np.vstack([runs[0][n] for n in nodes])
        total = base.copy()
        for run in runs[1:]:
            mat = np.vstack([run[n] for n in nodes])
            rotation, _ = orthogonal_procrustes(mat, base)
            total += mat @ rotation
        total /= len(runs)

        print(
            f"  [n2v-avg] averaged {len(runs)} runs over seeds {tuple(self.seeds)} "
            f"on {len(nodes):,} shared nodes"
        )
        return {node: total[i] for i, node in enumerate(nodes)}


@dataclass
class ConcatEmbeddingStrategy(EmbeddingStrategy):
    """
    Concatenates a Node2Vec vector and a Spectral vector per node.

    Motivation (reply to Dr. Ayati, 2026-06-23): spectral embedding fixes the
    GLOBAL hub bias (no single kinase like VRK3 wins everywhere) but does not
    fix the WITHIN-CATEGORY hub bias — one kinase per category (PIK3R1/
    TGFBR2/CDK1) still wins ~100% of the time. The two methods capture
    different structure (node2vec: local random-walk neighbourhoods; spectral:
    global community structure via the Laplacian), so concatenating both
    keeps each signal available to the downstream logistic regression instead
    of forcing one or the other.

    directed vs. undirected:
      The LOO runner builds ONE embedding graph with directedness given by
      this strategy's `directed` attribute, then calls fit(graph) once.
      directed=True here, matching Node2VecStrategy's default, so node2vec
      is fit on exactly the same kind of graph it would see standalone.
      SpectralEmbeddingStrategy.fit() requires symmetric adjacency, so its
      sub-call is given an explicit undirected copy (graph.to_undirected())
      rather than reusing the directed graph node2vec receives — per Dr.
      Ayati's note, each sub-strategy gets its own appropriately-directed
      copy rather than assuming one shared graph works for both.
    """

    node2vec: Node2VecStrategy = field(default_factory=Node2VecStrategy)
    spectral: SpectralEmbeddingStrategy = field(default_factory=SpectralEmbeddingStrategy)
    directed: bool = True

    def fit(self, graph: nx.Graph) -> Dict[str, np.ndarray]:
        n2v_graph = graph if graph.is_directed() else graph.to_directed()
        spectral_graph = graph.to_undirected() if graph.is_directed() else graph

        n2v_emb = self.node2vec.fit(n2v_graph)
        spectral_emb = self.spectral.fit(spectral_graph)

        common_nodes = set(n2v_emb) & set(spectral_emb)
        return {node: np.concatenate([n2v_emb[node], spectral_emb[node]]) for node in common_nodes}
