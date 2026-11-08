"""Test 3 of Dr. Ayati's validation pipeline: kinase rank shift, healthy vs cancer.

Her instruction (2026-10-29), verbatim in substance:

    No cross validation. For all phosphosites and kinases in the healthy graph,
    run the embedding, train the model on the concatenated embeddings, then go
    over all the phosphosites and predict their kinases. Do the same on the
    liver graph, compare ranking and find kinases with significant shifts
    (using Kolmogorov-Smirnov test).

So, per graph: fit ONE concatenated embedding, train ONE logistic regression on
every known kinase-target edge, then score every (kinase, site) pair. No
holdout and no own-edge masking, which is why `mask_own_edges=False` is passed.
The known edges are deliberately ranked by a model that saw them, because the
quantity of interest is the SHIFT between the two graphs, not held-out accuracy.

The embedding is still fit on a graph with `phosphorylates` stripped, which is
unrelated to cross validation: it stops the embedding itself from encoding the
prediction target, and it is the long-standing convention in this project.

Two graphs, one shared node set, differing only in co-phosphorylation edges,
so unlike the old generic-vs-liver comparison there is no site-coverage
asymmetry to confound the shift.

A caveat carried over from the earlier KS-test round: within one graph most
kinases' `rank_in_site` is nearly constant across sites (hub bias), so a
one-rank shift yields ks_statistic ~ 1.0 trivially. Each kinase therefore gets
a within-graph rank standard deviation and an `informative` flag, and only
informative kinases are highlighted. Every kinase stays in the CSV.

Smoke run first (per Salvador, 2026-11-02: small batches, not 6,909):

    .venv312/Scripts/python -m src_prediction.runners.run_rank_shift --max-sites 150

Full run:

    .venv312/Scripts/python -m src_prediction.runners.run_rank_shift --all-sites

CoPheeMap graph (2026-11-05): every graph site is ranked, measured or not, and
Test 2's protein-OR-phospho flag is attached to each kinase as a label only:

    .venv312/Scripts/python -m src_prediction.runners.run_rank_shift --all-sites \\
        --nodes outputs_v3/graph/copheemap_nodes.csv.gz \\
        --edges outputs_v3/graph/copheemap_edges.csv.gz \\
        --kinase-filters outputs_v3/kinase_filters/kinases_all.csv \\
        --out-dir outputs_v3/rank_shift --embedding spectral

Per-site null (2026-11-05): --site-rank-kinases FILE (one kinase node id per
line) also writes site_ranks_{pass}_{tag}.csv.gz, every site's rank for only
those kinases, in the real comparison and in each null. The full ranks file
is written as before. scripts/copheemap/run_overnight_sitenull.ps1 uses it.
"""

from __future__ import annotations

import argparse
import ctypes
from ctypes import wintypes
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
from scipy import stats

from src.graph.rebuild_network import CANCER_RELATIONS, HEALTHY_RELATIONS
from src_prediction.core.config import PRED_OUTPUTS_DIR
from src_prediction.core.graph_loader import load_graph
from src_prediction.core.io_utils import write_csv_gz, write_text
from src_prediction.embeddings.embedding_strategy import (
    ConcatEmbeddingStrategy,
    EmbeddingStrategy,
    Node2VecStrategy,
    SeedAveragedNode2VecStrategy,
    SpectralEmbeddingStrategy,
)
from src_prediction.engine.inference_all import run_inference_all

REBUILD_NODES = Path("outputs/rebuild_union_nodes.csv.gz")
REBUILD_EDGES = Path("outputs/rebuild_union_edges.csv.gz")
OUT_DIR = PRED_OUTPUTS_DIR / "rank_shift"

GRAPHS = {"healthy": HEALTHY_RELATIONS, "cancer": CANCER_RELATIONS}

# the cancer-only co-phosphorylation edges, the ones the null model rewires
CANCER_COPHOS = sorted(CANCER_RELATIONS - HEALTHY_RELATIONS)

# std_rank above this in at least one graph => the kinase actually moves
# between sites, so a KS result on it means something. Same threshold as
# build_rank_ks_test.py so the two rounds stay comparable.
STD_RANK_MIN = 1.0
SITE_SAMPLE_SEED = 20261102
EMBED_DIM = 32


class _ProcessMemoryCounters(ctypes.Structure):
    """PROCESS_MEMORY_COUNTERS, as GetProcessMemoryInfo fills it in."""

    _fields_ = [
        ("cb", wintypes.DWORD),
        ("PageFaultCount", wintypes.DWORD),
        ("PeakWorkingSetSize", ctypes.c_size_t),
        ("WorkingSetSize", ctypes.c_size_t),
        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
        ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
        ("PagefileUsage", ctypes.c_size_t),
        ("PeakPagefileUsage", ctypes.c_size_t),
    ]


def peak_working_set_gib() -> float:
    """High-water mark of this process's working set, in GiB. 0.0 if unavailable.

    The process has to report this itself. PowerShell's PeakWorkingSet64 reads 0
    once the process has exited, and polling it from outside misses the peak of a
    short run, so the number that decides whether an all-sites run fits in memory
    is printed here instead.

    The argtypes matter: without them the HANDLE is marshalled as a 32-bit int,
    the call fails on 64-bit Python and the result is a silent 0.
    """
    try:
        kernel32 = ctypes.windll.kernel32
        psapi = ctypes.windll.psapi
        kernel32.GetCurrentProcess.restype = wintypes.HANDLE
        psapi.GetProcessMemoryInfo.argtypes = [
            wintypes.HANDLE,
            ctypes.POINTER(_ProcessMemoryCounters),
            wintypes.DWORD,
        ]
        psapi.GetProcessMemoryInfo.restype = wintypes.BOOL
        counters = _ProcessMemoryCounters()
        counters.cb = ctypes.sizeof(_ProcessMemoryCounters)
        if not psapi.GetProcessMemoryInfo(
            kernel32.GetCurrentProcess(), ctypes.byref(counters), counters.cb
        ):
            return 0.0
        return counters.PeakWorkingSetSize / 2**30
    except Exception:
        return 0.0


def _strategy(
    seed: int,
    embedding: str,
    n2v_seeds: tuple,
    drop_null_space: bool,
) -> EmbeddingStrategy:
    """The embedding for one pass.

    `drop_null_space` is the 2026-11-03 spectral repair. Without it the
    embedding is a function of the graph AND the seed, which is what made the
    first Test 3 pass indistinguishable from its own seed control, so every
    variant here runs with it on.
    """
    if embedding in ("r2v", "r2v_mf"):
        # runs in its own venv; see src_prediction/embeddings/r2v_strategy.py
        from src_prediction.embeddings.r2v_strategy import Residual2VecStrategy

        method = "mfi" if embedding == "r2v_mf" else "sgd"
        return Residual2VecStrategy(dimensions=EMBED_DIM, seed=seed, method=method)

    # workers/batch_words passed explicitly: the Node2VecStrategy defaults
    # (8 / 4) are not what any run in this project has ever used.
    spectral = SpectralEmbeddingStrategy(
        dimensions=EMBED_DIM, random_state=seed, drop_null_space=drop_null_space
    )
    if embedding == "spectral":
        return spectral

    if len(n2v_seeds) > 1:
        node2vec = SeedAveragedNode2VecStrategy(
            dimensions=EMBED_DIM, seeds=tuple(n2v_seeds), workers=4, batch_words=10000
        )
    else:
        node2vec = Node2VecStrategy(
            dimensions=EMBED_DIM, workers=4, batch_words=10000, seed=n2v_seeds[0]
        )
    return ConcatEmbeddingStrategy(node2vec=node2vec, spectral=spectral)


def _degree_preserving_null(edges: pd.DataFrame, seed: int) -> pd.DataFrame:
    """Rewire the cancer co-phosphorylation edges, keeping every node's degree.

    The second control Test 3 has to clear. The seed control asks whether a
    shift survives re-running the same graph; this asks whether it survives
    keeping the cancer graph's degree sequence while destroying WHICH sites are
    co-phosphorylated with which. A shift that persists here is a degree
    effect, not a co-phosphorylation pattern.

    Each relation is rewired separately so its own degree sequence is held,
    and every other relation is passed through untouched.
    """
    mask = edges["relation"].isin(CANCER_COPHOS)
    rewired = [edges.loc[~mask]]
    for relation, grp in edges.loc[mask].groupby("relation", sort=True):
        g = nx.from_pandas_edgelist(grp, "source", "target")
        n_edges = g.number_of_edges()
        if n_edges >= 2:
            # nswap = one swap per edge on average; max_tries guards against a
            # degree sequence that admits few valid swaps.
            nx.double_edge_swap(g, nswap=n_edges, max_tries=n_edges * 20, seed=seed)
        src, tgt = zip(*g.edges()) if n_edges else ((), ())
        print(f"  [null] {relation}: {n_edges:,} edges rewired")
        rewired.append(
            pd.DataFrame(
                {
                    "source": list(src),
                    "target": list(tgt),
                    "relation": relation,
                    "weight": np.nan,
                    "n_common": np.nan,
                }
            )
        )
    return pd.concat(rewired, ignore_index=True)


def _positive_edges(edges: pd.DataFrame) -> pd.DataFrame:
    """Known kinase-target edges, as the engine expects them."""
    pos = edges.loc[edges["relation"] == "phosphorylates", ["source", "target"]].copy()
    pos.columns = ["kinase_node_id", "site_node_id"]
    pos["kinase_node_id"] = pos["kinase_node_id"].astype(str)
    pos["site_node_id"] = pos["site_node_id"].astype(str)
    return pos.drop_duplicates().reset_index(drop=True)


def _ks_table(healthy: pd.DataFrame, cancer: pd.DataFrame) -> pd.DataFrame:
    """Per-kinase KS test on the rank_in_site distributions of the two graphs."""
    h = healthy.groupby("kinase_node_id")["rank_in_site"]
    c = cancer.groupby("kinase_node_id")["rank_in_site"]
    rows = []
    for kinase in sorted(set(healthy["kinase_node_id"]) & set(cancer["kinase_node_id"])):
        a = h.get_group(kinase).to_numpy(dtype=float)
        b = c.get_group(kinase).to_numpy(dtype=float)
        if len(a) < 2 or len(b) < 2:
            continue
        ks = stats.ks_2samp(a, b)
        rows.append(
            {
                "kinase_node_id": kinase,
                "n_sites_healthy": len(a),
                "n_sites_cancer": len(b),
                "median_rank_healthy": float(np.median(a)),
                "median_rank_cancer": float(np.median(b)),
                # negative delta = ranks better (closer to 1) under cancer
                "median_rank_delta": float(np.median(b) - np.median(a)),
                "std_rank_healthy": float(np.std(a, ddof=1)),
                "std_rank_cancer": float(np.std(b, ddof=1)),
                "ks_statistic": float(ks.statistic),
                "p_value": float(ks.pvalue),
            }
        )
    out = pd.DataFrame(rows)
    if out.empty:
        return out

    # Holm-Bonferroni across kinases
    out = out.sort_values("p_value").reset_index(drop=True)
    m = len(out)
    # step-down: with p sorted ascending, (m - i) * p_i then a forward running
    # max, clipped to 1. NOT the reverse cumulative-min used for Benjamini-Hochberg.
    pv = out["p_value"].to_numpy(dtype=float)
    out["p_holm"] = np.clip(np.maximum.accumulate((m - np.arange(m)) * pv), 0.0, 1.0)
    out["significant"] = out["p_holm"] < 0.05
    # Does the kinase's rank vary BETWEEN sites within a graph? This separates a
    # site-specific shift from a uniform one. It does NOT gate significance: a
    # kinase that ranks uniformly better under cancer is a real shift and is
    # precisely what Test 3 asks for, so gating on it would hide true findings.
    # It is reported so a KS statistic near 1.0 is not misread as site-level
    # structure when the rank is in fact near-constant.
    out["site_specific"] = out[["std_rank_healthy", "std_rank_cancer"]].max(axis=1) > STD_RANK_MIN
    out["abs_delta"] = out["median_rank_delta"].abs()
    return out.sort_values(["significant", "abs_delta"], ascending=[False, False]).reset_index(
        drop=True
    )


def _summary(ks: pd.DataFrame, coverage: dict, n_sites: int, n_kinases: int) -> str:
    L = [
        "Test 3 - kinase rank shift, healthy vs cancer",
        "=" * 64,
        "",
        "Design: one shared node set; the graphs differ ONLY in which",
        "co-phosphorylation edges they carry. No cross validation: one global",
        "model per graph, trained on every known kinase-target edge, then used",
        "to rank all of them (mask_own_edges=False).",
        "",
        f"sites scored      : {n_sites:,}",
        f"candidate kinases : {n_kinases:,}",
    ]
    for g, n in coverage.items():
        L.append(f"coverage {g:<9}: {n:,} sites with a score")
    L.append("")
    if ks.empty:
        L.append("No kinase had enough sites in both graphs for a KS test.")
        return "\n".join(L)

    n_sig = int(ks["significant"].sum())
    n_ss = int((ks["significant"] & ks["site_specific"]).sum())
    L += [
        f"kinases tested          : {len(ks):,}",
        f"  significant (Holm)    : {n_sig:,}",
        f"  of those site-specific: {n_ss:,}  (rank varies between sites)",
        f"  of those uniform      : {n_sig - n_ss:,}  (rank near-constant across sites)",
        "",
        "A uniform shift is still a real shift and is what Test 3 asks for. The",
        "split is reported because for a near-constant rank the KS statistic",
        "saturates near 1.0 after a shift of one rank, so it must be read",
        "alongside median_rank_delta rather than on its own.",
        "",
    ]
    sig = ks.loc[ks["significant"]].copy()
    if sig.empty:
        L.append("No kinase reached Holm-adjusted significance.")
    else:
        gained = sig.loc[sig["median_rank_delta"] < 0]
        lost = sig.loc[sig["median_rank_delta"] > 0]
        L.append(f"Gained relevance under cancer, rank improved ({len(gained)} kinases):")
        for _, r in gained.nsmallest(15, "median_rank_delta").iterrows():
            L.append(
                f"  {r['kinase_node_id']:<22} delta={r['median_rank_delta']:+8.1f}  "
                f"healthy={r['median_rank_healthy']:7.1f} cancer={r['median_rank_cancer']:7.1f}  "
                f"KS={r['ks_statistic']:.3f}  p_holm={r['p_holm']:.3g}  "
                f"{'site-specific' if r['site_specific'] else 'uniform'}"
            )
        L.append("")
        L.append(f"Lost relevance under cancer, rank worsened ({len(lost)} kinases):")
        for _, r in lost.nlargest(15, "median_rank_delta").iterrows():
            L.append(
                f"  {r['kinase_node_id']:<22} delta={r['median_rank_delta']:+8.1f}  "
                f"healthy={r['median_rank_healthy']:7.1f} cancer={r['median_rank_cancer']:7.1f}  "
                f"KS={r['ks_statistic']:.3f}  p_holm={r['p_holm']:.3g}  "
                f"{'site-specific' if r['site_specific'] else 'uniform'}"
            )
    return "\n".join(L)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--max-sites",
        type=int,
        default=150,
        help="smoke-run site cap (default 150); use --all-sites for the full pass",
    )
    ap.add_argument("--all-sites", action="store_true", help="score every phosphosite")
    ap.add_argument(
        "--seed-control",
        action="store_true",
        help="NULL CONTROL: score the healthy graph twice with different embedding "
        "seeds instead of healthy vs cancer. Any shift it reports is embedding "
        "instability, not biology, so it is the noise floor the real comparison "
        "has to clear.",
    )
    ap.add_argument(
        "--embedding",
        choices=("concat", "spectral", "r2v", "r2v_mf"),
        default="concat",
        help="concat = seed-averaged node2vec + repaired spectral; spectral = spectral alone; "
        "r2v = Residual2Vec SGD, configuration-model null, in its own venv (R2V_PYTHON); "
        "r2v_mf = Residual2Vec matrix factorization (r2v-config, block approximation)",
    )
    ap.add_argument(
        "--node2vec-seeds",
        default="42,7,13",
        help="comma-separated; more than one averages them after Procrustes alignment",
    )
    ap.add_argument(
        "--null-model",
        action="store_true",
        help="NULL CONTROL: healthy vs a degree-preserving rewiring of the cancer "
        "co-phosphorylation edges. A shift that survives this is a degree effect.",
    )
    ap.add_argument(
        "--null-seed",
        type=int,
        default=42,
        help="rewiring seed for --null-model. One null is one draw, so a kinase "
        "carrying no signal beats it about half the time; vary this to build a "
        "null DISTRIBUTION per kinase and read an empirical p off it.",
    )
    ap.add_argument(
        "--no-drop-null-space",
        action="store_true",
        help="disable the 2026-11-03 spectral repair (for reproducing the broken runs)",
    )
    ap.add_argument(
        "--site-chunk-size",
        type=int,
        default=500,
        help="how many sites' feature matrices are held at once. Lower it if an "
        "all-sites run runs out of memory; it does not change any score.",
    )
    ap.add_argument("--tag", default=None, help="suffix for the output file names")
    ap.add_argument("--nodes", type=Path, default=REBUILD_NODES)
    ap.add_argument("--edges", type=Path, default=REBUILD_EDGES)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument(
        "--kinase-filters",
        type=Path,
        default=None,
        help="Test 2 kinases_all.csv with protein_or_phospho; adds it to the KS "
        "table as a label. No kinase is dropped.",
    )
    ap.add_argument(
        "--site-rank-kinases",
        type=Path,
        default=None,
        help="file with one kinase node id per line; also writes "
        "site_ranks_{pass}_{tag}.csv.gz with every site's rank for those kinases",
    )
    args = ap.parse_args()

    if not args.nodes.exists() or not args.edges.exists():
        raise SystemExit(
            f"rebuilt graph not found ({args.nodes}, {args.edges}).\n"
            "Run: .venv312/Scripts/python -m src.graph.rebuild_network"
        )

    graph = load_graph(args.nodes, args.edges, label="rebuild")
    nodes, edges = graph.nodes, graph.edges

    candidate_kinases = nodes.loc[nodes["is_kinase"] == 1, ["node_id"]].copy()
    candidate_kinases["node_id"] = candidate_kinases["node_id"].astype(str)
    positive_edges = _positive_edges(edges)

    site_rank_kinases: set[str] = set()
    if args.site_rank_kinases is not None:
        lines = args.site_rank_kinases.read_text(encoding="utf-8").splitlines()
        site_rank_kinases = {x.strip() for x in lines if x.strip()}
        unknown = sorted(site_rank_kinases - set(candidate_kinases["node_id"]))
        if unknown:
            raise SystemExit(f"--site-rank-kinases: not candidate kinases: {', '.join(unknown)}")

    all_sites = sorted(nodes.loc[nodes["node_type"] == "site", "node_id"].astype(str))
    if args.all_sites:
        target_sites = all_sites
    else:
        rng = np.random.default_rng(SITE_SAMPLE_SEED)
        n = min(args.max_sites, len(all_sites))
        target_sites = sorted(rng.choice(all_sites, size=n, replace=False).tolist())

    print("=" * 70)
    print("TEST 3  kinase rank shift, healthy vs cancer")
    print("=" * 70)
    print(f"  graph              : {len(nodes):,} nodes / {len(edges):,} edges")
    print(f"  candidate kinases  : {len(candidate_kinases):,}")
    print(f"  known kinase-target: {len(positive_edges):,}")
    print(
        f"  sites to score     : {len(target_sites):,} of {len(all_sites):,}"
        f"{'  (SMOKE RUN)' if not args.all_sites else ''}"
    )
    print()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    ranks: dict[str, pd.DataFrame] = {}
    coverage: dict[str, int] = {}

    n2v_seeds = tuple(int(x) for x in str(args.node2vec_seeds).split(",") if x.strip())
    drop_null_space = not args.no_drop_null_space
    print(f"  embedding          : {args.embedding}")
    if args.embedding == "concat":
        print(f"  node2vec seeds     : {n2v_seeds}")
    print(f"  spectral repair    : {'on' if drop_null_space else 'OFF'}")
    print()

    if args.seed_control and args.null_model:
        raise SystemExit(
            "--seed-control and --null-model are different controls; run one at a time"
        )

    # (name, relations, spectral seed, node2vec seeds, edge frame)
    if args.seed_control:
        # The same graph twice. For concat both halves of the embedding have to
        # move, or the control only tests the spectral half.
        passes = [
            ("healthy_seedA", HEALTHY_RELATIONS, 42, n2v_seeds, edges),
            ("healthy_seedB", HEALTHY_RELATIONS, 7, tuple(x + 100 for x in n2v_seeds), edges),
        ]
        mode = "seedcontrol"
        print("  MODE: seed control (healthy twice, different seeds)")
    elif args.null_model:
        print("  MODE: null model (healthy vs degree-preserving cancer rewiring)")
        print(f"  null rewiring seed : {args.null_seed}")
        null_edges = _degree_preserving_null(edges, seed=args.null_seed)
        passes = [
            ("healthy", HEALTHY_RELATIONS, 42, n2v_seeds, edges),
            ("cancer_null", CANCER_RELATIONS, 42, n2v_seeds, null_edges),
        ]
        mode = "nullmodel"
    else:
        passes = [(name, rel, 42, n2v_seeds, edges) for name, rel in GRAPHS.items()]
        mode = "healthy_vs_cancer"
    print()

    tag = args.tag or f"{mode}_{args.embedding}"

    for name, relations, seed, pass_n2v_seeds, pass_edges in passes:
        print("=" * 70)
        print(f"  {name.upper()} graph")
        print("=" * 70)
        out = run_inference_all(
            graph_edges=pass_edges,
            positive_edges=positive_edges,
            target_sites=target_sites,
            candidate_kinases=candidate_kinases,
            embedding_strategy=_strategy(seed, args.embedding, pass_n2v_seeds, drop_null_space),
            allowed_relations=relations,
            mask_own_edges=False,
            site_chunk_size=args.site_chunk_size,
        )
        ranks[name] = out
        coverage[name] = out["site_node_id"].nunique()
        write_csv_gz(out, args.out_dir / f"ranks_{name}_{tag}.csv.gz")
        print(f"  wrote {len(out):,} rows -> ranks_{name}.csv.gz\n")
        if site_rank_kinases:
            sub = out.loc[out["kinase_node_id"].astype(str).isin(site_rank_kinases)]
            write_csv_gz(sub, args.out_dir / f"site_ranks_{name}_{tag}.csv.gz")
            print(f"  wrote {len(sub):,} rows -> site_ranks_{name}_{tag}.csv.gz\n")

    # the comparison must be on sites both graphs actually scored
    a_name, b_name = passes[0][0], passes[1][0]
    shared = set(ranks[a_name]["site_node_id"]) & set(ranks[b_name]["site_node_id"])
    print(f"sites scored by BOTH passes: {len(shared):,}")
    h = ranks[a_name].loc[ranks[a_name]["site_node_id"].isin(shared)]
    c = ranks[b_name].loc[ranks[b_name]["site_node_id"].isin(shared)]

    ks = _ks_table(h, c)
    if not ks.empty and args.kinase_filters is not None:
        # a label only: every kinase stays in the ranking and the table
        f = pd.read_csv(args.kinase_filters)
        passing = set(f.loc[f["protein_or_phospho"].astype(bool), "node_id"].astype(str))
        ks["test2_protein_or_phospho"] = ks["kinase_node_id"].astype(str).isin(passing)
    if not ks.empty:
        write_csv_gz(ks, args.out_dir / f"ks_{tag}.csv.gz")
        ks.to_csv(args.out_dir / f"ks_{tag}.csv", index=False)

    text = _summary(ks, coverage, len(shared), len(candidate_kinases))
    write_text(text, args.out_dir / f"rank_shift_summary_{tag}.txt")
    print()
    print(text)
    peak = peak_working_set_gib()
    if peak:
        print(
            f"[rank-shift] peak working set: {peak:.2f} GiB  (site chunk {args.site_chunk_size:,})"
        )


if __name__ == "__main__":
    main()
