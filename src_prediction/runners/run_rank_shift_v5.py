"""Test 3 with pair-only features (v5 feature set "a"), CoPheeMap p98 graph, strict set.

    .venv312/Scripts/python -m src_prediction.runners.run_rank_shift_v5 --out-dir DIR --tag healthy_vs_cancer
    ... --seed-control --tag seedcontrol
    ... --null-model --null-seed 1 --tag nullseed01

New runner; run_rank_shift.py and run_rank_shift_v4.py are not changed. Same
passes as run_rank_shift_v4 --graph v3 (healthy vs cancer; seed control =
healthy twice with spectral seeds 42 and 7; null = healthy vs a
degree-preserving rewiring of the cancer co-phosphorylation edges), with the
features of src_prediction/engine/inference_v5.py:

  a   [cos, motif percentile, motif missing] (default): no site-only or
      kinase-only embedding term, so the ranking at a site depends only on the pair
  b   [K, cos, motif, motif missing];  v4  the v4 features

Scoring: the 299 Test 2 kinases at the 13,051 measured sites; training uses all
435 candidates. Spectral, 32 dimensions, null-space repair on.

Writes ranks_{pass}_{tag}.csv.gz, ks_{tag}.csv, stats_{tag}.json and
rank_shift_summary_{tag}.txt (written last, so it marks a finished run).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

from src.graph.rebuild_network import CANCER_RELATIONS, HEALTHY_RELATIONS
from src_prediction.core.graph_loader import load_graph
from src_prediction.core.io_utils import write_csv_gz, write_text
from src_prediction.engine.inference_v4 import MotifLookup, fit_embedding
from src_prediction.engine.inference_v5 import FEATURE_SETS, score
from src_prediction.runners.run_rank_shift import (
    _degree_preserving_null,
    _ks_table,
    _positive_edges,
    _strategy,
    _summary,
    peak_working_set_gib,
)

NODES = Path("outputs_v3/graph/copheemap_nodes.csv.gz")
EDGES = Path("outputs_v3/graph/copheemap_edges.csv.gz")
MOTIF = Path("outputs_v4/kinlib/motif_percentile_all.csv.gz")
FILTERS = Path("outputs_v3/kinase_filters/kinases_all.csv")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--feature-set", choices=FEATURE_SETS, default="a")
    ap.add_argument("--motif", type=Path, default=MOTIF)
    ap.add_argument("--kinase-filters", type=Path, default=FILTERS)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--seed-control", action="store_true")
    ap.add_argument("--null-model", action="store_true")
    ap.add_argument("--null-seed", type=int, default=1)
    ap.add_argument("--site-chunk-size", type=int, default=500)
    ap.add_argument(
        "--sites-limit", type=int, default=0, help="testing only: first N measured sites"
    )
    a = ap.parse_args()
    if a.seed_control and a.null_model:
        raise SystemExit(
            "--seed-control and --null-model are different controls; run one at a time"
        )

    g = load_graph(NODES, EDGES, label="v3")
    nodes, edges = g.nodes, g.edges
    train = nodes.loc[nodes["is_kinase"] == 1, "node_id"].astype(str).tolist()
    f = pd.read_csv(a.kinase_filters)
    strict = f.loc[f["protein_or_phospho"].astype(bool), "node_id"].astype(str).tolist()
    sites = sorted(
        nodes.loc[(nodes["node_type"] == "site") & (nodes["measured"] == 1), "node_id"].astype(str)
    )
    if a.sites_limit:
        sites = sites[: a.sites_limit]
    pos = _positive_edges(edges)
    motif = MotifLookup(a.motif)
    print(
        f"graph v3: {len(nodes):,} nodes / {len(edges):,} edges; train candidates {len(train)}; "
        f"scored {len(strict)} kinases x {len(sites):,} sites; feature set {a.feature_set}"
    )

    if a.seed_control:
        passes = [
            ("healthy_seedA", HEALTHY_RELATIONS, 42, edges),
            ("healthy_seedB", HEALTHY_RELATIONS, 7, edges),
        ]
    elif a.null_model:
        print(f"null rewiring seed {a.null_seed}")
        passes = [
            ("healthy", HEALTHY_RELATIONS, 42, edges),
            ("cancer_null", CANCER_RELATIONS, 42, _degree_preserving_null(edges, seed=a.null_seed)),
        ]
    else:
        passes = [
            ("healthy", HEALTHY_RELATIONS, 42, edges),
            ("cancer", CANCER_RELATIONS, 42, edges),
        ]

    a.out_dir.mkdir(parents=True, exist_ok=True)
    ranks, stats = {}, {}
    for name, rel, seed, e in passes:
        print(f"=== {name} ===", flush=True)
        emb = fit_embedding(e, rel, _strategy(seed, "spectral", (42,), True))
        r, st, _, _ = score(
            emb,
            pos,
            train,
            strict,
            sites,
            motif,
            feature_set=a.feature_set,
            site_chunk_size=a.site_chunk_size,
        )
        ranks[name], stats[name] = r, st
        write_csv_gz(
            r[["kinase_node_id", "site_node_id", "is_true_kinase", "rank_in_site", "score"]],
            a.out_dir / f"ranks_{name}_{a.tag}.csv.gz",
        )
    (_, h), (_, c) = list(ranks.items())
    ks = _ks_table(h, c)
    ks["test2_protein_or_phospho"] = True
    ks.to_csv(a.out_dir / f"ks_{a.tag}.csv", index=False)
    (a.out_dir / f"stats_{a.tag}.json").write_text(json.dumps(stats, indent=2, default=str))
    cov = {n: r["site_node_id"].nunique() for n, r in ranks.items()}
    write_text(
        _summary(ks, cov, len(set(h["site_node_id"]) & set(c["site_node_id"])), len(strict)),
        a.out_dir / f"rank_shift_summary_{a.tag}.txt",
    )
    peak = peak_working_set_gib()
    if peak:
        print(f"[rank-shift-v5] peak working set: {peak:.2f} GiB")


if __name__ == "__main__":
    main()
