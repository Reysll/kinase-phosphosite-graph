"""CoPheeMap p98 graph with pathway nodes in place of pathway cliques (patch F).

    .venv312/Scripts/python -m src.graph.build_copheemap_pathway_nodes

Reads the CoPheeMap p98 graph (outputs_v3/graph/copheemap_{nodes,edges}.csv.gz,
built by build_copheemap_network, which is not changed) and replaces its two
clique relations:

  protein_same_pathway  (every pair of an MSigDB set's proteins)
  site_same_pathway     (every pair of a PTMsigDB set's sites)

with one node of type "pathway" per set and membership edges:

  protein_in_pathway    PATHWAY:MSIGDB:L<line>:<name>   -> each member protein
  site_in_ptmset        PATHWAY:PTMSIGDB:L<line>:<name> -> each member site

A set is parsed exactly as src/builders/msigdb.py and ptmsigdb.py parse it,
restricted to the graph's own protein and site nodes, and kept under the same
rule as before: at least 2 members in the graph and at most MAX_PROTEIN_CLIQUE
(100) proteins or MAX_SITE_CLIQUE (50) sites. The line number makes ids
unique (PTMsigDB repeats 99 set names). Every other node and edge is copied
unchanged: same correlation, PPI, has_site, phosphorylates and
dephosphorylates edges.

Pathway nodes have is_kinase 0 and measured 0, so they are never candidates
and never ranked sites. HEALTHY_RELATIONS_PW / CANCER_RELATIONS_PW are the
relation sets that select the two graphs from the one edge file.

Writes outputs_v4/graph/copheemap_pw_{nodes,edges}.csv.gz, copheemap_pw_meta.json.
"""

from __future__ import annotations

import argparse
import json
import re
import time
from pathlib import Path

import pandas as pd

from src.builders.msigdb import _parse_geneset_line
from src.builders.ptmsigdb import _parse_site_token
from src.core.config import MAX_PROTEIN_CLIQUE, MAX_SITE_CLIQUE, MSIGDB_FILE, PTMSIGDB_FILE
from src.core.ids import protein_id, site_id
from src.core.io_utils import write_edges_csv_gz, write_nodes_csv_gz
from src.core.normalize import normalize_protein
from src.graph.build_copheemap_network import embedding_components
from src.graph.rebuild_network import CANCER_RELATIONS, HEALTHY_RELATIONS, _git_commit

IN_NODES = Path("outputs_v3/graph/copheemap_nodes.csv.gz")
IN_EDGES = Path("outputs_v3/graph/copheemap_edges.csv.gz")
OUT_DIR = Path("outputs_v4/graph")

CLIQUE_RELATIONS = {"protein_same_pathway", "site_same_pathway"}
PATHWAY_RELATIONS = {"protein_in_pathway", "site_in_ptmset"}
HEALTHY_RELATIONS_PW = (HEALTHY_RELATIONS - CLIQUE_RELATIONS) | PATHWAY_RELATIONS
CANCER_RELATIONS_PW = (CANCER_RELATIONS - CLIQUE_RELATIONS) | PATHWAY_RELATIONS


def msigdb_sets(path, allowed: set[str]) -> list[tuple[str, list[str]]]:
    out = []
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for i, line in enumerate(fh, 1):
            if "\t" not in line.strip():
                continue
            name = line.split("\t", 1)[0].strip()
            kept = {protein_id(g) for g in map(normalize_protein, _parse_geneset_line(line)) if g}
            kept = sorted(kept & allowed)
            if 2 <= len(kept) <= MAX_PROTEIN_CLIQUE:
                out.append((f"PATHWAY:MSIGDB:L{i}:{name}", kept))
    return out


def ptmsigdb_sets(path, allowed: set[str]) -> list[tuple[str, list[str]]]:
    out = []
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for i, line in enumerate(fh, 1):
            parts = re.split(r"[\t\s]+", line.strip())
            if len(parts) < 2:
                continue
            kept = set()
            for tok in parts[1:]:
                p = _parse_site_token(tok)
                if p is not None and site_id(*p) in allowed:
                    kept.add(site_id(*p))
            kept = sorted(kept)
            if 2 <= len(kept) <= MAX_SITE_CLIQUE:
                out.append((f"PATHWAY:PTMSIGDB:L{i}:{parts[0].rstrip(':')}", kept))
    return out


def run(in_nodes: Path, in_edges: Path, out_dir: Path) -> dict:
    t0 = time.time()
    nodes = pd.read_csv(in_nodes)
    edges = pd.read_csv(in_edges)
    prot = set(nodes.loc[nodes["node_type"] == "protein", "node_id"])
    site = set(nodes.loc[nodes["node_type"] == "site", "node_id"])
    msig = msigdb_sets(MSIGDB_FILE, prot)
    ptm = ptmsigdb_sets(PTMSIGDB_FILE, site)
    print(f"MSigDB sets kept: {len(msig):,}; PTMsigDB sets kept: {len(ptm):,}")

    member = pd.DataFrame(
        [(p, m, "protein_in_pathway") for p, ms in msig for m in ms]
        + [(p, m, "site_in_ptmset") for p, ms in ptm for m in ms],
        columns=["source", "target", "relation"],
    )
    for c in edges.columns:
        if c not in member.columns:
            member[c] = pd.NA
    kept = edges.loc[~edges["relation"].isin(CLIQUE_RELATIONS)]
    out_edges = pd.concat([kept, member[edges.columns]], ignore_index=True)

    pw = pd.DataFrame({"node_id": [p for p, _ in msig] + [p for p, _ in ptm]})
    pw["node_type"] = "pathway"
    for c in nodes.columns:
        if c not in pw.columns:
            pw[c] = 0 if nodes[c].dtype.kind in "iuf" else ""
    out_nodes = pd.concat([nodes, pw[nodes.columns]], ignore_index=True)
    if out_nodes["node_id"].duplicated().any():
        raise SystemExit("duplicate node ids")

    out_dir.mkdir(parents=True, exist_ok=True)
    write_nodes_csv_gz(out_nodes, out_dir / "copheemap_pw_nodes.csv.gz")
    write_edges_csv_gz(out_edges, out_dir / "copheemap_pw_edges.csv.gz")

    counts = out_edges["relation"].value_counts()
    comps = {
        "healthy": embedding_components(out_edges, HEALTHY_RELATIONS_PW),
        "cancer": embedding_components(out_edges, CANCER_RELATIONS_PW),
        "healthy_v3": embedding_components(edges, HEALTHY_RELATIONS),
        "cancer_v3": embedding_components(edges, CANCER_RELATIONS),
    }
    print(out_nodes["node_type"].value_counts().to_string())
    print(counts.to_string())
    for g, c in comps.items():
        print(
            f"  {g} embedding graph: {c['nodes']:,} nodes, {c['edges']:,} edges, "
            f"{c['components']:,} components, giant {c['giant']:,}"
        )
    return {
        "git_commit": _git_commit(),
        "source_graph": [str(in_nodes), str(in_edges)],
        "rule": "pathway nodes, sets with 2..100 proteins / 2..50 sites in the graph",
        "nodes": int(len(out_nodes)),
        "node_types": {str(k): int(v) for k, v in out_nodes["node_type"].value_counts().items()},
        "pathway_nodes": {"msigdb": len(msig), "ptmsigdb": len(ptm)},
        "edges": int(len(out_edges)),
        "relations": {str(k): int(v) for k, v in counts.items()},
        "relations_removed": {
            r: int((edges["relation"] == r).sum()) for r in sorted(CLIQUE_RELATIONS)
        },
        "embedding_components": comps,
        "build_seconds": round(time.time() - t0),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--nodes", type=Path, default=IN_NODES)
    ap.add_argument("--edges", type=Path, default=IN_EDGES)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    a = ap.parse_args()
    stats = run(a.nodes, a.edges, a.out_dir)
    meta = a.out_dir / "copheemap_pw_meta.json"
    meta.write_text(json.dumps(stats, indent=2), encoding="utf-8")
    print(f"wrote {meta}")


if __name__ == "__main__":
    main()
