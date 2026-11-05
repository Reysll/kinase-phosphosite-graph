"""Build the healthy and HCC networks from the CoPheeMap data on one node set.

    .venv312/Scripts/python -m src.graph.build_copheemap_network
    .venv312/Scripts/python -m src.graph.build_copheemap_network --percentile 98

Same design as `rebuild_network.py` (one shared node set, one edge file, the
two graphs differing only in co-phosphorylation edges), with CoPheeMap HCC
(Zenodo 10.5281/zenodo.14553766) in place of the old liver workbook. That
module is left untouched so the earlier graphs stay reproducible.

Inputs are the products of scripts/copheemap/: the 70% pooled-coverage tables
and the site mapping to UniProt canonical positions.

  Nodes
    sites     every measured phosphosite (UniProt canonical position), every
              PhosphoSitePlus substrate site and every DEPOD site
    proteins  every measured protein, every site's parent, every
              PhosphoSitePlus kinase and substrate protein and every DEPOD
              phosphatase
    Node ids use one symbol convention: STRING's name, resolved through
    `build_symbol_aliases` to the PhosphoSitePlus symbol for the same UniProt
    accession, else UniProt's gene name for the accession the data maps to.

  Edges, shared by both graphs
    PPI (STRING, confidence > 700), MSigDB protein-protein and PTMsigDB
    site-site pathway edges, has_site, phosphorylates, dephosphorylates

  Edges, one set per graph
    co-phosphorylation across the Normal samples (site_corr_ctrl_*, healthy)
    or the Tumor samples (site_corr_cancer_*, cancer), by
    `src.graph.blockwise_corr`. Default rule: the 98th percentile.

The node table carries `measured` (a site or protein in the filtered data)
and `has_measured_site` (a protein with at least one measured site), which
Test 2 and Test 3 read.

Writes outputs_v3/graph/copheemap_{nodes,edges}.csv.gz and copheemap_meta.json.
"""

from __future__ import annotations

import argparse
import gzip
import json
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from src.builders.kinase_substrate import build_kinase_substrate_graph
from src.builders.msigdb import build_msigdb_edges
from src.builders.ppase_substrate import build_ppase_substrate_graph
from src.builders.ppi import build_ppi_edges
from src.builders.ptmsigdb import build_ptmsigdb_edges
from src.core.config import (
    GENE_PROTEIN_MAP,
    KINASE_SUBSTRATE_FILE,
    MSIGDB_FILE,
    PPASE_FILE,
    PPI_FILE,
    PTMSIGDB_FILE,
    STRING_ALIASES_FILE,
)
from src.core.gene_symbols import build_symbol_aliases
from src.core.ids import protein_id, site_id
from src.core.io_utils import write_edges_csv_gz, write_nodes_csv_gz
from src.graph.blockwise_corr import correlation_edges
from src.graph.liver_network import _merge_edges
from src.graph.rebuild_network import (
    CANCER_RELATIONS,
    HEALTHY_RELATIONS,
    _annotate,
    _git_commit,
    _label_stats,
    all_kinases,
    all_phosphatases,
    psp_substrate_sites,
)

FILTERED = Path("data/processed/copheemap/filtered")
UNIPROT = Path("data/processed/copheemap/uniprot")
OUT_DIR = Path("outputs_v3/graph")


def _uniprot_gene_names(fasta: Path) -> dict[str, str]:
    """Canonical accession to UniProt gene name (GN=)."""
    out = {}
    with gzip.open(fasta, "rt") as fh:
        for line in fh:
            if line.startswith(">") and " GN=" in line:
                acc = line.split("|")[1]
                out[acc] = line.split(" GN=")[1].split(" ")[0]
    return out


def _ensg_accessions(idmapping: Path, canonical: set[str]) -> dict[str, set[str]]:
    """Unversioned Ensembl gene id to canonical accessions."""
    out: dict[str, set[str]] = defaultdict(set)
    with gzip.open(idmapping, "rt") as fh:
        for line in fh:
            acc, kind, val = line.rstrip("\n").split("\t")
            if kind == "Ensembl":
                base = acc.split("-")[0]
                if base in canonical:
                    out[val.split(".")[0]].add(base)
    return out


def _data_accession_symbols(
    sites: pd.DataFrame, prots: pd.DataFrame, uniprot: Path
) -> dict[str, str]:
    """UniProt gene name for every accession the CoPheeMap rows map to."""
    gn = _uniprot_gene_names(uniprot / "UP000005640_9606.fasta.gz")
    ensg = _ensg_accessions(uniprot / "UP000005640_9606.idmapping.gz", set(gn))
    accs = set(sites["accession"].dropna().astype(str)) - {""}
    for g in prots["ensg"]:
        accs |= ensg.get(g, set())
    return {a: gn[a] for a in accs if a in gn}


def _condition_matrix(path: Path, sites: pd.DataFrame, min_identified: int) -> pd.DataFrame:
    x = pd.read_csv(path, sep="\t", index_col=0).loc[sites["row_id"]]
    x.index = sites["site_node"].to_numpy()
    x = x.loc[x.notna().sum(axis=1) >= min_identified]
    return x.groupby(level=0, sort=True).mean()


def embedding_components(edges: pd.DataFrame, relations: set[str]) -> dict:
    """Connectivity on the embedding-graph convention: phosphorylates removed,
    undirected, only nodes that keep an edge, so every component has two or
    more nodes."""
    e = edges.loc[edges["relation"].isin(relations - {"phosphorylates"}), ["source", "target"]]
    codes, uniques = pd.factorize(pd.concat([e["source"], e["target"]], ignore_index=True))
    n = len(uniques)
    s, t = codes[: len(e)], codes[len(e) :]
    adj = coo_matrix((np.ones(len(e), dtype=np.int8), (s, t)), shape=(n, n))
    k, labels = connected_components(adj, directed=False)
    sizes = np.bincount(labels)
    return {
        "nodes": int(n),
        "edges": int(len(e)),
        "components": int(k),
        "giant": int(sizes.max()) if n else 0,
    }


def run(
    filtered: Path,
    uniprot: Path,
    out_dir: Path,
    percentile: float | None,
    top_k: int | None,
    min_identified: int = 6,
    min_common: int = 6,
) -> dict:
    t_start = time.time()
    print("=" * 72)
    print("STEP 1  base graph: PhosphoSitePlus and DEPOD")
    print("=" * 72)
    k_nodes, k_edges = build_kinase_substrate_graph(KINASE_SUBSTRATE_FILE)
    p_nodes, p_edges = build_ppase_substrate_graph(PPASE_FILE, expand_multisite=True)
    edges_df = pd.concat([k_edges, p_edges], ignore_index=True).drop_duplicates(
        subset=["source", "target", "relation"]
    )
    edges_df["weight"] = np.nan
    edges_df["n_common"] = np.nan
    base_nodes = pd.concat([k_nodes, p_nodes], ignore_index=True).drop_duplicates(
        subset=["node_id", "node_type"]
    )
    kinases = all_kinases(KINASE_SUBSTRATE_FILE)
    phosphatases = all_phosphatases(PPASE_FILE)
    psp_sites, psp_prots = psp_substrate_sites(KINASE_SUBSTRATE_FILE)

    print()
    print("=" * 72)
    print("STEP 2  CoPheeMap sites and proteins, one symbol convention")
    print("=" * 72)
    sites = pd.read_csv(filtered / "phospho_sites_uniprot.tsv.gz", sep="\t")
    sites = sites.dropna(subset=["symbol"]).copy()
    prots = pd.read_csv(filtered / "protein_ids.tsv.gz", sep="\t").dropna(subset=["symbol"])
    acc_symbols = _data_accession_symbols(sites, prots, uniprot)
    aliases, ambiguous, _, symbol_stats = build_symbol_aliases(
        GENE_PROTEIN_MAP,
        STRING_ALIASES_FILE,
        KINASE_SUBSTRATE_FILE,
        accession_symbols=acc_symbols,
    )
    for key, value in symbol_stats.items():
        print(f"    {key}={value:,}")

    def resolve(sym: str) -> str:
        return aliases.get(sym, sym)

    sites["gene"] = sites["symbol"].map(resolve)
    sites["site_node"] = [
        site_id(g, f"{r}{int(p)}")
        for g, r, p in zip(sites["gene"], sites["residue"], sites["uniprot_pos"])
    ]
    sites["protein_node"] = sites["gene"].map(protein_id)
    measured_sites = set(sites["site_node"])
    site_parents = set(sites["protein_node"])
    measured_prots = {protein_id(resolve(s)) for s in prots["symbol"]}
    renamed_rows = int((sites["gene"] != sites["symbol"]).sum())
    print(
        f"  measured sites: {len(measured_sites):,} ({renamed_rows:,} rows renamed by the resolver)"
    )
    print(f"  measured proteins: {len(measured_prots):,}; site parents: {len(site_parents):,}")
    has_site = (
        sites[["protein_node", "site_node"]]
        .drop_duplicates()
        .rename(columns={"protein_node": "source", "site_node": "target"})
        .assign(relation="has_site", weight=np.nan, n_common=np.nan)
    )

    site_ids = (
        measured_sites
        | psp_sites
        | set(base_nodes.loc[base_nodes["node_type"] == "site", "node_id"].astype(str))
    )
    protein_ids = (
        site_parents
        | measured_prots
        | psp_prots
        | kinases
        | phosphatases
        | set(base_nodes.loc[base_nodes["node_type"] == "protein", "node_id"].astype(str))
    )
    nodes_df = pd.DataFrame(
        [(n, "site") for n in sorted(site_ids)] + [(n, "protein") for n in sorted(protein_ids)],
        columns=["node_id", "node_type"],
    )
    nodes_df = _annotate(nodes_df, kinases, phosphatases)
    nodes_df["measured"] = nodes_df["node_id"].isin(measured_sites | measured_prots).astype(int)
    nodes_df["has_measured_site"] = nodes_df["node_id"].isin(site_parents).astype(int)
    print(
        f"\n  NODE SET: {len(nodes_df):,} nodes "
        f"({len(site_ids):,} sites / {len(protein_ids):,} proteins)"
    )
    edges_df = _merge_edges(edges_df, has_site)

    print()
    print("=" * 72)
    print("STEP 3  shared edges")
    print("=" * 72)
    ptm = build_ptmsigdb_edges(PTMSIGDB_FILE, allowed_site_ids=site_ids)
    edges_df = _merge_edges(edges_df, ptm.assign(weight=np.nan, n_common=np.nan))
    msig = build_msigdb_edges(MSIGDB_FILE, allowed_protein_ids=protein_ids)
    edges_df = _merge_edges(edges_df, msig.assign(weight=np.nan, n_common=np.nan))
    ppi = build_ppi_edges(
        ppi_path=PPI_FILE,
        gene_map_path=GENE_PROTEIN_MAP,
        existing_protein_ids=protein_ids,
        min_confidence_score=0,
        symbol_aliases=aliases,
    )
    if "confidence_score" in ppi.columns:
        ppi = ppi.rename(columns={"confidence_score": "weight"})
    edges_df = _merge_edges(edges_df, ppi)

    print()
    print("=" * 72)
    print("STEP 4  co-phosphorylation, Normal (healthy) and Tumor (cancer)")
    print("=" * 72)
    corr_stats = {}
    for cond, pos, neg in (
        ("Normal", "site_corr_ctrl_pos", "site_corr_ctrl_neg"),
        ("Tumor", "site_corr_cancer_pos", "site_corr_cancer_neg"),
    ):
        t0 = time.time()
        mat = _condition_matrix(filtered / f"phospho_{cond}.tsv.gz", sites, min_identified)
        corr = correlation_edges(
            mat,
            pos,
            neg,
            min_common=min_common,
            percentile=percentile,
            top_k=top_k,
            label=cond,
        )
        corr_stats[cond] = {"sites": int(mat.shape[0]), "edges": int(len(corr))}
        edges_df = _merge_edges(edges_df, corr)
        print(f"  {cond}: {time.time() - t0:.0f} s\n")

    print("=" * 72)
    print("STEP 5  restrict to declared nodes, write, verify")
    print("=" * 72)
    declared = set(nodes_df["node_id"])
    before = len(edges_df)
    edges_df = edges_df.loc[
        edges_df["source"].astype(str).isin(declared)
        & edges_df["target"].astype(str).isin(declared)
    ]
    edges_df = edges_df.drop_duplicates(subset=["source", "target", "relation"])
    print(f"  edges dropped for an undeclared endpoint: {before - len(edges_df):,}")
    no_parent = site_ids - set(edges_df.loc[edges_df["relation"] == "has_site", "target"])
    print(f"  sites without a has_site edge: {len(no_parent):,}")

    out_nodes = out_dir / "copheemap_nodes.csv.gz"
    out_edges = out_dir / "copheemap_edges.csv.gz"
    write_nodes_csv_gz(nodes_df, out_nodes)
    write_edges_csv_gz(edges_df, out_edges)

    counts = edges_df["relation"].value_counts()
    n_labels, n_sites_labelled, n_kin5 = _label_stats(edges_df)
    comps = {
        "healthy": embedding_components(edges_df, HEALTHY_RELATIONS),
        "cancer": embedding_components(edges_df, CANCER_RELATIONS),
    }
    print(f"\n  nodes: {len(nodes_df):,}  ->  {out_nodes}")
    print(f"  edges: {len(edges_df):,}  ->  {out_edges}")
    print("\n  per-relation counts:")
    print(counts.to_string())
    for g, c in comps.items():
        print(
            f"  {g} embedding graph: {c['nodes']:,} nodes, {c['edges']:,} edges, "
            f"{c['components']:,} components, giant {c['giant']:,}"
        )
    elapsed = time.time() - t_start
    print(f"\n  build time: {elapsed / 60:.1f} min")

    return {
        "git_commit": _git_commit(),
        "data": "CoPheeMap HCC, zenodo 10.5281/zenodo.14553766, 70% pooled coverage",
        "rule": f"percentile {percentile:g}" if percentile is not None else f"top {top_k}",
        "min_identified": min_identified,
        "min_common": min_common,
        "nodes": len(nodes_df),
        "sites": len(site_ids),
        "proteins": len(protein_ids),
        "measured_sites": len(measured_sites),
        "measured_proteins": len(measured_prots),
        "edges": len(edges_df),
        "relations": {str(k): int(v) for k, v in counts.items()},
        "correlation": corr_stats,
        "embedding_components": comps,
        "symbols_renamed": symbol_stats["symbols_renamed"],
        "symbols_ambiguous": symbol_stats["ambiguous"],
        "site_rows_renamed": renamed_rows,
        "kinase_site_labels": n_labels,
        "sites_labelled": n_sites_labelled,
        "kinases_ge5_labels": n_kin5,
        "build_seconds": round(elapsed),
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--filtered", type=Path, default=FILTERED)
    ap.add_argument("--uniprot", type=Path, default=UNIPROT)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    rule = ap.add_mutually_exclusive_group()
    rule.add_argument("--percentile", type=float, default=None)
    rule.add_argument("--top-k", type=int, default=None)
    args = ap.parse_args()
    percentile = args.percentile
    if percentile is None and args.top_k is None:
        percentile = 98.0

    stats = run(args.filtered, args.uniprot, args.out_dir, percentile, args.top_k)
    meta = args.out_dir / "copheemap_meta.json"
    meta.write_text(json.dumps(stats, indent=2), encoding="utf-8")
    print(f"wrote {meta}")


if __name__ == "__main__":
    main()
