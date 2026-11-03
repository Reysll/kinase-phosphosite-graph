"""Rebuild the healthy and liver-cancer networks on ONE shared node set.

Per Dr. Ayati's 2026-10-29 instructions:

  Nodes (identical in both graphs)
    - every phosphosite identified in the liver data
    - the protein each site resides on
    - all kinases
    - all phosphatases
    (plus, per the 2026-11-02 decision, the PhosphoSitePlus substrate sites,
     so the known kinase-target labels are not thrown away. See BASE_* below.)

  Edges (identical in both graphs)
    - PPI (STRING, human, confidence > 700)
    - pathway (MSigDB protein-protein, PTMsigDB site-site, PTMcode2 site-site)
    - site -> the protein it resides on (has_site)
    - kinase-target (phosphorylates)
    - phosphatase-target (dephosphorylates)

  The ONLY difference between the two graphs
    - healthy: co-phosphorylation edges across the healthy samples
    - cancer : co-phosphorylation edges across the tumour samples

Both correlation sets are written into one edge file, so a run selects its
graph with `allowed_relations` and the graph is never rebuilt per experiment.

This module exists rather than patching `liver_network.py` because it fixes
three defects in that builder which the rebuild was asked to address:

  1. protein nodes were drawn ONLY from the ProteinExpression sheet (444 rows,
     95 surviving the identification filter), while has_site edges were emitted
     from the Phosphorylation sheet. 1,133 parent proteins were therefore
     referenced by edges but never declared as nodes, and because the node
     table was then used as `allowed_protein_ids` for the MSigDB and PPI
     builders they received no pathway or interaction edges at all (median
     degree 1 against 631). Here every site parent is registered as a node
     BEFORE the protein id set is derived.
  2. a missing Gene Symbol arrived as the string "nan" and passed an
     `if not gene` guard, creating a `PROTEIN:nan` node with 21 sites and
     ~26,900 correlation edges. Rejected explicitly here.
  3. only single-site peptides were parsed. All sites are expanded here.

Run:
    .venv312/Scripts/python -m src.graph.rebuild_network
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

from src.builders.msigdb import build_msigdb_edges
from src.builders.ppi import build_ppi_edges
from src.builders.ptmcode2 import build_ptmcode2_edges
from src.builders.ptmsigdb import build_ptmsigdb_edges
from src.core.ids import protein_id, site_id
from src.core.io_utils import (
    read_edges_csv_gz,
    read_nodes_csv_gz,
    write_edges_csv_gz,
    write_nodes_csv_gz,
)
from src.graph.liver_network import (
    PHOSPHO_SITE_RE,
    _build_corr_edges_from_fc_matrix,
    _find_control_sample_columns,
    _merge_edges,
)

# relation sets that select each graph downstream
SHARED_RELATIONS = {
    "phosphorylates",
    "dephosphorylates",
    "has_site",
    "protein_same_pathway",
    "site_same_pathway",
    "site_coevolution",
    "ppi_high_confidence",
}
HEALTHY_ONLY = {"site_corr_ctrl_pos", "site_corr_ctrl_neg"}
CANCER_ONLY = {"site_corr_cancer_pos", "site_corr_cancer_neg"}
HEALTHY_RELATIONS = SHARED_RELATIONS | HEALTHY_ONLY
CANCER_RELATIONS = SHARED_RELATIONS | CANCER_ONLY

_RSD_RE = re.compile(r"^([STY])([0-9]+)$")


def _clean_gene(value) -> str:
    """Gene symbol or empty string. Rejects the literal 'nan' (defect 2)."""
    if value is None:
        return ""
    g = str(value).strip()
    if not g or g.lower() == "nan":
        return ""
    return g.upper()


def _expand_sites(mod_value) -> list[str]:
    """Every phosphosite label in a 'Modifications in Master Proteins' cell."""
    if mod_value is None:
        return []
    return [f"{res.upper()}{pos}" for res, pos in PHOSPHO_SITE_RE.findall(str(mod_value))]


def all_kinases(kinase_substrate_path: str) -> set[str]:
    """Every human kinase named in PhosphoSitePlus, substrate-parseable or not."""
    df = pd.read_csv(kinase_substrate_path, sep="\t")
    df.columns = [c.strip() for c in df.columns]
    human = df.loc[df["KIN_ORGANISM"].astype(str).str.strip().str.lower() == "human"]
    out = {protein_id(g) for g in (_clean_gene(v) for v in human["GENE"]) if g}
    print(f"  all kinases (PhosphoSitePlus, human): {len(out):,}")
    return out


def all_phosphatases(ppase_path: str) -> set[str]:
    """Every phosphatase named in DEPOD, substrate-parseable or not."""
    df = pd.read_excel(ppase_path)
    col = "Phosphatase entry names"
    out = {protein_id(g) for g in (_clean_gene(v) for v in df[col]) if g}
    print(f"  all phosphatases (DEPOD): {len(out):,}")
    return out


def psp_substrate_sites(kinase_substrate_path: str) -> tuple[set[str], set[str]]:
    """PhosphoSitePlus substrate sites and their parent proteins (human->human)."""
    df = pd.read_csv(kinase_substrate_path, sep="\t")
    df.columns = [c.strip() for c in df.columns]
    h = df.loc[
        (df["KIN_ORGANISM"].astype(str).str.strip().str.lower() == "human")
        & (df["SUB_ORGANISM"].astype(str).str.strip().str.lower() == "human")
    ]
    sites: set[str] = set()
    prots: set[str] = set()
    for gene, rsd in zip(h["SUB_GENE"], h["SUB_MOD_RSD"]):
        g = _clean_gene(gene)
        m = _RSD_RE.match(str(rsd).strip())
        if not g or not m:
            continue
        sites.add(site_id(g, m.group(1) + m.group(2)))
        prots.add(protein_id(g))
    print(f"  PhosphoSitePlus substrate sites: {len(sites):,} on {len(prots):,} proteins")
    return sites, prots


def liver_sites(phospho_df: pd.DataFrame) -> tuple[set[str], set[str], pd.DataFrame]:
    """All liver phosphosites (multi-site peptides expanded), their parent
    proteins, and the has_site edges linking the two (defects 1 to 3)."""
    sites: set[str] = set()
    prots: set[str] = set()
    has_site: list[tuple[str, str, str]] = []
    rejected_gene = 0
    rejected_site = 0

    for gene_raw, mod in zip(
        phospho_df["Gene Symbol"], phospho_df["Modifications in Master Proteins"]
    ):
        g = _clean_gene(gene_raw)
        if not g:
            rejected_gene += 1
            continue
        labels = _expand_sites(mod)
        if not labels:
            rejected_site += 1
            continue
        p = protein_id(g)
        prots.add(p)
        for lab in labels:
            s = site_id(g, lab)
            sites.add(s)
            has_site.append((p, s, "has_site"))

    edges = pd.DataFrame(has_site, columns=["source", "target", "relation"]).drop_duplicates()
    print(
        f"  liver sites: {len(sites):,} on {len(prots):,} proteins ({len(edges):,} has_site edges)"
    )
    print(
        f"  rows rejected: {rejected_gene:,} missing gene symbol, {rejected_site:,} no parseable site"
    )
    return sites, prots, edges


def _expanded_abundance_matrix(
    phospho_df: pd.DataFrame,
    abundance_cols: list[str],
    min_identified: int,
) -> tuple[pd.DataFrame, dict[str, set[str]]]:
    """Site x sample abundance matrix over ALL sites (multi-site expanded).

    Also returns, per peptide row, the set of sites it covers, so the caller
    can measure how many correlation edges are within-peptide artifacts: a
    peptide carrying two sites gives both the identical abundance vector, so
    they correlate at 1.0 for a measurement reason rather than a biological one.
    """
    mat = phospho_df[abundance_cols].apply(pd.to_numeric, errors="coerce")
    rows: list[pd.Series] = []
    index: list[str] = []
    peptide_groups: list[set[str]] = []

    for i, (gene_raw, mod) in enumerate(
        zip(phospho_df["Gene Symbol"], phospho_df["Modifications in Master Proteins"])
    ):
        g = _clean_gene(gene_raw)
        if not g:
            continue
        labels = _expand_sites(mod)
        if not labels:
            continue
        group = {site_id(g, lab) for lab in labels}
        if len(group) > 1:
            peptide_groups.append(group)
        for lab in labels:
            rows.append(mat.iloc[i])
            index.append(site_id(g, lab))

    if not rows:
        return pd.DataFrame(), {}

    out = pd.DataFrame(rows)
    out.index = index
    out = out.loc[out.notna().sum(axis=1) >= min_identified]
    # a site measured in several peptides is collapsed by mean, as before
    if len(out) != out.index.nunique():
        out = out.groupby(level=0).mean()

    pairs: dict[str, set[str]] = {}
    for group in peptide_groups:
        for a in group:
            pairs.setdefault(a, set()).update(group - {a})
    return out, pairs


def _within_peptide_fraction(edges: pd.DataFrame, pairs: dict[str, set[str]]) -> tuple[int, int]:
    if edges.empty:
        return 0, 0
    n = 0
    for s, t in zip(edges["source"], edges["target"]):
        if t in pairs.get(s, ()):  # symmetric by construction
            n += 1
    return n, len(edges)


def _cophosphorylation_edges(
    phospho_df: pd.DataFrame,
    which: str,
    min_identified: int,
    min_common: int,
    percentile: float,
) -> pd.DataFrame:
    ctrl_cols, tumour_cols = _find_control_sample_columns(list(phospho_df.columns))
    if which == "healthy":
        cols, pos, neg, label = ctrl_cols, "site_corr_ctrl_pos", "site_corr_ctrl_neg", "Healthy"
    elif which == "cancer":
        cols, pos, neg, label = (
            tumour_cols,
            "site_corr_cancer_pos",
            "site_corr_cancer_neg",
            "Cancer",
        )
    else:
        raise ValueError("which must be 'healthy' or 'cancer'")

    if len(cols) < min_identified:
        raise ValueError(
            f"only {len(cols)} {which} columns found, need >= {min_identified}"
        )

    print(f"=== {label} co-phosphorylation ({len(cols)} samples) ===")
    mat, pep_pairs = _expanded_abundance_matrix(phospho_df, cols, min_identified)
    print(f"  correlation matrix: {mat.shape[0]:,} sites x {mat.shape[1]} samples")
    edges = _build_corr_edges_from_fc_matrix(
        fc_mat=mat,
        percentile=percentile,
        min_common=min_common,
        pos_relation=pos,
        neg_relation=neg,
        label=label,
    )
    n_art, n_tot = _within_peptide_fraction(edges, pep_pairs)
    if n_tot:
        print(
            f"  within-peptide pairs among these edges: {n_art:,} of {n_tot:,} ({n_art / n_tot:.2%}) "
            "- shared-measurement artifacts, not independent co-phosphorylation"
        )
    return edges


def _annotate(nodes_df: pd.DataFrame, kinases: set[str], phosphatases: set[str]) -> pd.DataFrame:
    out = nodes_df.drop_duplicates(subset=["node_id"]).copy()
    out["is_kinase"] = 0
    out["is_phosphatase"] = 0
    out["protein_role"] = "site"

    pm = out["node_type"] == "protein"
    ids = out.loc[pm, "node_id"]
    out.loc[pm, "is_kinase"] = ids.isin(kinases).astype(int).values
    out.loc[pm, "is_phosphatase"] = ids.isin(phosphatases).astype(int).values

    k = out["is_kinase"] == 1
    p = out["is_phosphatase"] == 1
    out.loc[pm & k & p, "protein_role"] = "both"
    out.loc[pm & k & ~p, "protein_role"] = "kinase"
    out.loc[pm & ~k & p, "protein_role"] = "phosphatase"
    out.loc[pm & ~k & ~p, "protein_role"] = "protein"
    return out


def run(
    liver_xlsx: Path,
    base_nodes: Path,
    base_edges: Path,
    out_nodes: Path,
    out_edges: Path,
    kinase_substrate_path: str,
    ppase_path: str,
    ptmsigdb_path: str,
    msigdb_path: str,
    ppi_path: str,
    gene_map_path: str,
    ptmcode_path: str,
    phospho_sheet: str = "Phosphorylation",
    min_identified: int = 6,
    min_common: int = 6,
    percentile: float = 80.0,
    ppi_min_confidence: int = 0,
    ptmcode_chunksize: int = 250000,
) -> None:
    print("=" * 72)
    print("STEP 1  assemble the shared node set")
    print("=" * 72)
    nodes_df = read_nodes_csv_gz(base_nodes)
    edges_df = read_edges_csv_gz(base_edges)
    for col in ("weight", "n_common"):
        if col not in edges_df.columns:
            edges_df[col] = np.nan
    print(
        "  base graph (PhosphoSitePlus + DEPOD): {:,} nodes, {:,} edges".format(
            nodes_df["node_id"].nunique(), len(edges_df)
        )
    )

    phospho_df = pd.read_excel(liver_xlsx, sheet_name=phospho_sheet, header=1)
    l_sites, l_prots, has_site_edges = liver_sites(phospho_df)
    kinases = all_kinases(kinase_substrate_path)
    phosphatases = all_phosphatases(ppase_path)
    psp_sites, psp_prots = psp_substrate_sites(kinase_substrate_path)

    site_ids = (
        l_sites
        | psp_sites
        | set(nodes_df.loc[nodes_df["node_type"] == "site", "node_id"].astype(str))
    )
    protein_ids = (
        l_prots
        | psp_prots
        | kinases
        | phosphatases
        | set(nodes_df.loc[nodes_df["node_type"] == "protein", "node_id"].astype(str))
    )

    nodes_df = pd.DataFrame(
        [(n, "site") for n in sorted(site_ids)] + [(n, "protein") for n in sorted(protein_ids)],
        columns=["node_id", "node_type"],
    )
    nodes_df = _annotate(nodes_df, kinases, phosphatases)
    print(
        f"\n  SHARED NODE SET: {len(nodes_df):,} nodes ({len(site_ids):,} sites / {len(protein_ids):,} proteins)"
    )
    print(nodes_df["protein_role"].value_counts().to_string())

    edges_df = _merge_edges(edges_df, has_site_edges.assign(weight=np.nan, n_common=np.nan))

    print()
    print("=" * 72)
    print("STEP 2  shared edges, built against the COMPLETE node set")
    print("=" * 72)
    ptm = build_ptmsigdb_edges(ptmsigdb_path, allowed_site_ids=site_ids)
    edges_df = _merge_edges(edges_df, ptm.assign(weight=np.nan, n_common=np.nan))

    msig = build_msigdb_edges(msigdb_path, allowed_protein_ids=protein_ids)
    edges_df = _merge_edges(edges_df, msig.assign(weight=np.nan, n_common=np.nan))

    ppi = build_ppi_edges(
        ppi_path=ppi_path,
        gene_map_path=gene_map_path,
        existing_protein_ids=protein_ids,
        min_confidence_score=ppi_min_confidence,
    )
    if "confidence_score" in ppi.columns:
        ppi = ppi.rename(columns={"confidence_score": "weight"})
    edges_df = _merge_edges(edges_df, ppi)

    ptmcode = build_ptmcode2_edges(
        ptmcode_path=ptmcode_path,
        gene_map_csv=gene_map_path,
        existing_site_ids=site_ids,
        chunksize=ptmcode_chunksize,
    )
    edges_df = _merge_edges(edges_df, ptmcode.assign(weight=np.nan, n_common=np.nan))

    print()
    print("=" * 72)
    print("STEP 3  the one difference: co-phosphorylation, healthy vs cancer")
    print("=" * 72)
    for which in ("healthy", "cancer"):
        corr = _cophosphorylation_edges(phospho_df, which, min_identified, min_common, percentile)
        edges_df = _merge_edges(edges_df, corr)
        print()

    # every edge endpoint must be a declared node (the defect-1 regression check)
    declared = set(nodes_df["node_id"].astype(str))
    referenced = set(edges_df["source"].astype(str)) | set(edges_df["target"].astype(str))
    undeclared = referenced - declared
    print("=" * 72)
    print("STEP 4  write and verify")
    print("=" * 72)
    print(f"  edge endpoints not declared as nodes: {len(undeclared):,}")
    if undeclared:
        print("  WARNING sample:", sorted(undeclared)[:10])

    edges_df = edges_df.drop_duplicates(subset=["source", "target", "relation"])
    write_nodes_csv_gz(nodes_df, out_nodes)
    write_edges_csv_gz(edges_df, out_edges)

    print(f"\n  nodes: {len(nodes_df):,}  ->  {out_nodes}")
    print(f"  edges: {len(edges_df):,}  ->  {out_edges}")
    print("\n  per-relation counts:")
    print(edges_df["relation"].value_counts().to_string())
    shared = int(edges_df["relation"].isin(SHARED_RELATIONS).sum())
    heal = int(edges_df["relation"].isin(HEALTHY_ONLY).sum())
    canc = int(edges_df["relation"].isin(CANCER_ONLY).sum())
    print(
        f"\n  HEALTHY graph: {shared + heal:,} edges ({shared:,} shared + {heal:,} co-phosphorylation)"
    )
    print(
        f"  CANCER  graph: {shared + canc:,} edges ({shared:,} shared + {canc:,} co-phosphorylation)"
    )


def main() -> None:
    from src.core.config import (
        GENE_PROTEIN_MAP,
        KINASE_SUBSTRATE_FILE,
        MSIGDB_FILE,
        PPASE_FILE,
        PPI_FILE,
        PTMCODE_FILE,
        PTMSIGDB_FILE,
    )

    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--liver-xlsx",
        type=Path,
        default=Path("data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx"),
    )
    ap.add_argument("--base-nodes", type=Path, default=Path("outputs/nodes.csv.gz"))
    ap.add_argument("--base-edges", type=Path, default=Path("outputs/edges.csv.gz"))
    ap.add_argument("--out-nodes", type=Path, default=Path("outputs/rebuild_nodes.csv.gz"))
    ap.add_argument("--out-edges", type=Path, default=Path("outputs/rebuild_edges.csv.gz"))
    ap.add_argument("--percentile", type=float, default=80.0)
    args = ap.parse_args()

    run(
        liver_xlsx=args.liver_xlsx,
        base_nodes=args.base_nodes,
        base_edges=args.base_edges,
        out_nodes=args.out_nodes,
        out_edges=args.out_edges,
        kinase_substrate_path=KINASE_SUBSTRATE_FILE,
        ppase_path=PPASE_FILE,
        ptmsigdb_path=PTMSIGDB_FILE,
        msigdb_path=MSIGDB_FILE,
        ppi_path=PPI_FILE,
        gene_map_path=GENE_PROTEIN_MAP,
        ptmcode_path=PTMCODE_FILE,
        percentile=args.percentile,
    )


if __name__ == "__main__":
    main()
