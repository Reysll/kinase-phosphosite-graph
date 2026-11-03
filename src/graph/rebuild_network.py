"""Rebuild the healthy and liver-cancer networks on ONE shared node set.

Per Dr. Ayati's 2026-10-29 instructions, with the 2026-11-03 corrections.

  Nodes (identical in both graphs), selected by --node-set:

    strict  exactly her parenthetical: every phosphosite identified in the
            liver data (multi-site peptides expanded), the protein each
            resides on, all kinases and all phosphatases.
    union   the above plus the PhosphoSitePlus substrate sites and their
            proteins. Keeps all known kinase-target labels; strict keeps only
            the fraction that happens to land on a liver-detected site.

  Edges (identical in both graphs), her list exactly:
    - PPI (STRING, human, confidence > 700)
    - pathway: MSigDB protein-protein and PTMsigDB site-site
    - site -> the protein it resides on (has_site)
    - kinase-target (phosphorylates) and phosphatase-target (dephosphorylates)

  PTMcode2 site-site coevolution is NOT in her list and is therefore off by
  default. --include-ptmcode2 adds it. Its edge count is reported either way.

  The ONLY difference between the two graphs is co-phosphorylation: across the
  healthy samples for one, across the tumour samples for the other.

Both correlation sets go into one edge file, so a run selects its graph with
`allowed_relations` and the graph is never rebuilt per experiment.

Everything is read from data/raw. Nothing under data/processed is used, and the
read audit proves it by recording every file the build opens.

This module exists rather than patching `liver_network.py` because it fixes
three defects in that builder which the rebuild was asked to address:

  1. protein nodes were drawn ONLY from the ProteinExpression sheet (444 rows,
     95 surviving the identification filter), while has_site edges were emitted
     from the Phosphorylation sheet. 1,133 parent proteins were therefore
     referenced by edges but never declared as nodes, and because the node
     table was then used as `allowed_protein_ids` for the MSigDB and PPI
     builders they received no pathway or interaction edges at all (median
     degree 1 against 631). Here every site parent is a node BEFORE the
     protein id set is derived.
  2. a missing Gene Symbol arrived as the string "nan" and passed an
     `if not gene` guard, creating a `PROTEIN:nan` node with 21 sites and
     ~26,900 correlation edges. Rejected explicitly here.
  3. only single-site peptides were parsed. All sites are expanded here, and
     a co-phosphorylation edge is suppressed when the two sites rest on
     exactly the same peptide measurements, since such a pair correlates at
     1.0 for a measurement reason rather than a biological one.

Run:
    .venv312/Scripts/python -m src.graph.rebuild_network --node-set union
    .venv312/Scripts/python -m src.graph.rebuild_network --node-set strict
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from src.builders.kinase_substrate import build_kinase_substrate_graph
from src.builders.msigdb import build_msigdb_edges
from src.builders.ppase_substrate import build_ppase_substrate_graph
from src.builders.ppi import build_ppi_edges
from src.builders.ptmcode2 import build_ptmcode2_edges
from src.builders.ptmsigdb import build_ptmsigdb_edges
from src.core.gene_symbols import build_symbol_aliases
from src.core.ids import protein_id, site_id
from src.core.io_utils import write_edges_csv_gz, write_nodes_csv_gz
from src.graph.liver_network import (
    PHOSPHO_SITE_RE,
    _build_corr_edges_from_fc_matrix,
    _find_control_sample_columns,
    _merge_edges,
)

# relation sets that select each graph downstream
BASE_RELATIONS = {
    "phosphorylates",
    "dephosphorylates",
    "has_site",
    "protein_same_pathway",
    "site_same_pathway",
    "ppi_high_confidence",
}
PTMCODE2_RELATION = "site_coevolution"
HEALTHY_ONLY = {"site_corr_ctrl_pos", "site_corr_ctrl_neg"}
CANCER_ONLY = {"site_corr_cancer_pos", "site_corr_cancer_neg"}
# site_coevolution is listed so a graph built WITH --include-ptmcode2 selects
# correctly; when those edges are absent the name simply matches nothing.
SHARED_RELATIONS = BASE_RELATIONS | {PTMCODE2_RELATION}
HEALTHY_RELATIONS = SHARED_RELATIONS | HEALTHY_ONLY
CANCER_RELATIONS = SHARED_RELATIONS | CANCER_ONLY

_RSD_RE = re.compile(r"^([STY])([0-9]+)$")


class ReadAudit:
    """Records every file path opened, to prove no cache was consulted."""

    def __init__(self) -> None:
        self.paths: set[str] = set()
        self._armed = False

    def install(self) -> None:
        def hook(event: str, args: tuple) -> None:
            if not self._armed or event != "open":
                return
            try:
                p = args[0]
            except (IndexError, TypeError):
                return
            if isinstance(p, (str, bytes, Path)):
                try:
                    self.paths.add(str(Path(os.fsdecode(p)).resolve()))
                except (ValueError, OSError):
                    pass

        sys.addaudithook(hook)
        self._armed = True

    def report(self, raw_dir: Path, processed_dir: Path) -> str:
        raw_dir = str(raw_dir.resolve())
        processed_dir = str(processed_dir.resolve())
        data_reads = sorted(p for p in self.paths if raw_dir in p or processed_dir in p)
        cached = [p for p in data_reads if processed_dir in p]
        lines = ["", "=" * 72, "READ AUDIT (item 3: raw data only)", "=" * 72]
        for p in data_reads:
            lines.append(f"  [{'CACHE' if processed_dir in p else 'raw  '}] {Path(p).name}")
        lines.append("")
        if cached:
            lines.append(f"  FAIL: {len(cached)} cached file(s) under data/processed were read")
        else:
            lines.append("  OK: no file under data/processed was read. Raw inputs only.")
        return "\n".join(lines)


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
    out = {protein_id(g) for g in (_clean_gene(v) for v in df["Phosphatase entry names"]) if g}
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
    """All liver phosphosites (multi-site expanded), their parent proteins, and
    the has_site edges linking the two (defects 1 to 3)."""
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
    print(f"  liver sites: {len(sites):,} on {len(prots):,} proteins ({len(edges):,} has_site)")
    print(
        f"  rows rejected: {rejected_gene:,} missing gene symbol, "
        f"{rejected_site:,} no parseable site"
    )
    return sites, prots, edges


def _expanded_abundance_matrix(
    phospho_df: pd.DataFrame,
    abundance_cols: list[str],
    min_identified: int,
) -> tuple[pd.DataFrame, dict[str, frozenset[int]]]:
    """Site x sample abundance matrix over ALL sites (multi-site expanded).

    Also returns, per site, the set of peptide ROW indices its values came
    from. Two sites backed by exactly the same rows have identical vectors and
    so correlate at 1.0 by construction (defect 3).
    """
    mat = phospho_df[abundance_cols].apply(pd.to_numeric, errors="coerce")
    rows: list[pd.Series] = []
    index: list[str] = []
    provenance: dict[str, set[int]] = {}

    for i, (gene_raw, mod) in enumerate(
        zip(phospho_df["Gene Symbol"], phospho_df["Modifications in Master Proteins"])
    ):
        g = _clean_gene(gene_raw)
        if not g:
            continue
        labels = _expand_sites(mod)
        if not labels:
            continue
        for lab in labels:
            s = site_id(g, lab)
            rows.append(mat.iloc[i])
            index.append(s)
            provenance.setdefault(s, set()).add(i)

    if not rows:
        return pd.DataFrame(), {}

    out = pd.DataFrame(rows)
    out.index = index
    out = out.loc[out.notna().sum(axis=1) >= min_identified]
    # a site measured in several peptides is collapsed by mean, as before
    if len(out) != out.index.nunique():
        out = out.groupby(level=0).mean()

    keep = set(out.index)
    return out, {s: frozenset(v) for s, v in provenance.items() if s in keep}


def _drop_same_peptide_edges(
    edges: pd.DataFrame, provenance: dict[str, frozenset[int]]
) -> tuple[pd.DataFrame, int]:
    """Remove correlation edges whose two sites rest on identical peptide rows.

    One shared measurement then sits behind both vectors, so the correlation
    carries no independent co-phosphorylation evidence (item 4).
    """
    if edges.empty:
        return edges, 0
    same = [
        provenance.get(s) is not None and provenance.get(s) == provenance.get(t)
        for s, t in zip(edges["source"], edges["target"])
    ]
    mask = np.array(same, dtype=bool)
    return edges.loc[~mask].copy(), int(mask.sum())


def _cophosphorylation_edges(
    phospho_df: pd.DataFrame,
    which: str,
    min_identified: int,
    min_common: int,
    percentile: float,
) -> tuple[pd.DataFrame, int]:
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
        raise ValueError(f"only {len(cols)} {which} columns found, need >= {min_identified}")

    print(f"=== {label} co-phosphorylation ({len(cols)} samples) ===")
    mat, provenance = _expanded_abundance_matrix(phospho_df, cols, min_identified)
    print(f"  correlation matrix: {mat.shape[0]:,} sites x {mat.shape[1]} samples")
    edges = _build_corr_edges_from_fc_matrix(
        fc_mat=mat,
        percentile=percentile,
        min_common=min_common,
        pos_relation=pos,
        neg_relation=neg,
        label=label,
    )
    before = len(edges)
    edges, dropped = _drop_same_peptide_edges(edges, provenance)
    print(
        f"  same-peptide edges removed: {dropped:,} of {before:,} "
        f"({dropped / max(before, 1):.3%}) - identical peptide provenance"
    )
    return edges, dropped


_IS_META = re.compile(r"^outputs/rebuild_[A-Za-z0-9_]+_meta\.json$")


def _git_commit() -> str:
    """The commit this build ran at, so a graph file can be traced to its code.

    Marked dirty when the working tree has uncommitted changes, because then
    the hash alone does not identify what produced the file.

    The meta files are excluded from that test. A build writes its own meta,
    and the meta files are tracked, so a build dirties the working tree as a
    side effect of running and every subsequent build would report dirty from
    an otherwise clean checkout.
    """
    try:
        head = subprocess.run(
            ["git", "rev-parse", "HEAD"], capture_output=True, text=True, timeout=10
        )
        if head.returncode != 0:
            return "unknown"
        commit = head.stdout.strip()
        status = subprocess.run(
            ["git", "status", "--porcelain", "--untracked-files=no"],
            capture_output=True,
            text=True,
            timeout=20,
        )
        if status.returncode != 0:
            return commit
        dirty = [
            line
            for line in status.stdout.splitlines()
            if line.strip() and not _IS_META.match(line[3:].split(" -> ")[-1].strip('"'))
        ]
        return f"{commit}-dirty" if dirty else commit
    except Exception:
        return "unknown"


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


def _label_stats(edges: pd.DataFrame) -> tuple[int, int, int]:
    """(kinase-site labels kept, sites carrying one, kinases with >= 5)."""
    pairs = edges.loc[edges["relation"] == "phosphorylates", ["source", "target"]].drop_duplicates()
    if pairs.empty:
        return 0, 0, 0
    per_kinase = pairs["source"].value_counts()
    return len(pairs), pairs["target"].nunique(), int((per_kinase >= 5).sum())


def run(
    liver_xlsx: Path,
    out_nodes: Path,
    out_edges: Path,
    kinase_substrate_path: str,
    ppase_path: str,
    ptmsigdb_path: str,
    msigdb_path: str,
    ppi_path: str,
    gene_map_path: str,
    ptmcode_path: str,
    string_aliases_path: str,
    node_set: str = "union",
    include_ptmcode2: bool = False,
    expand_ppase_multisite: bool = True,
    phospho_sheet: str = "Phosphorylation",
    min_identified: int = 6,
    min_common: int = 6,
    percentile: float = 80.0,
    ppi_min_confidence: int = 0,
    ptmcode_chunksize: int = 250000,
) -> dict:
    if node_set not in ("union", "strict"):
        raise ValueError("node_set must be 'union' or 'strict'")

    print("=" * 72)
    print(f"STEP 1  base graph from RAW data (node-set={node_set})")
    print("=" * 72)
    k_nodes, k_edges = build_kinase_substrate_graph(kinase_substrate_path)
    p_nodes, p_edges = build_ppase_substrate_graph(
        ppase_path, expand_multisite=expand_ppase_multisite
    )
    edges_df = pd.concat([k_edges, p_edges], ignore_index=True).drop_duplicates(
        subset=["source", "target", "relation"]
    )
    edges_df["weight"] = np.nan
    edges_df["n_common"] = np.nan
    base_nodes = pd.concat([k_nodes, p_nodes], ignore_index=True).drop_duplicates(
        subset=["node_id", "node_type"]
    )
    print(f"  base: {base_nodes['node_id'].nunique():,} nodes, {len(edges_df):,} edges")

    print()
    print("=" * 72)
    print("STEP 2  assemble the shared node set")
    print("=" * 72)
    phospho_df = pd.read_excel(liver_xlsx, sheet_name=phospho_sheet, header=1)
    l_sites, l_prots, has_site_edges = liver_sites(phospho_df)
    kinases = all_kinases(kinase_substrate_path)
    phosphatases = all_phosphatases(ppase_path)
    psp_sites, psp_prots = psp_substrate_sites(kinase_substrate_path)

    if node_set == "union":
        site_ids = (
            l_sites
            | psp_sites
            | set(base_nodes.loc[base_nodes["node_type"] == "site", "node_id"].astype(str))
        )
        protein_ids = (
            l_prots
            | psp_prots
            | kinases
            | phosphatases
            | set(base_nodes.loc[base_nodes["node_type"] == "protein", "node_id"].astype(str))
        )
    else:  # strict: exactly her parenthetical
        site_ids = set(l_sites)
        protein_ids = l_prots | kinases | phosphatases

    nodes_df = pd.DataFrame(
        [(n, "site") for n in sorted(site_ids)] + [(n, "protein") for n in sorted(protein_ids)],
        columns=["node_id", "node_type"],
    )
    nodes_df = _annotate(nodes_df, kinases, phosphatases)
    print(
        f"\n  NODE SET ({node_set}): {len(nodes_df):,} nodes "
        f"({len(site_ids):,} sites / {len(protein_ids):,} proteins)"
    )
    print(nodes_df["protein_role"].value_counts().to_string())

    edges_df = _merge_edges(edges_df, has_site_edges.assign(weight=np.nan, n_common=np.nan))

    print()
    print("=" * 72)
    print("STEP 3  shared edges, built against the COMPLETE node set")
    print("=" * 72)
    ptm = build_ptmsigdb_edges(ptmsigdb_path, allowed_site_ids=site_ids)
    edges_df = _merge_edges(edges_df, ptm.assign(weight=np.nan, n_common=np.nan))

    msig = build_msigdb_edges(msigdb_path, allowed_protein_ids=protein_ids)
    edges_df = _merge_edges(edges_df, msig.assign(weight=np.nan, n_common=np.nan))

    # One symbol convention for node ids: PhosphoSitePlus's gene symbol for a
    # protein, else the liver data's symbol for its UniProt accession. Without
    # this the STRING file and the project disagree on 261 symbols and nodes
    # move silently. See src/core/gene_symbols.py.
    symbol_aliases, symbol_ambiguous, _, symbol_stats = build_symbol_aliases(
        gene_map_path, string_aliases_path, kinase_substrate_path, liver_xlsx
    )
    print("  symbol normalization:")
    for key, value in symbol_stats.items():
        print(f"    {key}={value:,}")
    if symbol_ambiguous:
        print(f"    ambiguous, left unchanged: {sorted(symbol_ambiguous)}")

    ppi = build_ppi_edges(
        ppi_path=ppi_path,
        gene_map_path=gene_map_path,
        existing_protein_ids=protein_ids,
        min_confidence_score=ppi_min_confidence,
        symbol_aliases=symbol_aliases,
    )
    if "confidence_score" in ppi.columns:
        ppi = ppi.rename(columns={"confidence_score": "weight"})
    edges_df = _merge_edges(edges_df, ppi)

    # Computed either way so the with/without counts can both be reported;
    # merged only when asked, since coevolution is not in her edge list.
    ptmcode = build_ptmcode2_edges(
        ptmcode_path=ptmcode_path,
        gene_map_csv=gene_map_path,
        existing_site_ids=site_ids,
        chunksize=ptmcode_chunksize,
        symbol_aliases=symbol_aliases,
    )
    n_ptmcode2 = len(ptmcode)
    if include_ptmcode2:
        edges_df = _merge_edges(edges_df, ptmcode.assign(weight=np.nan, n_common=np.nan))
        print(f"  PTMcode2 INCLUDED: {n_ptmcode2:,} coevolution edges")
    else:
        print(f"  PTMcode2 EXCLUDED (not in her edge list): {n_ptmcode2:,} edges withheld")

    print()
    print("=" * 72)
    print("STEP 4  the one difference: co-phosphorylation, healthy vs cancer")
    print("=" * 72)
    same_peptide_dropped = 0
    for which in ("healthy", "cancer"):
        corr, dropped = _cophosphorylation_edges(
            phospho_df, which, min_identified, min_common, percentile
        )
        same_peptide_dropped += dropped
        edges_df = _merge_edges(edges_df, corr)
        print()

    print("=" * 72)
    print("STEP 5  restrict to declared nodes, write, verify")
    print("=" * 72)
    declared = set(nodes_df["node_id"].astype(str))
    before = len(edges_df)
    edges_df = edges_df.loc[
        edges_df["source"].astype(str).isin(declared)
        & edges_df["target"].astype(str).isin(declared)
    ].copy()
    print(f"  edges dropped for an undeclared endpoint: {before - len(edges_df):,}")

    referenced = set(edges_df["source"].astype(str)) | set(edges_df["target"].astype(str))
    print(f"  edge endpoints not declared as nodes: {len(referenced - declared):,}")

    edges_df = edges_df.drop_duplicates(subset=["source", "target", "relation"])
    write_nodes_csv_gz(nodes_df, out_nodes)
    write_edges_csv_gz(edges_df, out_edges)

    counts = edges_df["relation"].value_counts()
    n_labels, n_sites_labelled, n_kin5 = _label_stats(edges_df)
    shared = int(edges_df["relation"].isin(SHARED_RELATIONS).sum())
    heal = int(edges_df["relation"].isin(HEALTHY_ONLY).sum())
    canc = int(edges_df["relation"].isin(CANCER_ONLY).sum())

    print(f"\n  nodes: {len(nodes_df):,}  ->  {out_nodes}")
    print(f"  edges: {len(edges_df):,}  ->  {out_edges}")
    print("\n  per-relation counts:")
    print(counts.to_string())
    print(f"\n  kinase-site labels kept : {n_labels:,} on {n_sites_labelled:,} sites")
    print(f"  kinases with >= 5 labels: {n_kin5:,}")
    print(f"  same-peptide edges removed (both graphs): {same_peptide_dropped:,}")
    print(f"\n  HEALTHY graph: {shared + heal:,} edges ({shared:,} shared + {heal:,} co-phos)")
    print(f"  CANCER  graph: {shared + canc:,} edges ({shared:,} shared + {canc:,} co-phos)")

    return {
        "git_commit": _git_commit(),
        "node_set": node_set,
        "include_ptmcode2": include_ptmcode2,
        "expand_ppase_multisite": expand_ppase_multisite,
        "nodes": len(nodes_df),
        "sites": len(site_ids),
        "proteins": len(protein_ids),
        "edges": len(edges_df),
        "relations": {str(k): int(v) for k, v in counts.to_dict().items()},
        "ptmcode2_edges_available": n_ptmcode2,
        "same_peptide_edges_removed": same_peptide_dropped,
        "symbols_renamed": symbol_stats["symbols_renamed"],
        "symbols_ambiguous": symbol_stats["ambiguous"],
        "kinase_site_labels": n_labels,
        "sites_labelled": n_sites_labelled,
        "kinases_ge5_labels": n_kin5,
        "healthy_edges": shared + heal,
        "cancer_edges": shared + canc,
    }


def main() -> None:
    from src.core.config import (
        GENE_PROTEIN_MAP,
        KINASE_SUBSTRATE_FILE,
        MSIGDB_FILE,
        PPASE_FILE,
        PPI_FILE,
        PROCESSED_DIR,
        PTMCODE_FILE,
        PTMSIGDB_FILE,
        RAW_DIR,
        STRING_ALIASES_FILE,
    )

    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--liver-xlsx",
        type=Path,
        default=Path("data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx"),
    )
    ap.add_argument("--node-set", choices=("union", "strict"), default="union")
    ap.add_argument("--include-ptmcode2", action="store_true")
    ap.add_argument(
        "--expand-ppase-multisite",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="a DEPOD row naming several dephosphosites becomes one edge per site",
    )
    ap.add_argument("--out-nodes", type=Path, default=None)
    ap.add_argument("--out-edges", type=Path, default=None)
    ap.add_argument("--percentile", type=float, default=80.0)
    ap.add_argument("--no-audit", action="store_true", help="skip the data/processed read audit")
    args = ap.parse_args()

    suffix = args.node_set + ("_ptmcode2" if args.include_ptmcode2 else "")
    out_nodes = args.out_nodes or Path(f"outputs/rebuild_{suffix}_nodes.csv.gz")
    out_edges = args.out_edges or Path(f"outputs/rebuild_{suffix}_edges.csv.gz")

    audit = ReadAudit()
    if not args.no_audit:
        audit.install()

    stats = run(
        liver_xlsx=args.liver_xlsx,
        out_nodes=out_nodes,
        out_edges=out_edges,
        kinase_substrate_path=KINASE_SUBSTRATE_FILE,
        ppase_path=PPASE_FILE,
        ptmsigdb_path=PTMSIGDB_FILE,
        msigdb_path=MSIGDB_FILE,
        ppi_path=PPI_FILE,
        gene_map_path=GENE_PROTEIN_MAP,
        ptmcode_path=PTMCODE_FILE,
        string_aliases_path=STRING_ALIASES_FILE,
        node_set=args.node_set,
        include_ptmcode2=args.include_ptmcode2,
        expand_ppase_multisite=args.expand_ppase_multisite,
        percentile=args.percentile,
    )

    if not args.no_audit:
        report = audit.report(Path(RAW_DIR), Path(PROCESSED_DIR))
        print(report)
        stats["read_audit_clean"] = "OK:" in report

    meta = Path(f"outputs/rebuild_{suffix}_meta.json")
    meta.write_text(json.dumps(stats, indent=2), encoding="utf-8")
    print(f"\nwrote {meta}")


if __name__ == "__main__":
    main()
