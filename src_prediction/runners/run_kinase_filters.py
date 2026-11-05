"""Test 2: candidate-kinase filters, both options, for the advisor to choose.

Dr. Ayati asked to "filter for kinases actually expressed in the protein
expression data to avoid false positives". Taken literally that is barely
usable: the ProteinExpression sheet holds 444 proteins in total, so almost no
kinase survives. The natural alternative is to require that the kinase itself
was phospho-detected in the liver data, which is a far larger set.

Both filters are produced here and neither is applied. The choice is hers.

    .venv312/Scripts/python -m src_prediction.runners.run_kinase_filters

CoPheeMap (2026-11-05): with --source copheemap the two flags are read from
the CoPheeMap graph's node table instead of the workbook, and the filter in
force is protein expression OR phospho detection. It labels results only; no
ranking is restricted by it.

    .venv312/Scripts/python -m src_prediction.runners.run_kinase_filters --source copheemap

writes outputs_v3/kinase_filters/ with the same files and columns plus
protein_or_phospho.

Writes outputs_prediction/kinase_filters/
    kinases_all.csv                  every candidate kinase, with both flags
    kinases_protein_expressed.csv    filter A
    kinases_phospho_detected.csv     filter B
    kinase_filters_report.txt
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd

from src.core.config import KINASE_SUBSTRATE_FILE
from src.graph.liver_network import PHOSPHO_SITE_RE
from src.graph.rebuild_network import _clean_gene, all_kinases
from src_prediction.core.config import PRED_OUTPUTS_DIR
from src_prediction.core.io_utils import write_text

LIVER_XLSX = Path("data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx")
OUT_DIR = PRED_OUTPUTS_DIR / "kinase_filters"
COPHEEMAP_NODES = Path("outputs_v3/graph/copheemap_nodes.csv.gz")
COPHEEMAP_OUT = Path("outputs_v3/kinase_filters")
MIN_IDENTIFIED = 6
_ABUNDANCE_RE = re.compile(r"control|sample|tumou?r|case", re.I)


def _abundance_cols(df: pd.DataFrame) -> list[str]:
    return [c for c in df.columns if _ABUNDANCE_RE.search(str(c))]


def _genes(df: pd.DataFrame, col: str = "Gene Symbol") -> set[str]:
    return {g for g in (_clean_gene(v) for v in df[col]) if g}


def _copheemap(nodes_path: Path, out_dir: Path) -> None:
    """Test 2 on the CoPheeMap graph: protein expression OR phospho detection.

    Read from the node table so the symbols are exactly the graph's. A kinase
    is in the protein expression data when its node is `measured` (a row of the
    70%-filtered protein table) and phospho-detected when it has at least one
    measured site (`has_measured_site`). The coverage filter is already
    applied, so both protein columns hold the same flag; both are kept so
    test3_candidates.py reads the file unchanged.
    """
    kinases = sorted(k.split(":", 1)[1] for k in all_kinases(KINASE_SUBSTRATE_FILE))
    nodes = pd.read_csv(nodes_path).set_index("node_id")
    rows = []
    for k in kinases:
        nid = f"PROTEIN:{k}"
        prot = bool(nid in nodes.index and nodes.at[nid, "measured"] == 1)
        phos = bool(nid in nodes.index and nodes.at[nid, "has_measured_site"] == 1)
        rows.append(
            {
                "kinase": k,
                "node_id": nid,
                "in_protein_expression": prot,
                "in_protein_expression_filtered": prot,
                "phospho_detected": phos,
                "protein_or_phospho": prot or phos,
            }
        )
    allk = pd.DataFrame(rows)
    out_dir.mkdir(parents=True, exist_ok=True)
    allk.to_csv(out_dir / "kinases_all.csv", index=False)
    allk.loc[allk["in_protein_expression"]].to_csv(
        out_dir / "kinases_protein_expressed.csv", index=False
    )
    allk.loc[allk["phospho_detected"]].to_csv(out_dir / "kinases_phospho_detected.csv", index=False)
    keep = allk.loc[allk["protein_or_phospho"]]
    keep.to_csv(out_dir / "kinases_protein_or_phospho.csv", index=False)

    n = len(allk)
    prot, phos = allk["in_protein_expression"], allk["phospho_detected"]
    lines = [
        "Test 2: candidate-kinase filter, CoPheeMap HCC",
        "=" * 64,
        "",
        f"graph node table : {nodes_path}",
        f"candidate kinases (all human kinases in PhosphoSitePlus): {n:,}",
        "",
        f"in protein expression (70% pooled coverage) : {int(prot.sum()):,}",
        f"phospho-detected (>= 1 measured site)       : {int(phos.sum()):,}",
        f"both                                        : {int((prot & phos).sum()):,}",
        f"PROTEIN OR PHOSPHO (the filter in force)    : {len(keep):,} of {n:,}"
        f"  ({len(keep) / n:.1%})",
        "",
        "RNA-seq is not used. The filter labels results only: no ranking is",
        "restricted by it.",
        "",
        f"members ({len(keep)}):",
    ]
    names = keep["kinase"].tolist()
    for i in range(0, len(names), 10):
        lines.append("  " + ", ".join(names[i : i + 10]))
    text = "\n".join(lines)
    write_text(text, out_dir / "kinase_filters_report.txt")
    print(text)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", choices=("liver", "copheemap"), default="liver")
    ap.add_argument("--xlsx", type=Path, default=LIVER_XLSX)
    ap.add_argument("--nodes", type=Path, default=COPHEEMAP_NODES)
    ap.add_argument("--out-dir", type=Path, default=None)
    args = ap.parse_args()
    if args.source == "copheemap":
        _copheemap(args.nodes, args.out_dir or COPHEEMAP_OUT)
        return
    args.out_dir = args.out_dir or OUT_DIR
    args.out_dir.mkdir(parents=True, exist_ok=True)

    kinases = {k.split(":", 1)[1] for k in all_kinases(KINASE_SUBSTRATE_FILE)}

    prot = pd.read_excel(args.xlsx, sheet_name="ProteinExpression", header=1)
    ph = pd.read_excel(args.xlsx, sheet_name="Phosphorylation", header=1)

    prot_all = _genes(prot)
    prot_cols = _abundance_cols(prot)
    prot_pass = _genes(prot.loc[prot[prot_cols].notna().sum(axis=1) >= MIN_IDENTIFIED])

    # phospho-detected: the kinase carries at least one parseable phosphosite
    ph_cols = _abundance_cols(ph)
    ph_keep = ph.loc[ph[ph_cols].notna().sum(axis=1) >= MIN_IDENTIFIED]
    ph_detected: set[str] = set()
    for gene_raw, mod in zip(ph_keep["Gene Symbol"], ph_keep["Modifications in Master Proteins"]):
        g = _clean_gene(gene_raw)
        if g and PHOSPHO_SITE_RE.findall(str(mod)):
            ph_detected.add(g)

    rows = []
    for k in sorted(kinases):
        rows.append(
            {
                "kinase": k,
                "node_id": f"PROTEIN:{k}",
                "in_protein_expression": k in prot_all,
                "in_protein_expression_filtered": k in prot_pass,
                "phospho_detected": k in ph_detected,
            }
        )
    allk = pd.DataFrame(rows)
    allk.to_csv(args.out_dir / "kinases_all.csv", index=False)

    fa = allk.loc[allk["in_protein_expression"]]
    fa_f = allk.loc[allk["in_protein_expression_filtered"]]
    fb = allk.loc[allk["phospho_detected"]]
    fa.to_csv(args.out_dir / "kinases_protein_expressed.csv", index=False)
    fb.to_csv(args.out_dir / "kinases_phospho_detected.csv", index=False)

    both = allk.loc[allk["in_protein_expression"] & allk["phospho_detected"]]
    lines = [
        "Test 2: candidate-kinase filters, both options",
        "=" * 64,
        "",
        f"candidate kinases (all human kinases in PhosphoSitePlus): {len(allk):,}",
        "",
        "FILTER A, her wording: present in the protein expression data",
        f"  unfiltered sheet (444 proteins)      : {len(fa):,} of {len(allk):,}"
        f"  ({len(fa) / len(allk):.1%})",
        f"  after min_identified={MIN_IDENTIFIED}             : {len(fa_f):,} of {len(allk):,}"
        f"  ({len(fa_f) / len(allk):.1%})",
        "",
        "FILTER B, alternative: the kinase is itself phospho-detected",
        f"  after min_identified={MIN_IDENTIFIED}             : {len(fb):,} of {len(allk):,}"
        f"  ({len(fb) / len(allk):.1%})",
        "",
        f"in BOTH A (unfiltered) and B            : {len(both):,}",
        "",
        "Filter A as written leaves too few kinases to rank: the whole",
        "ProteinExpression sheet is 444 proteins, and only 96 of its rows pass",
        f"the {MIN_IDENTIFIED}-sample identification filter, which is also why protein",
        "co-expression edges were disabled in this project long ago. Applying it",
        "would reduce the candidate set below the point where a ranking is",
        "meaningful. Filter B keeps a usable set and still excludes kinases with",
        "no evidence of being present in liver tissue.",
        "",
        "Neither filter has been applied to any run. Both lists are written so",
        "the choice can be made deliberately.",
        "",
        f"FILTER A members ({len(fa)}):",
        "  " + ", ".join(fa["kinase"].tolist()),
        "",
        f"FILTER A after the identification filter ({len(fa_f)}):",
        "  " + (", ".join(fa_f["kinase"].tolist()) or "none"),
        "",
        f"FILTER B members ({len(fb)}):",
    ]
    names = fb["kinase"].tolist()
    for i in range(0, len(names), 10):
        lines.append("  " + ", ".join(names[i : i + 10]))

    text = "\n".join(lines)
    write_text(text, args.out_dir / "kinase_filters_report.txt")
    print(text)


if __name__ == "__main__":
    main()
