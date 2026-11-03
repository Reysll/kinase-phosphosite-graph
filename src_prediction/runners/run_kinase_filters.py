"""Test 2: candidate-kinase filters, both options, for the advisor to choose.

Dr. Ayati asked to "filter for kinases actually expressed in the protein
expression data to avoid false positives". Taken literally that is barely
usable: the ProteinExpression sheet holds 444 proteins in total, so almost no
kinase survives. The natural alternative is to require that the kinase itself
was phospho-detected in the liver data, which is a far larger set.

Both filters are produced here and neither is applied. The choice is hers.

    .venv312/Scripts/python -m src_prediction.runners.run_kinase_filters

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
MIN_IDENTIFIED = 6
_ABUNDANCE_RE = re.compile(r"control|sample|tumou?r|case", re.I)


def _abundance_cols(df: pd.DataFrame) -> list[str]:
    return [c for c in df.columns if _ABUNDANCE_RE.search(str(c))]


def _genes(df: pd.DataFrame, col: str = "Gene Symbol") -> set[str]:
    return {g for g in (_clean_gene(v) for v in df[col]) if g}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--xlsx", type=Path, default=LIVER_XLSX)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = ap.parse_args()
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
