"""Prepare the input table for Test 1, kinase activity inference with RoKAI.

Dr. Ayati asked for RoKAI Explorer run locally in R on the phosphorylation and
expression data. This module does the Python half: it turns the liver
phosphoproteomics sheet into the per-site quantification table RoKAI consumes,
and maps gene symbols onto the UniProt accessions RoKAI identifies sites by.

RoKAI identifies a site as (UniProt accession, residue, position). The liver
sheet carries gene symbols only, so the accession has to come from elsewhere.
PhosphoSitePlus is used as the mapping source because it already pairs every
substrate gene with its accession (SUB_GENE / SUB_ACC_ID) and every kinase gene
with its own (GENE / KIN_ACC_ID), and it is a source the project already has.
Coverage is reported rather than assumed, since liver-only proteins absent from
PhosphoSitePlus cannot be mapped this way.

Multi-site peptides are expanded, matching src/graph/rebuild_network.py, so the
site population here is the same one the graphs use.

    .venv312/Scripts/python -m src_prediction.runners.run_rokai_prep

Writes outputs_prediction/rokai/
    rokai_input.csv       Protein, Position, Residue, Quantification, Gene
    rokai_unmapped.csv    sites whose gene has no accession, for inspection
    rokai_prep_summary.txt
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from src.core.config import KINASE_SUBSTRATE_FILE
from src.graph.liver_network import PHOSPHO_SITE_RE
from src_prediction.core.config import PRED_OUTPUTS_DIR
from src_prediction.core.io_utils import write_text

LIVER_XLSX = Path("data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx")
OUT_DIR = PRED_OUTPUTS_DIR / "rokai"
MIN_IDENTIFIED = 6


def gene_to_uniprot(psp_path: str) -> dict[str, str]:
    """Gene symbol -> UniProt accession, from both sides of PhosphoSitePlus."""
    df = pd.read_csv(psp_path, sep="\t")
    df.columns = [c.strip() for c in df.columns]
    human = df.loc[df["KIN_ORGANISM"].astype(str).str.strip().str.lower() == "human"]
    out: dict[str, str] = {}
    for gene_col, acc_col, org_col in (
        ("SUB_GENE", "SUB_ACC_ID", "SUB_ORGANISM"),
        ("GENE", "KIN_ACC_ID", "KIN_ORGANISM"),
    ):
        sub = df.loc[df[org_col].astype(str).str.strip().str.lower() == "human"]
        for g, a in zip(sub[gene_col], sub[acc_col]):
            g = str(g).strip().upper()
            a = str(a).strip()
            if not g or g == "NAN" or not a or a == "nan":
                continue
            # keep the first accession seen; isoform suffixes stripped
            out.setdefault(g, a.split("-")[0])
    _ = human
    return out


def site_log2_fc(xlsx: Path, min_identified: int = MIN_IDENTIFIED) -> pd.DataFrame:
    """Per-site log2(mean tumour / mean control), multi-site peptides expanded."""
    df = pd.read_excel(xlsx, sheet_name="Phosphorylation", header=1)
    ctrl = [c for c in df.columns if "Control" in str(c)]
    samp = [c for c in df.columns if "Sample" in str(c)]
    if not ctrl or not samp:
        raise ValueError("could not find Control/Sample columns")

    cm = df[ctrl].apply(pd.to_numeric, errors="coerce")
    sm = df[samp].apply(pd.to_numeric, errors="coerce")
    enough = (cm.notna().sum(axis=1) >= 1) & (sm.notna().sum(axis=1) >= min_identified)

    c_mean = cm.mean(axis=1, skipna=True)
    s_mean = sm.mean(axis=1, skipna=True)
    valid = enough & (c_mean > 0) & (s_mean > 0)

    rows = []
    for i, (gene_raw, mod) in enumerate(
        zip(df["Gene Symbol"], df["Modifications in Master Proteins"])
    ):
        if not valid.iloc[i]:
            continue
        g = str(gene_raw).strip().upper()
        if not g or g == "NAN":
            continue
        lfc = float(np.log2(s_mean.iloc[i] / c_mean.iloc[i]))
        for res, pos in PHOSPHO_SITE_RE.findall(str(mod)):
            rows.append((g, res.upper(), int(pos), lfc))

    out = pd.DataFrame(rows, columns=["Gene", "Residue", "Position", "Quantification"])
    # a site seen in several peptides is averaged, as the graph builder does
    return (
        out.groupby(["Gene", "Residue", "Position"], as_index=False)["Quantification"]
        .mean()
        .sort_values(["Gene", "Position"])
        .reset_index(drop=True)
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--xlsx", type=Path, default=LIVER_XLSX)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = ap.parse_args()

    print("=== building per-site log2 fold change ===")
    sites = site_log2_fc(args.xlsx)
    print(f"  sites with usable quantification: {len(sites):,}")

    print("=== mapping gene symbols to UniProt via PhosphoSitePlus ===")
    mapping = gene_to_uniprot(KINASE_SUBSTRATE_FILE)
    print(f"  genes with an accession: {len(mapping):,}")

    sites["Protein"] = sites["Gene"].map(mapping)
    mapped = sites.loc[sites["Protein"].notna()].copy()
    unmapped = sites.loc[sites["Protein"].isna()].copy()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    mapped[["Protein", "Position", "Residue", "Quantification", "Gene"]].to_csv(
        args.out_dir / "rokai_input.csv", index=False
    )
    unmapped[["Gene", "Residue", "Position", "Quantification"]].to_csv(
        args.out_dir / "rokai_unmapped.csv", index=False
    )

    n_genes = sites["Gene"].nunique()
    n_genes_mapped = mapped["Gene"].nunique()
    lines = [
        "RoKAI input preparation (Test 1)",
        "=" * 60,
        "",
        f"sites with usable log2 fold change : {len(sites):,}",
        f"  mapped to a UniProt accession    : {len(mapped):,} ({len(mapped) / max(len(sites), 1):.1%})",
        f"  unmapped                         : {len(unmapped):,}",
        "",
        f"distinct genes                     : {n_genes:,}",
        f"  mapped                           : {n_genes_mapped:,} ({n_genes_mapped / max(n_genes, 1):.1%})",
        "",
        "Quantification is log2(mean tumour / mean control) per site, with",
        "multi-site peptides expanded and a site seen in several peptides averaged.",
        "Sites need at least one control and "
        f"{MIN_IDENTIFIED} tumour measurements, and strictly positive means.",
        "",
        "The accession mapping comes from PhosphoSitePlus, so a liver-detected",
        "protein that PhosphoSitePlus does not mention cannot be mapped. Those",
        "sites are listed in rokai_unmapped.csv. If RoKAI needs them, the",
        "mapping has to come from a UniProt ID-mapping file instead, which the",
        "project does not currently hold.",
        "",
        "NOT YET VERIFIED: RoKAI's exact expected column names. This writes",
        "Protein/Position/Residue/Quantification, which matches the published",
        "RoKAI site format, but the column header spelling should be checked",
        "against the installed package's own documentation before the R step",
        "is run, since the package could not be installed in this session.",
    ]
    text = "\n".join(lines)
    write_text(text, args.out_dir / "rokai_prep_summary.txt")
    print()
    print(text)


if __name__ == "__main__":
    main()
