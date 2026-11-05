"""Filter the CoPheeMap HCC tables by sample coverage.

    .venv312/Scripts/python -I scripts/copheemap/preprocess_copheemap.py
    .venv312/Scripts/python -I scripts/copheemap/preprocess_copheemap.py --mode tumor

Input is the extracted Zenodo archive 10.5281/zenodo.14553766
(copheemap_hcc.tar.gz, md5 6b67ac84db568b9fc6b77950d7f06a70): six
tab-separated tables, a Normal and a Tumor file for each of phospho, protein
and RNA-seq. Rows are features and columns are samples.

  phospho   57,919 sites, keyed ENSG|ENSP|<residue><position>|<flank>|<n>
  protein   11,175 genes, keyed by versioned Ensembl gene ID
  RNA-seq   17,734 / 17,733 genes, keyed by unversioned Ensembl gene ID

Phospho and protein carry 165 Normal and 165 Tumor samples, RNA-seq 159 of
each. Normal and Tumor sample labels never coincide, but column i of the
Normal file and column i of the Tumor file differ by exactly one in every
file (111/112, 114/113, P1014/T1013), which is the numbering of paired
samples from one patient. That pairing is read from the numbering and is not
stated by the files.

Values are log2 intensities. The phospho files also hold -inf in 510 cells,
which is read as not measured.

A row is kept when it is measured in at least --min-coverage of the samples.
--mode says which samples count:

  pooled   all Normal and Tumor samples together
  both     within Normal and within Tumor separately, passing in both
  tumor    Tumor samples only
  normal   Normal samples only

Every mode's row count is printed, whichever one is written, so the choice
between them stays visible. The written tables keep both conditions for the
rows that pass, with Tumor reindexed to the Normal row order. The default,
pooled, keeps 13,132 sites and 8,369 proteins; tumor reproduces the advisor's
counts of 13,130 and 8,370.

Each kept row is also mapped to the project's node identifiers, written as
<kind>_ids.tsv.gz: an Ensembl gene ID resolves to its STRING protein through
the Ensembl_gene aliases, and a STRING protein to its preferred name, which
gives PROTEIN:<SYMBOL> and, for phospho, SITE:<SYMBOL>-<residue><position>.
This is STRING's naming alone; the graph build applies the project's full
symbol resolver on top, so a handful of symbols may still change there.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

RAW = Path("data/processed/copheemap/extracted/copheemap_hcc")
OUT = Path("data/processed/copheemap/filtered")
STRING_INFO = Path("data/raw/9606.protein.info.v12.5.txt.gz")
STRING_ALIASES = Path("data/raw/9606.protein.aliases.v12.5.txt.gz")

FILES = {
    "phospho": "HCC_phospho_site_abundance_log2_reference_intensity_normalized_{}.txt",
    "protein": "HCC_proteomics_gene_abundance_log2_reference_intensity_normalized_{}.txt",
    "rna": "HCC_RNAseq_gene_RSEM_coding_UQ_log2_{}.txt",
}
MODES = ("pooled", "both", "tumor", "normal")


def read_table(path: Path) -> pd.DataFrame:
    t = pd.read_csv(path, sep="\t", index_col=0, low_memory=False)
    # each file ends its lines with a tab, which pandas reads as an empty column
    t = t.loc[:, [c for c in t.columns if not str(c).startswith("Unnamed")]]
    # the phospho files hold -inf (log2 of a zero intensity) in 510 cells; it is
    # treated as not measured, which changes no filter count
    return t.replace([np.inf, -np.inf], np.nan)


def load(raw: Path, kind: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    normal = read_table(raw / FILES[kind].format("Normal"))
    tumor = read_table(raw / FILES[kind].format("Tumor"))
    shared = normal.index.intersection(tumor.index)
    return normal.loc[shared], tumor.loc[shared]


def keep_mask(normal: pd.DataFrame, tumor: pd.DataFrame, mode: str, cov: float) -> pd.Series:
    n_ok = normal.notna().sum(axis=1)
    t_ok = tumor.notna().sum(axis=1)
    if mode == "pooled":
        return (n_ok + t_ok) >= cov * (normal.shape[1] + tumor.shape[1])
    if mode == "both":
        return (n_ok >= cov * normal.shape[1]) & (t_ok >= cov * tumor.shape[1])
    if mode == "tumor":
        return t_ok >= cov * tumor.shape[1]
    if mode == "normal":
        return n_ok >= cov * normal.shape[1]
    raise ValueError(mode)


def string_maps(info: Path, aliases: Path) -> tuple[dict, dict]:
    """ENSP to STRING preferred name, and unversioned ENSG to ENSP."""
    i = pd.read_csv(info, sep="\t", usecols=[0, 1])
    i.columns = ["string_id", "symbol"]
    ensp_symbol = dict(
        zip(
            i["string_id"].str.split(".", n=1).str[1],
            i["symbol"].astype(str).str.strip().str.upper(),
        )
    )
    a = pd.read_csv(aliases, sep="\t")
    a.columns = ["string_id", "alias", "source"]
    g = a.loc[a["source"] == "Ensembl_gene"]
    ensg_ensp = dict(zip(g["alias"], g["string_id"].str.split(".", n=1).str[1]))
    return ensp_symbol, ensg_ensp


def map_ids(kind: str, index: pd.Index, ensp_symbol: dict, ensg_ensp: dict) -> pd.DataFrame:
    """One row per kept feature, with its PROTEIN and, for phospho, SITE node."""
    if kind == "phospho":
        f = pd.Series(index, index=index).str.split("|", expand=True)
        ensp = f[1].str.split(".").str[0]
        out = pd.DataFrame(
            {
                "ensg": f[0].str.split(".").str[0],
                "ensp": ensp,
                "site": f[2],
                "flank": f[3],
                "n": f[4],
            },
            index=index,
        )
    else:
        ensg = pd.Series(index, index=index).str.split(".").str[0]
        out = pd.DataFrame({"ensg": ensg, "ensp": ensg.map(ensg_ensp)}, index=index)
    # A phospho row's ENSP is the isoform the site was measured on, which is
    # often not STRING's protein for that gene, so fall back to the gene.
    out["symbol"] = out["ensp"].map(ensp_symbol).fillna(out["ensg"].map(ensg_ensp).map(ensp_symbol))
    out["protein_node"] = "PROTEIN:" + out["symbol"]
    if kind == "phospho":
        out["site_node"] = "SITE:" + out["symbol"] + "-" + out["site"]
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw-dir", type=Path, default=RAW)
    ap.add_argument("--out-dir", type=Path, default=OUT)
    ap.add_argument("--min-coverage", type=float, default=0.70)
    ap.add_argument("--mode", choices=MODES, default="pooled")
    ap.add_argument("--string-info", type=Path, default=STRING_INFO)
    ap.add_argument("--string-aliases", type=Path, default=STRING_ALIASES)
    args = ap.parse_args()

    args.out_dir.mkdir(parents=True, exist_ok=True)
    ensp_symbol, ensg_ensp = string_maps(args.string_info, args.string_aliases)
    lines = [
        "CoPheeMap HCC coverage filter",
        "raw    : %s" % args.raw_dir,
        "rule   : measured in at least %.0f%% of the counted samples" % (100 * args.min_coverage),
        "written: mode %s" % args.mode,
        "",
        "%-8s %8s %8s %8s %8s %8s %8s %8s" % ("table", "rows", "Normal", "Tumor", *MODES),
    ]
    mapped = {}
    for kind in FILES:
        normal, tumor = load(args.raw_dir, kind)
        counts = {m: int(keep_mask(normal, tumor, m, args.min_coverage).sum()) for m in MODES}
        lines.append(
            "%-8s %8d %8d %8d %8d %8d %8d %8d"
            % (kind, len(normal), normal.shape[1], tumor.shape[1], *(counts[m] for m in MODES))
        )
        keep = keep_mask(normal, tumor, args.mode, args.min_coverage)
        normal.loc[keep].to_csv(args.out_dir / f"{kind}_Normal.tsv.gz", sep="\t")
        tumor.loc[keep].to_csv(args.out_dir / f"{kind}_Tumor.tsv.gz", sep="\t")
        ids = map_ids(kind, normal.index[keep], ensp_symbol, ensg_ensp)
        ids.to_csv(args.out_dir / f"{kind}_ids.tsv.gz", sep="\t", index_label="row_id")
        mapped[kind] = (len(ids), int(ids["symbol"].notna().sum()))

    lines += ["", "identifier mapping, %s rows" % args.mode]
    for kind, (n, ok) in mapped.items():
        lines.append("  %-8s %6d of %6d rows map to a STRING symbol" % (kind, ok, n))
    report = "\n".join(lines) + "\n"
    (args.out_dir / "coverage_report.txt").write_text(report, encoding="utf-8")
    print(report)
    print("wrote %s" % args.out_dir)


if __name__ == "__main__":
    main()
