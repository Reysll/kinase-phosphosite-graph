"""Convert the liver data into RokaiXplorer's input format (Test 1).

Dr. Ayati asked for RokaiXplorer, github.com/serhan-yilmaz/RokaiXplorer, run
locally in R. Its tutorial specifies three CSV inputs:

  phosphoproteomics   columns: Protein, Position, then one column per sample.
                      Protein is the UniProt ID. Position is the position of
                      the phosphosite on the protein. Values are per-sample
                      intensities.
  protein expression  columns: Protein, then one column per sample. Optional.
  sample metadata     first column holds the name of the group specifier, then
                      one column per sample. The first row is "Group" and
                      carries the Case/Control status. Further rows are
                      optional extra groupings.

So it wants per-sample INTENSITIES and does the differential analysis itself.
It does not want fold changes.

Two things found in the data that matter here:

  1. Both sheets already carry UniProt accessions, "Protein Accession" in the
     Phosphorylation sheet and "Accession" in ProteinExpression, and 100% of
     them match the UniProt accession pattern. No gene-symbol mapping is
     needed and coverage is essentially complete.

  2. The two sheets do NOT share sample labels. Phosphorylation uses fractions
     F1 to F48 and ProteinExpression uses F26 to F61, overlapping in only 4
     labels per group, which is coincidence rather than correspondence. The
     two assays therefore cannot be paired sample by sample from the file
     alone, so each gets its own metadata file and the combined phospho plus
     expression mode needs the correspondence from whoever generated the data.

Run:
    .venv312/Scripts/python -m src_prediction.runners.run_rokai_prep

Writes scripts/rokai/data/
    phospho.csv            Protein, Position, <36 sample columns>
    phospho_metadata.csv   Group row, Case/Control per phospho sample
    protein.csv            Protein, <36 sample columns>
    protein_metadata.csv   Group row, Case/Control per protein sample
    site_residues.csv      Protein, Position, Residue, Gene  (traceability)
    mapping_report.txt

CoPheeMap (2026-11-05, Patch E): with --source copheemap the phospho input is
built from the 70%-filtered CoPheeMap tables instead of the workbook.

    .venv312/Scripts/python -m src_prediction.runners.run_rokai_prep --source copheemap

  Protein, Position  UniProt accession and canonical position from the
                     sequence-window mapping (map_sites_uniprot.py); the 64
                     unmapped rows are dropped, and rows that land on the same
                     (accession, position) are averaged in intensity space
  samples            165 Control_<id> (Normal) and 165 Case_<id> (Tumor)
  values             2^x. CoPheeMap is log2 and RokaiXplorer applies log2
                     itself (server_process_data_bysample.R), so the app sees
                     the original log2 values again

No protein expression file is written: the run is phospho only, unpaired.
Writes scripts/rokai/data_v3/ phospho.csv, phospho_metadata.csv,
site_residues.csv and mapping_report.txt.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd

from src.graph.liver_network import PHOSPHO_SITE_RE
from src_prediction.core.io_utils import write_text

LIVER_XLSX = Path("data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx")
OUT_DIR = Path("scripts/rokai/data")
COPHEEMAP_FILTERED = Path("data/processed/copheemap/filtered")
COPHEEMAP_OUT = Path("scripts/rokai/data_v3")

# a UniProt accession, either the 6-character or the 10-character form
_UNIPROT_RE = re.compile(
    r"^[OPQ][0-9][A-Z0-9]{3}[0-9]$|^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}$"
)
_FRACTION_RE = re.compile(r"F(\d+)")


def _clean_accession(value) -> str:
    """First accession of a cell, isoform suffix stripped, if it is UniProt."""
    if value is None:
        return ""
    v = str(value).strip()
    if not v or v.lower() == "nan":
        return ""
    v = v.split(";")[0].split("-")[0].strip()
    return v if _UNIPROT_RE.match(v) else ""


def _sample_columns(columns) -> tuple[list[str], list[str]]:
    ctrl = [c for c in columns if "Control" in str(c)]
    tumour = [c for c in columns if "Sample" in str(c)]
    return ctrl, tumour


def _pretty(col: str, group: str, i: int) -> str:
    """Readable, stable sample name that keeps the original fraction id."""
    m = _FRACTION_RE.search(str(col))
    frac = m.group(1) if m else str(i)
    return f"{group}_F{frac}"


def _metadata_frame(ctrl_names: list[str], tumour_names: list[str]) -> pd.DataFrame:
    """RokaiXplorer metadata: first column is the specifier name, first row Group."""
    row = {"RowName": "Group"}
    for n in ctrl_names:
        row[n] = "Control"
    for n in tumour_names:
        row[n] = "Case"
    return pd.DataFrame([row])


def build_phospho(xlsx: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    df = pd.read_excel(xlsx, sheet_name="Phosphorylation", header=1)
    ctrl, tumour = _sample_columns(df.columns)
    ctrl_names = [_pretty(c, "Control", i) for i, c in enumerate(ctrl)]
    tumour_names = [_pretty(c, "Case", i) for i, c in enumerate(tumour)]

    vals = df[ctrl + tumour].apply(pd.to_numeric, errors="coerce")
    vals.columns = ctrl_names + tumour_names

    rows = []
    residues = []
    stats = {"rows": len(df), "no_accession": 0, "no_site": 0, "expanded": 0}
    for i in range(len(df)):
        acc = _clean_accession(df["Protein Accession"].iloc[i])
        if not acc:
            stats["no_accession"] += 1
            continue
        hits = PHOSPHO_SITE_RE.findall(str(df["Modifications in Master Proteins"].iloc[i]))
        if not hits:
            stats["no_site"] += 1
            continue
        if len(hits) > 1:
            stats["expanded"] += 1
        gene = str(df["Gene Symbol"].iloc[i]).strip()
        for res, pos in hits:
            rows.append((acc, int(pos), *vals.iloc[i].tolist()))
            residues.append((acc, int(pos), res.upper(), gene))

    phospho = pd.DataFrame(rows, columns=["Protein", "Position", *vals.columns])
    # a site seen in several peptides is averaged, matching the graph builder
    before = len(phospho)
    phospho = phospho.groupby(["Protein", "Position"], as_index=False).mean()
    stats["rows_emitted"] = before
    stats["sites"] = len(phospho)
    stats["collapsed"] = before - len(phospho)

    residues_df = (
        pd.DataFrame(residues, columns=["Protein", "Position", "Residue", "Gene"])
        .drop_duplicates()
        .sort_values(["Protein", "Position"])
    )
    meta = _metadata_frame(ctrl_names, tumour_names)
    return phospho, meta, residues_df, stats


def build_protein(xlsx: Path) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    df = pd.read_excel(xlsx, sheet_name="ProteinExpression", header=1)
    ctrl, tumour = _sample_columns(df.columns)
    ctrl_names = [_pretty(c, "Control", i) for i, c in enumerate(ctrl)]
    tumour_names = [_pretty(c, "Case", i) for i, c in enumerate(tumour)]

    vals = df[ctrl + tumour].apply(pd.to_numeric, errors="coerce")
    vals.columns = ctrl_names + tumour_names

    acc = df["Accession"].map(_clean_accession)
    keep = acc != ""
    out = pd.concat([acc.loc[keep].rename("Protein"), vals.loc[keep]], axis=1)
    before = len(out)
    out = out.groupby("Protein", as_index=False).mean()
    stats = {
        "rows": len(df),
        "no_accession": int((~keep).sum()),
        "rows_emitted": before,
        "proteins": len(out),
    }
    meta = _metadata_frame(ctrl_names, tumour_names)
    return out, meta, stats


def _copheemap(filtered: Path, out_dir: Path) -> None:
    """RokaiXplorer phospho input from the filtered CoPheeMap tables."""
    sites = pd.read_csv(filtered / "phospho_sites_uniprot.tsv.gz", sep="\t")
    normal = pd.read_csv(filtered / "phospho_Normal.tsv.gz", sep="\t", index_col=0)
    tumour = pd.read_csv(filtered / "phospho_Tumor.tsv.gz", sep="\t", index_col=0)
    normal.columns = [f"Control_{c}" for c in normal.columns]
    tumour.columns = [f"Case_{c}" for c in tumour.columns]
    vals = 2.0 ** pd.concat([normal, tumour], axis=1)

    mapped = sites.loc[sites["method"] != "unmapped"].set_index("row_id")
    keys = mapped[["accession", "uniprot_pos"]].rename(
        columns={"accession": "Protein", "uniprot_pos": "Position"}
    )
    keys["Position"] = keys["Position"].astype(int)
    phospho = keys.join(vals, how="inner")
    rows_emitted = len(phospho)
    phospho = phospho.groupby(["Protein", "Position"], as_index=False).mean()

    residues = (
        mapped.rename(
            columns={
                "accession": "Protein",
                "uniprot_pos": "Position",
                "residue": "Residue",
                "symbol": "Gene",
            }
        )[["Protein", "Position", "Residue", "Gene"]]
        .astype({"Position": int})
        .drop_duplicates()
        .sort_values(["Protein", "Position"])
    )
    meta = _metadata_frame(list(normal.columns), list(tumour.columns))

    out_dir.mkdir(parents=True, exist_ok=True)
    phospho.to_csv(out_dir / "phospho.csv", index=False, float_format="%.7g")
    meta.to_csv(out_dir / "phospho_metadata.csv", index=False)
    residues.to_csv(out_dir / "site_residues.csv", index=False)

    measured = phospho.drop(columns=["Protein", "Position"]).notna()
    lines = [
        "RokaiXplorer input preparation, CoPheeMap HCC (Patch E)",
        "=" * 68,
        "",
        f"source                               : {filtered}",
        f"phospho rows after the 70% filter    : {len(sites):,}",
        f"  dropped, no UniProt position       : {int((sites['method'] == 'unmapped').sum()):,}",
        f"  mapped by sequence window          : {int((sites['method'] == 'window').sum()):,}",
        f"  mapped by position only            : {int((sites['method'] == 'position').sum()):,}",
        f"site rows emitted                    : {rows_emitted:,}",
        f"distinct (accession, position) sites : {len(phospho):,}",
        f"  rows averaged into another         : {rows_emitted - len(phospho):,}",
        f"distinct proteins                    : {phospho['Protein'].nunique():,}",
        f"Control (Normal) columns             : {len(normal.columns)}",
        f"Case (Tumor) columns                 : {len(tumour.columns)}",
        f"measured cells                       : {int(measured.values.sum()):,} of {measured.size:,}",
        "",
        "Values are 2^x of the CoPheeMap log2 intensities, written to 7",
        "significant digits (log2 error under 1e-6). RokaiXplorer takes log2",
        "itself, so it works on the original values. Duplicates are averaged",
        "in intensity space, as the workbook conversion does.",
        "",
        "Phospho only. No expression file and no patient pairing, so the app",
        "compares the 165 Normal and 165 Tumor samples as two groups.",
        "",
        "FILES WRITTEN",
        "  phospho.csv           Protein, Position, 165 Control_* and 165 Case_* columns",
        "  phospho_metadata.csv  Group row, Control/Case per sample",
        "  site_residues.csv     Protein, Position, Residue, Gene (not an input)",
    ]
    text = "\n".join(lines)
    write_text(text, out_dir / "mapping_report.txt")
    print(text)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", choices=("liver", "copheemap"), default="liver")
    ap.add_argument("--xlsx", type=Path, default=LIVER_XLSX)
    ap.add_argument("--filtered", type=Path, default=COPHEEMAP_FILTERED)
    ap.add_argument("--out-dir", type=Path, default=None)
    args = ap.parse_args()
    if args.source == "copheemap":
        _copheemap(args.filtered, args.out_dir or COPHEEMAP_OUT)
        return
    args.out_dir = args.out_dir or OUT_DIR
    args.out_dir.mkdir(parents=True, exist_ok=True)

    print("=== phosphoproteomics ===")
    phospho, ph_meta, residues, ph_stats = build_phospho(args.xlsx)
    print(f"  sites: {ph_stats['sites']:,}")
    phospho.to_csv(args.out_dir / "phospho.csv", index=False)
    ph_meta.to_csv(args.out_dir / "phospho_metadata.csv", index=False)
    residues.to_csv(args.out_dir / "site_residues.csv", index=False)

    print("=== protein expression ===")
    protein, pr_meta, pr_stats = build_protein(args.xlsx)
    print(f"  proteins: {pr_stats['proteins']:,}")
    protein.to_csv(args.out_dir / "protein.csv", index=False)
    pr_meta.to_csv(args.out_dir / "protein_metadata.csv", index=False)

    ph_frac = {m.group(1) for c in phospho.columns for m in [_FRACTION_RE.search(c)] if m}
    pr_frac = {m.group(1) for c in protein.columns for m in [_FRACTION_RE.search(c)] if m}

    lines = [
        "RokaiXplorer input preparation (Test 1)",
        "=" * 68,
        "",
        "IDENTIFIERS",
        "  RokaiXplorer identifies a phosphosite by (UniProt accession, position).",
        "  Both liver sheets already carry accessions, so no gene-symbol mapping",
        "  is involved and coverage is essentially complete:",
        f"    phospho rows                      : {ph_stats['rows']:,}",
        f"      rejected, no UniProt accession  : {ph_stats['no_accession']:,}",
        f"      rejected, no parseable site     : {ph_stats['no_site']:,}",
        f"      site rows emitted               : {ph_stats['rows_emitted']:,}",
        f"      distinct sites after averaging  : {ph_stats['sites']:,}",
        f"        (collapsed duplicates: {ph_stats['collapsed']:,})",
        f"    protein rows                      : {pr_stats['rows']:,}",
        f"      rejected, no UniProt accession  : {pr_stats['no_accession']:,}",
        f"      distinct proteins               : {pr_stats['proteins']:,}",
        "",
        "  An earlier version of this script mapped gene symbols onto accessions",
        "  through PhosphoSitePlus and reported only 48.4% coverage. That was an",
        "  artifact of the detour; the accessions were in the file all along.",
        "",
        "MULTI-SITE PEPTIDES",
        f"  {ph_stats['expanded']:,} peptide rows carry more than one phosphosite. Each site gets",
        "  that peptide's intensities, so such sites share one measurement. This",
        "  matches how the graphs are built, but it means RokaiXplorer cannot",
        "  distinguish those sites from one another.",
        "",
        "SAMPLE CORRESPONDENCE: UNRESOLVED",
        f"  phospho fractions : {len(ph_frac)} labels, {min(ph_frac, key=int)} to {max(ph_frac, key=int)}",
        f"  protein fractions : {len(pr_frac)} labels, {min(pr_frac, key=int)} to {max(pr_frac, key=int)}",
        f"  shared labels     : {len(ph_frac & pr_frac)}",
        "  The two assays use different fraction numbering, so a phospho sample",
        "  cannot be matched to a protein sample from the file alone. Each input",
        "  therefore has its own metadata file. Running RokaiXplorer with both",
        "  phospho and expression data together needs the sample correspondence",
        "  from whoever produced the dataset. Until then, use phospho.csv with",
        "  phospho_metadata.csv alone.",
        "",
        "FILES WRITTEN",
        "  phospho.csv           Protein, Position, 18 Control_* and 18 Case_* columns",
        "  phospho_metadata.csv  Group row, Control/Case per phospho sample",
        "  protein.csv           Protein, 18 Control_* and 18 Case_* columns",
        "  protein_metadata.csv  Group row, Control/Case per protein sample",
        "  site_residues.csv     Protein, Position, Residue, Gene (not an input;",
        "                        kept because RokaiXplorer takes position only)",
    ]
    text = "\n".join(lines)
    write_text(text, args.out_dir / "mapping_report.txt")
    print()
    print(text)


if __name__ == "__main__":
    main()
