"""Compare the sample labels of the CoPheeMap phosphosite, protein and RNA-seq tables.

    .venv312/Scripts/python -m thesis.analysis.copheemap_sample_labels

Reads only the header line of each extracted table. A sample column is one whose
name is a number, with an optional P or T prefix in the RNA-seq tables.

Writes thesis/analysis/out/copheemap_sample_labels.txt.
"""

from __future__ import annotations

import re
from pathlib import Path

DIR = Path("data/processed/copheemap/extracted/copheemap_hcc")
OUT = Path("thesis/analysis/out/copheemap_sample_labels.txt")
TABLES = {
    "phosphosite": "HCC_phospho_site_abundance_log2_reference_intensity_normalized_{}.txt",
    "protein": "HCC_proteomics_gene_abundance_log2_reference_intensity_normalized_{}.txt",
    "RNA-seq": "HCC_RNAseq_gene_RSEM_coding_UQ_log2_{}.txt",
}
SAMPLE = re.compile(r"^[PT]?(\d+)$")


def labels(name: str, condition: str) -> list[int]:
    with open(DIR / TABLES[name].format(condition), encoding="utf-8") as f:
        header = f.readline().rstrip("\r\n").split("\t")
    return [int(m.group(1)) for c in header if (m := SAMPLE.match(c.strip('"')))]


def main() -> None:
    lab = {n: {c: labels(n, c) for c in ("Normal", "Tumor")} for n in TABLES}
    lines = ["CoPheeMap sample labels, from the table headers", ""]
    for n, d in lab.items():
        norm, tum = d["Normal"], d["Tumor"]
        diff = [a - b for a, b in zip(norm, tum)]
        lines.append(
            f"{n}: {len(norm)} normal, {len(tum)} tumor; labels shared between conditions "
            f"{len(set(norm) & set(tum))}; normal minus tumor label at the same position: "
            f"+1 in {diff.count(1)}, -1 in {diff.count(-1)}, other {len(diff) - diff.count(1) - diff.count(-1)}"
        )
    lines.append("")
    for c in ("Normal", "Tumor"):
        rna, ph, pr = (set(lab[n][c]) for n in ("RNA-seq", "phosphosite", "protein"))
        lines.append(
            f"{c}: phosphosite and protein labels identical {ph == pr}; "
            f"RNA-seq labels among them {len(rna & ph)} of {len(rna)}; "
            f"phosphosite labels without RNA-seq {len(ph - rna)}"
        )
    text = "\n".join(lines) + "\n"
    OUT.write_text(text, encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
