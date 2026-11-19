"""Check src.graph.blockwise_corr against the edges the current builder wrote.

    .venv312/Scripts/python -m scripts.copheemap.verify_blockwise_corr

Rebuilds the healthy and cancer correlation edges from the old liver workbook
at the 80th percentile with the blockwise module, applies the same
same-peptide filter the builder applies, and compares them with the
site_corr_* edges of outputs/rebuild_union_edges.csv.gz: the same ordered
pairs, the same relation names (and so the same signs), weights within 1e-6
and the same n_common. Opens the workbook read-only and records its md5 before
and after. Reads the edge file, and writes what it prints to
thesis/analysis/out/verify_blockwise_corr.txt. Exits non-zero on any mismatch or
if the workbook's md5 changes.
"""

from __future__ import annotations

import hashlib
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from src.graph.blockwise_corr import correlation_edges
from src.graph.liver_network import _find_control_sample_columns
from src.graph.rebuild_network import _drop_same_peptide_edges, _expanded_abundance_matrix

XLSX = Path("data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx")
EDGES = Path("outputs/rebuild_union_edges.csv.gz")
NODES = Path("outputs/rebuild_union_nodes.csv.gz")
OUT = Path("thesis/analysis/out/verify_blockwise_corr.txt")
TOL = 1e-6


def md5(path: Path) -> str:
    return hashlib.md5(path.read_bytes()).hexdigest()


def main() -> int:
    md5_before = md5(XLSX)
    ph = pd.read_excel(XLSX, sheet_name="Phosphorylation", header=1)
    ctrl, tumour = _find_control_sample_columns(list(ph.columns))
    old = pd.read_csv(EDGES)
    declared = set(pd.read_csv(NODES, usecols=["node_id"])["node_id"].astype(str))

    ok = True
    report = [f"workbook md5 before: {md5_before}"]
    for cols, pos, neg in (
        (ctrl, "site_corr_ctrl_pos", "site_corr_ctrl_neg"),
        (tumour, "site_corr_cancer_pos", "site_corr_cancer_neg"),
    ):
        t0 = time.time()
        mat, prov = _expanded_abundance_matrix(ph, cols, 6)
        new = correlation_edges(mat, pos, neg, min_common=6, percentile=80.0, label=pos[:-4])
        new, dropped = _drop_same_peptide_edges(new, prov)
        new = new.loc[new["source"].isin(declared) & new["target"].isin(declared)]
        ref = old.loc[old["relation"].isin([pos, neg])]

        key = ["source", "target", "relation"]
        merged = new.merge(ref, on=key, how="outer", suffixes=("_new", "_old"), indicator=True)
        only_new = int((merged["_merge"] == "left_only").sum())
        only_old = int((merged["_merge"] == "right_only").sum())
        both = merged.loc[merged["_merge"] == "both"]
        dw = np.abs(both["weight_new"] - both["weight_old"]).max()
        dc = int((both["n_common_new"] != both["n_common_old"]).sum())
        # the same pair under the other orientation would show up as one of each
        flipped = len(
            new.merge(ref.rename(columns={"source": "target", "target": "source"}), on=key)
        )
        line = (
            f"{pos[:-4]}: new {len(new):,}  old {len(ref):,}  matched {len(both):,}  "
            f"only new {only_new}  only old {only_old}  reversed pairs {flipped}  "
            f"max |dw| {dw:.2e}  n_common differs {dc}  same-peptide dropped {dropped}  "
            f"({time.time() - t0:.0f} s)"
        )
        print(line)
        report.append(line)
        if only_new or only_old or dw > TOL or dc:
            ok = False
    md5_after = md5(XLSX)
    report.append(f"workbook md5 after:  {md5_after}")
    ok = ok and md5_after == md5_before
    verdict = "MATCH" if ok else "MISMATCH"
    print(report[0], report[-1], verdict, sep=chr(10))
    OUT.write_text("\n".join(report + [verdict]) + "\n", encoding="utf-8")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
