"""Kinase Library motif percentiles for every site with a window (patch G).

    C:/Users/chavy/kinlib/venv/Scripts/python -I scripts/copheemap/kinlib_score_v4.py

Same scoring as scripts/copheemap/kinlib_score.py (kinase-library 1.8.0, own
venv; Ser/Thr sites against Ser/Thr matrices, Tyr sites against Tyr matrices
including non-canonical ones; matrix names to genes by TYPE and MATRIX_NAME
in kinome_information.tsv), on outputs_v4/kinlib/site_windows.tsv: the
measured sites and every other PhosphoSitePlus site of the graph, so the
classifier's training pairs have the feature too. One column per our kinase
node id (all 435 candidates that have a matrix).

Kinase Library matrices come from positional scanning peptide libraries
(Johnson et al. 2023, Nature 613:759-766; Yaron-Barir et al. 2024, Nature
629:1174-1181), not from PhosphoSitePlus, and the percentile is against the
package's own reference phosphoproteome, so no PSP label enters the feature.

Writes outputs_v4/kinlib/motif_percentile_all.csv.gz and kinlib_v4_report.txt.
"""

import time
from pathlib import Path

import pandas as pd

import kinase_library as kl

WIN = Path("outputs_v4/kinlib/site_windows.tsv")
FILTERS = Path("outputs_v3/kinase_filters/kinases_all.csv")
OUT = Path("outputs_v4/kinlib")


def main() -> None:
    t0 = time.time()
    w = pd.read_csv(WIN, sep="\t")
    pps = kl.PhosphoProteomics(
        w.rename(columns={"window": "Sequence"}), seq_col="Sequence", suppress_warnings=True
    )
    info = pd.read_csv(
        Path(kl.__file__).parent / "databases" / "kinase_data" / "kinome_information.tsv", sep="\t"
    ).set_index(["TYPE", "MATRIX_NAME"])["GENE_NAME"]
    f = pd.read_csv(FILTERS)
    ours = dict(zip(f["kinase"], f["node_id"]))
    blocks = []
    for kin_type, res in (("ser_thr", ["S", "T"]), ("tyrosine", ["Y"])):
        p = pps.percentile(
            kin_type=kin_type, values_only=True, non_canonical=kin_type == "tyrosine"
        )
        p = p.loc[~p.index.duplicated()]
        sub = pps.data.loc[pps.data["phos_res"].str.upper().isin(res)]
        m = p.reindex(sub["Sequence"].to_numpy())
        m.index = sub["site_node_id"].to_numpy()
        m.columns = [ours.get(info.get((kin_type, c), c)) for c in m.columns]
        m = m.loc[:, [c is not None for c in m.columns]]
        blocks.append(m.T.groupby(level=0).max().T)  # one column per kinase
    out = pd.concat(blocks, axis=0)
    out.index.name = "site_node_id"
    out.to_csv(OUT / "motif_percentile_all.csv.gz", float_format="%.2f")
    test2 = set(f.loc[f["protein_or_phospho"].astype(bool), "node_id"])
    L = [
        "Kinase Library motif percentiles, all graph sites with a window (kinase-library 1.8.0)",
        f"sites scored {len(out):,} of {len(w):,} windows; kinases with a matrix {out.shape[1]} of 435, "
        f"of the 299 Test 2 kinases {len(test2 & set(out.columns))}",
        f"runtime {time.time() - t0:.0f} s",
    ]
    (OUT / "kinlib_v4_report.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
