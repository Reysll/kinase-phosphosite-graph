"""15-residue windows for every site node of the CoPheeMap graph (patch G input).

    .venv312/Scripts/python -m scripts.copheemap.motif_windows_v4

Measured sites take their window from the CoPheeMap phospho table (column
flank, as outputs_v3/kinlib). Other sites that are PhosphoSitePlus substrates
take SITE_+/-7_AA from data/raw/Kinase_Substrate_Dataset.tsv, human rows,
with the node id built as src/builders/kinase_substrate.py builds it (columns
SUB_GENE and SUB_MOD_RSD, normalize_protein, normalize_site). Only the
sequence is used, never which kinase the row names, so no label enters the
feature. Where both sources have a window the two are compared and reported.

Writes outputs_v4/kinlib/site_windows.tsv (site_node_id, window, source).
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from src.core.ids import site_id
from src.core.io_utils import read_table
from src.core.normalize import normalize_protein, normalize_site

NODES = Path("outputs_v4/graph/copheemap_pw_nodes.csv.gz")
SITES = Path("data/processed/copheemap/filtered/phospho_sites_uniprot.tsv.gz")
PSP = Path("data/raw/Kinase_Substrate_Dataset.tsv")
OUT = Path("outputs_v4/kinlib")


def _ok(w: pd.Series, node: pd.Series) -> pd.Series:
    res = node.str.rsplit("-", n=1).str[1].str[0]
    return w.str.len().eq(15) & w.str[7].eq(res)


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    n = pd.read_csv(NODES, usecols=["node_id", "node_type", "measured"])
    graph_sites = set(n.loc[n["node_type"] == "site", "node_id"])
    measured = set(n.loc[(n["node_type"] == "site") & (n["measured"] == 1), "node_id"])

    c = pd.read_csv(SITES, sep="\t", usecols=["site_node", "flank"], dtype=str)
    c = c.loc[c["site_node"].isin(measured)].drop_duplicates("site_node")
    c = pd.DataFrame(
        {"site_node_id": c["site_node"], "window": c["flank"].str.upper(), "source": "copheemap"}
    )
    c = c.loc[_ok(c["window"], c["site_node_id"])]

    p = read_table(str(PSP))
    p = p.loc[
        p.iloc[:, 3].astype(str).str.lower().str.contains("human")
        & p.iloc[:, 8].astype(str).str.lower().str.contains("human")
    ]
    lab = p.iloc[:, 9].astype(str).map(normalize_site)
    gene = p.iloc[:, 7].astype(str).map(normalize_protein)
    p = pd.DataFrame(
        {
            "site_node_id": [site_id(g, s) if s else None for g, s in zip(gene, lab)],
            "window": p.iloc[:, 11].astype(str).str.upper().str.strip(),
        }
    ).dropna()
    p = p.loc[p["site_node_id"].isin(graph_sites) & _ok(p["window"], p["site_node_id"])]
    p = p.drop_duplicates("site_node_id").assign(source="psp")

    both = c.merge(p, on="site_node_id", suffixes=("_c", "_p"))
    same = (both["window_c"] == both["window_p"]).mean() if len(both) else float("nan")
    out = pd.concat([c, p.loc[~p["site_node_id"].isin(set(c["site_node_id"]))]], ignore_index=True)
    out.to_csv(OUT / "site_windows.tsv", sep="\t", index=False)
    L = [
        f"graph sites {len(graph_sites):,}; measured {len(measured):,}",
        f"CoPheeMap windows (measured) {len(c):,}; PSP windows for other sites "
        f"{int((out['source'] == 'psp').sum()):,}; total {len(out):,}",
        f"sites with both: {len(both):,}, identical window {same:.1%}",
        f"graph sites without a window: {len(graph_sites) - len(out):,}",
    ]
    (OUT / "site_windows_report.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
