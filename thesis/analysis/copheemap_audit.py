"""Referential-integrity audit, node composition and components of the CoPheeMap graph.

    .venv312/Scripts/python -m thesis.analysis.copheemap_audit

Reads outputs_v3/graph/copheemap_{nodes,edges}.csv.gz only; builds nothing and
fits no embedding. Components follow the embedding-graph convention of
Chapter III: phosphorylates removed, undirected, components of two or more
nodes. Writes thesis/analysis/out/copheemap_audit.txt, the component sizes to
thesis/figures/fig_3_3_components.csv and Figure 3.3 to
thesis/figures/fig_3_3_components.png.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from src.graph.rebuild_network import CANCER_RELATIONS, HEALTHY_RELATIONS

NODES = Path("outputs_v3/graph/copheemap_nodes.csv.gz")
EDGES = Path("outputs_v3/graph/copheemap_edges.csv.gz")
OUT = Path("thesis/analysis/out/copheemap_audit.txt")
FIG = Path("thesis/figures/fig_3_3_components")
CORR = {"site_corr_ctrl_pos", "site_corr_ctrl_neg", "site_corr_cancer_pos", "site_corr_cancer_neg"}


def components(e: pd.DataFrame, rel: set[str]) -> np.ndarray:
    """Sizes of the components with two or more nodes, largest first."""
    x = e.loc[e["relation"].isin(rel) & (e["relation"] != "phosphorylates")]
    ids = pd.Index(pd.unique(np.concatenate([x["source"].to_numpy(), x["target"].to_numpy()])))
    i, j = ids.get_indexer(x["source"]), ids.get_indexer(x["target"])
    a = coo_matrix((np.ones(len(i)), (i, j)), shape=(len(ids), len(ids)))
    _, lab = connected_components(a, directed=False)
    sizes = np.bincount(lab)
    return np.sort(sizes[sizes >= 2])[::-1]


def main() -> None:
    n = pd.read_csv(NODES)
    e = pd.read_csv(EDGES, usecols=["source", "target", "relation"])
    L = ["CoPheeMap graph audit (outputs_v3/graph/copheemap_*)", ""]
    declared = set(n["node_id"])
    ends = set(e["source"]) | set(e["target"])
    hs = e.loc[e["relation"] == "has_site"]
    sites = set(n.loc[n["node_type"] == "site", "node_id"])
    nanlike = {"nan", "none", "null", ""}
    bad = [
        x for x in declared | ends if x.split(":", 1)[-1].split("-")[0].strip().lower() in nanlike
    ]
    L += [
        "1. Referential integrity",
        f"   edge-referenced but undeclared nodes: {len(ends - declared)}",
        f"   has_site parents missing from the node table: {len(set(hs['source']) - declared)}",
        f"   sites with no has_site edge: {len(sites - set(hs['target']))}",
        f"   nan-like identifiers (node table or edge endpoints): {len(bad)}",
        "",
    ]
    prot = n.loc[n["node_type"] == "protein"]
    L += [
        "2. Node composition",
        f"   nodes {len(n):,}; sites {len(sites):,} (measured {int(n.loc[n['node_type'] == 'site', 'measured'].sum()):,}); "
        f"proteins {len(prot):,} (measured {int(prot['measured'].sum()):,})",
        f"   proteins: kinase {int(prot['is_kinase'].sum())}, phosphatase {int(prot['is_phosphatase'].sum())}, "
        f"both {int((prot['is_kinase'] & prot['is_phosphatase']).sum())}, "
        f"neither {int(((prot['is_kinase'] == 0) & (prot['is_phosphatase'] == 0)).sum()):,}",
        "",
    ]
    # degree of proteins in the healthy embedding graph
    h = e.loc[e["relation"].isin(HEALTHY_RELATIONS) & (e["relation"] != "phosphorylates")]
    deg = (
        pd.concat([h["source"], h["target"]]).value_counts().reindex(prot["node_id"], fill_value=0)
    )
    L += [
        "3. Protein degree, healthy embedding graph",
        f"   proteins at degree 1 or below: {int((deg <= 1).sum())} of {len(deg):,}; median degree {deg.median():.0f}",
        "",
    ]
    base = set(HEALTHY_RELATIONS) - CORR
    rows = []
    L.append("4. Components (phosphorylates removed, undirected, size >= 2)")
    for name, rel in (
        ("base relations only", base),
        ("healthy graph", set(HEALTHY_RELATIONS)),
        ("cancer graph", set(CANCER_RELATIONS)),
    ):
        s = components(e, rel)
        L.append(
            f"   {name:<20} components {len(s):>4}; nodes {int(s.sum()):,}; largest {int(s[0]):,}; "
            f"sizes of the rest: {', '.join(map(str, s[1:])) if len(s) <= 40 else 'see csv'}"
        )
        rows += [{"graph": name, "rank": k + 1, "size": int(v)} for k, v in enumerate(s)]
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(L) + "\n", encoding="utf-8")
    df = pd.DataFrame(rows)
    df.to_csv(FIG.with_suffix(".csv"), index=False)

    fig, ax = plt.subplots(figsize=(6.4, 3.8), dpi=200)
    for (name, g), m, c in zip(
        df.groupby("graph", sort=False), ("o", "s", "^"), ("#6b7280", "#1f5fa8", "#c2410c")
    ):
        ax.scatter(
            g["rank"],
            g["size"],
            marker=m,
            s=18,
            color=c,
            label=f"{name} ({len(g)} components)",
            zorder=3,
        )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("component, largest first")
    ax.set_ylabel("nodes in component")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(FIG.with_suffix(".png"))
    plt.close(fig)
    print("\n".join(L))


if __name__ == "__main__":
    main()
