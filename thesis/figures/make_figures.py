"""Generate every thesis figure from the output files, at 300 dpi.

    .venv312/Scripts/python -m thesis.figures.make_figures
    .venv312/Scripts/python -m thesis.figures.make_figures --only 5_2 5_5

Read only with respect to data, outputs and src. Writes PNGs and, where a
figure needs a quantity no output file carries, the computed table beside it so
the figure is reproducible without refitting.

Each figure is independent and failures are reported rather than fatal, so one
missing input does not cost the rest.
"""

from __future__ import annotations

import argparse
import traceback
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path("thesis/figures")
AOUT = Path("thesis/analysis/out")
DPI = 300

# one restrained palette, used everywhere
C_MAIN = "#1f4e79"
C_ALT = "#a33a3a"
C_THIRD = "#5a7d3a"
C_GREY = "#8a8a8a"

plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["Times New Roman", "DejaVu Serif"],
        "font.size": 9,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "axes.edgecolor": "#444444",
        "axes.linewidth": 0.8,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "legend.frameon": False,
        "figure.dpi": DPI,
        "savefig.dpi": DPI,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02,
    }
)


def save(fig, name: str) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{name}.png"
    fig.savefig(path)
    plt.close(fig)
    print(f"  wrote {path}")


# ---------------------------------------------------------------- Chapter III


def fig_3_1_schema() -> None:
    """Hand-drawn schema of the two-graph construction."""
    fig, ax = plt.subplots(figsize=(6.0, 3.4))
    ax.axis("off")

    boxes = {
        "protein": (0.14, 0.70, "Protein\nPROTEIN:AKT1"),
        "kinase": (0.14, 0.30, "Protein, kinase\nPROTEIN:CDKL5"),
        "site": (0.62, 0.70, "Phosphosite\nSITE:SQSTM1-T269"),
        "site2": (0.62, 0.30, "Phosphosite\nSITE:SQSTM1-S272"),
    }
    for key, (x, y, label) in boxes.items():
        fc = "#eef3f8" if "kinase" not in key else "#f8eeee"
        ec = C_MAIN if "kinase" not in key else C_ALT
        ax.add_patch(
            plt.Rectangle((x - 0.12, y - 0.075), 0.24, 0.15, fc=fc, ec=ec, lw=1.0, zorder=2)
        )
        ax.text(x, y, label, ha="center", va="center", fontsize=7.5, zorder=3)

    def arrow(a, b, label, color, style="-", dy=0.0, rad=0.0):
        xa, ya, _ = boxes[a]
        xb, yb, _ = boxes[b]
        ax.annotate(
            "",
            xy=(xb - 0.125, yb + dy),
            xytext=(xa + 0.125, ya + dy),
            arrowprops=dict(
                arrowstyle="->",
                color=color,
                lw=1.0,
                linestyle=style,
                connectionstyle=f"arc3,rad={rad}",
            ),
            zorder=1,
        )
        mx, my = (xa + xb) / 2, (ya + yb) / 2 + dy
        ax.text(
            mx,
            my + 0.035 + abs(rad) * 0.35,
            label,
            ha="center",
            va="bottom",
            fontsize=7,
            color=color,
        )

    arrow("kinase", "site", "phosphorylates (target)", C_ALT, "--", rad=0.12)
    arrow("protein", "site", "has_site", C_MAIN, dy=0.02)
    ax.annotate(
        "",
        xy=(0.62, 0.395),
        xytext=(0.62, 0.605),
        arrowprops=dict(arrowstyle="<->", color=C_THIRD, lw=1.2),
    )
    ax.text(
        0.645,
        0.50,
        "co-phosphorylation\nthe only difference\nbetween the two graphs",
        fontsize=7,
        color=C_THIRD,
        va="center",
    )
    ax.annotate(
        "",
        xy=(0.14, 0.395),
        xytext=(0.14, 0.605),
        arrowprops=dict(arrowstyle="<->", color=C_GREY, lw=1.0),
    )
    rel = pd.read_csv("outputs_v3/graph/copheemap_edges.csv.gz", usecols=["relation"])[
        "relation"
    ].value_counts()
    healthy = int(rel[rel.index.str.startswith("site_corr_ctrl")].sum())
    cancer = int(rel[rel.index.str.startswith("site_corr_cancer")].sum())
    shared = int(rel.sum()) - healthy - cancer
    ax.text(
        0.025,
        0.50,
        "protein_same_pathway\nppi_high_confidence\ndephosphorylates",
        fontsize=7,
        color=C_GREY,
        va="center",
        ha="left",
    )
    ax.text(
        0.50,
        0.05,
        f"Shared by both graphs: {shared:,} edges.  Healthy adds {healthy:,}, cancer adds {cancer:,}.",
        fontsize=7.5,
        ha="center",
        color="#333333",
    )
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    save(fig, "fig_3_1_schema")


def fig_3_2_ncommon() -> None:
    """Channels in common behind each stored co-phosphorylation edge."""
    e = pd.read_csv(
        "outputs/rebuild_union_edges.csv.gz", usecols=["relation", "weight", "n_common"]
    )
    corr = e.loc[e["relation"].str.startswith("site_corr")].copy()
    corr["n_common"] = corr["n_common"].astype(int)
    corr["absr"] = corr["weight"].abs()

    fig, ax = plt.subplots(figsize=(6.0, 3.0))
    counts = corr["n_common"].value_counts().sort_index()
    ax.bar(counts.index, counts.values / 1000.0, color=C_MAIN, width=0.75)
    ax.set_xlabel("channels in common behind the correlation")
    ax.set_ylabel("edges (thousands)")
    ax.set_xticks(range(int(counts.index.min()), int(counts.index.max()) + 1))

    ax2 = ax.twinx()
    m = corr.groupby("n_common")["absr"].mean()
    ax2.plot(m.index, m.values, color=C_ALT, marker="o", ms=3, lw=1.2)
    ax2.set_ylabel("mean |r|", color=C_ALT)
    ax2.tick_params(axis="y", colors=C_ALT)
    ax2.set_ylim(0, 1.02)
    ax.set_title(
        f"All four correlation relations, {len(corr):,} edges. Mass at the low end, mean |r| flat."
    )
    save(fig, "fig_3_2_ncommon")
    m.to_csv(OUT / "fig_3_2_ncommon_meanr.csv")
    counts.to_csv(OUT / "fig_3_2_ncommon_counts.csv")


def fig_3_3_components() -> None:
    """Component-size distribution of the three embedding graphs."""
    import networkx as nx

    from src.graph.rebuild_network import BASE_RELATIONS, CANCER_RELATIONS, HEALTHY_RELATIONS

    e = pd.read_csv("outputs/rebuild_union_edges.csv.gz", usecols=["source", "target", "relation"])
    sets = {
        "base relations only": set(BASE_RELATIONS) - {"phosphorylates"},
        "healthy": set(HEALTHY_RELATIONS) - {"phosphorylates"},
        "cancer": set(CANCER_RELATIONS) - {"phosphorylates"},
    }
    fig, ax = plt.subplots(figsize=(6.0, 3.0))
    rows = []
    for (label, rels), col in zip(sets.items(), (C_GREY, C_MAIN, C_ALT)):
        sub = e.loc[e["relation"].isin(rels)]
        g = nx.from_pandas_edgelist(sub, "source", "target")
        sizes = sorted((len(c) for c in nx.connected_components(g)), reverse=True)
        rows.append({"graph": label, "components": len(sizes), "largest": sizes[0]})
        ax.plot(
            range(1, len(sizes) + 1),
            sizes,
            marker="o",
            ms=2.5,
            lw=1.0,
            color=col,
            label=f"{label}: {len(sizes)} components, largest {sizes[0]:,}",
        )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("component, ordered by size")
    ax.set_ylabel("nodes in the component")
    ax.legend(loc="upper right")
    ax.set_title("The giant component holds almost everything; the remainder is tiny")
    save(fig, "fig_3_3_components")
    pd.DataFrame(rows).to_csv(OUT / "fig_3_3_components.csv", index=False)


# ----------------------------------------------------------------- Chapter IV


def fig_4_1_pipeline() -> None:
    """The final pipeline, from the two sample sets to the two evaluations."""
    from matplotlib.patches import FancyArrowPatch, Rectangle

    ink, muted = "#222222", "#555555"
    styles = {
        "input": ("#f3f3f3", C_GREY),
        "graph": ("#eef3f8", C_MAIN),
        "eval": ("#fdf3f3", C_ALT),
    }
    fig, ax = plt.subplots(figsize=(6.5, 5.0))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    def box(x0, x1, y0, y1, title, body, kind="graph"):
        fc, ec = styles[kind]
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fc=fc, ec=ec, lw=0.9, zorder=2))
        cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
        ax.text(
            cx,
            cy + 2.3,
            title,
            ha="center",
            va="center",
            fontsize=8,
            fontweight="bold",
            color=ink,
            zorder=3,
        )
        ax.text(
            cx,
            cy - 2.2,
            body,
            ha="center",
            va="center",
            fontsize=7,
            color=muted,
            linespacing=1.1,
            zorder=3,
        )

    def arrow(p, q, color=muted):
        ax.add_patch(
            FancyArrowPatch(
                p,
                q,
                arrowstyle="-|>",
                mutation_scale=7,
                lw=0.9,
                color=color,
                shrinkA=0,
                shrinkB=0,
                zorder=1,
            )
        )

    def side_input(x, label, y_from=27):
        ax.text(
            x, 25, label, ha="center", va="center", fontsize=7, color=muted, linespacing=1.1
        )
        arrow((x, y_from), (x, 32), color=C_GREY)

    box(6, 46, 88, 99, "CoPheeMap HCC", "165 normal and 165 tumor samples", "input")
    box(54, 94, 88, 99, "Curated sources", "PhosphoSitePlus, DEPOD, STRING,\nMSigDB, PTMsigDB", "input")
    box(28, 72, 72, 83, "Shared node set", "32,523 nodes, one set for both graphs")
    arrow((26, 88), (40, 83))
    arrow((74, 88), (60, 83))
    box(6, 46, 56, 67, "Healthy graph", "shared edges + co-phosphorylation\nfrom the normal samples")
    box(54, 94, 56, 67, "Cancer graph", "shared edges + co-phosphorylation\nfrom the tumor samples")
    arrow((40, 72), (26, 67))
    arrow((60, 72), (74, 67))

    ax.add_patch(Rectangle((1, 21), 98, 30, fc="none", ec="#bbbbbb", lw=0.8, ls="--", zorder=1))
    ax.text(
        2.2, 48.6, "run separately on each graph", fontsize=7, style="italic", color=muted, va="center"
    )
    arrow((26, 56), (26, 51))
    arrow((74, 56), (74, 51))
    xs = [(3, 25), (28, 50), (53, 73), (76, 97)]
    box(*xs[0], 32, 45, "Spectral embedding", "32 dimensions,\nnull space removed")
    box(*xs[1], 32, 45, "Pair-only features", "cosine, motif percentile,\nmotif missing")
    box(*xs[2], 32, 45, "Logistic regression", "trained on\n435 kinases")
    box(*xs[3], 32, 45, "Rank kinases", "299 kinases at\n13,051 sites")
    for a, b in zip(xs[:-1], xs[1:]):
        arrow((a[1], 38.5), (b[0], 38.5))
    side_input(14, "known kinase-site edges\nremoved (used only as labels)", y_from=28)
    side_input(39, "Kinase Library motif scores")
    side_input(63, "PhosphoSitePlus labels")

    box(6, 46, 2, 15, "Held-out evaluation", "five-fold, 1,407 known pairs,\nin each graph", "eval")
    box(
        54,
        94,
        2,
        15,
        "Tumor shift",
        "per-site rank change, against 50\ndegree-preserving nulls",
        "eval",
    )
    ax.plot([86, 86], [32, 18], color=muted, lw=0.9, zorder=1)
    ax.plot([26, 86], [18, 18], color=muted, lw=0.9, zorder=1)
    arrow((26, 18), (26, 15))
    arrow((74, 18), (74, 15))
    save(fig, "fig_4_1_pipeline")


def _healthy_embedding_graph():
    import networkx as nx

    from src.graph.rebuild_network import HEALTHY_RELATIONS

    e = pd.read_csv("outputs/rebuild_union_edges.csv.gz", usecols=["source", "target", "relation"])
    rels = set(HEALTHY_RELATIONS) - {"phosphorylates"}
    sub = e.loc[e["relation"].isin(rels)]
    return nx.from_pandas_edgelist(sub, "source", "target")


def fig_4_2_spectrum() -> None:
    """Lowest eigenvalues of the normalized Laplacian, rebuilt healthy graph."""
    import networkx as nx
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    g = _healthy_embedding_graph()
    c = nx.number_connected_components(g)
    nodes = list(g.nodes())
    n = len(nodes)
    idx = {nd: i for i, nd in enumerate(nodes)}
    r, cc = [], []
    for u, v in g.edges():
        i, j = idx[u], idx[v]
        r += [i, j]
        cc += [j, i]
    A = sp.csr_matrix((np.ones(len(r), dtype=np.float32), (r, cc)), shape=(n, n))
    A = (A + A.T).sign().astype(np.float32)
    deg = np.asarray(A.sum(axis=1)).flatten()
    dis = sp.diags(np.where(deg > 0, deg**-0.5, 1.0))
    L = sp.eye(n, format="csr") - dis @ A @ dis
    k = c + 40
    rng = np.random.default_rng(42)
    vals = np.sort(spla.eigsh(L, k=k, which="SM", v0=rng.standard_normal(n))[0])

    fig, ax = plt.subplots(figsize=(6.0, 3.0))
    x = np.arange(1, len(vals) + 1)
    pos = np.clip(vals, 1e-16, None)
    ax.plot(x, pos, marker="o", ms=3, lw=1.0, color=C_MAIN)
    ax.axvspan(0.5, c + 0.5, color="#f0d9d9", zorder=0)
    ax.set_yscale("log")
    ax.set_xlabel("eigenvalue, ordered ascending")
    ax.set_ylabel("eigenvalue (log scale)")
    first_nz = vals[c] if len(vals) > c else np.nan
    ax.annotate(
        f"first non-zero: {first_nz:.2e}",
        xy=(c + 1, max(first_nz, 1e-16)),
        xytext=(c + 8, max(first_nz, 1e-16) * 1e-3),
        arrowprops=dict(arrowstyle="->", lw=0.8, color="#444444"),
        fontsize=7.5,
    )
    # headroom, so the null-space label does not run into the title
    ax.set_ylim(top=ax.get_ylim()[1] * 60)
    ax.text(
        c / 2 + 0.5,
        ax.get_ylim()[1] * 0.002,
        f"null space\nC = {c}",
        ha="center",
        fontsize=7.5,
        color=C_ALT,
    )
    ax.set_title(
        f"Rebuilt healthy graph, {n:,} nodes. The shaded block carries no community structure."
    )
    save(fig, "fig_4_2_spectrum")
    pd.DataFrame({"index": x, "eigenvalue": vals}).to_csv(OUT / "fig_4_2_spectrum.csv", index=False)


def fig_4_3_seedcorr() -> None:
    """Per-dimension across-seed correlation for every row of Table 4.1, from saved files."""
    from matplotlib.colors import LinearSegmentedColormap

    a = pd.read_csv(AOUT / "spectral_repair_build_a.csv")
    b = pd.read_csv(OUT / "fig_4_2_seedcorr.csv")
    rows = [
        (f"A  {name}", g.sort_values("dimension")["abs_corr"].to_numpy())
        for name, g in a.groupby("configuration", sort=False)
    ]
    rows += [
        ("B  33 vectors, drop 1 (original)", b.iloc[:, 0].to_numpy()),
        ("B  C + 33 vectors, drop all C (the repair)", b.iloc[:, 1].to_numpy()),
    ]
    mat = np.vstack([v for _, v in rows])

    fig, ax = plt.subplots(figsize=(6.5, 2.1))
    cmap = LinearSegmentedColormap.from_list("corr", ["#ffffff", C_MAIN])
    mesh = ax.pcolormesh(
        np.arange(0.5, 33.5),
        np.arange(0, len(rows) + 1),
        mat,
        cmap=cmap,
        vmin=0,
        vmax=1,
        edgecolors="#d5d5d5",
        linewidth=0.3,
    )
    ax.invert_yaxis()
    ax.axhline(3, color="#444444", lw=1.0)
    ax.set_yticks(np.arange(len(rows)) + 0.5)
    ax.set_yticklabels([name for name, _ in rows], fontsize=7.5)
    ax.tick_params(axis="y", length=0)
    ax.set_xticks([1, 8, 16, 24, 32])
    ax.set_xlabel("embedding dimension")
    for i, (_, v) in enumerate(rows):
        ax.text(
            33.0,
            i + 0.5,
            f"median {np.median(v):.4f}; {(v > 0.9).sum()} of 32 above 0.9",
            va="center",
            fontsize=7.5,
        )
    cax = fig.add_axes([0.2, -0.2, 0.3, 0.04])
    bar = fig.colorbar(mesh, cax=cax, orientation="horizontal")
    bar.set_label("|corr| between seeds 42 and 7", fontsize=7.5)
    bar.ax.tick_params(labelsize=7)
    save(fig, "fig_4_2_seedcorr")


# ------------------------------------------------------------------ Chapter V


def fig_5_1_null_vs_real() -> None:
    """Adjusted rank under the real liver network against the null."""
    real = pd.read_csv(
        "outputs_prediction/liver_multi_kinase_spectral/results.csv.gz",
        usecols=["trial_index", "adjusted_held_out_rank"],
    )
    null = pd.read_csv(
        AOUT / "null/null_spectral_seed1_results.csv.gz",
        usecols=["trial_index", "adjusted_held_out_rank"],
    )
    m = real.merge(null, on="trial_index", suffixes=("_real", "_null")).dropna()
    same = (m["adjusted_held_out_rank_real"] == m["adjusted_held_out_rank_null"]).mean()

    fig, ax = plt.subplots(figsize=(4.2, 4.0))
    hb = ax.hexbin(
        m["adjusted_held_out_rank_null"],
        m["adjusted_held_out_rank_real"],
        gridsize=60,
        bins="log",
        cmap="Blues",
        mincnt=1,
    )
    # the limit is taken over the two rank columns only; taking it over the
    # whole frame includes trial_index and stretches both axes to ~6,900
    hi = max(
        m["adjusted_held_out_rank_real"].max(),
        m["adjusted_held_out_rank_null"].max(),
    )
    lim = [0, hi + 5]
    ax.plot(lim, lim, color=C_ALT, lw=0.9, ls="--")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("adjusted rank, degree-preserving null")
    ax.set_ylabel("adjusted rank, real liver network")
    ax.set_title(f"{same:.1%} of {len(m):,} trials receive an identical rank")
    fig.colorbar(hb, ax=ax, label="trials (log)", shrink=0.8)
    save(fig, "fig_5_1_null_vs_real")
    pd.DataFrame([{"n_trials": len(m), "identical_fraction": same}]).to_csv(
        OUT / "fig_5_1_null_vs_real.csv", index=False
    )


def fig_5_4_degree_rank() -> None:
    """Mean within-site rank against embedding-graph degree."""
    nets = ["generic", "control", "liver_fc"]
    fig, axes = plt.subplots(1, 3, figsize=(7.3, 2.5), sharey=True)
    summary = []
    for ax, net in zip(axes, nets):
        for emb, col, mk in (("spectral", C_MAIN, "o"), ("node2vec", C_ALT, "^")):
            p = AOUT / f"relational_only/degree_rank_{net}_{emb}.csv"
            if not p.exists():
                continue
            d = pd.read_csv(p)
            ax.scatter(d["degree"], d["mean_rank"], s=5, color=col, alpha=0.55, marker=mk)
            rho = d["degree"].corr(d["mean_rank"], method="spearman")
            summary.append({"network": net, "embedding": emb, "spearman": rho})
        rhos = {s["embedding"]: s["spearman"] for s in summary if s["network"] == net}
        ax.set_title(
            f"{net}\nspectral {rhos.get('spectral', float('nan')):.3f}   "
            f"node2vec {rhos.get('node2vec', float('nan')):.3f}",
            fontsize=8,
        )
        ax.set_xlabel("embedding-graph degree")
    axes[0].set_ylabel("mean rank within site")
    handles = [
        plt.Line2D([], [], marker="o", ls="", color=C_MAIN, label="spectral"),
        plt.Line2D([], [], marker="^", ls="", color=C_ALT, label="node2vec"),
    ]
    axes[2].legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(1.02, 1.0),
        borderaxespad=0,
        frameon=False,
    )
    save(fig, "fig_5_4_degree_rank")
    pd.DataFrame(summary).to_csv(OUT / "fig_5_4_degree_rank.csv", index=False)


def fig_5_3_popularity() -> None:
    """Adjusted-rank distributions, baseline against the models."""
    base = pd.read_csv(
        AOUT / "popularity_baseline_trials.csv.gz",
        usecols=["trial_index", "adjusted_held_out_rank"],
    )
    # NOTE: popularity_baseline_trials.csv.gz holds the PRE-PARITY variant,
    # median 26.0 and Hit@20 44.47%, which matches the OLD row of
    # popularity_baseline.txt exactly. The parity-corrected baseline quoted in
    # the text, median 25.0 and Hit@20 45.08%, is slightly stronger, and its
    # per-trial ranks were not saved. The series is labelled accordingly rather
    # than relabelled, since the figure is about the shape of the distributions.
    series = {"popularity baseline (pre-parity)": base["adjusted_held_out_rank"].dropna()}
    for label, path in (
        ("generic, spectral", "outputs_prediction/generic_multi_kinase_spectral/results.csv.gz"),
        ("liver FC, spectral", "outputs_prediction/liver_multi_kinase_spectral/results.csv.gz"),
        ("liver FC, node2vec", "outputs_prediction/liver_multi_kinase/results.csv.gz"),
    ):
        if Path(path).exists():
            series[label] = pd.read_csv(path, usecols=["adjusted_held_out_rank"])[
                "adjusted_held_out_rank"
            ].dropna()

    fig, ax = plt.subplots(figsize=(6.8, 3.2))
    cols = [C_THIRD, C_GREY, C_MAIN, C_ALT]
    rows = []
    for (label, v), col in zip(series.items(), cols):
        x = np.sort(v.values)
        y = np.arange(1, len(x) + 1) / len(x)
        lw = 1.8 if "baseline" in label else 1.1
        ax.plot(x, y, color=col, lw=lw, label=f"{label}  median {np.median(x):.0f}")
        rows.append(
            {
                "series": label,
                "n": len(x),
                "median": float(np.median(x)),
                "hit_at_20": float((x <= 20).mean()),
            }
        )
    ax.axvline(20, color="#bbbbbb", lw=0.8, ls=":")
    ax.text(21, 0.06, "Hit@20", fontsize=7, color="#777777")
    ax.set_xscale("log")
    ax.set_xlabel("adjusted rank of the held-out kinase (log scale)")
    ax.set_ylabel("fraction of trials at or below")
    ax.legend(loc="upper left", bbox_to_anchor=(1.02, 1.0), borderaxespad=0, frameon=False)
    ax.set_title(
        "The annotation-count baseline dominates every model\n"
        "parity-corrected baseline: median 25, Hit@20 45.1%",
        fontsize=8.5,
    )
    save(fig, "fig_5_3_popularity")
    pd.DataFrame(rows).to_csv(OUT / "fig_5_3_popularity.csv", index=False)


def fig_5_2_rank_sd() -> None:
    """Per-kinase standard deviation of within-site rank."""
    fig, axes = plt.subplots(1, 2, figsize=(6.2, 3.4), sharey=True)
    rows = []
    for ax, emb in zip(axes, ("spectral", "node2vec")):
        for net, col in (("control", C_MAIN), ("liver_fc", C_ALT), ("generic", C_GREY)):
            p = AOUT / f"relational_only/degree_rank_{net}_{emb}.csv"
            if not p.exists():
                continue
            d = pd.read_csv(p)
            ax.hist(
                d["sd_rank"],
                bins=np.linspace(0, 25, 40),
                histtype="step",
                lw=1.2,
                color=col,
                label=f"{net}, median {d['sd_rank'].median():.2f}",
            )
            rows.append(
                {
                    "embedding": emb,
                    "network": net,
                    "median_sd_rank": float(d["sd_rank"].median()),
                    "pct_le_1": float((d["sd_rank"] <= 1).mean()),
                }
            )
        ax.set_title(emb, fontsize=9)
        ax.set_xlabel("per-kinase SD of rank across sites")
        ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.30),
            frameon=False,
            fontsize=7,
        )
    axes[0].set_ylabel("kinases")
    save(fig, "fig_5_2_rank_sd")
    pd.DataFrame(rows).to_csv(OUT / "fig_5_2_rank_sd.csv", index=False)


def fig_5_5_test3_margins() -> None:
    """Real shift against the null maximum, with the candidates marked."""
    d = pd.read_csv(AOUT / "test3_candidates.csv")
    x = d["null_max_all"]
    y = d["abs_delta_all"]
    cand = d["is_candidate"].astype(bool)
    sup = (d["excess_150"] <= -20) & (d["excess_all"] <= -20)

    fig, ax = plt.subplots(figsize=(5.6, 4.2))
    ax.scatter(x[~cand & ~sup], y[~cand & ~sup], s=10, color=C_GREY, alpha=0.6, label="other")
    ax.scatter(x[sup], y[sup], s=12, color="#c08a2e", alpha=0.85, label=f"suppressed ({sup.sum()})")
    ax.scatter(x[cand], y[cand], s=16, color=C_MAIN, label=f"candidates ({cand.sum()})")
    lim = [0, float(max(x.max(), y.max())) * 1.05]
    ax.plot(lim, lim, color="#555555", lw=0.9)
    ax.plot(lim, [v + 20 for v in lim], color=C_ALT, lw=0.9, ls="--", label="+20 rank margin")
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("maximum |shift| over the null draws")
    ax.set_ylabel("real |shift|, healthy to cancer")
    ax.legend(
        loc="upper left", bbox_to_anchor=(1.02, 1.0), borderaxespad=0, frameon=False
    )
    n_nulls = int(d["n_nulls_all"].iloc[0])
    ax.set_title(f"All sites, {n_nulls} null draws. Most kinases fall below the diagonal.")
    save(fig, "fig_5_5_test3_margins")


def fig_5_6_sqstm1() -> None:
    """SQSTM1 T269 and S272, every channel, grouped by batch."""
    import re

    from thesis.analysis.sqstm1_lead_site import PHOSPHO_BATCHES, _col_map

    ph = pd.read_excel(
        "data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx",
        sheet_name="Phosphorylation",
        header=1,
    )
    cmap = _col_map(ph)
    RE = re.compile(r"([STY])\s*([0-9]+)")
    rows = {}
    gene = ph["Gene Symbol"].astype(str).str.strip()
    for i, mod in zip(
        ph.index[gene == "SQSTM1"], ph.loc[gene == "SQSTM1", "Modifications in Master Proteins"]
    ):
        hits = RE.findall(str(mod))
        if len(hits) == 1 and str(mod).replace("Q13501 ", "").startswith("1xPhospho"):
            site = f"{hits[0][0]}{hits[0][1]}"
            if site in ("T269", "S272") and site not in rows:
                rows[site] = i

    fig, axes = plt.subplots(1, 2, figsize=(6.4, 3.0), sharey=True)
    for ax, site in zip(axes, ["T269", "S272"]):
        row = rows[site]
        for bi, (ctrl, tum) in enumerate(PHOSPHO_BATCHES):
            for off, (chans, col, lab) in enumerate(
                ((ctrl, C_MAIN, "control"), (tum, C_ALT, "tumour"))
            ):
                vals = [
                    pd.to_numeric(ph.loc[row, cmap[c]], errors="coerce") for c in chans if c in cmap
                ]
                xs = np.full(len(vals), bi + (off * 0.26) - 0.13)
                ax.scatter(
                    xs,
                    vals,
                    s=16,
                    color=col,
                    label=lab if bi == 0 else None,
                    zorder=3,
                )
        ax.set_yscale("log")
        ax.set_xticks(range(len(PHOSPHO_BATCHES)))
        ax.set_xticklabels([f"{t[0]}-{t[-1]}" for _, t in PHOSPHO_BATCHES], rotation=45, ha="right")
        ax.set_title(f"SQSTM1 {site}", fontsize=9)
        ax.grid(axis="y", lw=0.4, color="#dddddd")
    axes[0].set_ylabel("abundance (log scale)")
    axes[0].legend(loc="upper left")
    axes[1].annotate(
        "tumour below control",
        xy=(3.1, 7e5),
        xytext=(1.4, 4e7),
        arrowprops=dict(arrowstyle="->", lw=0.8, color="#444444"),
        fontsize=7,
    )
    save(fig, "fig_5_6_sqstm1")


# Experiment 2 figures come from saved CoPheeMap outputs (make_figures_exp2.py);
# the functions above for 3_2, 3_3 and 4_2 drew the replaced shared-node build.
from thesis.figures import make_figures_exp2 as exp2  # noqa: E402

# ------------------------------------------------- algorithm boxes, Chapter IV
#
# Captioned as figures because the format check requires every captioned block
# to be a table or a figure, so an "Algorithm N" caption would need the checker
# changed. Rendered rather than set as body text so the indentation survives
# Word's paragraph handling, in the document's own serif face.

ALG_SPECTRAL = """Algorithm. Spectral embedding with the null-space repair.

Input   embedding graph G minus Y, dimensions d, seed
Output  d coordinates per node

 1  A  <- adjacency of G minus Y, symmetrized and binarized
 2  D  <- diag(row sums of A)
 3  L  <- I - D^(-1/2) A D^(-1/2)
 4  C  <- connected components of the undirected G minus Y
 5  W, lambda <- the C + d + 1 smallest eigenpairs of L, seeded
 6  sort W by ascending lambda
 7  z  <- count of numerically zero lambda
 8  if z < C then report the shortfall and drop C anyway
 9  return columns C to C + d - 1 of W

Dropping one vector is correct only when C = 1."""

ALG_FEATURES = """Algorithm. Pair features and logistic regression.

Input   embeddings u and v, associations Y, candidates script K,
        target sites S*, feature design, negative cap c = 50
Output  a rank for every candidate at every target site

 1  T <- {(k, s, 1) : (k, s) in Y}
 2  for each site s carrying a known association
 3      known <- {k : (k, s) in Y}
 4      N(s)  <- the first c members of script K not in known
 5      T     <- T union {(k, s, 0) : k in N(s)}
 6  for each (k, s, y) in T
 7      x(k, s) <- design(u(k), v(s), m(k, s), miss(k, s))
 8  scaler <- standardize on the matrix of x over T
 9  model  <- logistic regression on (scaler(x), y)
10  for each site s in S*
11      for each k in script K
12          f(k, s) <- model(scaler(x(k, s)))
13      order script K by descending f, ties by node identifier
14      rank(k | s) <- the position of k in that order
15  return rank

The design chooses which blocks of x are kept; see Table 4.3."""

ALG_NULL = """Algorithm. The null-model shift test and the candidate rule.

Input   two graphs H and C differing in one relation r, draws N = 50
Output  the candidate kinases

 1  rank_H, rank_C <- the previous algorithm on H and on C
 2  D(k, s) <- rank_C(k, s) - rank_H(k, s)
 3  T(k)    <- median of D(k, s) over the sites s
 4  for i = 1 to N
 5      C_i    <- C with relation r rewired, every degree preserved
 6      rank_i <- the previous algorithm on C_i
 7      T_i(k) <- median of rank_i(k, s) - rank_H(k, s) over s
 8  for each kinase k
 9      mu, sd <- mean and sd of |T_i(k)| over the N draws
10      if sd = 0 then hold k out as a degenerate null
11      z(k)   <- (|T(k)| - mu) / sd
12  p <- the one-sided normal tail of z, Holm corrected over the kinases
13  select k when |T(k)| > max_i |T_i(k)| and p(k) < 0.05
14  return the selected kinases

The margin, |T(k)| minus max_i |T_i(k)|, is an effect size and selects nothing."""


def _algorithm_box(text: str, name: str) -> None:
    lines = text.splitlines()
    fig = plt.figure(figsize=(6.0, 0.148 * len(lines) + 0.18))
    fig.text(
        0.012,
        0.985,
        text,
        va="top",
        ha="left",
        family="serif",
        size=8.2,
        linespacing=1.42,
    )
    fig.patches.append(
        plt.Rectangle(
            (0.002, 0.004),
            0.996,
            0.992,
            transform=fig.transFigure,
            fill=False,
            edgecolor="#444444",
            linewidth=0.8,
        )
    )
    save(fig, name)


def fig_4_4_algorithm_spectral() -> None:
    """Algorithm box: spectral embedding with the null-space repair."""
    _algorithm_box(ALG_SPECTRAL, "fig_4_4_alg_spectral")


def fig_4_5_algorithm_features() -> None:
    """Algorithm box: pair features and logistic regression."""
    _algorithm_box(ALG_FEATURES, "fig_4_5_alg_features")


def fig_4_6_algorithm_null() -> None:
    """Algorithm box: the null-model shift test and the candidate rule."""
    _algorithm_box(ALG_NULL, "fig_4_6_alg_null")


FIGURES = {
    "3_1": fig_3_1_schema,
    "3_2": exp2.fig_3_2_cophos,
    "3_3": exp2.fig_3_3_components,
    "4_1": fig_4_1_pipeline,
    "4_2": fig_4_3_seedcorr,
    "4_3": exp2.fig_4_3_spectrum,
    "4_4": fig_4_4_algorithm_spectral,
    "4_5": fig_4_5_algorithm_features,
    "4_6": fig_4_6_algorithm_null,
    "5_1": fig_5_1_null_vs_real,
    "5_2": fig_5_2_rank_sd,
    "5_3": fig_5_3_popularity,
    "5_4": fig_5_4_degree_rank,
    "5_5": exp2.fig_5_5_pct_improved,
    "5_6": exp2.fig_5_6_margins,
    "5_7": exp2.fig_5_7_activity,
}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--only", nargs="*", default=None, help="figure keys, e.g. 5_2 5_5")
    args = ap.parse_args()
    keys = args.only or list(FIGURES)
    ok, bad = [], []
    for k in keys:
        print(f"[{k}] {FIGURES[k].__doc__.splitlines()[0]}")
        try:
            FIGURES[k]()
            ok.append(k)
        except Exception:
            bad.append(k)
            print(f"  FAILED {k}")
            traceback.print_exc(limit=3)
    print(f"\n{len(ok)} figures written: {', '.join(ok)}")
    if bad:
        print(f"{len(bad)} FAILED: {', '.join(bad)}")


if __name__ == "__main__":
    main()
