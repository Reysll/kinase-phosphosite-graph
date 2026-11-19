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
    """The pipeline, with the controls attached to what each one tests."""
    fig, ax = plt.subplots(figsize=(6.2, 3.6))
    ax.axis("off")
    steps = [
        "graph",
        "strip\nphosphorylates",
        "embed\nnodes",
        "pair\nfeatures",
        "logistic\nregression",
        "rank kinases\nper site",
    ]
    xs = np.linspace(0.08, 0.92, len(steps))
    for x, s in zip(xs, steps):
        ax.add_patch(
            plt.Rectangle((x - 0.065, 0.60), 0.13, 0.17, fc="#eef3f8", ec=C_MAIN, lw=1.0, zorder=2)
        )
        ax.text(x, 0.685, s, ha="center", va="center", fontsize=7.5, zorder=3)
    for a, b in zip(xs[:-1], xs[1:]):
        ax.annotate(
            "",
            xy=(b - 0.068, 0.685),
            xytext=(a + 0.068, 0.685),
            arrowprops=dict(arrowstyle="->", color="#555555", lw=0.9),
        )

    controls = [
        (xs[0], "degree-preserving\nnull", "is it the degree\nsequence?"),
        (xs[2], "seed control", "is it embedding\nrandomness?"),
        (xs[4], "popularity\nbaseline", "does the model beat\nthe annotation prior?"),
        (xs[5], "site-dependence\ndecomposition", "does the rank\ndepend on the site?"),
    ]
    for x, name, question in controls:
        ax.annotate(
            "",
            xy=(x, 0.40),
            xytext=(x, 0.585),
            arrowprops=dict(arrowstyle="->", color=C_ALT, lw=0.9, linestyle=":"),
        )
        ax.add_patch(
            plt.Rectangle((x - 0.085, 0.22), 0.17, 0.18, fc="#fdf3f3", ec=C_ALT, lw=0.9, zorder=2)
        )
        ax.text(x, 0.31, name, ha="center", va="center", fontsize=7, zorder=3, color=C_ALT)
        ax.text(x, 0.15, question, ha="center", va="top", fontsize=6.5, color="#555555")
    ax.text(
        0.5,
        0.92,
        "Two evaluation regimes consume the ranking: leave-one-out and predict-all",
        ha="center",
        fontsize=8,
    )
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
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
    """Per-dimension across-seed correlation under the three configurations."""
    import networkx as nx

    from src_prediction.embeddings.embedding_strategy import SpectralEmbeddingStrategy

    g = _healthy_embedding_graph()
    c = nx.number_connected_components(g)

    def fit(seed, drop):
        s = SpectralEmbeddingStrategy(dimensions=32, random_state=seed, drop_null_space=drop)
        return s.fit(g)

    def percorr(a, b):
        keys = sorted(set(a) & set(b))
        A = np.array([a[k] for k in keys])
        B = np.array([b[k] for k in keys])
        return np.array([abs(np.corrcoef(A[:, i], B[:, i])[0, 1]) for i in range(A.shape[1])])

    runs = {
        "k = 33, drop 1\n(original)": percorr(fit(42, False), fit(7, False)),
        f"k = C + 33, drop all C\n(the repair, C = {c})": percorr(fit(42, True), fit(7, True)),
    }
    fig, ax = plt.subplots(figsize=(6.8, 2.8))
    for i, ((label, v), col) in enumerate(zip(runs.items(), (C_ALT, C_MAIN))):
        ax.scatter(
            np.arange(1, len(v) + 1),
            v,
            s=18,
            color=col,
            label=f"{label}  median {np.median(v):.4f}, {(v > 0.9).sum()}/32 above 0.9",
            zorder=3 - i,
            alpha=0.9,
        )
    ax.axhline(0.9, color=C_GREY, lw=0.8, ls=":")
    ax.set_ylim(-0.03, 1.05)
    ax.set_xlabel("embedding dimension")
    ax.set_ylabel("|corr| between seeds 42 and 7")
    ax.legend(
        loc="upper left", bbox_to_anchor=(1.02, 1.0), borderaxespad=0, frameon=False
    )
    ax.set_title(
        f"Current union build, {len(g):,} nodes, C = {c}. The repair fixes the "
        "remaining dimensions.",
        fontsize=8.5,
    )
    save(fig, "fig_4_2_seedcorr")
    pd.DataFrame(runs).to_csv(OUT / "fig_4_2_seedcorr.csv", index=False)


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

FIGURES = {
    "3_1": fig_3_1_schema,
    "3_2": exp2.fig_3_2_cophos,
    "3_3": exp2.fig_3_3_components,
    "4_1": fig_4_1_pipeline,
    "4_2": fig_4_3_seedcorr,
    "4_3": exp2.fig_4_3_spectrum,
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
