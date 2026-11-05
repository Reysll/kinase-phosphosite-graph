"""Per-site null for the CoPheeMap site-level candidates.

    .venv312/Scripts/python -m scripts.copheemap.site_null_v3

Reads outputs_v3/rank_shift_sitenull/ (run_overnight_sitenull.ps1) by
default. The overnight run of 2026-11-05 already saved full per-site ranks for
every null, so the same analysis runs on it with

    .venv312/Scripts/python -m scripts.copheemap.site_null_v3 \\
        --real outputs_v3/rank_shift --nulls outputs_v3/rank_shift/nulls

It reads site_ranks_*.csv.gz when present (seconds) and the full ranks_*
files otherwise (a few minutes).

For each kinase-site pair:

  real gain   = healthy rank - cancer rank, in the real comparison
  null gain_i = healthy rank - rewired-cancer rank, in null i
  margin      = real gain - max_i null gain_i
  beats all   = real gain > every null gain

Pairs: the 320 in outputs_v3/site_candidates/top10_per_kinase.csv (the 36
kept ones flagged), plus CDK1, MAPK12, MAPK13 and CDKL5 at SQSTM1 T269 and
S272, and CDKL5 at its five RokaiXplorer targets.

Selection-adjusted version: for each kinase and each null, the null's own
top 10 gains over the measured sites. A pair passes when its real gain is
above the null's 10th-best gain in all nulls (passes_10th), and above the
null's best gain in all nulls (passes_best).

Also reports CDKL5's healthy and cancer ranks at SQSTM1 T269 and S272 in the
real graph and the nulls, and the top 15 site pairs with non-catalytic
kinases removed and ILK marked as a pseudokinase.

Writes outputs_v3/site_null/site_null_pairs.csv, site_null_report.txt and
site_candidates_catalytic_top15.csv.
"""

from __future__ import annotations

import argparse
import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

SC = Path("outputs_v3/site_candidates")
OUT = Path("outputs_v3/site_null")
DIFF = Path("outputs_v3/diffsites/diffsites_all.csv")
TOP_N = 10
TOP_PAIRS = 15
PSEUDOKINASES = {"ILK": "pseudokinase"}
SQSTM1 = ("SITE:SQSTM1-T269", "SITE:SQSTM1-S272")
WATCH = ("CDK1", "MAPK12", "MAPK13", "CDKL5")
# CDKL5's RokaiXplorer targets at minsubs 2, as matched in site_candidates.txt
CDKL5_TARGETS = (
    "SITE:RBMX-S261",
    "SITE:SQSTM1-T269",
    "SITE:SQSTM1-S272",
    "SITE:ELOA-S285",
    "SITE:MPLKIP-S40",
)
COLS = ["kinase_node_id", "site_node_id", "rank_in_site"]


def _file(d: Path, stem: str) -> Path:
    small = d / f"site_ranks_{stem}.csv.gz"
    return small if small.exists() else d / f"ranks_{stem}.csv.gz"


def _read(path: Path, kinases: set[str]) -> pd.Series:
    it = pd.read_csv(path, usecols=COLS, chunksize=2_000_000)
    part = pd.concat(c.loc[c["kinase_node_id"].isin(kinases)] for c in it)
    return part.set_index(["kinase_node_id", "site_node_id"])["rank_in_site"]


def _ranks(job: tuple[Path, Path, set[str]]) -> pd.DataFrame:
    """Healthy and cancer rank of the given kinases at every site."""
    healthy, cancer, kinases = job
    return pd.DataFrame({"healthy": _read(healthy, kinases), "cancer": _read(cancer, kinases)})


def _pairs() -> pd.DataFrame:
    top = pd.read_csv(SC / "top10_per_kinase.csv")
    top["kept"] = top["differential"] & top["direction_agrees"]
    top["set"] = "top10"
    extra = [(k, s) for k in WATCH for s in SQSTM1] + [("CDKL5", s) for s in CDKL5_TARGETS]
    extra = pd.DataFrame(extra, columns=["kinase", "site_node_id"]).drop_duplicates()
    extra["set"] = "watched"
    extra["kept"] = False
    p = pd.concat([top, extra], ignore_index=True)
    p = p.drop_duplicates(["kinase", "site_node_id"], keep="first")
    p["kinase_node_id"] = "PROTEIN:" + p["kinase"]
    return p


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--real", type=Path, default=Path("outputs_v3/rank_shift_sitenull"))
    ap.add_argument("--nulls", type=Path, default=None, help="default: <real>/nulls")
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--workers", type=int, default=6)
    args = ap.parse_args()
    nulls_dir = args.nulls or args.real / "nulls"

    pairs = _pairs()
    kinases = set(pairs["kinase_node_id"])

    tags = sorted(
        m.group(1)
        for f in nulls_dir.glob("*rank_shift_summary_nullseed*.txt")
        if (m := re.search(r"(nullseed\d+)", f.name))
    )
    if not tags:
        raise SystemExit(f"no finished nulls (rank_shift_summary_nullseed*.txt) in {nulls_dir}")
    jobs = {
        "real": (
            _file(args.real, "healthy_healthy_vs_cancer"),
            _file(args.real, "cancer_healthy_vs_cancer"),
        )
    }
    for t in tags:
        jobs[t] = (_file(nulls_dir, f"healthy_{t}"), _file(nulls_dir, f"cancer_null_{t}"))
    missing = [str(p) for pair in jobs.values() for p in pair if not p.exists()]
    if missing:
        raise SystemExit("missing rank files:\n  " + "\n  ".join(missing))

    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        ranks = dict(zip(jobs, ex.map(_ranks, [(h, c, kinases) for h, c in jobs.values()])))
    gains = {t: r["healthy"] - r["cancer"] for t, r in ranks.items()}

    # selection-adjusted null: each null's own top 10 gains per kinase, over
    # the measured sites the real top 10 was drawn from
    measured = set(pd.read_csv(DIFF, usecols=["site_node_id"])["site_node_id"])
    tenth, best = {}, {}
    for t in tags:
        g = gains[t]
        g = g.loc[g.index.get_level_values("site_node_id").isin(measured)]
        top = g.groupby(level="kinase_node_id").nlargest(TOP_N).droplevel(0)
        by_k = top.groupby(level="kinase_node_id")
        tenth[t], best[t] = by_k.min(), by_k.max()
    tenth, best = pd.DataFrame(tenth), pd.DataFrame(best)

    idx = pd.MultiIndex.from_frame(pairs[["kinase_node_id", "site_node_id"]])
    real = gains.pop("real").reindex(idx)
    null = pd.DataFrame({t: g.reindex(idx) for t, g in gains.items()})
    pairs = pairs.reset_index(drop=True)
    pairs["real_gain"] = real.to_numpy()
    pairs["null_max_gain"] = null.max(axis=1).to_numpy()
    pairs["null_min_gain"] = null.min(axis=1).to_numpy()
    pairs["null_median_gain"] = null.median(axis=1).to_numpy()
    pairs["margin"] = pairs["real_gain"] - pairs["null_max_gain"]
    pairs["n_nulls"] = null.notna().sum(axis=1).to_numpy()
    pairs["n_nulls_ge_real"] = null.ge(real, axis=0).sum(axis=1).to_numpy()
    pairs["beats_all_nulls"] = (pairs["n_nulls_ge_real"] == 0) & (pairs["n_nulls"] == len(tags))
    t10 = tenth.reindex(pairs["kinase_node_id"]).to_numpy()
    tb = best.reindex(pairs["kinase_node_id"]).to_numpy()
    rg = pairs["real_gain"].to_numpy()[:, None]
    pairs["null_10th_max"] = t10.max(axis=1)
    pairs["n_nulls_beat_10th"] = (rg > t10).sum(axis=1)
    pairs["passes_10th"] = pairs["n_nulls_beat_10th"] == len(tags)
    pairs["null_best_max"] = tb.max(axis=1)
    pairs["n_nulls_beat_best"] = (rg > tb).sum(axis=1)
    pairs["passes_best"] = pairs["n_nulls_beat_best"] == len(tags)
    if "rank_gain" in pairs:
        known = pairs["rank_gain"].notna()
        mismatch = int((pairs.loc[known, "rank_gain"] != pairs.loc[known, "real_gain"]).sum())
    else:
        mismatch = 0

    order = ["set", "kept", "kinase", "site_node_id", "real_gain", "null_max_gain", "margin"]
    rest = [c for c in pairs.columns if c not in order and c != "kinase_node_id"]
    pairs = pairs[order + rest].sort_values(
        ["set", "kept", "margin"], ascending=[True, False, False]
    )
    args.out.mkdir(parents=True, exist_ok=True)
    pairs.to_csv(args.out / "site_null_pairs.csv", index=False)

    kept = pairs.loc[pairs["kept"]].sort_values("margin", ascending=False)
    top10 = pairs.loc[pairs["set"] == "top10"]
    L = [
        "Per-site null, CoPheeMap site-level candidates",
        "Generated by scripts/copheemap/site_null_v3.py",
        "",
        f"real comparison : {args.real}",
        f"nulls           : {nulls_dir} ({len(tags)} finished)",
        f"rank files      : {'site_ranks_*' if 'site_ranks_' in jobs['real'][0].name else 'full ranks_*'}",
        f"real gain differing from top10_per_kinase.csv: {mismatch} pairs",
        "",
        "margin = real rank gain - max null rank gain at that site (ranks)",
        "",
        f"{'':<46}{'pairs':>7}{'beat all':>10}{'median margin':>15}",
    ]
    for name, s in (
        ("top 10 per kinase", top10),
        ("  kept (differential, direction agrees)", kept),
    ):
        L.append(
            f"{name:<46}{len(s):>7}{int(s['beats_all_nulls'].sum()):>10}{s['margin'].median():>15.1f}"
        )
    L += ["", "Kept pairs, by margin:", ""]
    hdr = "{:<9}{:<22}{:>6}{:>9}{:>8}{:>6}{:>7}  {}"
    L.append(hdr.format("kinase", "site", "gain", "null max", "margin", ">=", "beats", "catalytic"))
    for _, r in kept.iterrows():
        L.append(
            hdr.format(
                r["kinase"],
                r["site_node_id"].replace("SITE:", ""),
                f"{r['real_gain']:.0f}",
                f"{r['null_max_gain']:.0f}",
                f"{r['margin']:+.0f}",
                int(r["n_nulls_ge_real"]),
                "yes" if r["beats_all_nulls"] else "no",
                r.get("catalytic", ""),
            )
        )
    L += ["", "'>=' is the number of nulls whose gain is at least the real gain.", ""]
    L += ["Watched pairs (a negative gain is a loss; null min is the largest null loss):", ""]
    hdr2 = "{:<9}{:<22}{:>6}{:>9}{:>9}{:>8}{:>7}"
    L.append(hdr2.format("kinase", "site", "gain", "null min", "null max", "margin", "beats"))
    w = pairs.loc[pairs["kinase"].isin(WATCH) & pairs["site_node_id"].isin(set(CDKL5_TARGETS))]
    w = w.loc[(w["kinase"] == "CDKL5") | w["site_node_id"].isin(SQSTM1)]
    for _, r in w.sort_values(["kinase", "site_node_id"]).iterrows():
        L.append(
            hdr2.format(
                r["kinase"],
                r["site_node_id"].replace("SITE:", ""),
                f"{r['real_gain']:.0f}",
                f"{r['null_min_gain']:.0f}",
                f"{r['null_max_gain']:.0f}",
                f"{r['margin']:+.0f}",
                "yes" if r["beats_all_nulls"] else "no",
            )
        )

    # ---- selection-adjusted null -----------------------------------------
    L += [
        "",
        "=" * 76,
        "Selection-adjusted null",
        "=" * 76,
        f"For each kinase and each null: that null's own top {TOP_N} gains over the",
        "measured sites. A pair passes the 10th-best test when its real gain is",
        f"above the null's {TOP_N}th-best gain in all {len(tags)} nulls, and the best test",
        "when it is above the null's best gain in all of them.",
        "",
        f"{'':<46}{'pairs':>7}{'10th-best':>11}{'best':>7}",
    ]
    for name, s in (
        ("top 10 per kinase", top10),
        ("  kept (differential, direction agrees)", kept),
    ):
        L.append(
            f"{name:<46}{len(s):>7}{int(s['passes_10th'].sum()):>11}{int(s['passes_best'].sum()):>7}"
        )

    # ---- CDKL5 at SQSTM1, in ranks -----------------------------------------
    L += [
        "",
        "CDKL5 at SQSTM1. Rank 1 is the best of 435 kinases, so a higher rank",
        "number is worse.",
        "",
        "{:<14}{:>9}{:>9}{:>16}{:>16}".format(
            "site", "healthy", "cancer", "null cancer", "null healthy"
        ),
    ]
    for s in SQSTM1:
        key = ("PROTEIN:CDKL5", s)
        rc = [ranks[t].at[key, "cancer"] for t in tags]
        rh = [ranks[t].at[key, "healthy"] for t in tags]
        L.append(
            "{:<14}{:>9}{:>9}{:>16}{:>16}".format(
                s.replace("SITE:", ""),
                int(ranks["real"].at[key, "healthy"]),
                int(ranks["real"].at[key, "cancer"]),
                f"{min(rc)} to {max(rc)}",
                f"{min(rh)} to {max(rh)}",
            )
        )

    # ---- top 15 site pairs, catalytic kinases only ---------------------------
    sc = pd.read_csv(SC / "site_candidates.csv")
    sc = sc.loc[sc["catalytic"] == "yes"].head(TOP_PAIRS).copy()
    res = pairs.set_index(["kinase", "site_node_id"])
    for c in ("passes_10th", "n_nulls_beat_10th", "passes_best", "n_nulls_beat_best"):
        sc[c] = [res.at[(k, s), c] for k, s in zip(sc["kinase"], sc["site_node_id"])]
    sc["note"] = sc["kinase"].map(PSEUDOKINASES).fillna("")
    sc.insert(0, "rank", range(1, len(sc) + 1))
    sc.to_csv(args.out / "site_candidates_catalytic_top15.csv", index=False)
    L += [
        "",
        f"Top {TOP_PAIRS} site pairs, non-catalytic kinases removed (same order as",
        f"site_candidates.csv; 10th and best are the number of nulls beaten, of {len(tags)}):",
        "",
    ]
    hdr3 = "{:>3} {:<9}{:<22}{:>7}{:>7}{:>8}{:>10}{:>8}{:>5}{:>6}{:>6}  {}"
    L.append(
        hdr3.format(
            "#",
            "kinase",
            "site",
            "health",
            "cancer",
            "log2FC",
            "BH",
            "ZScore",
            "dir",
            "10th",
            "best",
            "note",
        )
    )
    for _, x in sc.iterrows():
        L.append(
            hdr3.format(
                x["rank"],
                x["kinase"],
                x["site_node_id"].replace("SITE:", ""),
                int(x["rank_healthy"]),
                int(x["rank_cancer"]),
                f"{x['log2fc']:.2f}",
                f"{x['bh']:.1e}",
                f"{x['rokai_zscore']:.2f}",
                x["rokai_direction"],
                int(x["n_nulls_beat_10th"]),
                int(x["n_nulls_beat_best"]),
                x["note"],
            )
        )
    text = "\n".join(L)
    (args.out / "site_null_report.txt").write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
