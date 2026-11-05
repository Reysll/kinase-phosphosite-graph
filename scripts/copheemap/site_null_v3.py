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

Writes outputs_v3/site_null/site_null_pairs.csv and site_null_report.txt.
"""

from __future__ import annotations

import argparse
import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

SC = Path("outputs_v3/site_candidates")
OUT = Path("outputs_v3/site_null")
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


def _read(path: Path, kinases: set[str], sites: set[str]) -> pd.Series:
    it = pd.read_csv(path, usecols=COLS, chunksize=2_000_000)
    part = pd.concat(
        c.loc[c["kinase_node_id"].isin(kinases) & c["site_node_id"].isin(sites)] for c in it
    )
    return part.set_index(["kinase_node_id", "site_node_id"])["rank_in_site"]


def _gain(job: tuple[Path, Path, set[str], set[str]]) -> pd.Series:
    healthy, cancer, kinases, sites = job
    return _read(healthy, kinases, sites) - _read(cancer, kinases, sites)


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
    kinases, sites = set(pairs["kinase_node_id"]), set(pairs["site_node_id"])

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
        gains = dict(zip(jobs, ex.map(_gain, [(h, c, kinases, sites) for h, c in jobs.values()])))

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
    text = "\n".join(L)
    (args.out / "site_null_report.txt").write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
