"""Extra tables for the v4 overnight run, read from the after_v4 matrix cache.

    .venv312/Scripts/python -m scripts.copheemap.after_v4_extra --root outputs_v4/rank_shift_v3graph

Run after scripts/copheemap/after_v4.py (it builds ROOT/_cache). Adds, with the
paired_v3 functions so the rule is the v3 one:
  - seed control: median of d over all (site, kinase) pairs
  - candidates and the kinases closest to the rule, by margin, with % sites improved
  - the top v3 paired candidates (by v3 margin) and where they stand in v4
  - TopK gain at K = 5, 10, 20 under the same rule, v4 next to v3
  - the cancer top 5 at the focus sites, v3 vs v4
Writes ROOT/../after_<ROOT name>/after_v4_extra.txt.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from scripts.copheemap.after_v4 import FOCUS, V3_CACHE, V3_PAIRED, V3_REPORT, _axes
from scripts.copheemap.paired_v3 import KS, paired, rule

_L: list[str] = []


def say(s: str = "") -> None:
    print(s, flush=True)
    _L.append(s)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, required=True)
    a = ap.parse_args()
    cache = a.root / "_cache"
    out = a.root.parent / f"after_{a.root.name}"
    sites, kinases = _axes(a.root / "ranks_healthy_healthy_vs_cancer.csv.gz")
    gene = kinases.str.split(":").str[1]
    names = sorted(p.stem[: -len("_healthy")] for p in cache.glob("*_healthy.npy"))
    nulls = [n for n in names if n.startswith("nullseed")]
    per = {
        n: pd.DataFrame(
            paired(np.load(cache / f"{n}_healthy.npy"), np.load(cache / f"{n}_cancer.npy")),
            index=gene,
        )
        for n in names
    }
    res = per["real"].copy()
    for col in ["paired_median"] + [f"top{k}_gain" for k in KS]:
        res = res.join(rule(res[col], pd.DataFrame({n: per[n][col] for n in nulls}), col))
    v3 = pd.read_csv(V3_PAIRED, index_col=0)
    strat = pd.read_csv(V3_REPORT, index_col=0)[["stratum", "catalytic"]]
    res = res.join(strat)
    say(f"Extra tables, root {a.root}; nulls {len(nulls)}")

    sd = np.load(cache / "seed_cancer.npy").astype(float) - np.load(cache / "seed_healthy.npy")
    say(
        f"seed control: median d over all pairs {np.median(sd):.1f}; max |d| {np.abs(sd).max():.0f}"
    )
    say("")

    pc = res["paired_median_candidate"].astype(bool)
    say(f"Paired candidates {int(pc.sum())}, then the closest others, by margin over the null max:")
    say(
        f"{'kinase':<10}{'med d':>7}{'% better':>10}{'null max':>10}{'margin':>8}{'Holm':>8}  cand  stratum  catalytic"
    )
    top = res.sort_values("paired_median_margin", ascending=False).head(15)
    for k, r in top.iterrows():
        say(
            f"{k:<10}{r['paired_median']:>7.1f}{r['pct_improved']:>10.1f}{r['paired_median_null_max']:>10.1f}"
            f"{r['paired_median_margin']:>8.1f}{r['paired_median_holm_z']:>8.3f}  {'yes' if pc[k] else 'no ':<4}"
            f"  {r['stratum']:<8} {r['catalytic']}"
        )
    say("")

    v3c = v3.loc[v3["paired_median_candidate"].astype(bool)].sort_values(
        "paired_median_margin", ascending=False
    )
    same = np.sign(v3c["paired_median"]) == np.sign(res.loc[v3c.index, "paired_median"])
    say(
        f"v3 candidates (60): v4 median d has the same sign for {int(same.sum())}; "
        f"v4 beats all nulls for {int(res.loc[v3c.index, 'paired_median_beats_all'].sum())}"
    )
    say(
        f"{'kinase':<10}{'v3 med d':>9}{'v3 margin':>10}{'v4 med d':>9}{'v4 null max':>12}{'v4 margin':>10}"
    )
    for k, r in v3c.head(10).iterrows():
        q = res.loc[k]
        say(
            f"{k:<10}{r['paired_median']:>9.1f}{r['paired_median_margin']:>10.1f}{q['paired_median']:>9.1f}"
            f"{q['paired_median_null_max']:>12.1f}{q['paired_median_margin']:>10.1f}"
        )
    say(
        f"median null max of |median d|: v3 {v3['paired_median_null_max'].median():.1f}, "
        f"v4 {res['paired_median_null_max'].median():.1f}"
    )
    say("")

    say("TopK gain (cancer - healthy sites in the top K), same rule on |gain|:")
    say(
        f"{'K':>4}{'any top-K v3':>14}{'v4':>6}{'med |gain| v3':>15}{'v4':>7}{'cand v3':>9}{'v4':>5}{'& paired v4':>13}"
    )
    for k in KS:
        any3 = (v3[f"top{k}_cancer"] + v3[f"top{k}_healthy"]) > 0
        any4 = (res[f"top{k}_cancer"] + res[f"top{k}_healthy"]) > 0
        c4 = res[f"top{k}_gain_candidate"].astype(bool)
        say(
            f"{k:>4}{int(any3.sum()):>14}{int(any4.sum()):>6}"
            f"{v3.loc[any3, f'top{k}_gain'].abs().median():>15.1f}{res.loc[any4, f'top{k}_gain'].abs().median():>7.1f}"
            f"{int(v3[f'top{k}_gain_candidate'].astype(bool).sum()):>9}{int(c4.sum()):>5}{int((c4 & pc).sum()):>13}"
        )
        if c4.any():
            g = res.loc[c4, f"top{k}_gain"].sort_values()
            say(f"      K={k} candidates: " + ", ".join(f"{i} {int(v):+d}" for i, v in g.items()))
    say("")

    c4m = np.load(cache / "real_cancer.npy")
    c3m = np.load(V3_CACHE / "real_cancer.npy")
    s3, k3 = _axes(Path("outputs_v3/strict50/rank_shift/ranks_healthy_healthy_vs_cancer.csv.gz"))
    assert s3.equals(sites) and k3.equals(kinases)
    say("Focus sites, cancer top 5, v4 | v3:")
    for s in FOCUS:
        i = sites.get_loc(s)
        t4 = ", ".join(gene[np.argsort(c4m[i])[:5]])
        t3 = ", ".join(gene[np.argsort(c3m[i])[:5]])
        say(f"   {s[5:]:<13} {t4} | {t3}")
    (out / "after_v4_extra.txt").write_text("\n".join(_L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
