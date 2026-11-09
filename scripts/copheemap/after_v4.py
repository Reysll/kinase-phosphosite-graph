"""Analysis after run_overnight_v4.ps1 (pathway nodes + motif feature, strict set).

    .venv312/Scripts/python -m scripts.copheemap.after_v4
    .venv312/Scripts/python -m scripts.copheemap.after_v4 --root DIR   # another run directory

A few minutes: the saved per-site ranks (real, seed control, every finished
null) are turned into site x kinase matrices (cached under ROOT/_cache, four
at a time), then, with the functions of scripts/copheemap/paired_v3.py so the
rule is exactly the v3 one:

  1. paired shift per kinase: median and mean of d = cancer rank - healthy
     rank over the measured sites, % of sites with d < 0 (better in tumor)
  2. null comparison and the candidate rule: |median d| beats every null AND
     the one-sided z test is Holm < 0.05 (a null with SD 0 is held out)
  3. the seed control (healthy twice, spectral seeds 42 and 7)
  4. strata, catalytic and Test 2 shares of the candidates
  5. comparison with the 60 v3 paired candidates (outputs_v3/paired)
  6. site specificity: distinct kinases in the top 10 over all measured
     sites, and the median rank of the known PSP pairs, v3 vs v4
  7. the eight focus sites: top 10 in healthy and cancer and the rank of
     every PSP kinase, v3 vs v4, with motif percentiles
  8. outputs_v4/kinase_report.csv: outputs_v3/kinase_report.csv plus the v4
     columns (prefix v4_)

Writes outputs_v4/after_v4/ (after_v4.txt, focus_sites_v4.csv) and the kinase report;
with --root DIR, DIR/../after_<name of DIR>/ instead.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from scripts.copheemap.paired_v3 import _matrix, paired, rule

ROOT = Path("outputs_v4/rank_shift")
OUT = Path("outputs_v4/after_v4")
V3_CACHE = Path("outputs_v3/paired/_cache")
V3_RANKS = Path("outputs_v3/strict50/rank_shift/ranks_healthy_healthy_vs_cancer.csv.gz")
V3_PAIRED = Path("outputs_v3/paired/paired_kinases.csv")
V3_REPORT = Path("outputs_v3/kinase_report.csv")
EDGES = Path("outputs_v4/graph/copheemap_pw_edges.csv.gz")
MOTIF = Path("outputs_v4/kinlib/motif_percentile_all.csv.gz")
FOCUS = [
    "SITE:NPM1-S254",
    "SITE:NPM1-T199",
    "SITE:NPM1-S70",
    "SITE:SQSTM1-T269",
    "SITE:SQSTM1-S272",
    "SITE:TOP2A-S1106",
    "SITE:TPX2-S738",
    "SITE:MCM2-S139",
]
WORKERS = 4
_L: list[str] = []


def say(s: str = "") -> None:
    print(s, flush=True)
    _L.append(s)


def _axes(path: Path) -> tuple[pd.Index, pd.Index]:
    df = pd.read_csv(path, usecols=["kinase_node_id", "site_node_id"])
    return pd.Index(sorted(df["site_node_id"].unique())), pd.Index(
        sorted(df["kinase_node_id"].unique())
    )


def _runs(root: Path) -> list[tuple[str, Path, Path]]:
    out = [
        (
            "real",
            root / "ranks_healthy_healthy_vs_cancer.csv.gz",
            root / "ranks_cancer_healthy_vs_cancer.csv.gz",
        )
    ]
    if (root / "rank_shift_summary_seedcontrol.txt").exists():
        out.append(
            (
                "seed",
                root / "ranks_healthy_seedA_seedcontrol.csv.gz",
                root / "ranks_healthy_seedB_seedcontrol.csv.gz",
            )
        )
    for f in sorted((root / "nulls").glob("rank_shift_summary_nullseed*.txt")):
        t = f.stem.split("_")[-1]
        out.append(
            (
                t,
                root / "nulls" / f"ranks_healthy_{t}.csv.gz",
                root / "nulls" / f"ranks_cancer_null_{t}.csv.gz",
            )
        )
    return out


def _load(
    root: Path, sites: pd.Index, kinases: pd.Index, cache: Path
) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    cache.mkdir(parents=True, exist_ok=True)
    runs = _runs(root)
    jobs = [
        (src, cache / f"{n}_{side}.npy", sites, kinases)
        for n, h, c in runs
        for side, src in (("healthy", h), ("cancer", c))
    ]
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        list(ex.map(_matrix, jobs))
    return {
        n: (np.load(cache / f"{n}_healthy.npy"), np.load(cache / f"{n}_cancer.npy"))
        for n, _, _ in runs
    }


def _strata(res: pd.DataFrame, c: pd.Series) -> str:
    return ", ".join(
        f"{s} {int((c & (res['stratum'] == s)).sum())}/{int((res['stratum'] == s).sum())} "
        f"({(c & (res['stratum'] == s)).sum() / max(1, (res['stratum'] == s).sum()):.1%})"
        for s in ("poor", "average", "rich")
    )


def _specificity(
    m: np.ndarray, kinases: pd.Index, known: np.ndarray
) -> tuple[int, float, int, int]:
    top = np.unique(np.where(m <= 10)[1])
    kr = m[known]
    return len(top), float(np.median(kr)), int((kr <= 10).sum()), int((kr <= 20).sum())


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", type=Path, default=ROOT)
    ap.add_argument("--cache", type=Path, default=None, help="matrix cache; default ROOT/_cache")
    a = ap.parse_args()
    out = a.root.parent / f"after_{a.root.name}" if a.root != ROOT else OUT
    out.mkdir(parents=True, exist_ok=True)

    sites, kinases = _axes(a.root / "ranks_healthy_healthy_vs_cancer.csv.gz")
    mats = _load(a.root, sites, kinases, a.cache or a.root / "_cache")
    nulls = sorted(n for n in mats if n.startswith("nullseed"))
    gene = kinases.str.split(":").str[1]
    say("After run_overnight_v4: pathway nodes (patch F) + motif feature (patch G), strict set")
    say(
        f"Generated by scripts/copheemap/after_v4.py; root {a.root}; {len(sites):,} sites x "
        f"{len(kinases)} kinases; nulls {len(nulls)}; seed control {'yes' if 'seed' in mats else 'no'}"
    )
    say("")

    # ---- 1-2. paired shift and the rule ------------------------------------
    per = {n: pd.DataFrame(paired(*mats[n]), index=gene) for n in mats}
    res = per["real"].copy()
    if nulls:
        res = res.join(
            rule(
                res["paired_median"],
                pd.DataFrame({n: per[n]["paired_median"] for n in nulls}),
                "paired_median",
            )
        )
        res["pct_improved_null_mean"] = pd.DataFrame(
            {n: per[n]["pct_improved"] for n in nulls}
        ).mean(axis=1)
    else:
        res["paired_median_candidate"] = False
    v3k = pd.read_csv(V3_REPORT, index_col=0)
    for c in ("stratum", "catalytic", "test2"):
        res[c] = v3k[c].reindex(res.index)
    cand = res["paired_median_candidate"].astype(bool)
    say("1-2. Paired shift, candidate rule (beat every null AND z Holm < 0.05)")
    say(
        f"   median |median d| {res['paired_median'].abs().median():.1f} ranks; median % improved "
        f"{res['pct_improved'].median():.1f}%"
    )
    if nulls:
        nm = pd.DataFrame({n: per[n]["paired_median"].abs() for n in nulls})
        say(
            f"   null median |median d| {nm.median(axis=0).median():.1f}; beat all nulls "
            f"{int(res['paired_median_beats_all'].sum())}; degenerate nulls "
            f"{int(res['paired_median_degenerate_null'].sum())}"
        )
    say(
        f"   candidates {int(cand.sum())}; gained in tumor {int((cand & (res['paired_median'] < 0)).sum())}"
    )
    say(f"   strata: {_strata(res, cand)}")
    say(
        f"   catalytic yes among candidates {int((cand & (res['catalytic'] == 'yes')).sum())}; Test 2 "
        + ", ".join(
            f"{t} {int((cand & (res['test2'] == t)).sum())}" for t in ("both", "phospho", "protein")
        )
    )

    # ---- 3. seed control -------------------------------------------------
    if "seed" in per:
        s = per["seed"]["paired_median"].abs()
        say(
            f"3. seed control: kinases with |median d| > 0 {int((s > 0).sum())} of {len(s)}; largest {s.max():.1f}"
        )

    # ---- 5. v3 comparison ------------------------------------------------
    v3 = (
        pd.read_csv(V3_PAIRED, index_col=0)["paired_median_candidate"]
        .astype(bool)
        .reindex(res.index, fill_value=False)
    )
    say(
        f"5. v3 paired candidates {int(v3.sum())}; v4 {int(cand.sum())}; both {int((v3 & cand).sum())}; "
        f"Jaccard {(v3 & cand).sum() / max(1, (v3 | cand).sum()):.3f}"
    )
    say(f"   v3 only: {', '.join(sorted(res.index[v3 & ~cand])) or 'none'}")
    say(f"   v4 only: {', '.join(sorted(res.index[~v3 & cand])) or 'none'}")
    both = res.index[v3 & cand]
    if len(both):
        v3d = pd.read_csv(V3_PAIRED, index_col=0)["paired_median"]
        say(
            f"   same direction among both: {int((np.sign(v3d[both]) == np.sign(res.loc[both, 'paired_median'])).sum())} of {len(both)}"
        )

    # ---- 6. site specificity ----------------------------------------------
    e = pd.read_csv(EDGES, usecols=["source", "target", "relation"])
    psp = e.loc[e["relation"] == "phosphorylates"]
    si, ki = sites.get_indexer(psp["target"]), kinases.get_indexer(psp["source"])
    known = np.zeros((len(sites), len(kinases)), dtype=bool)
    known[si[(si >= 0) & (ki >= 0)], ki[(si >= 0) & (ki >= 0)]] = True
    v3_s, v3_k = _axes(V3_RANKS) if (V3_CACHE / "real_healthy.npy").exists() else (None, None)
    say(
        "6. Site specificity over all measured sites (distinct kinases in any top 10; known PSP pairs)"
    )
    say(f"   {'':<16}{'distinct top-10':>16}{'known median':>14}{'in top 10':>11}{'in top 20':>11}")
    for side, j in (("healthy", 0), ("cancer", 1)):
        if v3_s is not None and v3_s.equals(sites) and v3_k.equals(kinases):
            m3 = np.load(V3_CACHE / f"real_{side}.npy")
            d, med, t10, t20 = _specificity(m3, kinases, known)
            say(f"   v3 {side:<12}{d:>16}{med:>14.1f}{t10:>11}{t20:>11}")
        d, med, t10, t20 = _specificity(mats["real"][j], kinases, known)
        say(f"   v4 {side:<12}{d:>16}{med:>14.1f}{t10:>11}{t20:>11}")
        res[f"top10_sites_{side}"] = (mats["real"][j] <= 10).sum(axis=0)
    say(f"   known PSP pairs in the strict set: {int(known.sum()):,}")

    # ---- 7. focus sites ----------------------------------------------------
    motif = pd.read_csv(MOTIF, index_col=0)
    rows = []
    have3 = v3_s is not None and v3_s.equals(sites) and v3_k.equals(kinases)
    m3 = {s: np.load(V3_CACHE / f"real_{s}.npy") for s in ("healthy", "cancer")} if have3 else {}
    say("7. Focus sites: v4 cancer top 10; PSP kinases as rank healthy->cancer, v4 (v3)")
    for s in FOCUS:
        if s not in sites:
            say(f"   {s[5:]}: not in the strict set")
            continue
        i = sites.get_loc(s)
        h4, c4 = mats["real"][0][i], mats["real"][1][i]
        ks = sorted(psp.loc[psp["target"] == s, "source"])
        lists = {
            "PSP known": ks,
            "top10 healthy v4": list(kinases[np.argsort(h4)[:10]]),
            "top10 cancer v4": list(kinases[np.argsort(c4)[:10]]),
        }
        if have3:
            lists["top10 cancer v3"] = list(kinases[np.argsort(m3["cancer"][i])[:10]])
        for role, kl in lists.items():
            for k in kl:
                j = kinases.get_loc(k) if k in kinases else None
                rows.append(
                    {
                        "site": s[5:],
                        "list": role,
                        "kinase": k.split(":")[1],
                        "in_test2": j is not None,
                        "v4_rank_healthy": int(h4[j]) if j is not None else np.nan,
                        "v4_rank_cancer": int(c4[j]) if j is not None else np.nan,
                        "v3_rank_healthy": int(m3["healthy"][i, j])
                        if (have3 and j is not None)
                        else np.nan,
                        "v3_rank_cancer": int(m3["cancer"][i, j])
                        if (have3 and j is not None)
                        else np.nan,
                        "motif_percentile": motif.at[s, k]
                        if (s in motif.index and k in motif.columns)
                        else np.nan,
                    }
                )
        kn = ", ".join(
            f"{k.split(':')[1]} {int(h4[kinases.get_loc(k)])}->{int(c4[kinases.get_loc(k)])}"
            + (
                f" ({int(m3['healthy'][i, kinases.get_loc(k)])}->{int(m3['cancer'][i, kinases.get_loc(k)])})"
                if have3
                else ""
            )
            if k in kinases
            else f"{k.split(':')[1]} not Test 2"
            for k in ks
        )
        say(f"   {s[5:]:<13} top10: {', '.join(x.split(':')[1] for x in lists['top10 cancer v4'])}")
        say(f"   {'':<13} PSP: {kn or 'none'}")
    pd.DataFrame(rows).to_csv(out / "focus_sites_v4.csv", index=False)

    # ---- 8. kinase report --------------------------------------------------
    keep = [c for c in res.columns if c not in ("stratum", "catalytic", "test2")]
    rep = v3k.join(res[keep].add_prefix("v4_"))
    rep["v3_paired_candidate"] = v3.reindex(rep.index)
    rep = rep.sort_values(
        ["v4_paired_median_candidate", "v4_paired_median_margin"]
        if nulls
        else ["v4_paired_median"],
        ascending=False,
    )
    Path("outputs_v4").mkdir(exist_ok=True)
    target = Path("outputs_v4/kinase_report.csv") if a.root == ROOT else out / "kinase_report.csv"
    rep.to_csv(target)
    say(f"8. wrote {target} ({len(rep)} rows, {rep.shape[1]} columns)")
    (out / "after_v4.txt").write_text("\n".join(_L) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
