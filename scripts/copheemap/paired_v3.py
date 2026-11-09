"""Paired rank shift and top-K gain on the strict set, against the 50 nulls.

    .venv312/Scripts/python -m scripts.copheemap.paired_v3            # steps 1 and 2
    .venv312/Scripts/python -m scripts.copheemap.paired_v3 --motif    # step 5

No rerun. Reads the strict rank files (299 Test 2 kinases re-ranked 1-299,
13,051 measured sites) in outputs_v3/strict50/rank_shift/ and its nulls/.

Paired shift. For each kinase and site, d = cancer rank - healthy rank. Per
kinase: median(d), mean(d) and the % of sites with d < 0 (better in tumor).
The current median_rank_delta, median(cancer) - median(healthy), drops this
pairing. Each null is the null run's own healthy pass against its rewired
cancer pass, treated the same way.

Candidate rule, as for the unpaired shift: |median(d)| beats every null
|median(d)| AND the one-sided z test (real against the null mean and SD)
is Holm < 0.05. A null with SD 0 is held out of the z family, so its kinase
cannot pass.

Top-K gain. Per kinase, (sites where it is in the top K in cancer) minus
(the same in healthy), K = 5, 10, 20 of 299, with the same rule on |gain|.

--motif (step 5, post hoc). At each site only kinases with a Kinase Library
motif percentile >= 90 are kept and re-ranked among themselves in their
existing order, in the real run and every null; the paired shift and the
rule are then redone. A kinase is summarised over the sites where it is kept.

Matrices are cached as int16 .npy in outputs_v3/paired/_cache/ (about 0.8 GB).
Writes outputs_v3/paired/ (or outputs_v3/paired_motif/).
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

SRS = Path("outputs_v3/strict50/rank_shift")
HOLM = Path("outputs_v3/strict50/holm/test3/test3_v3_kinases.csv")
MOTIF = Path("outputs_v3/kinlib/motif_percentile_ours.csv.gz")
CACHE = Path("outputs_v3/paired/_cache")
KS = (5, 10, 20)
MOTIF_MIN = 90.0
WORKERS = 4


def holm(p: np.ndarray) -> np.ndarray:
    n = len(p)
    order = np.argsort(p)
    adj = np.maximum.accumulate(p[order] * (n - np.arange(n)))
    out = np.empty(n)
    out[order] = np.clip(adj, 0, 1)
    return out


def axes() -> tuple[pd.Index, pd.Index]:
    df = pd.read_csv(
        SRS / "ranks_healthy_healthy_vs_cancer.csv.gz", usecols=["kinase_node_id", "site_node_id"]
    )
    return pd.Index(sorted(df["site_node_id"].unique())), pd.Index(
        sorted(df["kinase_node_id"].unique())
    )


def _matrix(job: tuple) -> str:
    src, dst, sites, kinases = job
    if dst.exists():
        return dst.name
    df = pd.read_csv(src, usecols=["kinase_node_id", "site_node_id", "rank_in_site"])
    i, j = sites.get_indexer(df["site_node_id"]), kinases.get_indexer(df["kinase_node_id"])
    if (i < 0).any() or (j < 0).any():
        raise ValueError(f"{src}: site or kinase outside the strict axes")
    m = np.zeros((len(sites), len(kinases)), dtype=np.int16)
    m[i, j] = df["rank_in_site"].to_numpy()
    if (m == 0).any():
        raise ValueError(f"{src}: incomplete matrix")
    np.save(dst, m)
    return dst.name


def runs() -> list[tuple[str, Path, Path]]:
    """(name, healthy file, cancer file): the real run, then every null."""
    out = [
        (
            "real",
            SRS / "ranks_healthy_healthy_vs_cancer.csv.gz",
            SRS / "ranks_cancer_healthy_vs_cancer.csv.gz",
        )
    ]
    for f in sorted((SRS / "nulls").glob("rank_shift_summary_nullseed*.txt")):
        t = f.stem.split("_")[-1]
        out.append(
            (
                t,
                SRS / "nulls" / f"ranks_healthy_{t}.csv.gz",
                SRS / "nulls" / f"ranks_cancer_null_{t}.csv.gz",
            )
        )
    return out


def load_all(sites: pd.Index, kinases: pd.Index) -> list[tuple[str, Path, Path]]:
    CACHE.mkdir(parents=True, exist_ok=True)
    rs = runs()
    jobs = [
        (src, CACHE / f"{name}_{side}.npy", sites, kinases)
        for name, h, c in rs
        for side, src in (("healthy", h), ("cancer", c))
    ]
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        for k, n in enumerate(ex.map(_matrix, jobs), 1):
            if k % 20 == 0:
                print(f"  cached {k}/{len(jobs)}", flush=True)
    return [
        (name, CACHE / f"{name}_healthy.npy", CACHE / f"{name}_cancer.npy") for name, _, _ in rs
    ]


def rerank(m: np.ndarray, keep: np.ndarray) -> np.ndarray:
    """Ranks among the kept kinases of each site, in the existing order; float, NaN elsewhere."""
    big = np.where(keep, m, np.iinfo(np.int16).max).astype(np.int32)
    r = big.argsort(axis=1).argsort(axis=1).astype(float) + 1
    r[~keep] = np.nan
    return r


def paired(h: np.ndarray, c: np.ndarray) -> dict[str, np.ndarray]:
    d = c.astype(float) - h.astype(float)
    with np.errstate(invalid="ignore"):
        out = {
            "paired_median": np.nanmedian(d, axis=0),
            "paired_mean": np.nanmean(d, axis=0),
            "pct_improved": 100 * np.nansum(d < 0, axis=0) / np.sum(~np.isnan(d), axis=0),
            "n_sites": np.sum(~np.isnan(d), axis=0),
            "unpaired_delta": np.nanmedian(c, axis=0) - np.nanmedian(h, axis=0),
        }
    for k in KS:
        out[f"top{k}_cancer"] = np.nansum(c <= k, axis=0)
        out[f"top{k}_healthy"] = np.nansum(h <= k, axis=0)
        out[f"top{k}_gain"] = out[f"top{k}_cancer"] - out[f"top{k}_healthy"]
    return out


def rule(real: pd.Series, nulls: pd.DataFrame, prefix: str) -> pd.DataFrame:
    """beat every null on |stat| AND one-sided z test, Holm < 0.05; SD 0 held out."""
    ra, na = real.abs(), nulls.abs()
    sd = na.std(axis=1, ddof=1)
    df = pd.DataFrame(
        {
            f"{prefix}_null_mean": na.mean(axis=1),
            f"{prefix}_null_sd": sd,
            f"{prefix}_null_max": na.max(axis=1),
        }
    )
    df[f"{prefix}_margin"] = ra - df[f"{prefix}_null_max"]
    df[f"{prefix}_beats_all"] = ra > df[f"{prefix}_null_max"]
    z = np.where(sd.fillna(0) > 0, (ra - df[f"{prefix}_null_mean"]) / sd.where(sd > 0), np.nan)
    p = stats.norm.sf(z)
    df[f"{prefix}_degenerate_null"] = ~(sd.fillna(0) > 0)
    df[f"{prefix}_holm_z"] = np.nan
    ok = ~np.isnan(p)
    df.loc[ok, f"{prefix}_holm_z"] = holm(p[ok])
    df[f"{prefix}_candidate"] = df[f"{prefix}_beats_all"] & (df[f"{prefix}_holm_z"] < 0.05)
    return df


def motif_mask(sites: pd.Index, kinases: pd.Index) -> np.ndarray:
    m = pd.read_csv(MOTIF, index_col=0)
    m = m.reindex(index=sites, columns=kinases)
    return (m >= MOTIF_MIN).to_numpy()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--motif", action="store_true")
    a = ap.parse_args()
    out = Path("outputs_v3/paired_motif" if a.motif else "outputs_v3/paired")
    out.mkdir(parents=True, exist_ok=True)

    sites, kinases = axes()
    print(f"strict axes: {len(sites):,} sites x {len(kinases)} kinases", flush=True)
    files = load_all(sites, kinases)
    keep = motif_mask(sites, kinases) if a.motif else None

    per_run = {}
    for name, hf, cf in files:
        h, c = np.load(hf), np.load(cf)
        if keep is not None:
            h, c = rerank(h, keep), rerank(c, keep)
        per_run[name] = pd.DataFrame(paired(h, c), index=kinases)
    real = per_run.pop("real")
    names = sorted(per_run)
    print(f"nulls: {len(names)}", flush=True)
    stat_cols = ["paired_median"] + ([] if a.motif else [f"top{k}_gain" for k in KS])
    res = real.copy()
    for col in stat_cols:
        nulls = pd.DataFrame({n: per_run[n][col] for n in names})
        res = res.join(rule(real[col], nulls, col))
    # null summaries of the other per-kinase measures, for the report
    for col in ("paired_mean", "pct_improved"):
        nn = pd.DataFrame({n: per_run[n][col] for n in names})
        res[f"{col}_null_mean"] = nn.mean(axis=1)
    res.index = res.index.str.split(":").str[1]
    res.index.name = "kinase"

    k = pd.read_csv(HOLM, index_col=0)
    for col in ("stratum", "catalytic", "test2", "delta_all", "excess_all", "is_candidate"):
        res[col] = k[col].reindex(res.index)
    res = res.rename(
        columns={"is_candidate": "unpaired_candidate", "delta_all": "unpaired_delta_check"}
    )
    res.to_csv(out / ("paired_motif_kinases.csv" if a.motif else "paired_kinases.csv"))
    report(res, out, a.motif, len(names), keep)


def _strata(res: pd.DataFrame, cand: pd.Series) -> str:
    return ", ".join(
        f"{s} {int((cand & (res['stratum'] == s)).sum())}/{int((res['stratum'] == s).sum())} "
        f"({(cand & (res['stratum'] == s)).sum() / max(1, (res['stratum'] == s).sum()):.1%})"
        for s in ("poor", "average", "rich")
    )


def report(res: pd.DataFrame, out: Path, motif: bool, n_nulls: int, keep) -> None:
    L = [
        "Paired rank shift"
        + (" after the motif filter (percentile >= 90)" if motif else "")
        + ", strict set",
        f"Generated by scripts/copheemap/paired_v3.py{' --motif' if motif else ''}; {n_nulls} nulls",
        "",
    ]
    old = res["unpaired_candidate"].fillna(False).astype(bool)
    pc = res["paired_median_candidate"]
    # the unpaired column recomputed here must match the saved Test 3 delta
    chk = (res["unpaired_delta"] - res["unpaired_delta_check"]).abs().max()
    if motif:
        kept = keep.sum(axis=0)
        L.append(
            f"kinases with at least one kept site: {int((res['n_sites'] > 0).sum())} of {len(res)}"
        )
        L.append(
            f"kept (site, kinase) pairs: {int(kept.sum()):,}; kinases kept per site, median "
            f"{np.median(keep.sum(axis=1)):.0f}"
        )
        L.append(
            f"non-catalytic kinases still present: {int(((res['catalytic'] == 'no') & (res['n_sites'] > 0)).sum())}"
            f"; among candidates: {int(((res['catalytic'] == 'no') & pc).sum())}"
        )
    else:
        L.append(f"check: unpaired median delta recomputed vs saved Test 3, max |diff| {chk:g}")
    L.append("")
    L.append(f"paired candidates (beat all {n_nulls} nulls and z Holm < 0.05): {int(pc.sum())}")
    L.append(
        f"  beat all nulls {int(res['paired_median_beats_all'].sum())}; degenerate nulls "
        f"{int(res['paired_median_degenerate_null'].sum())}"
    )
    L.append(
        f"  unpaired candidates (strict, 50 nulls): {int(old.sum())}; survive {int((old & pc).sum())}; "
        f"lost {int((old & ~pc).sum())}; new {int((~old & pc).sum())}"
    )
    L.append(f"  lost: {', '.join(sorted(res.index[old & ~pc]))}")
    L.append(f"  new : {', '.join(sorted(res.index[~old & pc]))}")
    L.append(f"  strata: {_strata(res, pc)}")
    L.append(
        f"  Spearman paired median vs unpaired delta: "
        f"{stats.spearmanr(res['paired_median'], res['unpaired_delta'], nan_policy='omit')[0]:.3f}"
    )
    L.append(
        f"  gained in tumor (median d < 0) among candidates: {int((pc & (res['paired_median'] < 0)).sum())}"
    )
    L.append("")
    L.append("Top 15 paired candidates by margin:")
    L.append(
        f"{'kinase':<10}{'med d':>8}{'mean d':>9}{'% better':>10}{'margin':>8}{'unpaired':>10}  stratum  catalytic"
    )
    for kname, r in (
        res.loc[pc].sort_values("paired_median_margin", ascending=False).head(15).iterrows()
    ):
        L.append(
            f"{kname:<10}{r['paired_median']:>8.1f}{r['paired_mean']:>9.1f}{r['pct_improved']:>10.1f}"
            f"{r['paired_median_margin']:>8.1f}{str(bool(r['unpaired_candidate'])):>10}  "
            f"{r['stratum']:<8} {r['catalytic']}"
        )
    if not motif:
        L.append("")
        L.append("Top-K gain, same rule on |gain| (K of 299):")
        L.append(
            f"{'K':>4}{'any top-K':>11}{'degenerate':>12}{'beat all':>10}{'candidates':>12}"
            f"{'& paired':>10}{'& unpaired':>12}{'median |gain|':>15}"
        )
        for k in KS:
            c = res[f"top{k}_gain_candidate"]
            anyk = (res[f"top{k}_cancer"] + res[f"top{k}_healthy"]) > 0
            L.append(
                f"{k:>4}{int(anyk.sum()):>11}{int(res[f'top{k}_gain_degenerate_null'].sum()):>12}"
                f"{int(res[f'top{k}_gain_beats_all'].sum()):>10}{int(c.sum()):>12}"
                f"{int((c & pc).sum()):>10}{int((c & old).sum()):>12}"
                f"{res.loc[anyk, f'top{k}_gain'].abs().median():>15.1f}"
            )
    (out / "report.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))


if __name__ == "__main__":
    main()
