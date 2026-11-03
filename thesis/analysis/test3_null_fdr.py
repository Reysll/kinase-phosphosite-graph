"""Test 3: is a kinase's real rank shift larger than its own null distribution.

Read only. Replaces the single-null comparison, which could not support the
decision rule: one draw means a kinase carrying no signal beats it about half
the time, and that is what the 2026-11-03 pass measured.

Two tests, reported side by side, because they fail in opposite directions.

**The z test** (primary). Per kinase,

    z = (real |delta| - mean null |delta|) / SD null |delta|

with a one-sided upper-tail normal p, then Benjamini-Hochberg across kinases.
It has no floor, so it can isolate a handful of kinases, but it assumes the
null |delta| values are roughly normal and it is sensitive to a small SD
estimated from few draws.

**The empirical add-one p** (conservative check). Per kinase,

    p = (1 + #{nulls with |delta| >= real |delta|}) / (1 + N)

It assumes nothing about the null's shape, but it is floored at 1/(N+1), so
at small N it cannot reach a small FDR for a small number of kinases at all.
The report prints how many kinases would have to pass together for each FDR
threshold to be reachable, so that bound travels with the number.

Kinases whose null distribution is degenerate (SD = 0) or clearly non-normal
(Shapiro-Wilk) are flagged. Degenerate ones are held out of the z family
entirely, since a z of infinity from identical draws is not evidence.

Spectral only. Concat was dropped; see RESEARCH_LOG.md.

    .venv312/Scripts/python -m thesis.analysis.test3_null_fdr
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

RS = Path("outputs_prediction/rank_shift")
NULLS = RS / "nulls"
REAL = RS / "ks_healthy_vs_cancer_spectral.csv"
FILTERS = Path("outputs_prediction/kinase_filters/kinases_all.csv")
KSEA = Path("outputs_prediction/ksea/ksea_psp.csv")
OUT = Path("thesis/analysis/out/test3_null_fdr.txt")

SHAPIRO_ALPHA = 0.05
_LINES: list[str] = []


def say(line: str = "") -> None:
    print(line)
    _LINES.append(line)


def _kinase_index(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    df["kinase"] = df["kinase_node_id"].str.split(":").str[1]
    return df.set_index("kinase")


def bh_fdr(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p values, in the input order.

    Written out rather than taken from scipy so the result does not depend on
    the scipy version available. Verified against
    scipy.stats.false_discovery_control to within 1e-12.
    """
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(ranked, 0, 1)
    return out


def _load() -> tuple[pd.DataFrame, pd.DataFrame, list[Path]]:
    real = _kinase_index(REAL)
    null_files = sorted(NULLS.glob("ks_nullseed*.csv"))
    if not null_files:
        raise SystemExit(
            "no null runs found in {}.\nRun: powershell -NoProfile "
            "-ExecutionPolicy Bypass -Command \"& 'thesis\\analysis\\"
            'run_test3_nulls.ps1\'"'.format(NULLS)
        )
    nulls = pd.DataFrame(
        {f.stem.split("_")[-1]: _kinase_index(f)["abs_delta"] for f in null_files}
    )
    return real, nulls, null_files


def _build(real: pd.DataFrame, nulls: pd.DataFrame) -> pd.DataFrame:
    n_nulls = nulls.shape[1]
    shared = real.index.intersection(nulls.index)
    real_abs = real.loc[shared, "abs_delta"]
    null_abs = nulls.loc[shared]

    # >= , not >, so a tie counts against the kinase rather than for it
    at_or_above = null_abs.ge(real_abs, axis=0).sum(axis=1)

    df = pd.DataFrame(
        {
            "median_rank_healthy": real.loc[shared, "median_rank_healthy"],
            "median_rank_cancer": real.loc[shared, "median_rank_cancer"],
            "delta": real.loc[shared, "median_rank_delta"],
            "abs_delta": real_abs,
            "ks": real.loc[shared, "ks_statistic"],
            "n_nulls": n_nulls,
            "nulls_at_or_above": at_or_above,
            "null_mean": null_abs.mean(axis=1),
            "null_sd": null_abs.std(axis=1, ddof=1),
            "null_median": null_abs.median(axis=1),
            "null_p95": null_abs.quantile(0.95, axis=1),
            "null_max": null_abs.max(axis=1),
        }
    )
    df["direction"] = np.where(df["delta"] < 0, "gained relevance", "lost relevance")
    # How much larger the real shift is than its null mean, in RANKS. z divides
    # this by the null SD, which on this data is a fraction of a rank, so z
    # alone cannot tell a large shift from a stable null. Both are reported.
    df["excess_ranks"] = df["abs_delta"] - df["null_mean"]

    # ---- shape of each null distribution ---------------------------------
    df["null_skew"] = null_abs.apply(lambda r: stats.skew(r.to_numpy()), axis=1)
    if n_nulls >= 3:
        df["shapiro_p"] = null_abs.apply(
            lambda r: (
                np.nan
                if np.ptp(r.to_numpy()) == 0
                else stats.shapiro(r.to_numpy()).pvalue
            ),
            axis=1,
        )
    else:
        df["shapiro_p"] = np.nan
    df["degenerate_null"] = df["null_sd"].fillna(0) == 0
    df["non_normal_null"] = (df["shapiro_p"] < SHAPIRO_ALPHA).fillna(False)

    # ---- the z test, degenerate nulls held out ---------------------------
    df["z"] = np.where(
        df["degenerate_null"], np.nan, (df["abs_delta"] - df["null_mean"]) / df["null_sd"]
    )
    df["p_z"] = stats.norm.sf(df["z"])  # one-sided upper tail; NaN stays NaN
    usable = df["p_z"].notna()
    df["fdr_z"] = np.nan
    df.loc[usable, "fdr_z"] = bh_fdr(df.loc[usable, "p_z"].to_numpy())

    # ---- the empirical add-one p, every kinase ----------------------------
    df["p_empirical"] = (1 + df["nulls_at_or_above"]) / (1 + n_nulls)
    df["fdr_empirical"] = bh_fdr(df["p_empirical"].to_numpy())

    return df.sort_values(["p_z", "abs_delta"], ascending=[True, False])


def _passing_table(passing: pd.DataFrame, label: str) -> None:
    say("")
    if passing.empty:
        say("NONE at {}.".format(label))
        return
    say("{} kinases at {}:".format(len(passing), label))
    say("")
    say(
        "{:<12}{:>9}{:>9}{:>9}{:>10}{:>9}{:>9}{:>9}{:>10}  {}".format(
            "kinase", "healthy", "cancer", "delta", "null mean", "null SD",
            "excess", "z", "FDR_z", "direction",
        )
    )
    for k, r in passing.iterrows():
        say(
            "{:<12}{:>9.1f}{:>9.1f}{:>9.1f}{:>10.1f}{:>9.2f}{:>9.1f}{:>9.1f}{:>10.4f}  {}".format(
                k, r["median_rank_healthy"], r["median_rank_cancer"], r["delta"],
                r["null_mean"], r["null_sd"], r["excess_ranks"], r["z"], r["fdr_z"],
                r["direction"],
            )
        )
    say("")
    say("'excess' is real |delta| minus the null mean, in ranks. 'z' is that")
    say("divided by the null SD. Read excess first: a kinase with an excess of")
    say("under a few ranks is not a candidate however large its z.")


def _args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--real", type=Path, default=REAL,
                    help="the healthy-vs-cancer per-kinase KS table")
    ap.add_argument("--nulls-dir", type=Path, default=NULLS,
                    help="directory of ks_nullseed*.csv files")
    ap.add_argument("--out", type=Path, default=OUT,
                    help="report path; the CSVs are written beside it")
    return ap.parse_args()


def main() -> None:
    global REAL, NULLS, OUT
    args = _args()
    REAL, NULLS, OUT = args.real, args.nulls_dir, args.out
    say("Test 3: the real rank shift against its own null distribution")
    say("Generated by thesis/analysis/test3_null_fdr.py. Read only.")

    real, nulls, null_files = _load()
    n_nulls = nulls.shape[1]
    df = _build(real, nulls)

    say("")
    say("real comparison : {}".format(REAL))
    say("null runs       : {} found in {}".format(len(null_files), NULLS))
    say("  " + ", ".join(f.name.replace("ks_", "").replace(".csv", "") for f in null_files))
    say("")
    say("{:<46}{:>8}".format("kinases in the real comparison", len(real)))
    say("{:<46}{:>8}".format("kinases in every null run", int(nulls.notna().all(axis=1).sum())))
    say("{:<46}{:>8}".format("kinases usable", len(df)))
    say("{:<46}{:>8}".format("  with a degenerate null (SD = 0)", int(df["degenerate_null"].sum())))
    say("{:<46}{:>8}".format("  in the z family", int(df["p_z"].notna().sum())))

    # ======================= the z test ==================================
    say("")
    say("=" * 76)
    say("PRIMARY: THE Z TEST")
    say("=" * 76)
    say("")
    say("z = (real |delta| - mean null |delta|) / SD null |delta|, one-sided")
    say("upper tail, BH across the {} kinases with a non-degenerate null.".format(
        int(df["p_z"].notna().sum())))
    say("")
    say("{:<46}{:>8}".format("z > 0 (real shift above its null mean)", int((df["z"] > 0).sum())))
    say("{:<46}{:>8}".format("z <= 0 (real shift at or below it)", int((df["z"] <= 0).sum())))
    say("{:<46}{:>8}".format("uncorrected p_z < 0.05", int((df["p_z"] < 0.05).sum())))
    say("{:<46}{:>8}".format("BH-FDR < 0.10", int((df["fdr_z"] < 0.10).sum())))
    say("{:<46}{:>8}".format("BH-FDR < 0.05", int((df["fdr_z"] < 0.05).sum())))
    say("")
    say("{:<46}{:>8.2f}".format("median z across kinases", df["z"].median()))
    say("{:<46}{:>8.2f}".format("mean z across kinases", df["z"].mean()))
    say("")
    say("A median z near 0 would mean the real shifts sit inside their nulls on")
    say("average; a negative median means they sit BELOW them.")

    say("")
    say("-" * 76)
    say("WHY THE Z TEST IS ANTI-CONSERVATIVE ON THIS DATA")
    say("-" * 76)
    sd = df["null_sd"].dropna()
    say("")
    say("The denominator is the spread of |delta| across rewirings. Here the")
    say("rewiring is nearly deterministic in its effect, so that spread is a")
    say("fraction of one rank and z inflates without the effect being large.")
    say("")
    say("{:<52}{:>12.2f}".format("null SD, median across kinases", sd.median()))
    say("{:<52}{:>12.2f}".format("null SD, 90th percentile", sd.quantile(0.90)))
    say("{:<52}{:>12.2f}".format("null SD, max", sd.max()))
    say("{:<52}{:>12}".format("kinases with null SD < 1 rank", int((sd < 1).sum())))
    say("{:<52}{:>12}".format("kinases with null SD = 0 exactly",
                              int(df["degenerate_null"].sum())))
    passers = df.loc[df["fdr_z"] < 0.10]
    if not passers.empty:
        say("")
        say("{:<52}{:>12}".format("passing at FDR < 0.10", len(passers)))
        say("{:<52}{:>12}".format("  of those with null SD < 1 rank",
                                  int((passers["null_sd"] < 1).sum())))
        say("{:<52}{:>12}".format("  of those with excess < 5 ranks",
                                  int((passers["excess_ranks"] < 5).sum())))
        say("{:<52}{:>12}".format("  of those with excess < 20 ranks",
                                  int((passers["excess_ranks"] < 20).sum())))
        say("{:<52}{:>12.1f}".format("  median excess, ranks",
                                     passers["excess_ranks"].median()))
    say("")
    say("A pass driven by a sub-rank SD is a statement that the rewiring is")
    say("reproducible, not that the kinase responds to cancer. The empirical")
    say("add-one p below does not have this failure mode, which is why both")
    say("are reported.")

    say("")
    say("-" * 76)
    say("Kinases at BH-FDR < 0.10, z test")
    say("-" * 76)
    _passing_table(df.loc[df["fdr_z"] < 0.10], "BH-FDR < 0.10")
    say("")
    say("-" * 76)
    say("Kinases at BH-FDR < 0.05, z test")
    say("-" * 76)
    _passing_table(df.loc[df["fdr_z"] < 0.05], "BH-FDR < 0.05")

    # ============== the empirical add-one p, conservative ================
    say("")
    say("=" * 76)
    say("CONSERVATIVE CHECK: THE EMPIRICAL ADD-ONE P")
    say("=" * 76)
    floor_p = 1 / (1 + n_nulls)
    say("")
    say("{:<52}{:>12}".format("null draws", n_nulls))
    say("{:<52}{:>12.4f}".format("smallest attainable p, 1/(N+1)", floor_p))
    say("{:<52}{:>12}".format("kinases beating EVERY null", int((df["nulls_at_or_above"] == 0).sum())))
    say("")
    say("BH adjusts the k-th smallest p to p * n / k, so reaching an FDR of q")
    say("at the floor needs k > p * n / q kinases AT the floor together:")
    say("")
    for q in (0.10, 0.05):
        need = int(np.floor(floor_p * len(df) / q)) + 1
        reachable = "reachable" if need <= len(df) else "NOT REACHABLE at this N"
        say(
            "    FDR < {:.2f} needs at least {:>4} of {} kinases to beat all {} nulls   {}".format(
                q, need, len(df), n_nulls, reachable
            )
        )
    say("")
    say("That is a property of N, not of the data, which is why the z test is")
    say("the primary one here and this is only a check on its assumptions.")
    say("")
    say("{:<52}{:>12}".format("BH-FDR < 0.10, empirical", int((df["fdr_empirical"] < 0.10).sum())))
    say("{:<52}{:>12}".format("BH-FDR < 0.05, empirical", int((df["fdr_empirical"] < 0.05).sum())))

    # ==================== do the two tests agree =========================
    say("")
    say("=" * 76)
    say("DO THE TWO TESTS AGREE")
    say("=" * 76)
    zp = set(df.index[df["fdr_z"] < 0.10])
    ep = set(df.index[df["fdr_empirical"] < 0.10])
    say("")
    say("{:<46}{:>8}".format("z test, FDR < 0.10", len(zp)))
    say("{:<46}{:>8}".format("empirical, FDR < 0.10", len(ep)))
    say("{:<46}{:>8}".format("both", len(zp & ep)))
    say("{:<46}{:>8}".format("z test only", len(zp - ep)))
    say("{:<46}{:>8}".format("empirical only", len(ep - zp)))
    if zp - ep:
        say("")
        say("  z only: " + ", ".join(sorted(zp - ep)))
        say("  A kinase here passes on the normal approximation but not on the")
        say("  draws themselves. At N = {} the empirical floor alone can explain".format(n_nulls))
        say("  that, so check its null shape flags below before trusting it.")

    # ======================= null shape ==================================
    say("")
    say("=" * 76)
    say("NULL DISTRIBUTIONS THAT BREAK THE Z TEST'S ASSUMPTION")
    say("=" * 76)
    say("")
    say("{:<52}{:>12}".format("degenerate, SD = 0, held out of the z family",
                              int(df["degenerate_null"].sum())))
    say("{:<52}{:>12}".format(
        "Shapiro-Wilk p < {:.2f}, non-normal".format(SHAPIRO_ALPHA),
        int(df["non_normal_null"].sum())))
    say("{:<52}{:>12}".format("|skew| > 1", int((df["null_skew"].abs() > 1).sum())))
    flagged = df.loc[df["non_normal_null"] | df["degenerate_null"]]
    passing_flagged = flagged.loc[flagged["fdr_z"] < 0.10]
    say("{:<52}{:>12}".format("flagged AND passing the z test at FDR < 0.10",
                              len(passing_flagged)))
    if not passing_flagged.empty:
        say("")
        say("These passes rest on a null the normal approximation does not fit.")
        say("Treat them as the least reliable entries on the list:")
        say("")
        say("{:<12}{:>10}{:>10}{:>10}{:>10}{:>11}".format(
            "kinase", "null SD", "skew", "shapiro", "z", "FDR_z"))
        for k, r in passing_flagged.iterrows():
            say("{:<12}{:>10.2f}{:>10.2f}{:>10.4f}{:>10.2f}{:>11.4f}".format(
                k, r["null_sd"], r["null_skew"],
                r["shapiro_p"] if pd.notna(r["shapiro_p"]) else float("nan"),
                r["z"] if pd.notna(r["z"]) else float("nan"), r["fdr_z"]))
    if int(df["degenerate_null"].sum()):
        say("")
        say("  degenerate: " + ", ".join(sorted(df.index[df["degenerate_null"]])[:30]))

    # ============ the null spread for the largest real shifts ============
    say("")
    say("=" * 76)
    say("THE NULL DISTRIBUTION PER KINASE, 20 LARGEST REAL SHIFTS")
    say("=" * 76)
    say("")
    say("Shown whether or not they pass, because a large real shift sitting")
    say("inside its own null spread is the point.")
    say("")
    top = df.sort_values("abs_delta", ascending=False).head(20)
    say("{:<12}{:>10}{:>10}{:>9}{:>9}{:>9}{:>8}{:>10}{:>10}".format(
        "kinase", "real |d|", "null mean", "null SD", "null med", "null max",
        "z", "FDR_z", "FDR_emp"))
    for k, r in top.iterrows():
        say("{:<12}{:>10.1f}{:>10.1f}{:>9.1f}{:>9.1f}{:>9.1f}{:>8}{:>10}{:>10.4f}".format(
            k, r["abs_delta"], r["null_mean"], r["null_sd"], r["null_median"],
            r["null_max"],
            "{:.2f}".format(r["z"]) if pd.notna(r["z"]) else "-",
            "{:.4f}".format(r["fdr_z"]) if pd.notna(r["fdr_z"]) else "-",
            r["fdr_empirical"]))

    # ==================== cross-reference ================================
    say("")
    say("=" * 76)
    say("CROSS-REFERENCE AGAINST TEST 2 AND KSEA")
    say("=" * 76)
    filt = pd.read_csv(FILTERS).set_index("kinase")
    ksea = pd.read_csv(KSEA).set_index("kinase")
    passing = df.loc[df["fdr_z"] < 0.10]
    shortlist = passing if not passing.empty else df.head(20)
    say("")
    if passing.empty:
        say("No kinase passes the z test at FDR < 0.10, so the 20 smallest p_z")
        say("are shown instead, labelled NOT passing, purely so the")
        say("cross-reference is on the record. These are not candidates.")
    say("")
    say("{:<12}{:>9}{:>8}{:>10}{:>11}{:>9}{:>9}{:>14}{:>11}".format(
        "kinase", "delta", "z", "FDR_z", "in ProtExp", "filtered", "phospho",
        "KSEA", "KSEA adj p"))
    rows = []
    for k, r in shortlist.iterrows():
        f = filt.loc[k] if k in filt.index else None
        kk = ksea.loc[k] if k in ksea.index else None
        say("{:<12}{:>9.1f}{:>8}{:>10}{:>11}{:>9}{:>9}{:>14}{:>11}".format(
            k, r["delta"],
            "{:.2f}".format(r["z"]) if pd.notna(r["z"]) else "-",
            "{:.4f}".format(r["fdr_z"]) if pd.notna(r["fdr_z"]) else "-",
            "yes" if f is not None and bool(f["in_protein_expression"]) else "no",
            "yes" if f is not None and bool(f["in_protein_expression_filtered"]) else "no",
            "yes" if f is not None and bool(f["phospho_detected"]) else "no",
            "{:.2f}".format(kk["ksea_score"]) if kk is not None else "not scoreable",
            "{:.3f}".format(kk["adj_p_value"]) if kk is not None else "-"))
        rows.append(
            {
                "kinase": k,
                "delta": r["delta"],
                "z": r["z"],
                "p_z": r["p_z"],
                "fdr_z": r["fdr_z"],
                "p_empirical": r["p_empirical"],
                "fdr_empirical": r["fdr_empirical"],
                "direction": r["direction"],
                "excess_ranks": r["excess_ranks"],
                "null_mean": r["null_mean"],
                "null_sd": r["null_sd"],
                "passes_z_fdr_010": bool(pd.notna(r["fdr_z"]) and r["fdr_z"] < 0.10),
                "null_shape_flagged": bool(r["non_normal_null"] or r["degenerate_null"]),
                "in_protein_expression": bool(f["in_protein_expression"]) if f is not None else None,
                "in_protein_expression_filtered": (
                    bool(f["in_protein_expression_filtered"]) if f is not None else None
                ),
                "phospho_detected": bool(f["phospho_detected"]) if f is not None else None,
                "ksea_score": kk["ksea_score"] if kk is not None else None,
                "ksea_adj_p": kk["adj_p_value"] if kk is not None else None,
            }
        )

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(_LINES) + "\n", encoding="utf-8")
    # the CSV names follow --out. They used to be hard-coded, so an
    # all-sites run wrote its tables over the 150-site ones while leaving
    # the report under its own name, which makes the two look consistent
    # when they are not
    table = OUT.with_name(OUT.stem + ".csv")
    short = OUT.with_name(OUT.stem + "_shortlist.csv")
    df.to_csv(table)
    pd.DataFrame(rows).to_csv(short, index=False)
    print("\nwrote {}".format(OUT))
    print("wrote {}".format(table))
    print("wrote {}".format(short))


if __name__ == "__main__":
    main()
