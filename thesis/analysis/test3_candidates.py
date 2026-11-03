"""Test 3 candidate selection: beat every null by a margin, in both site sets.

Read only. Replaces the z test as the PRIMARY rule, and regenerates the
advisor shortlist from the files, so it can be rerun whenever a longer null
sweep finishes, or RokaiXplorer or KSEA is rebuilt. The shortlist carries
both of the other two tests' directions and an agree_all3 column, and is
sorted by it.

    .venv312/Scripts/python -m thesis.analysis.test3_candidates

**Why the z test was demoted.** It divides by the SD of |delta| across
rewirings, so it has to drop every kinase whose nulls are identical. On this
data that was 205 of 432 kinases at 150 sites and 359 of 432 at all sites, and
those are often the clearest cases rather than the weakest: a null that returns
the same |delta| on every seed, against a real shift 100 ranks away, is strong
evidence that got thrown out for having no variance to divide by. The z test
also inflates without bound as that SD approaches zero, which is the opposite
failure. Both columns are kept for reference.

**The rule.**

    beats_all_nulls   real |delta| > every null |delta|
    excess            real |delta| - MAX null |delta|, in ranks
    candidate         beats_all_nulls
                      AND excess >= --excess-min (default 20 ranks)
                      AND the direction agrees between the 150-site and the
                          all-sites run

The margin is taken against the null MAXIMUM, not its mean, which is what
makes the rule safe to apply to a degenerate null: with identical draws the
max is the mean, and the kinase is judged on how far the real shift sits
beyond the worst case the rewiring produced. Note that excess >= 20 already
implies beats_all_nulls, since beating every null is exactly excess > 0. Both
are reported because they answer different questions, one categorical and one
about size.

The direction requirement is the part that cannot be gamed by a single run.
A kinase has to move the same way on 150 sites and on 14,930 to be listed.

**Suppressed pairing.** Kinases whose real shift is far BELOW their null
(excess <= -20) are reported separately. They are not candidates, but they are
not noise either: the real cancer edges move them LESS than a degree-preserving
rewiring of those same edges does, and that is a result about the pairing.

Spectral only. Concat was dropped; see RESEARCH_LOG.md.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

RS_150 = Path("outputs_prediction/rank_shift")
RS_ALL = Path("outputs_prediction/rank_shift_allsites")
REAL_150 = RS_150 / "ks_healthy_vs_cancer_spectral.csv"
REAL_ALL = RS_ALL / "ks_healthy_vs_cancer.csv"
FILTERS = Path("outputs_prediction/kinase_filters/kinases_all.csv")
KSEA = Path("outputs_prediction/ksea/ksea_psp.csv")
ROKAI = Path("scripts/rokai/data/rokaixplorer_kinases.csv.csv")
OUT = Path("thesis/analysis/out/test3_candidates.txt")

REPORT_THRESHOLDS = (10, 20, 40)
SUPPRESSED_AT = -20.0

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


def _read_nulls(nulls_dir: Path) -> tuple[pd.DataFrame, list[str], list[str]]:
    """Each null run's |delta| per kinase, one column per seed.

    Files that cannot be parsed are skipped and named, not fatal: a longer
    null sweep may be writing into this directory while the table is being
    regenerated, which is the normal case here.
    """
    kept: dict[str, pd.Series] = {}
    skipped: list[str] = []
    for f in sorted(nulls_dir.glob("ks_nullseed*.csv")):
        try:
            kept[f.stem.split("_")[-1]] = _kinase_index(f)["abs_delta"]
        except Exception as exc:
            skipped.append("{} ({})".format(f.name, type(exc).__name__))
    if not kept:
        raise SystemExit("no readable null runs in {}".format(nulls_dir))
    return pd.DataFrame(kept), sorted(kept), skipped


def _build(real_path: Path, nulls_dir: Path, label: str) -> pd.DataFrame:
    real = _kinase_index(real_path)
    nulls, seeds, skipped = _read_nulls(nulls_dir)
    if skipped:
        say("  WARNING {}: skipped unreadable null files: {}".format(label, ", ".join(skipped)))

    shared = real.index.intersection(nulls.index)
    real_abs = real.loc[shared, "abs_delta"]
    null_abs = nulls.loc[shared]
    n_nulls = null_abs.shape[1]

    df = pd.DataFrame(
        {
            "median_rank_healthy": real.loc[shared, "median_rank_healthy"],
            "median_rank_cancer": real.loc[shared, "median_rank_cancer"],
            "delta": real.loc[shared, "median_rank_delta"],
            "abs_delta": real_abs,
            "ks": real.loc[shared, "ks_statistic"],
            "p_holm": real.loc[shared, "p_holm"],
            "n_nulls": n_nulls,
            "null_mean": null_abs.mean(axis=1),
            "null_sd": null_abs.std(axis=1, ddof=1),
            "null_median": null_abs.median(axis=1),
            "null_max": null_abs.max(axis=1),
        }
    )
    df["direction"] = np.where(df["delta"] < 0, "gained", "lost")

    # THE RULE. The margin is against the null maximum, so a degenerate null
    # is judged on the same footing as any other rather than dropped.
    df["excess"] = df["abs_delta"] - df["null_max"]
    df["beats_all_nulls"] = df["abs_delta"] > df["null_max"]

    # ---- kept for reference only -----------------------------------------
    df["degenerate_null"] = df["null_sd"].fillna(0) == 0
    df["z"] = np.where(
        df["degenerate_null"],
        np.nan,
        (df["abs_delta"] - df["null_mean"]) / df["null_sd"],
    )
    p_z = stats.norm.sf(df["z"])
    df["fdr_z"] = np.nan
    usable = pd.notna(p_z)
    df.loc[usable, "fdr_z"] = bh_fdr(p_z[usable])
    # >= , not >, so a tie counts against the kinase rather than for it
    at_or_above = null_abs.ge(real_abs, axis=0).sum(axis=1)
    df["p_empirical"] = (1 + at_or_above) / (1 + n_nulls)
    df["fdr_empirical"] = bh_fdr(df["p_empirical"].to_numpy())

    df.columns = ["{}_{}".format(c, label) for c in df.columns]
    return df


def _counts(df: pd.DataFrame, label: str) -> None:
    say("")
    say("{:<44}{:>8}".format("kinases with a real shift and a null", len(df)))
    say("{:<44}{:>8}".format("  beating every null", int(df["beats_all"].sum())))
    say(
        "{:<44}{:>8}".format(
            "  direction agrees across site sets", int(df["direction_agrees"].sum())
        )
    )
    for t in REPORT_THRESHOLDS:
        n_margin = int((df["excess_min"] >= t).sum())
        n_rule = int((df["beats_all"] & df["direction_agrees"] & (df["excess_min"] >= t)).sum())
        mark = "  <- --excess-min" if t == int(label) else ""
        say("{:<44}{:>8}{:>10}{}".format("  excess >= {} ranks".format(t), n_margin, n_rule, mark))
    say("")
    say("The first column counts the margin alone, the second the full rule.")
    n = len(df)
    n_agree = int(df["direction_agrees"].sum())
    if n_agree == n:
        say("")
        say("NOTE: the direction clause currently selects nothing. All {} "
            "kinases".format(n))
        say("move the same way on 150 sites and on all sites, so the rule")
        say("reduces to the margin. That is a finding about the two site sets")
        say("rather than a slack condition: a kinase's shift does not depend on")
        say("which sites are scored. It is kept in the rule because it costs")
        say("nothing and would catch a disagreement if one appeared.")


def _candidate_table(cand: pd.DataFrame) -> None:
    say("")
    if cand.empty:
        say("NO CANDIDATES at this threshold.")
        return
    say("{} candidates:".format(len(cand)))
    say("")
    say(
        "{:<12}{:>9}{:>9}{:>9}{:>10}{:>9}{:>9}{:>9}  {}".format(
            "kinase",
            "healthy",
            "cancer",
            "delta",
            "null max",
            "excess",
            "ex(150)",
            "ex(all)",
            "direction",
        )
    )
    for k, r in cand.iterrows():
        say(
            "{:<12}{:>9.1f}{:>9.1f}{:>9.1f}{:>10.1f}{:>9.1f}{:>9.1f}{:>9.1f}  {}".format(
                k,
                r["median_rank_healthy_all"],
                r["median_rank_cancer_all"],
                r["delta_all"],
                r["null_max_all"],
                r["excess_min"],
                r["excess_150"],
                r["excess_all"],
                r["direction_all"],
            )
        )
    say("")
    say("Ranks, delta and null max are from the ALL-SITES run, which has full")
    say("site coverage. 'excess' is the SMALLER of the two site sets' margins,")
    say("so a candidate clears the threshold on both, not on its better one.")
    say("")
    say("This list can only SHRINK as more nulls arrive. The margin is taken")
    say("against the null maximum, and a maximum over more draws can only rise,")
    say("so every excess here is an upper bound at the null counts printed at")
    say("the top. Rerun this script when a longer sweep finishes.")


def _suppressed_table(sup: pd.DataFrame) -> None:
    say("")
    say("=" * 76)
    say("SUPPRESSED BY REAL PAIRING")
    say("=" * 76)
    say("")
    say(
        "Real |delta| at least {:.0f} ranks BELOW the null maximum in both".format(
            abs(SUPPRESSED_AT)
        )
    )
    say("site sets. Not candidates. The real cancer edges move these kinases")
    say("LESS than a degree-preserving rewiring of those same edges does, so")
    say("the specific pairing of the edges is holding them in place. Reported")
    say("because it is a result about the pairing, not an absence of one.")
    say("")
    if sup.empty:
        say("NONE.")
        return
    say("{} kinases:".format(len(sup)))
    say("")
    say(
        "{:<12}{:>9}{:>9}{:>9}{:>10}{:>9}{:>9}  {}".format(
            "kinase", "healthy", "cancer", "delta", "null max", "ex(150)", "ex(all)", "direction"
        )
    )
    for k, r in sup.iterrows():
        say(
            "{:<12}{:>9.1f}{:>9.1f}{:>9.1f}{:>10.1f}{:>9.1f}{:>9.1f}  {}".format(
                k,
                r["median_rank_healthy_all"],
                r["median_rank_cancer_all"],
                r["delta_all"],
                r["null_max_all"],
                r["excess_150"],
                r["excess_all"],
                r["direction_all"],
            )
        )


def _read_rokai(path: Path) -> pd.DataFrame | None:
    """RokaiXplorer's kinase activity export, indexed by gene.

    Read straight from the tool's CSV rather than from a converted copy, so
    there is one fewer file to keep in step. The columns taken are Activity
    (the fitted activity, signed), ZScore, FDR and isSignificant. A missing
    file is not an error: the columns stay blank and the three-way agreement
    reads 'incomplete'.
    """
    if not path.exists():
        say("  WARNING {} does not exist; RokaiXplorer columns left blank".format(path))
        return None
    try:
        r = pd.read_csv(path)
    except Exception as exc:
        say("  WARNING could not read {} ({})".format(path, type(exc).__name__))
        return None
    missing = {"Gene", "Activity", "ZScore", "FDR"} - set(r.columns)
    if missing:
        say("  WARNING {} lacks {}; RokaiXplorer columns left blank".format(path, sorted(missing)))
        return None
    r = r.rename(
        columns={
            "Activity": "rokai_activity",
            "ZScore": "rokai_zscore",
            "FDR": "rokai_fdr",
            "isSignificant": "rokai_significant",
            "NumSubs": "rokai_n_substrates",
            "Targets": "rokai_targets",
        }
    )
    return r.set_index("Gene")


def _direction_agrees(direction: str, score: float) -> bool:
    """A kinase gaining predicted relevance should score UP, and vice versa."""
    up = score > 0
    return (direction == "gained" and up) or (direction == "lost" and not up)


def _shortlist(cand: pd.DataFrame, rokai_path: Path) -> pd.DataFrame:
    """One row per candidate, for the advisor.

    Ordered by whether all three tests agree, then by whether Test 3 and KSEA
    agree, then by excess. Each agreement is three-way rather than two: a
    kinase a test cannot score carries no evidence either way, which is a
    weaker objection than one scored in the opposite direction, so it sits
    between agreement and disagreement.
    """
    filt = pd.read_csv(FILTERS).set_index("kinase")
    ksea = pd.read_csv(KSEA).set_index("kinase")
    rokai = _read_rokai(rokai_path)

    rows = []
    for k, r in cand.iterrows():
        f = filt.loc[k] if k in filt.index else None
        kk = ksea.loc[k] if k in ksea.index else None
        rk = rokai.loc[k] if rokai is not None and k in rokai.index else None
        direction = r["direction_all"]

        if kk is None:
            ksea_agree, ksea_order = "not scoreable", 1
        elif _direction_agrees(direction, kk["ksea_score"]):
            ksea_agree, ksea_order = "yes", 2
        else:
            ksea_agree, ksea_order = "no", 0

        if rk is None:
            rokai_agree = "not scoreable"
        elif _direction_agrees(direction, rk["rokai_activity"]):
            rokai_agree = "yes"
        else:
            rokai_agree = "no"

        # all three: agreement needs both other tests to have scored the
        # kinase AND to point the same way as Test 3
        if "no" in (ksea_agree, rokai_agree):
            all3, all3_order = "no", 0
        elif ksea_agree == "yes" and rokai_agree == "yes":
            all3, all3_order = "yes", 2
        else:
            all3, all3_order = "incomplete", 1

        rows.append(
            {
                "kinase": k,
                "healthy_rank": r["median_rank_healthy_all"],
                "cancer_rank": r["median_rank_cancer_all"],
                "delta": r["delta_all"],
                "null_max": r["null_max_all"],
                "excess": r["excess_min"],
                "direction": direction,
                "in_protein_expression": (
                    bool(f["in_protein_expression"]) if f is not None else False
                ),
                "strict_filter": (
                    bool(f["in_protein_expression_filtered"]) if f is not None else False
                ),
                "phospho_detected": (bool(f["phospho_detected"]) if f is not None else False),
                "ksea_score": kk["ksea_score"] if kk is not None else np.nan,
                "ksea_adj_p": kk["adj_p_value"] if kk is not None else np.nan,
                "test3_and_ksea_agree": ksea_agree,
                "rokai_activity": rk["rokai_activity"] if rk is not None else np.nan,
                "rokai_zscore": rk["rokai_zscore"] if rk is not None else np.nan,
                "rokai_fdr": rk["rokai_fdr"] if rk is not None else np.nan,
                "rokai_direction": (
                    ("up" if rk["rokai_activity"] > 0 else "down") if rk is not None else ""
                ),
                "rokai_n_substrates": (rk["rokai_n_substrates"] if rk is not None else np.nan),
                "test3_and_rokai_agree": rokai_agree,
                "agree_all3": all3,
                "_all3_order": all3_order,
                "_ksea_order": ksea_order,
            }
        )
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    return (
        out.sort_values(["_all3_order", "_ksea_order", "excess"], ascending=[False, False, False])
        .drop(columns=["_all3_order", "_ksea_order"])
        .reset_index(drop=True)
    )


def _shortlist_table(sl: pd.DataFrame, rokai_path: Path) -> None:
    say("")
    say("=" * 76)
    say("SHORTLIST FOR DR. AYATI")
    say("=" * 76)
    say("")
    if sl.empty:
        say("Empty, because no kinase passed the rule.")
        return
    say("Sorted by whether all three tests agree, then by whether Test 3 and")
    say("KSEA agree, then by excess. 'agree' is gained relevance with the other")
    say("test scoring UP, or lost relevance with it scoring DOWN.")
    say("RokaiXplorer activity read from {}".format(rokai_path))
    say("")
    say(
        "{:<11}{:>8}{:>8}{:>8}{:>8}{:>7}{:>6}{:>6}{:>8}{:>8}{:>7}{:>8}{:>9}  {}".format(
            "kinase",
            "healthy",
            "cancer",
            "delta",
            "excess",
            "dir",
            "PrExp",
            "strct",
            "phospho",
            "KSEA",
            "adj p",
            "Rokai",
            "RokFDR",
            "agree ksea/rokai/all3",
        )
    )
    for _, r in sl.iterrows():
        say(
            "{:<11}{:>8.1f}{:>8.1f}{:>8.1f}{:>8.1f}{:>7}{:>6}{:>6}{:>8}{:>8}{:>7}{:>8}{:>9}  {} / {} / {}".format(
                r["kinase"],
                r["healthy_rank"],
                r["cancer_rank"],
                r["delta"],
                r["excess"],
                r["direction"][:6],
                "yes" if r["in_protein_expression"] else "no",
                "yes" if r["strict_filter"] else "no",
                "yes" if r["phospho_detected"] else "no",
                "{:.2f}".format(r["ksea_score"]) if pd.notna(r["ksea_score"]) else "-",
                "{:.3f}".format(r["ksea_adj_p"]) if pd.notna(r["ksea_adj_p"]) else "-",
                "{:.3f}".format(r["rokai_activity"]) if pd.notna(r["rokai_activity"]) else "-",
                "{:.1e}".format(r["rokai_fdr"]) if pd.notna(r["rokai_fdr"]) else "-",
                r["test3_and_ksea_agree"],
                r["test3_and_rokai_agree"],
                r["agree_all3"],
            )
        )
    say("")
    for col, name, third in (
        ("test3_and_ksea_agree", "Test 3 vs KSEA ", "not scoreable"),
        ("test3_and_rokai_agree", "Test 3 vs Rokai", "not scoreable"),
        ("agree_all3", "all three      ", "incomplete"),
    ):
        v = sl[col].value_counts()
        say(
            "{}: {} agree, {} disagree, {} {}".format(
                name,
                int(v.get("yes", 0)),
                int(v.get("no", 0)),
                int(v.get(third, 0)),
                third,
            )
        )
    say(
        "filters        : {} in ProteinExpression, {} through the strict filter, "
        "{} phospho-detected".format(
            int(sl["in_protein_expression"].sum()),
            int(sl["strict_filter"].sum()),
            int(sl["phospho_detected"].sum()),
        )
    )
    agreed = sl.loc[sl["agree_all3"] == "yes", "kinase"].tolist()
    say("")
    if agreed:
        say("Agreeing in all three tests: {}".format(", ".join(agreed)))
    else:
        say("No kinase agrees in all three tests.")
    say("")
    say("Both of the other two tests score a kinase from its known substrates")
    say("in this dataset, so a kinase with few measured substrates can agree on")
    say("very little evidence. The substrate-overlap section of")
    say("thesis/analysis/test3_substrate_overlap.py reports what each agreement")
    say("rests on.")


def _args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--real-150", type=Path, default=REAL_150)
    ap.add_argument("--nulls-150", type=Path, default=RS_150 / "nulls")
    ap.add_argument("--real-all", type=Path, default=REAL_ALL)
    ap.add_argument("--nulls-all", type=Path, default=RS_ALL / "nulls")
    ap.add_argument(
        "--excess-min",
        type=float,
        default=20.0,
        help="how many ranks the real shift must clear the null maximum by, "
        "in BOTH site sets (default 20). Counts at 10, 20 and 40 are always "
        "reported so the threshold's effect is visible.",
    )
    ap.add_argument(
        "--rokai",
        type=Path,
        default=ROKAI,
        help="RokaiXplorer kinase activity export, read as exported (columns Gene, Activity, ZScore, FDR). A missing file leaves those columns blank.",
    )
    ap.add_argument(
        "--out", type=Path, default=OUT, help="report path; the CSVs are written beside it"
    )
    return ap.parse_args()


def main() -> None:
    args = _args()

    say("Test 3: candidates that beat every null by a margin, in both site sets")
    say("Generated by thesis/analysis/test3_candidates.py. Read only.")
    say("")

    a = _build(args.real_150, args.nulls_150, "150")
    b = _build(args.real_all, args.nulls_all, "all")

    say("150 sites  : {}".format(args.real_150))
    say("             {} nulls in {}".format(int(a["n_nulls_150"].iloc[0]), args.nulls_150))
    say("all sites  : {}".format(args.real_all))
    say("             {} nulls in {}".format(int(b["n_nulls_all"].iloc[0]), args.nulls_all))
    say("")
    say(
        "Rule: beats every null AND excess >= {:.0f} ranks in both site sets AND".format(
            args.excess_min
        )
    )
    say("the direction agrees. 'excess' is real |delta| minus the null MAXIMUM.")

    df = a.join(b, how="inner")
    df["beats_all"] = df["beats_all_nulls_150"] & df["beats_all_nulls_all"]
    df["direction_agrees"] = df["direction_150"] == df["direction_all"]
    # the smaller of the two margins, so a candidate clears the bar on both
    df["excess_min"] = df[["excess_150", "excess_all"]].min(axis=1)
    df["is_candidate"] = (
        df["beats_all"] & df["direction_agrees"] & (df["excess_min"] >= args.excess_min)
    )

    say("")
    say("=" * 76)
    say("THE RULE, AND WHAT EACH THRESHOLD SELECTS")
    say("=" * 76)
    _counts(df, str(int(args.excess_min)))

    say("")
    say("-" * 76)
    say("Candidates at excess >= {:.0f} ranks".format(args.excess_min))
    say("-" * 76)
    cand = df.loc[df["is_candidate"]].sort_values("excess_min", ascending=False)
    _candidate_table(cand)

    # ---- the z test, for reference only -----------------------------------
    say("")
    say("=" * 76)
    say("THE Z TEST AND THE EMPIRICAL P, FOR REFERENCE")
    say("=" * 76)
    say("")
    say("Neither selects any more. The z test is shown because it was the")
    say("primary rule until 2026-11-03, and because the overlap says how much")
    say("the change of rule actually changed.")
    say("")
    z150 = df["fdr_z_150"] < 0.10
    zall = df["fdr_z_all"] < 0.10
    say(
        "{:<52}{:>8}".format(
            "dropped by the z test, 150 sites (SD = 0)", int(df["degenerate_null_150"].sum())
        )
    )
    say(
        "{:<52}{:>8}".format(
            "dropped by the z test, all sites (SD = 0)", int(df["degenerate_null_all"].sum())
        )
    )
    say(
        "{:<52}{:>8}".format(
            "  of those, candidates under the new rule",
            int((df["degenerate_null_all"] & df["is_candidate"]).sum()),
        )
    )
    say("{:<52}{:>8}".format("z test FDR < 0.10, 150 sites", int(z150.sum())))
    say("{:<52}{:>8}".format("z test FDR < 0.10, all sites", int(zall.sum())))
    say(
        "{:<52}{:>8}".format(
            "empirical FDR < 0.10, either site set",
            int(((df["fdr_empirical_150"] < 0.10) | (df["fdr_empirical_all"] < 0.10)).sum()),
        )
    )
    say(
        "{:<52}{:>8}".format(
            "candidates also passing the z test at all sites",
            int((df["is_candidate"] & zall).sum()),
        )
    )
    say(
        "{:<52}{:>8}".format(
            "z passers at all sites that are NOT candidates",
            int((zall & ~df["is_candidate"]).sum()),
        )
    )

    sup = df.loc[
        (df["excess_150"] <= SUPPRESSED_AT) & (df["excess_all"] <= SUPPRESSED_AT)
    ].sort_values("excess_min")
    _suppressed_table(sup)

    sl = _shortlist(cand, args.rokai)
    _shortlist_table(sl, args.rokai)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("\n".join(_LINES) + "\n", encoding="utf-8")
    table = args.out.with_name(args.out.stem + ".csv")
    short = args.out.with_name(args.out.stem + "_shortlist.csv")
    df.to_csv(table)
    sl.to_csv(short, index=False)
    print("\nwrote {}".format(args.out))
    print("wrote {}".format(table))
    print("wrote {}".format(short))


if __name__ == "__main__":
    main()
