"""Test 3: apply the two-control rule and build the advisor shortlist.

Read only. Consumes the six per-kinase tables `run_test3.ps1` produces and
writes one report.

The rule, per Salvador 2026-11-03:

    a kinase counts as shifted only if its shift beats BOTH its seed control
    and its null in the same embedding

Operationalised as: the kinase is Holm-significant in the healthy-vs-cancer
run, and its |median_rank_delta| there is strictly greater than its
|median_rank_delta| in the seed-control run AND in the degree-preserving-null
run. Significance alone is not used as the bar because the controls reach it
too, which is the entire reason they were run.

    .venv312/Scripts/python -m thesis.analysis.test3_shortlist
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

RS = Path("outputs_prediction/rank_shift")
FILTERS = Path("outputs_prediction/kinase_filters/kinases_all.csv")
KSEA = Path("outputs_prediction/ksea/ksea_psp.csv")
OUT = Path("thesis/analysis/out/test3_shortlist.txt")

MODES = ("healthy_vs_cancer", "seedcontrol", "nullmodel")
_LINES: list[str] = []


def say(line: str = "") -> None:
    print(line)
    _LINES.append(line)


def load(embedding: str) -> dict:
    out = {}
    for mode in MODES:
        df = pd.read_csv(RS / "ks_{}_{}.csv".format(mode, embedding))
        df["kinase"] = df["kinase_node_id"].str.split(":").str[1]
        out[mode] = df.set_index("kinase")
    return out


def describe(tables: dict, embedding: str) -> None:
    say("")
    say("=" * 72)
    say("{}: the comparison and its two controls".format(embedding.upper()))
    say("=" * 72)
    say("")
    say("{:<30}{:>14}{:>14}{:>14}".format("", "healthy vs", "seed", "degree"))
    say("{:<30}{:>14}{:>14}{:>14}".format("", "cancer", "control", "null"))
    rows = [
        ("kinases tested", lambda d: len(d)),
        ("Holm significant", lambda d: int(d["significant"].sum())),
        ("  of those site-specific", lambda d: int((d["significant"] & d["site_specific"]).sum())),
        ("|delta| median", lambda d: d["abs_delta"].median()),
        ("|delta| 75th percentile", lambda d: d["abs_delta"].quantile(0.75)),
        ("|delta| max", lambda d: d["abs_delta"].max()),
        ("|delta| = 0, no shift at all", lambda d: int((d["abs_delta"] == 0).sum())),
        ("KS median", lambda d: d["ks_statistic"].median()),
        ("KS min", lambda d: d["ks_statistic"].min()),
        ("KS = 1.0 exactly", lambda d: int((d["ks_statistic"] >= 1.0).sum())),
    ]
    for label, fn in rows:
        vals = [fn(tables[m]) for m in MODES]
        fmt = "{:>14,.2f}" if isinstance(vals[0], float) else "{:>14,}"
        say("{:<30}".format(label) + "".join(fmt.format(v) for v in vals))


def apply_rule(tables: dict) -> pd.DataFrame:
    hvc, sc, nm = tables["healthy_vs_cancer"], tables["seedcontrol"], tables["nullmodel"]
    shared = hvc.index.intersection(sc.index).intersection(nm.index)
    df = pd.DataFrame(
        {
            "median_rank_healthy": hvc.loc[shared, "median_rank_healthy"],
            "median_rank_cancer": hvc.loc[shared, "median_rank_cancer"],
            "delta": hvc.loc[shared, "median_rank_delta"],
            "abs_delta": hvc.loc[shared, "abs_delta"],
            "abs_delta_seedcontrol": sc.loc[shared, "abs_delta"],
            "abs_delta_null": nm.loc[shared, "abs_delta"],
            "ks": hvc.loc[shared, "ks_statistic"],
            "p_holm": hvc.loc[shared, "p_holm"],
            "significant": hvc.loc[shared, "significant"],
        }
    )
    df["beats_seedcontrol"] = df["abs_delta"] > df["abs_delta_seedcontrol"]
    df["beats_null"] = df["abs_delta"] > df["abs_delta_null"]
    df["passes"] = df["significant"] & df["beats_seedcontrol"] & df["beats_null"]
    # a negative delta means a lower rank number in cancer, so a better rank
    df["direction"] = ["gained relevance" if d < 0 else "lost relevance" for d in df["delta"]]
    return df


def report_rule(df: pd.DataFrame, embedding: str) -> pd.DataFrame:
    say("")
    say("-" * 72)
    say("{}: the rule applied".format(embedding))
    say("-" * 72)
    say("")
    say("{:<44}{:>8}".format("kinases with both controls available", len(df)))
    say("{:<44}{:>8}".format("Holm significant in healthy vs cancer", int(df["significant"].sum())))
    say("{:<44}{:>8}".format("beats its seed control", int(df["beats_seedcontrol"].sum())))
    say("{:<44}{:>8}".format("beats its degree-preserving null", int(df["beats_null"].sum())))
    say("{:<44}{:>8}".format("beats BOTH and is significant", int(df["passes"].sum())))

    passing = df.loc[df["passes"]].sort_values("abs_delta", ascending=False)
    say("")
    if passing.empty:
        say("NO KINASE PASSES in this embedding.")
        return passing
    say("{} kinases pass:".format(len(passing)))
    say("")
    say(
        "{:<12}{:>9}{:>9}{:>9}{:>7}{:>9}{:>9}{:>12}  {}".format(
            "kinase",
            "healthy",
            "cancer",
            "delta",
            "KS",
            "|d|seed",
            "|d|null",
            "p_holm",
            "direction",
        )
    )
    for k, r in passing.iterrows():
        say(
            "{:<12}{:>9.1f}{:>9.1f}{:>9.1f}{:>7.3f}{:>9.1f}{:>9.1f}{:>12.2e}  {}".format(
                k,
                r["median_rank_healthy"],
                r["median_rank_cancer"],
                r["delta"],
                r["ks"],
                r["abs_delta_seedcontrol"],
                r["abs_delta_null"],
                r["p_holm"],
                r["direction"],
            )
        )
    return passing


def diagnose_null(df: pd.DataFrame, embedding: str) -> None:
    """Is beating the null evidence, or is it a coin flip?

    The null is ONE degree-preserving rewiring, so a kinase whose real shift
    carries no information still beats it about half the time. This asks
    whether the pass rate departs from that, and whether the real shifts are
    larger than the null's at all.
    """
    from scipy import stats

    n = len(df)
    beats = int(df["beats_null"].sum())
    binom = stats.binomtest(beats, n, 0.5)
    wilcoxon = stats.wilcoxon(df["abs_delta"], df["abs_delta_null"])
    say("")
    say("{}: is beating the null informative".format(embedding))
    say("")
    say("{:<44}{:>12}".format("kinases", n))
    say(
        "{:<44}{:>12}".format(
            "real |delta| > null |delta|", "{} ({:.1f}%)".format(beats, 100 * beats / n)
        )
    )
    say("{:<44}{:>12.3g}".format("binomial test of that against 50 percent", binom.pvalue))
    say("{:<44}{:>12.2f}".format("median real |delta|", df["abs_delta"].median()))
    say("{:<44}{:>12.2f}".format("median null |delta|", df["abs_delta_null"].median()))
    say("{:<44}{:>12.3g}".format("paired Wilcoxon, real vs null", wilcoxon.pvalue))


def main() -> None:
    say("Test 3: the two-control rule and the advisor shortlist")
    say("Generated by thesis/analysis/test3_shortlist.py. Read only.")
    say("")
    say("Source: outputs_prediction/rank_shift, the 6-run pass of 2026-11-03,")
    say("150 sites, union rebuild, drop_null_space on.")

    results = {}
    for embedding in ("concat", "spectral"):
        tables = load(embedding)
        describe(tables, embedding)
        df = apply_rule(tables)
        results[embedding] = (df, report_rule(df, embedding))

    say("")
    say("=" * 72)
    say("HOW MUCH THE RULE ACTUALLY FILTERS")
    say("=" * 72)
    for embedding in ("concat", "spectral"):
        diagnose_null(results[embedding][0], embedding)

    say("")
    say("=" * 72)
    say("KINASES PASSING IN BOTH EMBEDDINGS")
    say("=" * 72)
    dc, ds = results["concat"][0], results["spectral"][0]
    pc = set(results["concat"][1].index)
    ps = set(results["spectral"][1].index)
    both = sorted(pc & ps)
    agree = [k for k in both if (dc.loc[k, "delta"] < 0) == (ds.loc[k, "delta"] < 0)]
    say("")
    say("{:<42}{:>8}".format("passing in concat", len(pc)))
    say("{:<42}{:>8}".format("passing in spectral", len(ps)))
    say("{:<42}{:>8}".format("passing in BOTH", len(both)))
    say("{:<42}{:>8}".format("passing in concat only", len(pc - ps)))
    say("{:<42}{:>8}".format("passing in spectral only", len(ps - pc)))
    say("{:<42}{:>8}".format("  of the both-set, same direction", len(agree)))
    say("{:<42}{:>8}".format("  of the both-set, OPPOSITE direction", len(both) - len(agree)))
    if both:
        say("")
        say("A kinase the two embeddings push in opposite directions is not a")
        say("candidate, whatever its p value, so only the agreeing set is carried")
        say("into the shortlist below.")
        say("")
        say("  agreeing: " + ", ".join(agree))
        say("")
        say("  opposite: " + ", ".join(k for k in both if k not in agree))

    say("")
    say("=" * 72)
    say("SHORTLIST: both embeddings, same direction, against Test 2 and KSEA")
    say("=" * 72)
    shortlist = sorted(agree)
    if not shortlist:
        say("")
        say("Empty. No kinase passes the rule in both embeddings with the same")
        say("direction, so there is nothing to cross-reference.")
    else:
        filt = pd.read_csv(FILTERS).set_index("kinase")
        ksea = pd.read_csv(KSEA).set_index("kinase")
        say("")
        say("'in ProtExp' is unfiltered ProteinExpression membership; 'filtered'")
        say("additionally requires identification in at least 6 samples. KSEA is")
        say("the PhosphoSitePlus-substrate KSEA on the liver FC data.")
        say("")
        say(
            "{:<12}{:>10}{:>10}{:>11}{:>9}{:>9}{:>14}{:>11}".format(
                "kinase",
                "concat d",
                "spectral",
                "in ProtExp",
                "filtered",
                "phospho",
                "KSEA",
                "KSEA adj p",
            )
        )
        rows = []
        for k in shortlist:
            cd = results["concat"][0]["delta"].get(k)
            sd = results["spectral"][0]["delta"].get(k)
            cd_s = "{:.1f}".format(cd) if k in pc and pd.notna(cd) else "-"
            sd_s = "{:.1f}".format(sd) if k in ps and pd.notna(sd) else "-"
            f = filt.loc[k] if k in filt.index else None
            kk = ksea.loc[k] if k in ksea.index else None
            say(
                "{:<12}{:>10}{:>10}{:>11}{:>9}{:>9}{:>14}{:>11}".format(
                    k,
                    cd_s,
                    sd_s,
                    "yes" if f is not None and bool(f["in_protein_expression"]) else "no",
                    "yes" if f is not None and bool(f["in_protein_expression_filtered"]) else "no",
                    "yes" if f is not None and bool(f["phospho_detected"]) else "no",
                    "{:.2f}".format(kk["ksea_score"]) if kk is not None else "not scoreable",
                    "{:.3f}".format(kk["adj_p_value"]) if kk is not None else "-",
                )
            )
            rows.append(
                {
                    "kinase": k,
                    "concat_delta": cd if k in pc else None,
                    "spectral_delta": sd if k in ps else None,
                    "passes_concat": k in pc,
                    "passes_spectral": k in ps,
                    "in_protein_expression": bool(f["in_protein_expression"])
                    if f is not None
                    else None,
                    "in_protein_expression_filtered": bool(f["in_protein_expression_filtered"])
                    if f is not None
                    else None,
                    "phospho_detected": bool(f["phospho_detected"]) if f is not None else None,
                    "ksea_score": kk["ksea_score"] if kk is not None else None,
                    "ksea_adj_p": kk["adj_p_value"] if kk is not None else None,
                }
            )
        pd.DataFrame(rows).to_csv(OUT.with_name("test3_shortlist.csv"), index=False)

    # the full per-embedding tables, so a degenerate pass stays visible
    for embedding in ("concat", "spectral"):
        results[embedding][0].to_csv(
            OUT.with_name("test3_rule_{}.csv".format(embedding))
        )

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text("\n".join(_LINES) + "\n", encoding="utf-8")
    print("\nwrote {}".format(OUT))


if __name__ == "__main__":
    main()
