"""Test 3 follow-up on the CoPheeMap graph: null z test, candidates, strata.

Runs the two existing analysis scripts unchanged, pointed at outputs_v3/,
then adds what they do not report. Nothing under thesis/ is written.

    .venv312/Scripts/python -m scripts.copheemap.run_test3_v3

1. thesis.analysis.test3_null_fdr     z test (BH) and empirical p, as for the
                                      old 20-null all-sites run
2. thesis.analysis.test3_candidates   the beat-every-null rule, excess >= 20

Two inputs are swapped by setting the modules' path constants, since neither
script takes them as flags:
  - Test 2 is read from outputs_v3/kinase_filters/kinases_all.csv;
  - KSEA is given as an empty table. The only KSEA file is from the old liver
    workbook, so every kinase reads "not scoreable" rather than being
    compared against a different dataset.

test3_candidates requires a 150-site run and an all-sites run and keeps a
kinase only when both move it the same way. CoPheeMap has one run, over all
22,445 graph sites, so it is passed as both. The direction clause is then
always true and excess is the all-sites excess. On the old data the clause
selected nothing either (every kinase agreed).

3. Added here:
   - Holm on the z test's one-sided p, beside the scripts' BH;
   - poor / average / rich strata (<= 5, 6 to 20, > 20 distinct
     PhosphoSitePlus substrate sites, counted from the graph's phosphorylates
     edges, the thresholds of src_prediction.data_prep.kinase_categories);
   - the top 15 candidates with the Test 2 label;
   - SQSTM1 T269 and S272: per-site ranks of CDKL5, MAPK13, CDK1 and MAPK12;
   - catalytic yes / no from outputs_v3/catalytic/kinases_catalytic.csv
     (run scripts/copheemap/catalytic_v3.py first).

Writes outputs_v3/test3/.
"""

from __future__ import annotations

import io
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import thesis.analysis.test3_candidates as tc
import thesis.analysis.test3_null_fdr as tn
from src_prediction.data_prep.kinase_categories import POOR_MAX, RICH_MIN

RS = Path("outputs_v3/rank_shift")
REAL = RS / "ks_healthy_vs_cancer.csv"
NULLS = RS / "nulls"
SEED = RS / "ks_seedcontrol.csv"
EDGES = Path("outputs_v3/graph/copheemap_edges.csv.gz")
FILTERS = Path("outputs_v3/kinase_filters/kinases_all.csv")
CATALYTIC = Path("outputs_v3/catalytic/kinases_catalytic.csv")
ROKAI = {
    m: Path(f"scripts/rokai/data_v3/rokaixplorer_kinases_minsubs{m}.csv") for m in (2, 1)
}
OUT = Path("outputs_v3/test3")

SITES = ("SITE:SQSTM1-T269", "SITE:SQSTM1-S272")
WATCH = ("CDKL5", "MAPK13", "CDK1", "MAPK12")

_LINES: list[str] = []


def say(line: str = "") -> None:
    print(line)
    _LINES.append(line)


def _no_ksea() -> io.StringIO:
    return io.StringIO("kinase,ksea_score,adj_p_value\n")


def holm(p: np.ndarray) -> np.ndarray:
    """Holm step-down adjusted p values, in the input order."""
    n = len(p)
    order = np.argsort(p)
    adj = np.maximum.accumulate(p[order] * (n - np.arange(n)))
    out = np.empty(n)
    out[order] = np.clip(adj, 0, 1)
    return out


def _label(f: pd.Series) -> str:
    prot, phos = bool(f["in_protein_expression"]), bool(f["phospho_detected"])
    return "both" if prot and phos else "protein" if prot else "phospho" if phos else "none"


def _rokai(path: Path) -> pd.DataFrame | None:
    """A RokaiXplorer kinase export, one row per gene.

    The minsubs 1 export lists RET twice (P07949 and the isoform "Ret iso3",
    Q15300). The row with more substrates is kept, so a gene index is unique.
    """
    if not path.exists():
        return None
    r = pd.read_csv(path)
    r = r.sort_values("NumSubs", ascending=False, kind="stable")
    return r.drop_duplicates("Gene").set_index("Gene")


def _stratum(n: int) -> str:
    return "poor" if n <= POOR_MAX else "average" if n <= RICH_MIN else "rich"


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)

    # ---- 1. the null z test, as for the old run --------------------------
    tn.FILTERS, tn.KSEA = FILTERS, _no_ksea()
    sys.argv = [
        "test3_null_fdr",
        "--real",
        str(REAL),
        "--nulls-dir",
        str(NULLS),
        "--out",
        str(OUT / "test3_null_fdr.txt"),
    ]
    tn.main()

    # ---- 2. candidates ----------------------------------------------------
    tc.FILTERS, tc.KSEA = FILTERS, _no_ksea()
    sys.argv = [
        "test3_candidates",
        "--real-150",
        str(REAL),
        "--nulls-150",
        str(NULLS),
        "--real-all",
        str(REAL),
        "--nulls-all",
        str(NULLS),
        "--rokai",
        str(ROKAI[2]),
        "--out",
        str(OUT / "test3_candidates.txt"),
    ]
    # test3_candidates indexes the export by gene, so give it unique genes
    read_rokai = tc._read_rokai
    tc._read_rokai = lambda path: (
        None
        if (r := read_rokai(path)) is None
        else r.sort_values("rokai_n_substrates", ascending=False, kind="stable").loc[
            lambda x: ~x.index.duplicated()
        ]
    )
    tc.main()

    # ---- 3. additions -----------------------------------------------------
    z = pd.read_csv(OUT / "test3_null_fdr.csv", index_col=0)
    cand = pd.read_csv(OUT / "test3_candidates.csv", index_col=0)
    seed = tn._kinase_index(SEED)
    filt = pd.read_csv(FILTERS).set_index("kinase")

    e = pd.read_csv(EDGES, usecols=["source", "target", "relation"])
    psp = e.loc[e["relation"] == "phosphorylates"]
    n_sub = psp.groupby("source")["target"].nunique()
    n_sub.index = n_sub.index.str.split(":").str[1]

    df = cand[
        [
            "delta_all",
            "abs_delta_all",
            "null_max_all",
            "excess_all",
            "beats_all_nulls_all",
            "p_holm_all",
            "is_candidate",
        ]
    ].copy()
    df["n_psp_substrates"] = n_sub.reindex(df.index).fillna(0).astype(int)
    df["stratum"] = df["n_psp_substrates"].map(_stratum)
    df["test2"] = [_label(filt.loc[k]) if k in filt.index else "none" for k in df.index]
    if not CATALYTIC.exists():
        raise SystemExit(
            f"{CATALYTIC} not found. Run: .venv312/Scripts/python -I scripts/copheemap/catalytic_v3.py"
        )
    df["catalytic"] = pd.read_csv(CATALYTIC, index_col="kinase")["catalytic"].reindex(df.index)
    df["p_z"] = z["p_z"].reindex(df.index)
    df["fdr_z"] = z["fdr_z"].reindex(df.index)
    df["holm_z"] = np.nan
    ok = df["p_z"].notna()
    df.loc[ok, "holm_z"] = holm(df.loc[ok, "p_z"].to_numpy())
    df["seed_abs_delta"] = seed["abs_delta"].reindex(df.index)
    df["seed_significant"] = seed["significant"].reindex(df.index)
    rokai = {m: _rokai(path) for m, path in ROKAI.items()}
    for m, r in rokai.items():
        if r is None:
            continue
        df[f"rokai{m}_n_substrates"] = r["NumSubs"].reindex(df.index)
        df[f"rokai{m}_activity"] = r["Activity"].reindex(df.index)
        df[f"rokai{m}_zscore"] = r["ZScore"].reindex(df.index)
        df[f"rokai{m}_direction"] = np.where(
            df[f"rokai{m}_activity"].isna(),
            "",
            np.where(df[f"rokai{m}_activity"] > 0, "up", "down"),
        )

    say("")
    say("=" * 76)
    say("ADDITIONS (scripts/copheemap/run_test3_v3.py)")
    say("=" * 76)
    say("")
    say("{:<52}{:>8}".format("kinases tested", len(df)))
    say("{:<52}{:>8}".format("seed control: Holm significant", int(seed["significant"].sum())))
    say("{:<52}{:>8}".format("seed control: |delta| > 0", int((seed["abs_delta"] > 0).sum())))
    say("{:<52}{:>8}".format("real: Holm significant (KS)", int(cand["p_holm_all"].lt(0.05).sum())))
    say("{:<52}{:>8}".format("beat every null", int(df["beats_all_nulls_all"].sum())))
    beat = df.loc[df["beats_all_nulls_all"]]
    say(
        "{:<52}{:>8.1f}".format(
            "  median excess over the null max, ranks", beat["excess_all"].median()
        )
    )
    say("{:<52}{:>8}".format("candidates, excess >= 20", int(df["is_candidate"].sum())))
    say("{:<52}{:>8}".format("z family (non-degenerate null)", int(ok.sum())))
    say("{:<52}{:>8}".format("  z test BH-FDR < 0.05", int((df["fdr_z"] < 0.05).sum())))
    say("{:<52}{:>8}".format("  z test Holm < 0.05", int((df["holm_z"] < 0.05).sum())))
    nc = df["catalytic"] == "no"
    say("{:<52}{:>8}".format("non-catalytic, tested", int(nc.sum())))
    say("{:<52}{:>8}".format("non-catalytic, candidates", int((nc & df["is_candidate"]).sum())))
    say(
        "  candidates: "
        + (", ".join(sorted(df.index[nc & df["is_candidate"]])) or "none")
    )

    say("")
    say("Strata (distinct PhosphoSitePlus substrate sites in the graph):")
    say(
        "poor <= {}, average {} to {}, rich > {}".format(POOR_MAX, POOR_MAX + 1, RICH_MIN, RICH_MIN)
    )
    say("")
    sets = {
        "tested": df,
        "beat every null": beat,
        "candidates": df.loc[df["is_candidate"]],
        "z Holm < 0.05": df.loc[df["holm_z"] < 0.05],
    }
    say("{:<20}{:>8}{:>10}{:>8}{:>8}".format("set", "poor", "average", "rich", "total"))
    for name, s in sets.items():
        v = s["stratum"].value_counts()
        say(
            "{:<20}{:>8}{:>10}{:>8}{:>8}".format(
                name, int(v.get("poor", 0)), int(v.get("average", 0)), int(v.get("rich", 0)), len(s)
            )
        )
    say("")
    say("Share of each stratum's tested kinases that are candidates:")
    for st in ("poor", "average", "rich"):
        t = int((df["stratum"] == st).sum())
        c = int(((df["stratum"] == st) & df["is_candidate"]).sum())
        say("  {:<8} {:>4} of {:>4}  ({:.1%})".format(st, c, t, c / t if t else 0))

    top = df.loc[df["is_candidate"]].sort_values("excess_all", ascending=False)
    top.insert(0, "candidate_rank", np.arange(1, len(top) + 1))
    say("")
    say("Top 15 candidates by excess over the null maximum:")
    say("")
    say(
        "{:>3} {:<10}{:>8}{:>9}{:>9}{:>10}{:>9}{:>6}  {:<8}".format(
            "#", "kinase", "delta", "null max", "excess", "Holm p", "stratum", "PSP", "Test 2"
        )
        + "  catalytic"
    )
    for k, r in top.head(15).iterrows():
        say(
            "{:>3} {:<10}{:>8.1f}{:>9.1f}{:>9.1f}{:>10.2g}{:>9}{:>6}  {:<8}".format(
                int(r["candidate_rank"]),
                k,
                r["delta_all"],
                r["null_max_all"],
                r["excess_all"],
                r["p_holm_all"],
                r["stratum"],
                int(r["n_psp_substrates"]),
                r["test2"],
            )
            + "  {}".format(r["catalytic"])
        )
    say("")
    say("Holm p is the per-kinase KS test of the real comparison over 22,445")
    say("sites; at that size it underflows to 0 for nearly every kinase.")

    # ---- RokaiXplorer --------------------------------------------------------
    say("")
    say("RokaiXplorer, Test 3 candidates. Nearly every scored kinase is")
    say("significant at FDR 0.1, so ZScore and Activity are reported, not")
    say("isSignificant. 'agree' is gained relevance with activity up, or lost")
    say("relevance with activity down.")
    cands = df.loc[df["is_candidate"]]
    for m, r in rokai.items():
        if r is None:
            say("  minsubs {}: {} missing".format(m, ROKAI[m]))
            continue
        inr = cands.loc[cands[f"rokai{m}_activity"].notna()]
        up = inr[f"rokai{m}_activity"] > 0
        agree = (inr["delta_all"] < 0) == up
        say("")
        say(
            "minsubs {}: {} kinases scored; {} of {} candidates present, "
            "{} up / {} down, {} poor, {} agree with Test 3".format(
                m, len(r), len(inr), len(cands), int(up.sum()), int((~up).sum()),
                int((inr["stratum"] == "poor").sum()), int(agree.sum()),
            )
        )
        say("  {:<10}{:>8}{:>9}{:>9}{:>6}{:>9}  {:<8}  {}".format(
            "kinase", "delta", "ZScore", "Activity", "dir", "stratum", "Test 2", "catalytic"))
        for k, x in inr.reindex(
            inr[f"rokai{m}_zscore"].abs().sort_values(ascending=False).index
        ).iterrows():
            say("  {:<10}{:>8.1f}{:>9.3f}{:>9.3f}{:>6}{:>9}  {:<8}  {}".format(
                k, x["delta_all"], x[f"rokai{m}_zscore"], x[f"rokai{m}_activity"],
                x[f"rokai{m}_direction"], x["stratum"], x["test2"], x["catalytic"]))

    # ---- SQSTM1 ------------------------------------------------------------
    say("")
    say("SQSTM1 sites. Test 3 candidates are kinases, so a site cannot be on")
    say("the list; these are the watched kinases' ranks AT the two sites.")
    say("")
    per = {}
    for g in ("healthy", "cancer"):
        it = pd.read_csv(RS / f"ranks_{g}_healthy_vs_cancer.csv.gz", chunksize=2_000_000)
        per[g] = pd.concat(c.loc[c["site_node_id"].isin(SITES)] for c in it)
    h = per["healthy"].set_index(["site_node_id", "kinase_node_id"])
    c = per["cancer"].set_index(["site_node_id", "kinase_node_id"])
    say(
        "{:<18}{:<9}{:>9}{:>9}{:>8}{:>7}".format(
            "site", "kinase", "healthy", "cancer", "delta", "known"
        )
    )
    for s in SITES:
        for k in WATCH:
            key = (s, f"PROTEIN:{k}")
            if key not in h.index:
                say("{:<18}{:<9}  not scored".format(s, k))
                continue
            rh, rc = int(h.at[key, "rank_in_site"]), int(c.at[key, "rank_in_site"])
            say(
                "{:<18}{:<9}{:>9}{:>9}{:>8}{:>7}".format(
                    s, k, rh, rc, rc - rh, "yes" if bool(h.at[key, "is_true_kinase"]) else "no"
                )
            )
        hs = h.loc[s]
        known = sorted(x.split(":")[1] for x in hs.index[hs["is_true_kinase"].astype(bool)])
        say("  {} known kinases in PhosphoSitePlus: {}".format(s, ", ".join(known) or "none"))
    say("")
    say("Kinase-level status of the watched kinases:")
    for k in WATCH:
        if k not in df.index:
            say("  {:<8} not tested".format(k))
            continue
        r = df.loc[k]
        pos = (
            "candidate #{}".format(int(top.at[k, "candidate_rank"]))
            if k in top.index
            else "not a candidate"
        )
        say(
            "  {:<8} delta {:+.1f}, excess {:+.1f}, {}, {}, Test 2 {}, catalytic {}".format(
                k, r["delta_all"], r["excess_all"], pos, r["stratum"], r["test2"], r["catalytic"]
            )
        )

    (OUT / "test3_v3_additions.txt").write_text("\n".join(_LINES) + "\n", encoding="utf-8")
    df.to_csv(OUT / "test3_v3_kinases.csv")
    print("\nwrote {}".format(OUT / "test3_v3_additions.txt"))
    print("wrote {}".format(OUT / "test3_v3_kinases.csv"))


if __name__ == "__main__":
    main()
