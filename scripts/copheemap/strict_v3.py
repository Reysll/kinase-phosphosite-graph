"""Strict Test 3 on CoPheeMap: Test 2 kinases only, measured sites only.

    .venv312/Scripts/python -m scripts.copheemap.strict_v3

No pipeline rerun. The saved rank files (real comparison, seed control and
the 20 nulls) are filtered to

  - the 299 Test 2 kinases (protein OR phospho), re-ranked within each site
    from 1 to 299 in their existing order, and
  - the 13,051 measured sites,

and written to outputs_v3/strict/rank_shift/ with the same names and layout
(the score column is dropped). The per-kinase KS table is rebuilt from them
with run_rank_shift._ks_table, then the existing analysis scripts run on that
directory unchanged in their rules:

  1. scripts.copheemap.run_test3_v3     null z test, candidates, strata
  2. scripts.copheemap.site_candidates_v3
  3. scripts.copheemap.site_null_v3     per-site and selection-adjusted null

Each is pointed at outputs_v3/strict/ by setting its path constants. Then a
current-vs-strict comparison is written to outputs_v3/strict/compare.txt and
the strict sheets are added to outputs_v3/advisor_package/candidates_v3.xlsx.

Step 0 is resumable: a run whose summary file exists is not rebuilt.
"""

from __future__ import annotations

import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

RS = Path("outputs_v3/rank_shift")
FILTERS = Path("outputs_v3/kinase_filters/kinases_all.csv")
NODES = Path("outputs_v3/graph/copheemap_nodes.csv.gz")
ST = Path("outputs_v3/strict")
SRS = ST / "rank_shift"
XLSX = Path("outputs_v3/advisor_package/candidates_v3.xlsx")
N_ALL = 435
EXCESS_MIN = 20
SCALED_MIN = round(EXCESS_MIN * 299 / N_ALL)  # 14
S14 = ST / "scaled14"
COLS = ["kinase_node_id", "site_node_id", "rank_in_site", "is_true_kinase"]
WORKERS = 2


def _keep_sets() -> tuple[set[str], set[str]]:
    f = pd.read_csv(FILTERS)
    kinases = set(f.loc[f["protein_or_phospho"].astype(bool), "node_id"].astype(str))
    n = pd.read_csv(NODES, usecols=["node_id", "node_type", "measured"])
    sites = set(n.loc[(n["node_type"] == "site") & (n["measured"] == 1), "node_id"])
    return kinases, sites


def _strict(path: Path, kinases: set[str], sites: set[str]) -> pd.DataFrame:
    it = pd.read_csv(
        path,
        usecols=COLS,
        dtype={"kinase_node_id": "category", "site_node_id": "category", "rank_in_site": "int32"},
        chunksize=2_000_000,
    )
    parts = []
    for c in it:
        c = c.loc[c["kinase_node_id"].isin(kinases) & c["site_node_id"].isin(sites)]
        parts.append(c.astype({"kinase_node_id": str, "site_node_id": str}))
    df = pd.concat(parts, ignore_index=True).astype(
        {"kinase_node_id": "category", "site_node_id": "category"}
    )
    # renumber within each site, keeping the existing order (ranks have no ties)
    df["rank_in_site"] = (
        df.groupby("site_node_id")["rank_in_site"].rank(method="first").astype("int32")
    )
    return df


def _job(job: tuple) -> str:
    """Filter one run's two passes, write them and the KS table."""
    from src_prediction.runners.run_rank_shift import _ks_table

    out_dir, tag, a_name, a_src, b_name, b_src, kinases, sites = job
    done = out_dir / f"rank_shift_summary_{tag}.txt"
    if done.exists():
        return f"{tag}: skipped, {done} exists"
    a = _strict(a_src, kinases, sites)
    b = _strict(b_src, kinases, sites)
    for name, df in ((a_name, a), (b_name, b)):
        df.to_csv(
            out_dir / f"ranks_{name}_{tag}.csv.gz",
            index=False,
            compression={"method": "gzip", "compresslevel": 1},
        )
    ks = _ks_table(a, b)
    ks["test2_protein_or_phospho"] = True
    ks.to_csv(out_dir / f"ks_{tag}.csv", index=False)
    done.write_text(
        f"strict filter of {a_src.parent / ('*_' + tag)}\n"
        f"kinases {a['kinase_node_id'].nunique()}, sites {a['site_node_id'].nunique()}, "
        f"rows {len(a)} / {len(b)}\n",
        encoding="utf-8",
    )
    return f"{tag}: {a['kinase_node_id'].nunique()} kinases, {a['site_node_id'].nunique()} sites"


def build(kinases: set[str], sites: set[str]) -> None:
    (SRS / "nulls").mkdir(parents=True, exist_ok=True)
    jobs = [
        (
            SRS,
            "healthy_vs_cancer",
            "healthy",
            RS / "ranks_healthy_healthy_vs_cancer.csv.gz",
            "cancer",
            RS / "ranks_cancer_healthy_vs_cancer.csv.gz",
            kinases,
            sites,
        ),
        (
            SRS,
            "seedcontrol",
            "healthy_seedA",
            RS / "ranks_healthy_seedA_seedcontrol.csv.gz",
            "healthy_seedB",
            RS / "ranks_healthy_seedB_seedcontrol.csv.gz",
            kinases,
            sites,
        ),
    ]
    # every finished null run (its summary is written last)
    tags = sorted(
        f.name[len("rank_shift_summary_") : -len(".txt")]
        for f in (RS / "nulls").glob("rank_shift_summary_nullseed*.txt")
    )
    for t in tags:
        jobs.append(
            (
                SRS / "nulls",
                t,
                "healthy",
                RS / "nulls" / f"ranks_healthy_{t}.csv.gz",
                "cancer_null",
                RS / "nulls" / f"ranks_cancer_null_{t}.csv.gz",
                kinases,
                sites,
            )
        )
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        for msg in ex.map(_job, jobs):
            print("  " + msg, flush=True)


def analyse() -> None:
    import scripts.copheemap.run_test3_v3 as t3
    import scripts.copheemap.site_candidates_v3 as sc
    import scripts.copheemap.site_null_v3 as sn

    t3.RS, t3.REAL, t3.NULLS = SRS, SRS / "ks_healthy_vs_cancer.csv", SRS / "nulls"
    t3.SEED, t3.OUT = SRS / "ks_seedcontrol.csv", ST / "test3"
    t3.OUT.mkdir(parents=True, exist_ok=True)
    t3.main()

    sc.RS, sc.KINASES, sc.OUT = SRS, ST / "test3" / "test3_v3_kinases.csv", ST / "site_candidates"
    sc.main()

    sn.SC = ST / "site_candidates"
    sys.argv = [
        "site_null_v3",
        "--real",
        str(SRS),
        "--nulls",
        str(SRS / "nulls"),
        "--out",
        str(ST / "site_null"),
        "--workers",
        str(WORKERS),
    ]
    sn.main()

    # the same site-level steps with the margin cut-off scaled to 299 kinases
    k = pd.read_csv(ST / "test3" / "test3_v3_kinases.csv", index_col=0)
    k["is_candidate"] = k["beats_all_nulls_all"] & (k["excess_all"] >= SCALED_MIN)
    (S14 / "test3").mkdir(parents=True, exist_ok=True)
    k.to_csv(S14 / "test3" / "test3_v3_kinases.csv")
    sc._LINES.clear()
    sc.KINASES, sc.OUT = S14 / "test3" / "test3_v3_kinases.csv", S14 / "site_candidates"
    sc.main()
    sn.SC = S14 / "site_candidates"
    sys.argv[sys.argv.index("--out") + 1] = str(S14 / "site_null")
    sn.main()


# ---- comparison ---------------------------------------------------------------


def _load(root: Path, sc_dir: str, sn_dir: str) -> dict:
    k = pd.read_csv(root / "test3" / "test3_v3_kinases.csv", index_col=0)
    pairs = pd.read_csv(root / sn_dir / "site_null_pairs.csv")
    sc = pd.read_csv(root / sc_dir / "site_candidates.csv")
    return {"k": k, "pairs": pairs, "sc": sc}


def _pass_list(d: dict) -> pd.DataFrame:
    """Kept, catalytic pairs passing the 10th-best test, in site_candidates order."""
    p = d["pairs"]
    p = p.loc[p["kept"] & p["passes_10th"] & (p["catalytic"] == "yes")]
    keys = set(zip(p["kinase"], p["site_node_id"]))
    sc = d["sc"]
    sc = sc.loc[[(a, b) in keys for a, b in zip(sc["kinase"], sc["site_node_id"])]].copy()
    best = p.set_index(["kinase", "site_node_id"])["passes_best"]
    sc["passes_best"] = [bool(best[(a, b)]) for a, b in zip(sc["kinase"], sc["site_node_id"])]
    return sc.reset_index(drop=True)


def compare() -> dict:
    cur = _load(Path("outputs_v3"), "site_candidates", "site_null")
    st = _load(ST, "site_candidates", "site_null")
    s14 = _load(S14, "site_candidates", "site_null")
    scaled = EXCESS_MIN * 299 / N_ALL
    L = ["Current vs strict Test 3, CoPheeMap", "Generated by scripts/copheemap/strict_v3.py", ""]
    L.append("current: 435 kinases ranked at 22,445 sites")
    L.append("strict : 299 Test 2 kinases re-ranked 1 to 299, 13,051 measured sites only")
    L.append("")

    rows = []
    for name, d in (("current", cur), ("strict", st)):
        k = d["k"]
        c20 = k["is_candidate"]
        c14 = k["beats_all_nulls_all"] & (k["excess_all"] >= round(scaled))
        cands = k.loc[c20]
        strat = {
            s: "{}/{} ({:.1%})".format(
                int((c20 & (k["stratum"] == s)).sum()),
                int((k["stratum"] == s).sum()),
                (c20 & (k["stratum"] == s)).sum() / max((k["stratum"] == s).sum(), 1),
            )
            for s in ("poor", "average", "rich")
        }
        pl = _pass_list(d)
        rows.append(
            {
                "": name,
                "kinases tested": len(k),
                "beat every null": int(k["beats_all_nulls_all"].sum()),
                "median margin of those": k.loc[k["beats_all_nulls_all"], "excess_all"].median(),
                f"candidates, margin >= {EXCESS_MIN}": int(c20.sum()),
                f"candidates, margin >= {round(scaled)}": int(c14.sum()),
                "  gained / lost": "{} / {}".format(
                    int((cands["delta_all"] < 0).sum()), int((cands["delta_all"] > 0).sum())
                ),
                "  non-catalytic": int((cands["catalytic"] == "no").sum()),
                "z test Holm < 0.05": int((k["holm_z"] < 0.05).sum()),
                "poor candidates / tested": strat["poor"],
                "average candidates / tested": strat["average"],
                "rich candidates / tested": strat["rich"],
                "kept site pairs": int(d["pairs"]["kept"].sum()),
                "kept, catalytic, pass 10th-best": len(pl),
                "  of those, pass best": int(pl["passes_best"].sum()),
            }
        )
    p14 = _pass_list(s14)
    rows.append(
        {
            "": f"strict, site steps at margin >= {SCALED_MIN}",
            "kept site pairs": int(s14["pairs"]["kept"].sum()),
            "kept, catalytic, pass 10th-best": len(p14),
            "  of those, pass best": int(p14["passes_best"].sum()),
        }
    )
    tab = pd.DataFrame(rows, dtype=object).set_index("").T.fillna("")
    L.append(tab.to_string())
    L.append("")
    L.append(f"Scaled margin: {EXCESS_MIN} x 299/435 = {scaled:.1f}, rounded to {round(scaled)}.")
    L.append(
        f"The third column reruns the site-level steps with kinase candidates at margin >= {SCALED_MIN}"
    )
    L.append("(kinase-level rows are those of the strict column).")

    def topk(k: pd.DataFrame) -> pd.DataFrame:
        return k.loc[k["is_candidate"]].sort_values("excess_all", ascending=False)

    tc, ts = topk(cur["k"]), topk(st["k"])
    L += ["", "Top 10 kinase candidates by margin over the null max:", ""]
    L.append("{:>3}  {:<26}{:<26}".format("#", "current (delta, margin)", "strict (delta, margin)"))
    for i in range(10):

        def cell(t: pd.DataFrame) -> str:
            if i >= len(t):
                return ""
            r = t.iloc[i]
            return f"{t.index[i]} ({r['delta_all']:+.0f}, {r['excess_all']:.0f})"

        L.append("{:>3}  {:<26}{:<26}".format(i + 1, cell(tc), cell(ts)))
    sc_set, ss_set = set(tc.index), set(ts.index)
    L += [
        "",
        f"candidates in both: {len(sc_set & ss_set)}; current only: {len(sc_set - ss_set)}; "
        f"strict only: {len(ss_set - sc_set)}",
        "same direction among shared: {} of {}".format(
            int(
                (
                    np.sign(cur["k"].loc[sorted(sc_set & ss_set), "delta_all"])
                    == np.sign(st["k"].loc[sorted(sc_set & ss_set), "delta_all"])
                ).sum()
            ),
            len(sc_set & ss_set),
        ),
        "current top 10 still candidates in strict: "
        + ", ".join(x for x in tc.index[:10] if x in ss_set),
        "current top 10 not candidates in strict: "
        + ", ".join(x for x in tc.index[:10] if x not in ss_set),
    ]

    pc, ps = _pass_list(cur), _pass_list(st)
    L += ["", "Top 10 site pairs (kept, catalytic, passing the 10th-best test):", ""]
    L.append(
        "{:>3}  {:<32}{:<32}{:<32}".format(
            "#",
            "current (healthy -> cancer)",
            "strict (healthy -> cancer)",
            f"strict, margin >= {SCALED_MIN}",
        )
    )
    for i in range(10):

        def cell2(t: pd.DataFrame) -> str:
            if i >= len(t):
                return ""
            r = t.iloc[i]
            return "{} {} ({}->{}){}".format(
                r["kinase"],
                r["site_node_id"].replace("SITE:", ""),
                int(r["rank_healthy"]),
                int(r["rank_cancer"]),
                "" if r["passes_best"] else "*",
            )

        L.append("{:>3}  {:<32}{:<32}{:<32}".format(i + 1, cell2(pc), cell2(ps), cell2(p14)))
    L.append("* passes the 10th-best test but not the best test in all 20 nulls")
    kc = set(zip(pc["kinase"], pc["site_node_id"]))
    for name, t in (("strict", ps), (f"strict, margin >= {SCALED_MIN}", p14)):
        kt = set(zip(t["kinase"], t["site_node_id"]))
        L.append(
            f"{name}: passing pairs shared with current {len(kc & kt)}; "
            f"current only {len(kc - kt)}; {name} only {len(kt - kc)}; shared: "
            + ", ".join(f"{a} {b.replace('SITE:', '')}" for a, b in sorted(kc & kt))
        )
    text = "\n".join(L)
    (ST / "compare.txt").write_text(text + "\n", encoding="utf-8")
    print(text)
    return {"cur": cur, "st": st, "s14": s14, "tab": tab, "ps": ps, "ts": ts}


def sqstm1() -> pd.DataFrame:
    """SQSTM1 sites on the strict ranks, real and null, for the watched kinases."""
    import re

    k = pd.read_csv(ST / "test3" / "test3_v3_kinases.csv", index_col=0)
    k_all = pd.read_csv(Path("outputs_v3/test3/test3_v3_kinases.csv"), index_col=0)
    diff = pd.read_csv(Path("outputs_v3/diffsites/diffsites_all.csv"), index_col=0)
    tags = sorted(
        m.group(1)
        for f in (SRS / "nulls").glob("rank_shift_summary_nullseed*.txt")
        if (m := re.search(r"(nullseed\d+)", f.name))
    )
    sites = ("SITE:SQSTM1-T269", "SITE:SQSTM1-S272")
    watch = ("CDKL5", "CDK1", "MAPK12", "MAPK13")
    ids = {f"PROTEIN:{x}" for x in watch}

    def grab(path: Path) -> pd.Series:
        it = pd.read_csv(
            path, usecols=["kinase_node_id", "site_node_id", "rank_in_site"], chunksize=2_000_000
        )
        d = pd.concat(
            c.loc[c["kinase_node_id"].isin(ids) & c["site_node_id"].isin(sites)] for c in it
        )
        return d.set_index(["kinase_node_id", "site_node_id"])["rank_in_site"]

    real_h = grab(SRS / "ranks_healthy_healthy_vs_cancer.csv.gz")
    real_c = grab(SRS / "ranks_cancer_healthy_vs_cancer.csv.gz")
    nc = pd.DataFrame({t: grab(SRS / "nulls" / f"ranks_cancer_null_{t}.csv.gz") for t in tags})
    rows = []
    for s in sites:
        for kin in watch:
            key = (f"PROTEIN:{kin}", s)
            scored = key in real_h.index
            kr = k_all.loc[kin]
            rows.append(
                {
                    "site": s.replace("SITE:", ""),
                    "kinase": kin,
                    "Test 2 label": kr["test2"],
                    "in strict set": scored,
                    "strict healthy rank (of 299)": real_h.get(key, np.nan),
                    "strict cancer rank (of 299)": real_c.get(key, np.nan),
                    "strict null cancer rank, min": nc.loc[key].min() if scored else np.nan,
                    "strict null cancer rank, max": nc.loc[key].max() if scored else np.nan,
                    "site log2FC (Tumor - Normal)": diff.at[s, "log2fc"],
                    "site BH": diff.at[s, "bh"],
                    "RokaiXplorer ZScore, minsubs 2": kr["rokai2_zscore"],
                    "RokaiXplorer Activity, minsubs 2": kr["rokai2_activity"],
                    "strict Test 3 delta": k["delta_all"].get(kin, np.nan),
                    "strict Test 3 margin": k["excess_all"].get(kin, np.nan),
                    "strict Test 3 candidate": bool(k["is_candidate"].get(kin, False)),
                }
            )
    out = pd.DataFrame(rows)
    print(out.iloc[:, :8].to_string())
    out.to_csv(ST / "sqstm1_strict.csv", index=False)
    return out


def workbook(res: dict, sq: pd.DataFrame) -> None:
    from scripts.copheemap.advisor_package_v3 import _kinase_sheet, _site_sheet

    st = res["st"]
    sheets = {
        "strict_test3_kinases": _kinase_sheet(st["k"]),
        "strict_site_pairs": _site_sheet(st["pairs"], st["sc"]),
        f"strict_site_pairs_m{SCALED_MIN}": _site_sheet(res["s14"]["pairs"], res["s14"]["sc"]),
        "strict_sqstm1": sq,
        "current_vs_strict": res["tab"].reset_index().rename(columns={"index": "measure"}),
    }
    with pd.ExcelWriter(XLSX, engine="openpyxl", mode="a", if_sheet_exists="replace") as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, index=False)
            ws = xw.sheets[name]
            ws.freeze_panes = "A2"
            for col in ws.columns:
                width = max(len(str(c.value)) if c.value is not None else 0 for c in col)
                ws.column_dimensions[col[0].column_letter].width = min(max(width, 8) + 2, 40)
    print(
        "sheets added to {}: {}".format(
            XLSX, ", ".join(f"{n} ({len(d)})" for n, d in sheets.items())
        )
    )


def main() -> None:
    kinases, sites = _keep_sets()
    print(f"strict set: {len(kinases)} kinases, {len(sites)} measured sites")
    build(kinases, sites)
    analyse()
    res = compare()
    sq = sqstm1()
    workbook(res, sq)


if __name__ == "__main__":
    main()
