"""Advisor package workbook: outputs_v3/advisor_package/candidates_v3.xlsx.

    .venv312/Scripts/python -m scripts.copheemap.advisor_package_v3

Needs run_test3_v3, site_candidates_v3 and site_null_v3 to have run.

Sheets:
  test3_kinases   the 66 Test 3 kinase candidates
  site_pairs      kept site pairs from catalytic kinases that pass the
                  selection-adjusted 10th-best null in all 20 nulls
  sqstm1          SQSTM1 T269 and S272 with CDKL5, CDK1, MAPK12 and MAPK13:
                  real and null ranks, the site's differential result and
                  each kinase's RokaiXplorer activity

Reads the null rank files for the sqstm1 sheet (about 2 minutes on the full
ranks_* files).
"""

from __future__ import annotations

import re
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

from scripts.copheemap.site_null_v3 import _ranks

KINASES = Path("outputs_v3/test3/test3_v3_kinases.csv")
PAIRS = Path("outputs_v3/site_null/site_null_pairs.csv")
SC = Path("outputs_v3/site_candidates/site_candidates.csv")
DIFF = Path("outputs_v3/diffsites/diffsites_all.csv")
RS = Path("outputs_v3/rank_shift")
NULLS = RS / "nulls"
OUT = Path("outputs_v3/advisor_package")
SITES = ("SITE:SQSTM1-T269", "SITE:SQSTM1-S272")
WATCH = ("CDKL5", "CDK1", "MAPK12", "MAPK13")
PSEUDOKINASES = {"ILK": "pseudokinase"}


def _kinase_sheet(k: pd.DataFrame) -> pd.DataFrame:
    c = k.loc[k["is_candidate"]].sort_values("excess_all", ascending=False)
    return pd.DataFrame(
        {
            "rank": range(1, len(c) + 1),
            "kinase": c.index,
            "delta (cancer - healthy median rank)": c["delta_all"].to_numpy(),
            "relevance in cancer": ["gained" if d < 0 else "lost" for d in c["delta_all"]],
            "null max |delta|": c["null_max_all"].to_numpy(),
            "margin over null max": c["excess_all"].to_numpy(),
            "PhosphoSitePlus substrates": c["n_psp_substrates"].to_numpy(),
            "stratum": c["stratum"].to_numpy(),
            "Test 2 label": c["test2"].to_numpy(),
            "catalytic": c["catalytic"].to_numpy(),
            "RokaiXplorer ZScore, minsubs 1": c["rokai1_zscore"].to_numpy(),
            "RokaiXplorer ZScore, minsubs 2": c["rokai2_zscore"].to_numpy(),
        }
    )


def _site_sheet(pairs: pd.DataFrame, sc: pd.DataFrame) -> pd.DataFrame:
    p = pairs.loc[pairs["kept"] & pairs["passes_10th"] & (pairs["catalytic"] == "yes")]
    p = p.set_index(["kinase", "site_node_id"])
    sc = sc.loc[[(k, s) in p.index for k, s in zip(sc["kinase"], sc["site_node_id"])]]
    rows = []
    for _, x in sc.iterrows():
        r = p.loc[(x["kinase"], x["site_node_id"])]
        rows.append(
            {
                "kinase": x["kinase"],
                "site": x["site_node_id"].replace("SITE:", ""),
                "healthy rank": x["rank_healthy"],
                "cancer rank": x["rank_cancer"],
                "rank gain": x["rank_gain"],
                "10th-best test: nulls beaten (of 20)": r["n_nulls_beat_10th"],
                "10th-best test: highest null 10th-best gain": r["null_10th_max"],
                "best test: nulls beaten (of 20)": r["n_nulls_beat_best"],
                "best test: highest null best gain": r["null_best_max"],
                "passes best test": bool(r["passes_best"]),
                "site log2FC (Tumor - Normal)": x["log2fc"],
                "site BH": x["bh"],
                "RokaiXplorer ZScore, minsubs 1": x["rokai_zscore"],
                "direction": x["rokai_direction"],
                "stratum": x["stratum"],
                "Test 2 label": x["test2"],
                "note": PSEUDOKINASES.get(x["kinase"], ""),
            }
        )
    out = pd.DataFrame(rows)
    out.insert(0, "order", range(1, len(out) + 1))
    return out


def _sqstm1_sheet(k: pd.DataFrame, diff: pd.DataFrame) -> pd.DataFrame:
    ids = {f"PROTEIN:{x}" for x in WATCH}
    tags = sorted(
        m.group(1)
        for f in NULLS.glob("rank_shift_summary_nullseed*.txt")
        if (m := re.search(r"(nullseed\d+)", f.name))
    )
    jobs = [
        (
            RS / "ranks_healthy_healthy_vs_cancer.csv.gz",
            RS / "ranks_cancer_healthy_vs_cancer.csv.gz",
            ids,
        )
    ] + [
        (NULLS / f"ranks_healthy_{t}.csv.gz", NULLS / f"ranks_cancer_null_{t}.csv.gz", ids)
        for t in tags
    ]
    with ProcessPoolExecutor(max_workers=6) as ex:
        res = list(ex.map(_ranks, jobs))
    real, nulls = res[0], res[1:]
    rows = []
    for s in SITES:
        for kin in WATCH:
            key = (f"PROTEIN:{kin}", s)
            nc = [n.at[key, "cancer"] for n in nulls]
            nh = [n.at[key, "healthy"] for n in nulls]
            kr = k.loc[kin]
            rows.append(
                {
                    "site": s.replace("SITE:", ""),
                    "kinase": kin,
                    "real healthy rank": real.at[key, "healthy"],
                    "real cancer rank": real.at[key, "cancer"],
                    "null cancer rank, min": min(nc),
                    "null cancer rank, max": max(nc),
                    "null healthy rank, min": min(nh),
                    "null healthy rank, max": max(nh),
                    "nulls": len(nulls),
                    "site log2FC (Tumor - Normal)": diff.at[s, "log2fc"],
                    "site BH": diff.at[s, "bh"],
                    "RokaiXplorer Activity, minsubs 2": kr["rokai2_activity"],
                    "RokaiXplorer ZScore, minsubs 2": kr["rokai2_zscore"],
                    "RokaiXplorer substrates, minsubs 2": kr["rokai2_n_substrates"],
                    "RokaiXplorer ZScore, minsubs 1": kr["rokai1_zscore"],
                    "Test 3 candidate": bool(kr["is_candidate"]),
                    "Test 3 delta": kr["delta_all"],
                }
            )
    return pd.DataFrame(rows)


def main() -> None:
    k = pd.read_csv(KINASES, index_col=0)
    pairs = pd.read_csv(PAIRS)
    sc = pd.read_csv(SC)
    diff = pd.read_csv(DIFF, index_col=0)
    sheets = {
        "test3_kinases": _kinase_sheet(k),
        "site_pairs": _site_sheet(pairs, sc),
        "sqstm1": _sqstm1_sheet(k, diff),
    }
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / "candidates_v3.xlsx"
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, index=False)
            ws = xw.sheets[name]
            ws.freeze_panes = "A2"
            for col in ws.columns:
                width = max(len(str(c.value)) if c.value is not None else 0 for c in col)
                ws.column_dimensions[col[0].column_letter].width = min(max(width, 8) + 2, 40)
    for name, df in sheets.items():
        print(f"{name}: {len(df)} rows")
    print(sheets["sqstm1"].iloc[:, :8].to_string())
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
