"""Add the 50-null spectral and Residual2Vec sheets to the advisor workbook.

    .venv312/Scripts/python -m scripts.copheemap.sheets_v3b

Reads the outputs of after_v3b.py (outputs_v3/strict50/holm, outputs_v3/r2v/strict/holm)
and the two seed controls, and adds four sheets to
outputs_v3/advisor_package/candidates_v3.xlsx. Prints the seed-control comparison.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from scripts.copheemap.advisor_package_v3 import _kinase_sheet, _site_sheet
from scripts.copheemap.strict_v3 import XLSX

ST50 = Path("outputs_v3/strict50")
STR = Path("outputs_v3/r2v/strict")


def _n(root: Path) -> int:
    return len(list((root / "rank_shift" / "nulls").glob("rank_shift_summary_nullseed*.txt")))


def _k(root: Path) -> pd.DataFrame:
    return pd.read_csv(root / "holm" / "test3" / "test3_v3_kinases.csv", index_col=0)


def _sites(root: Path) -> pd.DataFrame:
    s = _site_sheet(
        pd.read_csv(root / "holm" / "site_null" / "site_null_pairs.csv"),
        pd.read_csv(root / "holm" / "site_candidates" / "site_candidates.csv"),
    )
    return s.rename(columns=lambda c: c.replace("(of 20)", f"(of {_n(root)})"))


def _seed(root: Path) -> dict:
    s = pd.read_csv(root / "rank_shift" / "ks_seedcontrol.csv")
    r = pd.read_csv(root / "rank_shift" / "ks_healthy_vs_cancer.csv")
    return {
        "kinases": len(s),
        "seed control: Holm-significant": int(s["significant"].sum()),
        "seed control: median |shift|": s["abs_delta"].median(),
        "seed control: largest |shift|": s["abs_delta"].max(),
        "healthy vs cancer: median |shift|": r["abs_delta"].median(),
        "healthy vs cancer: largest |shift|": r["abs_delta"].max(),
    }


def main() -> None:
    ks, kr = _k(ST50), _k(STR)
    cs = set(ks.index[ks["is_candidate"]])
    cr = set(kr.index[kr["is_candidate"]])
    br = set(kr.index[kr["beats_all_nulls_all"]])
    rows = []
    for name in sorted(cs | cr | br):
        ds, dr = ks.at[name, "delta_all"], kr.at[name, "delta_all"]
        rows.append(
            {
                "kinase": name,
                "found by": "both"
                if name in cs and name in cr
                else ("spectral only" if name in cs else ("r2v only" if name in cr else "neither")),
                "r2v beats all nulls": bool(name in br),
                "spectral delta": ds,
                "spectral margin": ks.at[name, "excess_all"],
                "r2v delta": dr,
                "r2v margin": kr.at[name, "excess_all"],
                "same direction": bool((ds > 0) == (dr > 0)),
                "stratum": ks.at[name, "stratum"],
                "catalytic": ks.at[name, "catalytic"],
            }
        )
    order = {"both": 0, "spectral only": 1, "r2v only": 2, "neither": 3}
    overlap = pd.DataFrame(rows).sort_values(
        ["found by", "spectral margin"], key=lambda c: c.map(order) if c.name == "found by" else -c
    )
    seed = (
        pd.DataFrame({"spectral": _seed(ST50), "Residual2Vec": _seed(STR)})
        .reset_index()
        .rename(columns={"index": "measure (strict set)"})
    )
    sheets = {
        f"strict_test3_kinases_{_n(ST50)}nulls": _kinase_sheet(ks),
        f"strict_site_pairs_{_n(ST50)}nulls": _sites(ST50),
        f"r2v_strict_kinases_{_n(STR)}nulls": _kinase_sheet(kr),
        "r2v_vs_spectral_overlap": overlap,
        "seed_control": seed,
    }
    with pd.ExcelWriter(XLSX, engine="openpyxl", mode="a", if_sheet_exists="replace") as xw:
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name, index=False)
            ws = xw.sheets[name]
            ws.freeze_panes = "A2"
            for col in ws.columns:
                width = max(len(str(c.value)) if c.value is not None else 0 for c in col)
                ws.column_dimensions[col[0].column_letter].width = min(max(width, 8) + 2, 40)
    print(seed.to_string(index=False))
    print(f"both: {', '.join(overlap.loc[overlap['found by'] == 'both', 'kinase'])}")
    print(f"spectral candidates where r2v beats all nulls: {', '.join(sorted(cs & br))}")
    print(
        "sheets added to {}: {}".format(
            XLSX, ", ".join(f"{n} ({len(d)})" for n, d in sheets.items())
        )
    )


if __name__ == "__main__":
    main()
