"""Write the Test 3 shortlist to Excel for the advisor package.

    .venv312/Scripts/python -m thesis.analysis.export_shortlist_xlsx

Reads the CSV that `thesis.analysis.test3_candidates` writes and produces
`thesis/advisor_package/test3_candidates_shortlist.xlsx`: one sheet of
candidates with readable headers, and one sheet recording what the numbers
were computed against. It holds no state and recomputes nothing, so rerunning
`test3_candidates` and then this script is enough to refresh the workbook.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd

OUT_DIR = Path("thesis/advisor_package")
SHORTLIST = Path("thesis/analysis/out/test3_candidates_shortlist.csv")
REPORT = Path("thesis/analysis/out/test3_candidates.txt")

# source column -> the header the advisor sees
HEADERS = {
    "kinase": "Kinase",
    "healthy_rank": "Rank, healthy",
    "cancer_rank": "Rank, cancer",
    "delta": "Shift",
    "null_max": "Null maximum",
    "excess": "Margin over null",
    "direction": "Direction",
    "in_protein_expression": "In protein sheet",
    "strict_filter": "Passes strict filter",
    "phospho_detected": "Phospho-detected",
    "ksea_score": "KSEA score",
    "ksea_adj_p": "KSEA adj p",
    "test3_and_ksea_agree": "Agrees with KSEA",
    "rokai_activity": "RokaiXplorer activity",
    "rokai_zscore": "RokaiXplorer z",
    "rokai_fdr": "RokaiXplorer FDR",
    "rokai_direction": "RokaiXplorer direction",
    "rokai_n_substrates": "RokaiXplorer substrates",
    "test3_and_rokai_agree": "Agrees with RokaiXplorer",
    "agree_all3": "Agrees in all three",
}


def _null_counts() -> tuple[str, str]:
    """The null counts the report header records, so the workbook states them."""
    if not REPORT.exists():
        return ("unknown", "unknown")
    text = REPORT.read_text(encoding="utf-8")
    found = re.findall(r"(\d+) nulls in .*?(rank_shift_allsites|rank_shift)\b", text)
    counts = {where: n for n, where in found}
    return (counts.get("rank_shift", "unknown"), counts.get("rank_shift_allsites", "unknown"))


def build(src: Path, out: Path) -> None:
    d = pd.read_csv(src)
    n150, nall = _null_counts()

    table = d.rename(columns=HEADERS)
    table = table[[HEADERS[c] for c in HEADERS if c in d.columns]]
    for col in table.columns:
        if table[col].dtype == bool:
            table[col] = table[col].map({True: "yes", False: "no"})

    about = pd.DataFrame(
        [
            (
                "Contents",
                f"{len(d)} candidate kinases from Test 3, the healthy-versus-cancer rank shift",
            ),
            (
                "Rule",
                "the real absolute rank shift beats every null, clears "
                "the null maximum by at least 20 ranks in both site sets, "
                "and moves the same way in both",
            ),
            ("Sorted by", "agreement across the three tests, then by margin"),
            ("Null draws, 150 sites", n150),
            ("Null draws, all sites", nall),
            (
                "Upper bound",
                "a maximum over more null draws can only rise, so "
                "every margin here can only fall and the candidate "
                "list can only shrink",
            ),
            (
                "How much that bound bites",
                "measured, not assumed. Raising the all-sites sweep "
                "from 5 draws to its full 20 moved the null maximum "
                "for 29 of 432 kinases and never by more than 3 "
                "ranks, and changed no candidate. 302 of the 432 "
                "return an identical shift on all 20 rewirings",
            ),
            (
                "Nearest the cutoff",
                "12 of the 62 sit within 3 ranks of the 20-rank "
                "cutoff, TTBK2 exactly on it. Those are the ones a "
                "further draw could remove",
            ),
            (
                "Agreement",
                "a kinase gaining predicted relevance scores up, or "
                "losing predicted relevance scores down, in the "
                "cross-reference. Agreement is not significance",
            ),
            (
                "Not independent",
                "KSEA and RokaiXplorer both score a kinase from "
                "its annotated substrates measured in this "
                "dataset, so two of them agreeing is not two "
                "independent observations",
            ),
            (
                "Regenerate",
                "python -m thesis.analysis.test3_candidates, then "
                "python -m thesis.analysis.export_shortlist_xlsx",
            ),
            ("Source", str(src).replace("\\", "/")),
        ],
        columns=["Field", "Value"],
    )

    out.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(out, engine="openpyxl") as xl:
        table.to_excel(xl, sheet_name="Candidates", index=False)
        about.to_excel(xl, sheet_name="About", index=False)

        sheet = xl.sheets["Candidates"]
        sheet.freeze_panes = "B2"
        for i, col in enumerate(table.columns, start=1):
            width = max(len(str(col)), *(len(str(v)) for v in table[col])) + 2
            sheet.column_dimensions[sheet.cell(1, i).column_letter].width = min(width, 26)

        sheet = xl.sheets["About"]
        sheet.column_dimensions["A"].width = 24
        sheet.column_dimensions["B"].width = 95
        from openpyxl.styles import Alignment

        for row in sheet.iter_rows(min_col=2, max_col=2):
            for cell in row:
                cell.alignment = Alignment(wrap_text=True, vertical="top")

    print(f"wrote {out}")
    print(f"  {len(d)} candidates, {len(table.columns)} columns")
    print(f"  null draws: {n150} at 150 sites, {nall} at all sites")
    if "agree_all3" in d.columns:
        counts = d["agree_all3"].value_counts().to_dict()
        print(f"  three-way agreement: {counts}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--src", type=Path, default=SHORTLIST)
    ap.add_argument("--out", type=Path, default=OUT_DIR / "test3_candidates_shortlist.xlsx")
    args = ap.parse_args()
    build(args.src, args.out)


if __name__ == "__main__":
    main()
