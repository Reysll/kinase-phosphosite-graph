"""Refresh the page and pdf_page of every CLAIMS.csv row against the built PDF.

    .venv312/Scripts/python -m thesis.audit.refresh_pages
    .venv312/Scripts/python -m thesis.audit.refresh_pages --dry-run

The restructure moved and renumbered sections, so every page in the ledger is
stale. For each distinct `section` label the script finds the printed page
where that heading appears in thesis/build/thesis.pdf, by the same footer-based
page numbering index_pages uses, and writes it back to every row carrying that
label. A label it cannot place is reported and left alone, so a silent wrong
page is never written.
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

import json

import pymupdf

from thesis.build.index_pages import printed_page

PDF = Path("thesis/build/thesis.pdf")
LEDGER = Path("thesis/audit/CLAIMS.csv")
ROMAN = re.compile(r"^[ivxlcdm]+$")

# Sections the restructure renamed, so an old label still finds its content.
# Every label in the ledger is now current, so none of these keys is reached;
# they are kept as the record of the renames. The entry for the summary section
# was dropped when closing the 5.22 gap made its target, 5.26, not exist.
RENAMED = {
    "7.1.1 What Was Contributed": "7.1.4 What Was Contributed",
    "7.1.2 Claims the Controls Do Not Support": "7.1.5 Claims the Controls Do Not Support",
    "7.2 Methodological Recommendations": "7.3 Methodological Recommendations",
    "7.3.1 Rerun the Experiment 1 Comparison on a Repaired Pipeline": "7.4.1 Rerun the Experiment 1 Comparison on a Repaired Pipeline",
    "7.3.2 Site-Level and Kinase-Level Held-Out Evaluation": "7.4.2 Site-Level and Kinase-Level Held-Out Evaluation",
    "7.3.3 A Stable, Site-Specific Debiased Embedding": "7.4.3 A Stable, Site-Specific Debiased Embedding",
    "7.4 Closing": "7.5 Closing",
}
# labels that are not headings: a run-in heading, a chapter opening, the abstract
ANCHOR = {
    "CHAPTER V: RESULTS, chapter opening": "CHAPTER V",
    "The defect.": "The defect.",
    "The repair.": "The repair.",
    "A remaining limitation.": "A remaining limitation.",
}


def printed_pages() -> list[tuple[str, object]]:
    """(text, printed page) per page, using the indexer's own footer rule."""
    out = []
    with pymupdf.open(PDF) as doc:
        for page in doc:
            text = page.get_text()
            out.append((text, printed_page(text)))
    return out


def norm(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip().lower()


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    pages = printed_pages()
    # body pages only: the table of contents repeats every heading with its page
    # number, and it is roman, so printed_page returns None there and it drops out
    flat = [(norm(t), n, i) for i, (t, n) in enumerate(pages) if isinstance(n, int)]

    with open(LEDGER, encoding="utf-8-sig", newline="") as fh:
        rd = csv.DictReader(fh)
        cols = rd.fieldnames
        rows = list(rd)

    # a REMOVED row's sentence is no longer in the thesis, so its section may no
    # longer exist either; it keeps the page it had as part of its record
    live = [r for r in rows if r["status"] != "REMOVED"]
    labels = sorted({r["section"] for r in live})
    found: dict[str, tuple[object, int]] = {"ABSTRACT": ("iii", 7)}
    # page_index.json already places every heading the contents lists, and it
    # reads the heading rather than the first mention of its words, so it is
    # preferred wherever it has an entry
    idx = json.loads(Path("thesis/build/page_index.json").read_text(encoding="utf-8"))
    by_heading = idx.get("Headings", {})
    phys = {n: i for i, (_, n) in enumerate(pages) if isinstance(n, int)}
    for label in labels:
        probe = ANCHOR.get(label, RENAMED.get(label, label))
        page = by_heading.get(probe) or by_heading.get(label)
        if page is None and label.startswith(("CHAPTER", "APPENDIX")):
            page = by_heading.get(label.split(",")[0])
        if page is not None and page in phys:
            found[label] = (page, phys[page] + 1)
    missing: list[str] = []
    for label in labels:
        if label in found:
            continue
        probe = ANCHOR.get(label, RENAMED.get(label, label))
        if probe.startswith("APPENDIX"):
            needle = norm(probe.split(":")[0])
        else:
            needle = norm(probe)
        hit = next(((n, i) for t, n, i in flat if needle in t), None)
        if hit is None and ":" in probe:
            hit = next(((n, i) for t, n, i in flat if norm(probe.split(":")[0]) in t), None)
        if hit is None or hit[0] is None:
            missing.append(label)
            continue
        found[label] = (hit[0], hit[1] + 1)

    changed = 0
    for r in live:
        hit = found.get(r["section"])
        if not hit:
            continue
        printed, physical = hit
        if r["page"] != str(printed) or r["pdf_page"] != str(physical):
            r["page"], r["pdf_page"] = str(printed), str(physical)
            changed += 1

    print(f"{len(labels)} distinct section labels, {len(found)} placed, {len(missing)} not placed")
    for m in missing:
        print(f"  not placed: {m!r} ({sum(1 for r in live if r['section'] == m)} rows)")
    print(f"{changed} of {len(live)} live rows had their page corrected, "
          f"{len(rows) - len(live)} REMOVED rows left alone")

    if not a.dry_run:
        with open(LEDGER, "w", encoding="utf-8-sig", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            w.writerows(rows)
        print("written")


if __name__ == "__main__":
    main()
