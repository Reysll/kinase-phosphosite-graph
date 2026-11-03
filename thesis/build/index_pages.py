"""Read a built PDF and record the printed page of every Table and Figure caption.

    .venv312/Scripts/python -m thesis.build.index_pages

Writes `thesis/build/page_index.json`, which the next build pass reads to fill
the List of Tables and the List of Figures with real page numbers. The printed
page is taken from the page's own footer rather than from the PDF's physical
page index, because the front matter is numbered in roman and the body
restarts at arabic 1.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

from pypdf import PdfReader

BUILD = Path("thesis/build")
CAP_RE = re.compile(r"\b(Table|Figure)\s+(\d+)\.(\d+)\.")
# the footer is the last standalone number on the page
FOOT_RE = re.compile(r"(?:^|\n)\s*(\d{1,3})\s*$")


def printed_page(text: str) -> int | None:
    """The arabic footer number of this page, or None if it has none."""
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if not lines:
        return None
    for ln in (lines[0], lines[-1]):
        if re.fullmatch(r"\d{1,3}", ln):
            return int(ln)
    return None


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdf", type=Path, default=BUILD / "thesis.pdf")
    ap.add_argument("--out", type=Path, default=BUILD / "page_index.json")
    args = ap.parse_args()

    reader = PdfReader(str(args.pdf))
    index: dict[str, dict[str, int]] = {"Table": {}, "Figure": {}}
    for page in reader.pages:
        text = page.extract_text() or ""
        pg = printed_page(text)
        if pg is None:
            continue
        for kind, a, b in CAP_RE.findall(text):
            label = f"{kind} {a}.{b}"
            index[kind].setdefault(label, pg)

    args.out.write_text(json.dumps(index, indent=2, sort_keys=True), encoding="utf-8")
    print(f"wrote {args.out}")
    for kind, d in index.items():
        print(f"  {kind}: {len(d)} captions indexed")


if __name__ == "__main__":
    main()
