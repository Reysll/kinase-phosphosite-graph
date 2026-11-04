"""Read a built PDF and record what the next build pass needs from it.

    .venv312/Scripts/python -m thesis.build.index_pages

Writes `thesis/build/page_index.json`, which the next build pass reads for two
things: the real page numbers of the List of Tables and the List of Figures,
and the length of each front-matter section, which decides whether that section
takes a blank page after it. The printed page is taken from the page's own
footer rather than from the PDF's physical page index, because the front matter
is numbered in roman and the body restarts at arabic 1.

Section lengths are counted over pages carrying text, so a blank page inserted
by a previous pass is not counted and the measurement does not drift upward on
every rebuild.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

from pypdf import PdfReader

BUILD = Path("thesis/build")
CAP_RE = re.compile(r"\b(Table|Figure)\s+([A-Z]|\d+)\.(\d+)\.")
# the footer is the last standalone number on the page
FOOT_RE = re.compile(r"(?:^|\n)\s*(\d{1,3})\s*$")
# front-matter sections whose length decides a blank page, plus the first body
# heading, which closes the last of them
FRONT_SECTIONS = [
    "ABSTRACT",
    "ACKNOWLEDGMENTS",
    "TABLE OF CONTENTS",
    "LIST OF TABLES",
    "LIST OF FIGURES",
]
BODY_START = "CHAPTER I:"


def printed_page(text: str) -> int | None:
    """The arabic footer number of this page, or None if it has none."""
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if not lines:
        return None
    for ln in (lines[0], lines[-1]):
        if re.fullmatch(r"\d{1,3}", ln):
            return int(ln)
    return None


def first_line(text: str) -> str:
    """The page's first line of content, ignoring the footer.

    Extraction puts the centred footer number before the body text on a
    numbered page, so a line that is only a page number, arabic or roman, is
    skipped.
    """
    for ln in text.splitlines():
        ln = ln.strip()
        if not ln:
            continue
        if re.fullmatch(r"\d{1,3}", ln) or re.fullmatch(r"(?i)[ivxlcdm]{1,7}", ln):
            continue
        return ln
    return ""


def front_page_counts(pages: list[str]) -> dict[str, int]:
    """How many text-carrying pages each front-matter section occupies."""
    starts: list[tuple[str, int]] = []
    for i, text in enumerate(pages):
        head = first_line(text)
        if head in FRONT_SECTIONS:
            starts.append((head, i))
        elif head.startswith(BODY_START):
            starts.append(("__body__", i))
            break
    counts: dict[str, int] = {}
    for j, (name, start) in enumerate(starts):
        if name == "__body__":
            continue
        end = starts[j + 1][1] if j + 1 < len(starts) else len(pages)
        counts[name] = sum(1 for t in pages[start:end] if t.strip())
    return counts


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdf", type=Path, default=BUILD / "thesis.pdf")
    ap.add_argument("--out", type=Path, default=BUILD / "page_index.json")
    args = ap.parse_args()

    reader = PdfReader(str(args.pdf))
    pages = [(page.extract_text() or "") for page in reader.pages]
    index: dict[str, dict] = {"Table": {}, "Figure": {}}
    for text in pages:
        pg = printed_page(text)
        if pg is None:
            continue
        for kind, a, b in CAP_RE.findall(text):
            label = f"{kind} {a}.{b}"
            index[kind].setdefault(label, pg)
    index["FrontPages"] = front_page_counts(pages)

    args.out.write_text(json.dumps(index, indent=2, sort_keys=True), encoding="utf-8")
    print(f"wrote {args.out}")
    for kind in ("Table", "Figure"):
        print(f"  {kind}: {len(index[kind])} captions indexed")
    for name, n in index["FrontPages"].items():
        tail = ", blank page follows" if n % 2 else ""
        print(f"  {name}: {n} page(s){tail}")


if __name__ == "__main__":
    main()
