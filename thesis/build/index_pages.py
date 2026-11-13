"""Read a built PDF and record what the next build pass needs from it.

    .venv312/Scripts/python -m thesis.build.index_pages

Writes `thesis/build/page_index.json`, which the next build pass reads for:

- the printed page of every table and figure caption (the two lists),
- the printed page of every heading the table of contents lists,
- the length of each front-matter section, which decides whether it takes a
  blank page after it and where the next section's roman numbering starts,
- the rows at which each table breaks across pages, so the next pass can split
  it there and set "Table X continued" at the top of the continuation page,
- the page, table and figure counts quoted in the abstract.

The printed page is taken from the page's own footer rather than from the PDF's
physical page index, because the front matter is numbered in roman and the
body restarts at arabic 1. Section lengths are counted over pages carrying
text, so a blank page inserted by a previous pass is not counted and the
measurement does not drift upward on every rebuild.
"""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import pymupdf

BUILD = Path("thesis/build")
CH = Path("thesis/chapters")
CAP_RE = re.compile(r"\b(Table|Figure)\s+([A-Z]|\d+)\.(\d+)[.:]")
FRONT_SECTIONS = [
    "ABSTRACT",
    "ACKNOWLEDGMENTS",
    "TABLE OF CONTENTS",
    "LIST OF TABLES",
    "LIST OF FIGURES",
]
CHAPTER_FILES = [
    "chapter_01_introduction",
    "chapter_02_background",
    "chapter_03_data_and_graph_v2",
    "chapter_04_methods_v2",
    "chapter_05_results_v2",
    "chapter_06_discussion",
    "chapter_07_conclusion",
]
NUM_LINE = re.compile(r"^(\d{1,3}|[ivxlcdm]{1,7})$", re.I)


def lines_of(text: str) -> list[str]:
    return [ln.strip() for ln in text.splitlines() if ln.strip()]


def printed_page(text: str) -> int | None:
    """The arabic footer number of this page, or None if it has none."""
    ls = lines_of(text)
    if not ls:
        return None
    for ln in (ls[0], ls[-1]):
        if re.fullmatch(r"\d{1,3}", ln):
            return int(ln)
    return None


def content(text: str) -> list[str]:
    """The page's lines without its footer number."""
    ls = lines_of(text)
    if ls and NUM_LINE.match(ls[-1]):
        ls = ls[:-1]
    if ls and NUM_LINE.match(ls[0]):
        ls = ls[1:]
    return ls


def is_body_start(text: str) -> bool:
    c = content(text)
    return bool(c) and c[0] == "CHAPTER I"


def front_page_counts(pages: list[str]) -> dict[str, int]:
    starts: list[tuple[str, int]] = []
    for i, text in enumerate(pages):
        c = content(text)
        head = c[0] if c else ""
        if head in FRONT_SECTIONS:
            starts.append((head, i))
        elif is_body_start(text):
            starts.append(("__body__", i))
            break
    counts: dict[str, int] = {}
    for j, (name, start) in enumerate(starts):
        if name == "__body__":
            continue
        end = starts[j + 1][1] if j + 1 < len(starts) else len(pages)
        counts[name] = sum(1 for t in pages[start:end] if t.strip())
    return counts


def norm(s: str) -> str:
    s = re.sub(r"[`*]", "", s)
    return re.sub(r"\s+", " ", s).strip()


def headings() -> list[tuple[str, str]]:
    """(key, text to find on the page) for every listed heading, in order."""
    out = []
    for f in CHAPTER_FILES:
        for ln in (CH / f"{f}.md").read_text(encoding="utf-8").splitlines():
            if not ln.startswith("#") or ln.startswith("####"):
                continue
            level = len(ln) - len(ln.lstrip("#"))
            text = ln.lstrip("#").strip()
            m = re.match(r"^CHAPTER ([IVX]+):", text)
            if level == 1 and m:
                out.append((text, f"CHAPTER {m.group(1)}"))
            elif level in (2, 3):
                out.append((text, norm(text)))
    out.append(("REFERENCES", "REFERENCES"))
    for ln in (CH / "appendices.md").read_text(encoding="utf-8").splitlines():
        m = re.match(r"^# (APPENDIX ([A-Z])):", ln)
        if m:
            out.append((ln.lstrip("#").strip(), m.group(1)))
    out.append(("VITA", "VITA"))
    return out


def heading_pages(pages: list[str], body: int) -> dict[str, int]:
    found, cur = {}, body
    for key, target in headings():
        for i in range(cur, len(pages)):
            c = content(pages[i])
            joined = " ".join(c)
            hit = (
                any(ln == target for ln in c)
                if target.isupper()
                else (
                    any(ln.startswith(target[:40]) for ln in c)
                    or (" " + target[:40]) in (" " + joined)
                )
            )
            if hit:
                pg = printed_page(pages[i])
                if pg is not None:
                    found[key] = pg
                cur = i
                break
    return found


def md_tables() -> list[tuple[str, list[str], list[list[str]]]]:
    """(caption label, header cells, body rows) of every captioned table."""
    out = []
    for f in CHAPTER_FILES + ["appendices"]:
        lines = (CH / f"{f}.md").read_text(encoding="utf-8").splitlines()
        label = None
        i = 0
        while i < len(lines):
            m = re.match(r"\*\*Table ([A-Z0-9]+\.\d+)\.\*\*", lines[i].strip())
            if m:
                label = f"Table {m.group(1)}"
            if (
                lines[i].startswith("|")
                and i + 1 < len(lines)
                and re.match(r"^\|[-|: ]+\|$", lines[i + 1].strip())
            ):
                rows = []
                j = i
                while j < len(lines) and lines[j].startswith("|"):
                    rows.append([norm(c) for c in lines[j].strip().strip("|").split("|")])
                    j += 1
                if label:
                    out.append((label, rows[0], rows[2:]))
                label = None
                i = j
                continue
            i += 1
    return out


def table_splits(pages: list[str], caps: dict[str, int]) -> dict[str, list[int]]:
    """Rows at which each table continues on a new page.

    A continuation page starts either with 'Table X continued' (an explicit
    split from the previous pass) or with the table's repeated header row (a
    break Word made). The first body row after the header gives the split.
    """
    tables = md_tables()
    splits: dict[str, list[int]] = {}
    for i, text in enumerate(pages):
        c = content(text)
        if not c:
            continue
        joined = " ".join(c)
        explicit = re.match(r"^(Table [A-Z0-9]+\.\d+) continued\b", joined)
        pg = printed_page(text)
        cands = []
        for label, header, body in tables:
            hdr = " ".join(header)
            if explicit and explicit.group(1) != label:
                continue
            rest = joined[len(explicit.group(0)) :].strip() if explicit else joined
            if not rest.startswith(hdr):
                continue
            after = rest[len(hdr) :].strip()
            cap_pg = caps.get(label)
            if cap_pg is None or (pg is not None and cap_pg > pg):
                continue
            for k, row in enumerate(body):
                if k == 0:
                    continue
                if after.startswith(" ".join(row)):
                    cands.append((pg - cap_pg if pg else 99, label, k))
                    break
        if cands:
            _, label, k = min(cands)
            splits.setdefault(label, [])
            if k not in splits[label]:
                splits[label].append(k)
    return {k: sorted(v) for k, v in splits.items()}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pdf", type=Path, default=BUILD / "thesis.pdf")
    ap.add_argument("--out", type=Path, default=BUILD / "page_index.json")
    args = ap.parse_args()

    doc = pymupdf.open(str(args.pdf))
    pages = [p.get_text() for p in doc]
    index: dict[str, dict] = {"Table": {}, "Figure": {}}
    for text in pages:
        pg = printed_page(text)
        if pg is None:
            continue
        for kind, a, b in CAP_RE.findall(text):
            label = f"{kind} {a}.{b}"
            # the caption itself, not a reference to it: a caption starts a line
            if any(ln.startswith(f"{label}:") for ln in content(text)):
                index[kind].setdefault(label, pg)
    index["FrontPages"] = front_page_counts(pages)
    body = next((i for i, t in enumerate(pages) if is_body_start(t)), 0)
    index["Headings"] = heading_pages(pages, body)
    index["TableSplits"] = table_splits(pages, index["Table"])
    # tables the build moved whole to a new page stay moved while their title
    # still opens a page, so the split decision does not oscillate between passes
    prev = json.loads(args.out.read_text(encoding="utf-8")) if args.out.exists() else {}
    was = set(prev.get("MovedTables", [])) | {
        lab for lab, cuts in prev.get("TableSplits", {}).items() if cuts and min(cuts) < 3
    }
    opens = {
        c[0].split(":")[0] for c in (content(t) for t in pages) if c and re.match(r"^Table [A-Z0-9]+\.\d+:", c[0])
    }
    index["MovedTables"] = sorted(was & opens)
    index["Counts"] = {
        "pages": sum(1 for t in pages if t.strip()),
        "tables": len(index["Table"]),
        "figures": len(index["Figure"]),
    }
    args.out.write_text(json.dumps(index, indent=2, sort_keys=True), encoding="utf-8")
    print(f"wrote {args.out}")
    for kind in ("Table", "Figure"):
        print(f"  {kind}: {len(index[kind])} captions indexed")
    print(f"  headings found: {len(index['Headings'])} of {len(headings())}")
    print(f"  table splits: {index['TableSplits']}; moved whole: {index['MovedTables']}")
    print(f"  counts: {index['Counts']}")
    for name, n in index["FrontPages"].items():
        tail = ", blank page follows" if n % 2 else ""
        print(f"  {name}: {n} page(s){tail}")


if __name__ == "__main__":
    main()
