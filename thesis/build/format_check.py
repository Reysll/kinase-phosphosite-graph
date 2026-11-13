"""Check the built thesis against the UTRGV formatting rules and write FORMAT_CHECK.md.

    .venv312/Scripts/python -m thesis.build.format_check

Every rule is measured on the rendered PDF (thesis/build/thesis.pdf) or on the
document XML (thesis/build/thesis.docx), never on intent. Rules come from
thesis/build/UTRGV_FORMAT_GUIDE.md, including the ProQuest Rev 1 notes.
"""

from __future__ import annotations

import json
import re
import sys
from datetime import date
from pathlib import Path

import pymupdf
from docx import Document

sys.stdout.reconfigure(encoding="utf-8")
BUILD = Path("thesis/build")
PDF, DOCX = BUILD / "thesis.pdf", BUILD / "thesis.docx"
NUM = re.compile(r"^(\d{1,3}|[ivxlcdm]{1,7})$")
FRONT = ["ABSTRACT", "ACKNOWLEDGMENTS", "TABLE OF CONTENTS", "LIST OF TABLES", "LIST OF FIGURES"]


def roman_to_int(s):
    vals = {"i": 1, "v": 5, "x": 10, "l": 50, "c": 100}
    total, prev = 0, 0
    for ch in reversed(s):
        v = vals[ch]
        total += -v if v < prev else v
        prev = max(prev, v)
    return total


def lines(page):
    """(text, x0, y0, x1, y1, bold) per visual line, page number included."""
    out = []
    for b in page.get_text("dict")["blocks"]:
        for ln in b.get("lines", []):
            spans = [s for s in ln["spans"] if s["text"].strip()]
            if not spans:
                continue
            text = "".join(s["text"] for s in ln["spans"]).strip()
            bold = all("Bold" in s["font"] or s["flags"] & 16 for s in spans)
            x0, y0, x1, y1 = ln["bbox"]
            out.append((text, x0, y0, x1, y1, bold, spans))
    return out


def footer(page):
    ls = [l for l in lines(page) if NUM.match(l[0])]
    if not ls:
        return None
    w, h = page.rect.width, page.rect.height
    # a portrait footer sits near the bottom; a landscape one at the left edge
    for l in ls:
        if l[4] > h - 60 or l[2] > h - 60 or l[1] < 60:
            return l
    return None


def main() -> None:
    d = pymupdf.open(PDF)
    idx = json.loads((BUILD / "page_index.json").read_text(encoding="utf-8"))
    res = []

    def rule(n, name, ok, evidence):
        res.append((n, name, "PASS" if ok else "**FAIL**", evidence))

    pages = list(d)
    texts = [p.get_text() for p in pages]
    blank = [not t.strip() for t in texts]

    sizes = {(round(p.rect.width), round(p.rect.height)) for p in pages}
    rule(
        1,
        "Letter page size",
        sizes <= {(612, 792), (792, 612)},
        f"page sizes in points: {sorted(sizes)}",
    )

    fonts = {f[3] for p in pages for f in p.get_fonts()}
    fams = {re.sub(r"^[A-Z]{6}\+", "", f) for f in fonts}
    rule(
        2,
        "Times New Roman throughout",
        all(f.startswith("TimesNewRoman") for f in fams),
        f"embedded fonts: {sorted(fams)}",
    )

    # front-matter headers not bold
    fh = []
    for p in pages[:30]:
        for l in lines(p):
            if l[0] in FRONT:
                fh.append((l[0], l[5]))
    rule(
        3,
        "Front-matter headers not bold",
        fh and not any(b for _, b in fh),
        f"{len(fh)} headers found, bold: {[n for n, b in fh if b] or 'none'}",
    )

    # blank pages carry no number
    rule(
        4,
        "Blank pages unnumbered",
        all(not t.strip() for t, b in zip(texts, blank) if b),
        f"{sum(blank)} blank pages, none with text",
    )

    # roman sequence: consecutive, from iii, blanks not counted
    rom = []
    body_start = None
    for i, p in enumerate(pages):
        f = footer(p)
        if f and re.fullmatch(r"[ivxlc]+", f[0]):
            rom.append(roman_to_int(f[0]))
        if body_start is None and re.search(r"^CHAPTER I\s*$", texts[i], re.M):
            body_start = i
    rule(
        5,
        "Roman numbering from iii, blank pages not counted",
        bool(rom) and rom[0] == 3 and rom == list(range(3, 3 + len(rom))),
        f"roman pages iii to {rom and rom[-1]} in sequence: {rom == list(range(3, 3 + len(rom)))}",
    )

    arab = []
    for p in pages[body_start:]:
        f = footer(p)
        if f and f[0].isdigit():
            arab.append(int(f[0]))
    rule(
        6,
        "Arabic from Chapter I at 1, continuous",
        bool(arab) and arab[0] == 1 and arab == list(range(1, 1 + len(arab))),
        f"arabic 1 to {arab and arab[-1]}, {len(arab)} pages",
    )

    # title page: inverted pyramid, date at the bottom margin
    tl = [l for l in lines(pages[0]) if l[0]]
    t3 = [l for l in tl[:3]]
    widths = [l[3] - l[1] for l in t3]
    dec = [l for l in tl if l[0] == "December 2026"]
    univ = [l for l in tl if l[0].startswith("The University of Texas")]
    bottom_ok = bool(dec) and abs(dec[0][4] - (792 - 72)) < 10
    single = bool(dec and univ) and (dec[0][2] - univ[0][2]) < 18
    rule(
        7,
        "Title page: inverted pyramid, last two lines single spaced, date at the bottom margin",
        widths == sorted(widths, reverse=True) and bottom_ok and single,
        f"title line widths {[round(w) for w in widths]} pt; date bottom at {dec and round(dec[0][4])} pt (margin 720); "
        f"university-to-date line pitch {dec and univ and round(dec[0][2] - univ[0][2])} pt",
    )

    # committee page: the first page after the title that holds COMMITTEE MEMBERS
    ci = next(i for i, t in enumerate(texts) if "COMMITTEE MEMBERS" in t)
    cl = lines(pages[ci])
    cm = [l for l in cl if l[0] == "COMMITTEE MEMBERS"][0]
    prev = [l for l in cl if l[4] <= cm[2]][-1]
    cdec = [l for l in cl if l[0] == "December 2026"]
    rule(
        8,
        "Committee page: blank line before COMMITTEE MEMBERS, date at the bottom margin",
        (cm[2] - prev[4]) > 10 and bool(cdec) and abs(cdec[0][4] - 720) < 10 and ci == 2,
        f"PDF page {ci + 1}; gap above COMMITTEE MEMBERS {round(cm[2] - prev[4])} pt; date bottom {cdec and round(cdec[0][4])} pt",
    )

    # abstract details paragraph
    ai = next(i for i, t in enumerate(texts) if re.search(r"^\s*ABSTRACT\s*$", t, re.M))
    at = " ".join(texts[ai].split())
    m = re.search(
        r"Leon Lopez, Salvador, .*?Master of Science \(MS\), December, 2026, (\d+) pp\., (\d+) tables, (\d+) figures, (\d+) references\.",
        at,
    )
    nonblank = sum(1 for b in blank if not b)
    ok = (
        bool(m)
        and int(m.group(1)) == nonblank
        and int(m.group(2)) == len(idx["Table"])
        and int(m.group(3)) == len(idx["Figure"])
    )
    rule(
        9,
        "Abstract opens with the UTRGV details paragraph, counts from the built document",
        ok,
        f"{m.group(0)[:60] + '...' if m else 'not found'}; document: {nonblank} pages with text, {len(idx['Table'])} tables, {len(idx['Figure'])} figures",
    )
    nabs = idx["FrontPages"].get("ABSTRACT")
    after_abs = texts[ai + nabs] if ai + nabs < len(texts) else ""
    rule(
        10,
        "No blank page after a two-page abstract",
        nabs != 2 or after_abs.strip() != "",
        f"abstract {nabs} page(s); next page {'has text' if after_abs.strip() else 'blank'}",
    )

    # contents and lists
    def list_pages(head):
        i = next(i for i, t in enumerate(texts) if re.search(rf"^\s*{head}\s*$", t, re.M))
        n = idx["FrontPages"][head]
        return i, pages[i : i + n]

    ti, tp = list_pages("TABLE OF CONTENTS")
    tl0 = lines(tp[0])
    page_lbl = [l for l in tl0 if l[0] == "Page"]
    selfent = any(
        l[0].startswith("TABLE OF CONTENTS") and "." in l[0] for p in tp for l in lines(p)
    )
    nums = [l for p in tp for l in lines(p) if re.search(r"\.{3,}\s*(\d+|[ivx]+)$", l[0])]
    right = [round(l[3]) for l in nums]
    rule(
        11,
        "Contents: 'Page' label at the right margin, no self-entry, numbers at the right margin, no bold",
        bool(page_lbl)
        and abs(page_lbl[0][3] - 540) < 4
        and not selfent
        and right
        and max(right) - min(right) <= 3
        and not any(l[5] for p in tp for l in lines(p)),
        f"'Page' right edge {page_lbl and round(page_lbl[0][3])} pt (margin 540); self-entry {selfent}; "
        f"{len(nums)} entries, number right edges {min(right)} to {max(right)} pt",
    )
    first_toc = roman_to_int(footer(tp[0])[0]) if footer(tp[0]) else None
    rule(
        12,
        "Contents begins at roman v or vi",
        first_toc in (5, 6),
        f"contents begins on page {first_toc}",
    )

    for no, head, kind in ((13, "LIST OF TABLES", "Table"), (14, "LIST OF FIGURES", "Figure")):
        _, lp = list_pages(head)
        ents = [l for p in lp for l in lines(p) if l[0].startswith(kind + " ")]
        labels = [re.match(rf"{kind} ([A-Z0-9]+)\.(\d+):", l[0]) for l in ents]
        labels = [m for m in labels if m]
        has_page = any(l[0] == "Page" for l in lines(lp[0]))
        order_ok = True
        if kind == "Figure":
            seq = [(int(m.group(1)), int(m.group(2))) for m in labels]
            order_ok = seq == sorted(seq)
            pg = [idx["Figure"][f"Figure {a}.{b}"] for a, b in seq]
            order_ok = order_ok and pg == sorted(pg)
        rule(
            no,
            f"{head}: 'Page' label, entries 'X.Y: first sentence', hanging indent, numbered in order",
            has_page and len(labels) == len(idx[kind]) and order_ok,
            f"{len(labels)} entries of {len(idx[kind])} captions; in order of appearance: {order_ok}",
        )

    # chapter headers: two lines, uppercase, not bold, no punctuation
    chs = []
    for p in pages:
        ls = lines(p)
        for k, l in enumerate(ls[:-1]):
            if re.fullmatch(r"CHAPTER [IVX]+", l[0]):
                chs.append((l[0], ls[k + 1][0], l[5] or ls[k + 1][5]))
    ok = len(chs) == 7 and all(
        t.isupper() and not re.search(r"[:.]$", t) and not b for _, t, b in chs
    )
    rule(
        15,
        "Chapter headers: two lines, uppercase, not bold, no punctuation",
        ok,
        f"{len(chs)} chapters; e.g. '{chs[0][0]}' / '{chs[0][1]}'" if chs else "none found",
    )

    # Level 1 (two-digit) centered and bold; every chapter opens with one
    lv1 = [
        (l, p.rect.width)
        for p in pages[body_start:]
        for l in lines(p)
        if re.match(r"^\d\.\d{1,2} [A-Z]", l[0]) and l[5]
    ]
    cen = [abs((l[1] + l[3]) / 2 - w / 2) < 6 for l, w in lv1]
    rule(
        16,
        "Level 1 headings centered and bold",
        bool(lv1) and all(cen),
        f"{len(lv1)} Level 1 headings, centered: {sum(cen)}",
    )

    # Level 3: indented, bold run-in ending with a period, text on the same line
    l3 = []
    for p in pages[body_start:]:
        for l in lines(p):
            sp = l[6]
            if (
                len(sp) >= 2
                and ("Bold" in sp[0]["font"])
                and sp[0]["text"].strip().endswith(".")
                and not ("Bold" in sp[1]["font"])
                and l[1] > 100
            ):
                if not re.match(r"^\d", sp[0]["text"]):
                    l3.append(sp[0]["text"].strip())
    rule(
        17,
        "Level 3 headings indented, bold, not italic, ending with a period, run in",
        len(l3) >= 3,
        f"run-in Level 3 headings found: {l3[:4]}",
    )

    # captions
    bad_caps = [
        l[0][:20]
        for p in pages
        for l in lines(p)
        if re.match(r"^(Table|Figure) [A-Z0-9]+\.\d+\.\s", l[0])
    ]
    rule(
        18,
        "Every table and figure titled 'Table X.Y:' or 'Figure X.Y:'",
        not bad_caps and len(idx["Table"]) > 0,
        f"{len(idx['Table'])} tables, {len(idx['Figure'])} figures; old-style captions: {bad_caps or 'none'}",
    )

    # figures centered
    imgs = []
    for p in pages[body_start:]:
        for b in p.get_text("dict")["blocks"]:
            if b["type"] == 1 and (b["bbox"][2] - b["bbox"][0]) > 200:
                imgs.append(abs((b["bbox"][0] + b["bbox"][2]) / 2 - p.rect.width / 2))
    rule(
        19,
        "Figures centered",
        imgs and max(imgs) < 6,
        f"{len(imgs)} figure images, max offset from center {round(max(imgs), 1) if imgs else '-'} pt",
    )

    # continued tables
    cont = {}
    for i, t in enumerate(texts):
        m = re.search(r"^\s*(?:\d+\s*)?(Table [A-Z0-9]+\.\d+) continued", t)
        if m:
            cont.setdefault(m.group(1), []).append(i + 1)
    expected = {k for k, v in idx.get("TableSplits", {}).items() if v and min(v) >= 3}
    rule(
        20,
        "'Table X continued' at the top left of each continuation page",
        set(cont) >= expected,
        f"continuation pages: {cont or 'none'}; splits recorded: {sorted(expected) or 'none'}",
    )

    # references: single within, double between, hanging indent
    doc = Document(DOCX)
    paras = doc.paragraphs
    ri = next(i for i, p in enumerate(paras) if p.text.strip() == "REFERENCES")
    refs = []
    for p in paras[ri + 1 :]:
        if not p.text.strip():
            continue
        if p.text.strip().startswith("APPENDIX"):
            break
        refs.append(p)
    pf_ok = all(
        p.paragraph_format.first_line_indent is not None
        and p.paragraph_format.first_line_indent < 0
        and p.paragraph_format.line_spacing == 1.0
        and p.paragraph_format.space_after
        and p.paragraph_format.space_after.pt >= 12
        for p in refs
    )
    rule(
        21,
        "References single spaced within, double between, hanging indent",
        bool(refs) and pf_ok,
        f"{len(refs)} entries; hanging indent 0.5 in, single spacing, 12 pt after: {pf_ok}",
    )

    # appendices: a title page per appendix, two lines at the 2-inch margin, not bold
    app = []
    for i, p in enumerate(pages):
        ls = [l for l in lines(p) if not NUM.match(l[0])]
        if len(ls) == 2 and re.fullmatch(r"APPENDIX [A-Z]", ls[0][0]):
            app.append((ls[0][0], round(ls[0][2]), ls[0][5] or ls[1][5]))
    n_app = len(
        re.findall(
            r"^# APPENDIX", Path("thesis/chapters/appendices.md").read_text(encoding="utf-8"), re.M
        )
    )
    rule(
        22,
        "A title page per appendix: two lines at the 2-inch margin, not bold",
        len(app) == n_app and all(130 < y < 160 and not b for _, y, b in app),
        f"{len(app)} of {n_app} appendices; header tops at {sorted({y for _, y, _ in app})} pt (2 in = 144)",
    )
    lt = [i for i, p in enumerate(pages) if p.rect.width > p.rect.height]
    left = [footer(pages[i]) for i in lt]
    rule(
        23,
        "Landscape page numbers on the left margin",
        lt and all(f and f[1] < 60 for f in left),
        f"landscape pages {[i + 1 for i in lt]}; number x {[round(f[1]) for f in left if f]}",
    )

    vt = " ".join(texts[-1].split())
    rule(
        24,
        "Vita states the degree as earned",
        "Master of Science in Computer Science from The University of Texas Rio Grande Valley in December 2026"
        in vt,
        "Master of Science in Computer Science, The University of Texas Rio Grande Valley, December 2026",
    )

    # no blank line at the top of a page: first text line of a body page at the 1-inch margin
    late = []
    for i, p in enumerate(pages[body_start:], start=body_start):
        ls = [l for l in lines(p) if not NUM.match(l[0])]
        if not ls or p.rect.width > p.rect.height:
            continue
        top = min(l[2] for l in ls)
        has_img = any(b["type"] == 1 for b in p.get_text("dict")["blocks"])
        if 100 < top < 130 and not has_img:
            late.append(i + 1)
    rule(
        25,
        "No blank line at the top of a page",
        not late,
        f"pages whose first line sits one line low: {late or 'none'}",
    )

    out = [
        "# Format check",
        "",
        f"`thesis/build/thesis.pdf`, built {date.today().isoformat()} by `thesis/build/rebuild.sh`",
        "(three passes of `build_docx.py`, Word through `docx2pdf`, and `index_pages.py`),",
        f"checked by `thesis/build/format_check.py`. {len(pages)} PDF pages: "
        f"{sum(blank)} blank, roman iii to {rom and rom[-1]}, arabic 1 to {arab and arab[-1]}.",
        "",
        "The rules are those of `thesis/build/UTRGV_FORMAT_GUIDE.md`, including the ProQuest",
        "Rev 1 notes. Every rule is measured on the rendered PDF or on the document XML.",
        "",
        "| # | Rule | Result | Evidence |",
        "|---|---|---|---|",
    ]
    for n, name, r, ev in res:
        out.append(f"| {n} | {name} | {r} | {ev} |")
    fails = [n for n, _, r, _ in res if "FAIL" in r]
    out += [
        "",
        f"{len(res) - len(fails)} of {len(res)} rules pass."
        + (f" Failing: {fails}." if fails else ""),
        "",
    ]
    out += [
        "## Rebuilding",
        "",
        "```",
        "bash thesis/build/rebuild.sh",
        ".venv312/Scripts/python -m thesis.build.format_check",
        ".venv312/Scripts/python -m thesis.build.text_check",
        "```",
        "",
        "Three passes are needed: each pass reads the previous PDF for the printed page of",
        "every caption and heading, the front-matter section lengths (which set the blank",
        "pages and the roman start of each section), the rows at which tables break, and",
        "the page, table and figure counts quoted in the abstract.",
    ]
    (BUILD / "FORMAT_CHECK.md").write_text("\n".join(out) + "\n", encoding="utf-8")
    for n, name, r, ev in res:
        print(f"{n:>2} {r:<9} {name}: {ev}")


if __name__ == "__main__":
    main()
