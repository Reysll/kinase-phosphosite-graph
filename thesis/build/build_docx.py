"""Build thesis/build/thesis.docx from the markdown chapters.

    .venv312/Scripts/python -m thesis.build.build_docx

Formatting follows the UTRGV Graduate College rules as enumerated in the
project instruction:

  letter page, Times New Roman 12 pt black throughout including code
  listings, 10 pt permitted in tables, figures and appendices; double-spaced
  body with indented first lines; no space before or after on preliminary
  pages; bold only on heading levels 1 to 4; a two-inch top margin on any page
  carrying a section header and one inch elsewhere; page numbers centred half
  an inch from the bottom; no number on the title, committee, copyright or
  blank pages; lower-case roman from the abstract at iii; arabic from Chapter
  I at 1; each chapter starting a new page; and the page order and blank pages
  of UTRGV_FORMAT_GUIDE.md.

Three implementation notes, all recorded in FORMAT_CHECK.md as well.

The two-inch top margin is produced by a spacer paragraph of exactly one inch
above the first heading of a section-header page, on top of the one-inch page
margin, because a Word margin is a property of a section and not of a page, so
setting it per section would apply it to every page of a chapter rather than
only the first.

The table of contents and the two lists are inserted as Word field codes with
updateFields set, so Word populates them with real page numbers when the file
is opened or converted. They are empty until then.

A blank page carries no page number, and in Word a footer belongs to a section,
so every blank page in the numbered front matter is its own section with
numbering suppressed. Whether a blank page is needed depends on how many pages
the preceding section occupies, which is not known until the document has been
rendered, so those counts come from the previous pass's PDF through
`page_index.json`. Build, convert, index, then build and convert again.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

from docx import Document
from docx.enum.section import WD_ORIENT, WD_SECTION
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor

ROOT = Path(".")
CH = ROOT / "thesis" / "chapters"
FIGDIR = ROOT / "thesis" / "figures"
BUILD = ROOT / "thesis" / "build"
EQDIR = BUILD / "equations"

BODY_PT = 12
SMALL_PT = 10
FONT = "Times New Roman"
# The guide asks for one font throughout, code listings included, so `mono`
# selects a size and a tab-stop layout rather than a second typeface.
MONO = FONT
BLACK = RGBColor(0, 0, 0)
CODE_TAB_IN = 0.25

# chapters in document order: (path, chapter label or None, starts a section-header page)
CHAPTERS = [
    (CH / "chapter_01_introduction.md", "CHAPTER I"),
    (CH / "chapter_02_background.md", "CHAPTER II"),
    (CH / "chapter_03_data_and_graph_v2.md", "CHAPTER III"),
    (CH / "chapter_04_methods_v2.md", "CHAPTER IV"),
    (CH / "chapter_05_results_v2.md", "CHAPTER V"),
    (CH / "chapter_06_discussion.md", "CHAPTER VI"),
    (CH / "chapter_07_conclusion.md", "CHAPTER VII"),
]

FIG_RE = re.compile(r"\*\*Figure\s+([A-Z]|\d+)\.(\d+)\.?\*\*")
TABLE_CAP_RE = re.compile(r"\*\*Table\s+([A-Z]|\d+)\.(\d+)\.?\*\*")
HTML_COMMENT_RE = re.compile(r"<!--.*?-->", re.S)
EQ_RE = re.compile(r"^\$\$(.+?)\$\$$", re.S)


# --------------------------------------------------------------------- helpers


def _run(p, text, *, size=BODY_PT, bold=False, italic=False, mono=False):
    r = p.add_run(text)
    r.font.name = MONO if mono else FONT
    r.font.size = Pt(size)
    r.font.bold = bold
    r.font.italic = italic
    r.font.color.rgb = BLACK
    # east-asian font must be set too or Word substitutes
    rpr = r._element.get_or_add_rPr()
    rfonts = rpr.find(qn("w:rFonts"))
    if rfonts is None:
        rfonts = OxmlElement("w:rFonts")
        rpr.append(rfonts)
    for attr in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        rfonts.set(qn(attr), MONO if mono else FONT)
    return r


_INLINE_RE = re.compile(r"(\*\*.+?\*\*|\*[^*]+?\*|`[^`]+?`)")


def _add_inline(p, text, *, size=BODY_PT):
    """Render **bold**, *italic* and `code` inside a paragraph.

    Bold is stripped rather than rendered in body text, because the guide
    permits bold only on heading levels 1 to 4. The emphasis is kept as
    italic, which is permitted, so the author's emphasis is not silently lost.
    """
    for part in _INLINE_RE.split(text):
        if not part:
            continue
        if part.startswith("**") and part.endswith("**"):
            _run(p, part[2:-2], size=size, italic=True)
        elif part.startswith("*") and part.endswith("*") and len(part) > 2:
            _run(p, part[1:-1], size=size, italic=True)
        elif part.startswith("`") and part.endswith("`"):
            _run(p, part[1:-1], size=size, mono=True)
        else:
            _run(p, part, size=size)


def _para(doc, *, double=True, indent=True, space=0, align=WD_ALIGN_PARAGRAPH.LEFT):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    if double:
        pf.line_spacing_rule = WD_LINE_SPACING.DOUBLE
    else:
        pf.line_spacing = 1.0
    pf.space_before = Pt(0)
    pf.space_after = Pt(space)
    pf.first_line_indent = Inches(0.5) if indent else Inches(0)
    p.alignment = align
    return p


def _spacer_one_inch(doc, page_break=False):
    """One inch of vertical space, so a one-inch margin reads as two.

    With page_break=True the spacer also starts the new page, which avoids the
    blank page a standalone break paragraph produces when the preceding
    content already reached the bottom of its own page.
    """
    p = doc.add_paragraph()
    if page_break:
        p.paragraph_format.page_break_before = True
    pf = p.paragraph_format
    pf.line_spacing_rule = WD_LINE_SPACING.EXACTLY
    pf.line_spacing = Pt(72)
    pf.space_before = Pt(0)
    pf.space_after = Pt(0)
    r = p.add_run("")
    r.font.size = Pt(1)
    return p


ROMAN = "lowerRoman"

# the front-matter sections that take a blank page when their length is odd,
# in document order, as UTRGV_FORMAT_GUIDE.md lists them
FRONT_SECTIONS = [
    "ABSTRACT",
    "ACKNOWLEDGMENTS",
    "TABLE OF CONTENTS",
    "LIST OF TABLES",
    "LIST OF FIGURES",
]


def _blank_unnumbered(doc):
    """A blank page inside the region that prints no page numbers at all."""
    p = doc.add_paragraph()
    p.paragraph_format.page_break_before = True
    p.paragraph_format.space_before = Pt(0)
    p.paragraph_format.space_after = Pt(0)
    _run(p, "", size=BODY_PT)


def _blank_numbered(doc):
    """A blank page in the numbered front matter, carrying no page number.

    A footer belongs to a Word section, so suppressing the number on one page
    means giving that page its own section. The page still consumes a number in
    the sequence; it simply does not print one.
    """
    sec = doc.add_section(WD_SECTION.NEW_PAGE)
    _set_margins(sec, top=1.0)
    _page_numbering(sec, show=False)
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(0)
    p.paragraph_format.space_after = Pt(0)
    _run(p, "", size=BODY_PT)


def _front_page_counts():
    """How many pages each front-matter section took in the previous pass.

    Read from `page_index.json`, written by `index_pages.py`. Absent on a first
    build, in which case every section is assumed to be one page, which is the
    common case and is corrected on the next pass.
    """
    import json

    path = BUILD / "page_index.json"
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8")).get("FrontPages", {})


def _heading(doc, text, level, *, centered=False):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.line_spacing_rule = WD_LINE_SPACING.DOUBLE
    pf.space_before = Pt(0)
    pf.space_after = Pt(0)
    pf.first_line_indent = Inches(0)
    pf.keep_with_next = True
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER if centered else WD_ALIGN_PARAGRAPH.LEFT
    _run(p, text, size=BODY_PT, bold=(level <= 4))
    p.style = doc.styles["Normal"]
    # outline level so the TOC field can find it
    ppr = p._element.get_or_add_pPr()
    ol = OxmlElement("w:outlineLvl")
    ol.set(qn("w:val"), str(level - 1))
    ppr.append(ol)
    return p


def _field(p, instr):
    fld = OxmlElement("w:fldSimple")
    fld.set(qn("w:instr"), instr)
    r = OxmlElement("w:r")
    rpr = OxmlElement("w:rPr")
    rf = OxmlElement("w:rFonts")
    for a in ("w:ascii", "w:hAnsi"):
        rf.set(qn(a), FONT)
    rpr.append(rf)
    sz = OxmlElement("w:sz")
    sz.set(qn("w:val"), str(BODY_PT * 2))
    rpr.append(sz)
    r.append(rpr)
    t = OxmlElement("w:t")
    t.text = " "
    r.append(t)
    fld.append(r)
    p._element.append(fld)


def _set_margins(section, *, top=1.0, landscape=False):
    long_side, short_side = Inches(11), Inches(8.5)
    section.page_width = long_side if landscape else short_side
    section.page_height = short_side if landscape else long_side
    section.orientation = WD_ORIENT.LANDSCAPE if landscape else WD_ORIENT.PORTRAIT
    section.top_margin = Inches(top)
    section.bottom_margin = Inches(1)
    section.left_margin = Inches(1)
    section.right_margin = Inches(1)
    section.footer_distance = Inches(0.5)
    section.header_distance = Inches(0.5)


# A page number on a landscape page has to sit where it would on a portrait
# page once the sheet is turned, which means rotated and against the edge that
# becomes the bottom. Word has no paragraph property for that, so the number
# goes in a VML text box anchored to the page, with its text running
# bottom-to-top. Turning the sheet clockwise brings the right-hand edge to the
# bottom and the digits upright.
_ROTATED_PAGE_NUMBER = """
<w:p {nsdecls}>
  <w:pPr>
    <w:spacing w:before="0" w:after="0"/>
    <w:jc w:val="left"/>
  </w:pPr>
  <w:r>
    <w:pict>
      <v:shapetype id="_x0000_t202" coordsize="21600,21600" o:spt="202"
                   path="m,l,21600r21600,l21600,xe">
        <v:stroke joinstyle="miter"/>
        <v:path gradientshapeok="t" o:connecttype="rect"/>
      </v:shapetype>
      <v:shape id="rotated_page_number" type="#_x0000_t202"
               style="position:absolute;margin-left:{left}pt;margin-top:{top}pt;
                      width:{w}pt;height:{h}pt;z-index:5;
                      mso-position-horizontal-relative:page;
                      mso-position-vertical-relative:page"
               filled="f" stroked="f">
        <v:textbox inset="0,0,0,0"
                   style="layout-flow:vertical;mso-layout-flow-alt:bottom-to-top">
          <w:txbxContent>
            <w:p>
              <w:pPr>
                <w:spacing w:before="0" w:after="0" w:line="240"
                           w:lineRule="auto"/>
                <w:jc w:val="center"/>
              </w:pPr>
              <w:fldSimple w:instr="PAGE">
                <w:r>
                  <w:rPr>
                    <w:rFonts w:ascii="{font}" w:hAnsi="{font}"/>
                    <w:sz w:val="{half_pt}"/>
                  </w:rPr>
                  <w:t> </w:t>
                </w:r>
              </w:fldSimple>
            </w:p>
          </w:txbxContent>
        </v:textbox>
      </v:shape>
    </w:pict>
  </w:r>
</w:p>
"""


def _rotated_footer_xml():
    """The footer paragraph that carries a landscape page's rotated number."""
    page_w, page_h = 11.0 * 72, 8.5 * 72
    box_w, box_h = 24.0, 216.0
    return _ROTATED_PAGE_NUMBER.format(
        nsdecls=(
            nsdecls("w")
            + ' xmlns:v="urn:schemas-microsoft-com:vml"'
            + ' xmlns:o="urn:schemas-microsoft-com:office:office"'
        ),
        left=round(page_w - 0.5 * 72 - box_w / 2, 1),
        top=round((page_h - box_h) / 2, 1),
        w=box_w,
        h=box_h,
        font=FONT,
        half_pt=BODY_PT * 2,
    )


def _page_numbering(section, fmt=None, start=None, show=True, rotated=False):
    sectpr = section._sectPr
    for old in sectpr.findall(qn("w:pgNumType")):
        sectpr.remove(old)
    if fmt or start:
        el = OxmlElement("w:pgNumType")
        if fmt:
            el.set(qn("w:fmt"), fmt)
        if start:
            el.set(qn("w:start"), str(start))
        sectpr.append(el)
    footer = section.footer
    footer.is_linked_to_previous = False
    for p in list(footer.paragraphs):
        p._element.getparent().remove(p._element)
    if rotated:
        footer._element.append(parse_xml(_rotated_footer_xml()))
        return
    p = footer.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(0)
    p.paragraph_format.space_after = Pt(0)
    p.paragraph_format.line_spacing = 1.0
    if show:
        _field(p, "PAGE")


def _update_fields_on_open(doc):
    settings = doc.settings.element
    el = OxmlElement("w:updateFields")
    el.set(qn("w:val"), "true")
    settings.append(el)


# ------------------------------------------------------------------- equations


def _render_equation(latex: str, name: str) -> Path:
    """Render one display equation to a 300 dpi PNG with matplotlib mathtext."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    EQDIR.mkdir(parents=True, exist_ok=True)
    out = EQDIR / f"{name}.png"
    body = latex.strip().replace("\n", " ")
    body = body.replace(r"\text{", r"\mathrm{").replace(r"\,", r"\ ")
    fig = plt.figure(figsize=(0.01, 0.01))
    fig.text(0, 0, f"${body}$", fontsize=14, fontfamily="serif")
    fig.savefig(out, dpi=300, bbox_inches="tight", pad_inches=0.08, transparent=False)
    plt.close(fig)
    return out


# ---------------------------------------------------------------- markdown bits


def _strip(md: str) -> list[str]:
    md = HTML_COMMENT_RE.sub("", md)
    lines = []
    for raw in md.splitlines():
        if raw.startswith(">"):
            continue  # internal draft note, not thesis content
        lines.append(raw.rstrip())
    return lines


def _flush_paragraph(doc, buf, *, size=BODY_PT, indent=True):
    if not buf:
        return
    text = " ".join(buf).strip()
    buf.clear()
    if not text:
        return
    m = FIG_RE.match(text)
    if m:
        _insert_figure(doc, m.group(1), m.group(2), text)
        return
    is_caption = bool(TABLE_CAP_RE.match(text))
    p = _para(doc, indent=indent and not is_caption, space=0)
    if is_caption:
        # a table caption sits above its table and travels with it
        p.paragraph_format.keep_with_next = True
    _add_inline(p, text, size=size)


def _insert_figure(doc, chap, num, caption):
    key = f"fig_{chap}_{num}"
    matches = sorted(FIGDIR.glob(f"{key}*.png"))
    if matches:
        p = _para(doc, double=False, indent=False, align=WD_ALIGN_PARAGRAPH.CENTER)
        p.add_run().add_picture(str(matches[0]), width=Inches(6.0))
    else:
        p = _para(doc, double=False, indent=False, align=WD_ALIGN_PARAGRAPH.CENTER)
        _run(p, f"[FIGURE TODO: {key}.png not found]", size=SMALL_PT, italic=True)
    cap = _para(doc, double=False, indent=False, space=12)
    _add_inline(cap, caption, size=SMALL_PT)


def _autofit(table):
    """Let Word size the columns to their content.

    A python-docx table defaults to a fixed layout with equal columns, which
    on a thirteen-column table breaks short values across lines.
    """
    tblpr = table._tbl.tblPr
    for tag in ("w:tblLayout", "w:tblW"):
        for old in tblpr.findall(qn(tag)):
            tblpr.remove(old)
    layout = OxmlElement("w:tblLayout")
    layout.set(qn("w:type"), "autofit")
    tblpr.append(layout)
    width = OxmlElement("w:tblW")
    width.set(qn("w:w"), "0")
    width.set(qn("w:type"), "auto")
    tblpr.append(width)
    table.autofit = True


# a table of fewer than this many body rows is held on one page; a longer one
# is allowed to break, and repeats its header row on each page
KEEP_WHOLE_ROWS = 10


def _row_props(row, *, header=False):
    """No row may split across a page, and a header row repeats on each page."""
    trpr = row._tr.get_or_add_trPr()
    trpr.append(OxmlElement("w:cantSplit"))
    if header:
        trpr.append(OxmlElement("w:tblHeader"))


def _row_keep_with_next(row):
    for cell in row.cells:
        for p in cell.paragraphs:
            p.paragraph_format.keep_with_next = True


def _add_table(doc, rows):
    header, body = rows[0], rows[2:]
    t = doc.add_table(rows=1 + len(body), cols=len(header))
    t.style = "Table Grid"
    t.alignment = WD_TABLE_ALIGNMENT.CENTER
    _autofit(t)
    for j, cell in enumerate(header):
        c = t.cell(0, j)
        c.text = ""
        p = c.paragraphs[0]
        p.paragraph_format.space_after = Pt(0)
        p.paragraph_format.line_spacing = 1.0
        _add_inline(p, cell, size=SMALL_PT)
    for i, row in enumerate(body, start=1):
        for j in range(len(header)):
            c = t.cell(i, j)
            c.text = ""
            p = c.paragraphs[0]
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.0
            _add_inline(p, row[j] if j < len(row) else "", size=SMALL_PT)

    _row_props(t.rows[0], header=True)
    for row in t.rows[1:]:
        _row_props(row)
    if len(body) < KEEP_WHOLE_ROWS:
        # every row but the last is tied to the one after it, so Word moves the
        # whole table to the next page rather than breaking it
        for row in t.rows[:-1]:
            _row_keep_with_next(row)

    _para(doc, double=False, indent=False, space=6)


def _code_tabs(p, depth):
    """Left tab stops every quarter inch, so indentation survives a
    proportional font."""
    if depth <= 0:
        return
    ppr = p._element.get_or_add_pPr()
    tabs = OxmlElement("w:tabs")
    for i in range(1, depth + 1):
        tab = OxmlElement("w:tab")
        tab.set(qn("w:val"), "left")
        tab.set(qn("w:pos"), str(int(i * CODE_TAB_IN * 1440)))
        tabs.append(tab)
    ppr.append(tabs)


def _add_code(doc, code_lines):
    """Code listing in a one-cell table at 10 pt, per the instruction.

    Leading spaces are converted to tab stops at quarter-inch intervals, four
    spaces to the stop, because Times New Roman is proportional and a run of
    spaces no longer holds a column. Everything past the first non-space
    character is left as written.
    """
    t = doc.add_table(rows=1, cols=1)
    t.style = "Table Grid"
    cell = t.cell(0, 0)
    cell.text = ""
    first = True
    for line in code_lines:
        p = cell.paragraphs[0] if first else cell.add_paragraph()
        first = False
        pf = p.paragraph_format
        pf.line_spacing = 1.0
        pf.space_before = Pt(0)
        pf.space_after = Pt(0)
        body = line.lstrip(" ")
        depth = (len(line) - len(body)) // 4
        _code_tabs(p, depth)
        _run(p, "\t" * depth + (body if body else " "), size=SMALL_PT, mono=True)
    _para(doc, double=False, indent=False, space=6)


def _split_row(line):
    return [c.strip() for c in line.strip().strip("|").split("|")]


def add_markdown(doc, path: Path, *, small=False, first_heading_level=1):
    """Render one markdown file into the document."""
    size = SMALL_PT if small else BODY_PT
    lines = _strip(path.read_text(encoding="utf-8"))
    buf: list[str] = []
    i = 0
    while i < len(lines):
        line = lines[i]

        if line.strip() == "":
            _flush_paragraph(doc, buf, size=size)
            i += 1
            continue

        if line.strip() in (":::landscape", ":::"):
            _flush_paragraph(doc, buf, size=size)
            sec = doc.add_section(WD_SECTION.NEW_PAGE)
            landscape = line.strip() == ":::landscape"
            _set_margins(sec, top=1.0, landscape=landscape)
            _page_numbering(sec, fmt="decimal", rotated=landscape)
            i += 1
            continue

        if line.startswith("```"):
            _flush_paragraph(doc, buf, size=size)
            j = i + 1
            code = []
            while j < len(lines) and not lines[j].startswith("```"):
                code.append(lines[j])
                j += 1
            _add_code(doc, code)
            i = j + 1
            continue

        if line.startswith("$$") and line.rstrip().endswith("$$") and len(line) > 4:
            _flush_paragraph(doc, buf, size=size)
            name = f"eq_{abs(hash(line)) % 10**8}"
            try:
                png = _render_equation(line.strip("$"), name)
                p = _para(doc, double=False, indent=False, align=WD_ALIGN_PARAGRAPH.CENTER, space=6)
                p.add_run().add_picture(str(png), height=Inches(0.28))
            except Exception:
                p = _para(doc, double=False, indent=False, align=WD_ALIGN_PARAGRAPH.CENTER)
                _run(p, line, size=size, mono=True)
            i += 1
            continue

        if (
            line.startswith("|")
            and i + 1 < len(lines)
            and set(lines[i + 1].replace("|", "").strip()) <= set("-: ")
        ):
            _flush_paragraph(doc, buf, size=size)
            rows = []
            j = i
            while j < len(lines) and lines[j].startswith("|"):
                rows.append(_split_row(lines[j]))
                j += 1
            _add_table(doc, rows)
            i = j
            continue

        if line.startswith("#"):
            _flush_paragraph(doc, buf, size=size)
            level = len(line) - len(line.lstrip("#"))
            text = line.lstrip("#").strip()
            _heading(doc, text, max(level, 1), centered=(level == 1))
            i += 1
            continue

        if line.strip() in ("---", "***"):
            _flush_paragraph(doc, buf, size=size)
            i += 1
            continue

        if line.lstrip().startswith(("- ", "* ")):
            _flush_paragraph(doc, buf, size=size)
            p = _para(doc, indent=False, space=0)
            p.paragraph_format.left_indent = Inches(0.5)
            p.paragraph_format.first_line_indent = Inches(-0.25)
            _add_inline(p, "•  " + line.lstrip()[2:], size=size)
            i += 1
            continue

        if re.match(r"^\s*\d+\.\s", line):
            _flush_paragraph(doc, buf, size=size)
            p = _para(doc, indent=False, space=0)
            p.paragraph_format.left_indent = Inches(0.5)
            p.paragraph_format.first_line_indent = Inches(-0.25)
            _add_inline(p, line.strip(), size=size)
            i += 1
            continue

        buf.append(line.strip())
        i += 1

    _flush_paragraph(doc, buf, size=size)


# ------------------------------------------------- lists of tables and figures

CAPTION_SOURCES = [p for p, _ in CHAPTERS] + [CH / "appendices.md"]


def _add_tab_leader(p, inches):
    """Right tab with a dot leader, so the page number lines up at the margin."""
    ppr = p._element.get_or_add_pPr()
    tabs = OxmlElement("w:tabs")
    tab = OxmlElement("w:tab")
    tab.set(qn("w:val"), "right")
    tab.set(qn("w:leader"), "dot")
    tab.set(qn("w:pos"), str(int(inches * 1440)))
    tabs.append(tab)
    ppr.append(tabs)


def _caption_index(kind: str):
    """(label, caption text, arabic page) for every Table or Figure caption.

    Page numbers come from `thesis/build/page_index.json`, which the second
    build pass writes after reading the first pass's PDF. Without that file the
    captions are listed with a placeholder rather than a wrong number.
    """
    import json

    idx_path = BUILD / "page_index.json"
    pages = {}
    if idx_path.exists():
        pages = json.loads(idx_path.read_text(encoding="utf-8")).get(kind, {})

    pat = re.compile(r"\*\*" + kind + r"\s+([A-Z]|\d+)\.(\d+)\.?\*\*\s*(.*)")
    out = []
    seen = set()
    for path in CAPTION_SOURCES:
        if not path.exists():
            continue
        for line in HTML_COMMENT_RE.sub("", path.read_text(encoding="utf-8")).splitlines():
            m = pat.match(line.strip())
            if not m:
                continue
            label = f"{kind} {m.group(1)}.{m.group(2)}"
            if label in seen:
                continue
            seen.add(label)
            text = m.group(3).strip()
            text = re.sub(r"\s+", " ", text)
            if len(text) > 110:
                text = text[:107].rstrip(" ,.;") + "..."
            out.append((label, text, pages.get(label)))
    return out


# ------------------------------------------------------------- preliminaries


def _centered_block(doc, lines, *, blank_before=0, page_break=False):
    first = True
    for _ in range(blank_before):
        p = _para(doc, double=False, indent=False, space=0)
        if first and page_break:
            p.paragraph_format.page_break_before = True
            first = False
        _run(p, "", size=BODY_PT)
    for text in lines:
        p = _para(doc, double=False, indent=False, space=0, align=WD_ALIGN_PARAGRAPH.CENTER)
        if first and page_break:
            p.paragraph_format.page_break_before = True
            first = False
        if text:
            _add_inline(p, text, size=BODY_PT)
        else:
            _run(p, "", size=BODY_PT)


def _prose_block(doc, lines):
    """Render blank-line separated prose as paragraphs, not line by line."""
    buf: list[str] = []
    for ln in list(lines) + [""]:
        if ln.strip():
            buf.append(ln.strip())
            continue
        if buf:
            p = _para(doc)
            _add_inline(p, " ".join(buf))
            buf = []


def _front_section(md_path: Path, name: str) -> list[str]:
    """Pull one '## NAME' block out of front_back_matter.md."""
    text = HTML_COMMENT_RE.sub("", md_path.read_text(encoding="utf-8"))
    blocks = re.split(r"\n## ", text)
    for b in blocks:
        if b.strip().startswith(name):
            body = b.split("\n", 1)[1] if "\n" in b else ""
            return [ln.rstrip() for ln in body.strip("\n").splitlines() if ln.strip() != "---"]
    raise KeyError(name)


def build(out_path: Path) -> None:
    doc = Document()

    normal = doc.styles["Normal"]
    normal.font.name = FONT
    normal.font.size = Pt(BODY_PT)
    normal.font.color.rgb = BLACK
    rpr = normal.element.get_or_add_rPr()
    rf = rpr.find(qn("w:rFonts"))
    if rf is None:
        rf = OxmlElement("w:rFonts")
        rpr.append(rf)
    for a in ("w:ascii", "w:hAnsi", "w:cs", "w:eastAsia"):
        rf.set(qn(a), FONT)

    fbm = CH / "front_back_matter.md"

    counts = _front_page_counts()

    # ---- SECTION 1: title, committee, copyright, each followed by a blank. --
    # Nothing in this region prints a page number, so the blanks need no
    # section of their own.
    s1 = doc.sections[0]
    _set_margins(s1, top=1.0)
    _page_numbering(s1, show=False)

    _spacer_one_inch(doc)
    _centered_block(doc, _front_section(fbm, "TITLE PAGE"))
    _blank_unnumbered(doc)

    _spacer_one_inch(doc, page_break=True)
    _centered_block(doc, _front_section(fbm, "COMMITTEE PAGE"))
    _blank_unnumbered(doc)

    _centered_block(doc, _front_section(fbm, "COPYRIGHT PAGE"), blank_before=14, page_break=True)
    _blank_unnumbered(doc)

    # ---- The numbered front matter, roman from iii. ------------------------
    # One Word section per part, so that the blank page after a part of odd
    # length can suppress its own page number. There is no dedication: the
    # guide marks it optional and the author omitted it.
    def _abstract():
        add_markdown(doc, CH / "abstract.md")

    def _acknowledgments():
        _heading(doc, "ACKNOWLEDGMENTS", 1, centered=True)
        _prose_block(doc, _front_section(fbm, "ACKNOWLEDGMENTS"))

    def _contents():
        _heading(doc, "TABLE OF CONTENTS", 1, centered=True)
        p = _para(doc, indent=False)
        _field(p, r'TOC \o "1-4" \h \z \u')

    def _caption_list(title, kind):
        _heading(doc, title, 1, centered=True)
        entries = _caption_index(kind)
        if not entries:
            p = _para(doc, indent=False)
            _run(p, f"[{title} is generated on the second build pass.]", italic=True)
        for label, caption, page in entries:
            p = _para(doc, double=False, indent=False, space=6)
            p.paragraph_format.left_indent = Inches(0.9)
            p.paragraph_format.first_line_indent = Inches(-0.9)
            _add_tab_leader(p, 6.0)
            _run(p, f"{label}: ", size=BODY_PT)
            _run(p, caption, size=BODY_PT)
            _run(p, "\t" + (str(page) if page else "[TODO]"), size=BODY_PT)

    renderers = {
        "ABSTRACT": _abstract,
        "ACKNOWLEDGMENTS": _acknowledgments,
        "TABLE OF CONTENTS": _contents,
        "LIST OF TABLES": lambda: _caption_list("LIST OF TABLES", "Table"),
        "LIST OF FIGURES": lambda: _caption_list("LIST OF FIGURES", "Figure"),
    }

    for idx, key in enumerate(FRONT_SECTIONS):
        sec = doc.add_section(WD_SECTION.NEW_PAGE)
        _set_margins(sec, top=1.0)
        _page_numbering(sec, fmt=ROMAN, start=3 if idx == 0 else None, show=True)
        _spacer_one_inch(doc)
        renderers[key]()
        if counts.get(key, 1) % 2 == 1:
            _blank_numbered(doc)

    # ---- SECTION 3: body, arabic from 1 ------------------------------------
    s3 = doc.add_section(WD_SECTION.NEW_PAGE)
    _set_margins(s3, top=1.0)
    _page_numbering(s3, fmt="decimal", start=1, show=True)

    for idx, (path, label) in enumerate(CHAPTERS):
        _spacer_one_inch(doc, page_break=bool(idx))
        add_markdown(doc, path)

    _spacer_one_inch(doc, page_break=True)
    add_markdown(doc, CH / "references_list.md")

    _spacer_one_inch(doc, page_break=True)
    add_markdown(doc, CH / "appendices.md", small=True)

    _spacer_one_inch(doc, page_break=True)
    _heading(doc, "VITA", 1, centered=True)
    _prose_block(doc, _front_section(fbm, "VITA"))

    _update_fields_on_open(doc)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(out_path))
    print(f"wrote {out_path}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=BUILD / "thesis.docx")
    args = ap.parse_args()
    build(args.out)


if __name__ == "__main__":
    main()
