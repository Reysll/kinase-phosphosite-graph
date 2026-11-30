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

The table of contents and the two lists are written as literal text, with the
page number of every entry taken from the previous pass's PDF through
`page_index.json`. They were Word field codes once, which left them empty
until Word recalculated them and made the file prompt its reader to update
fields on opening. The document now carries no field but the page number in
each footer.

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
            # A command flag's leading hyphens become non-breaking hyphens, so
            # Word cannot split `--source` across two lines at the hyphen.
            code = re.sub(r"(?<![\w-])-+(?=\w)", lambda m: "‑" * len(m.group()), part[1:-1])
            _run(p, code, size=size, mono=True)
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
    means giving that page its own section. It is not counted either: the next
    section restarts its numbering at the value the blank would have taken.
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


# set by an appendix title page: the next block starts a new page
_PENDING_BREAK = {"on": False}


def _take_break(p):
    if _PENDING_BREAK["on"]:
        p.paragraph_format.page_break_before = True
        _PENDING_BREAK["on"] = False


def _heading(doc, text, level, *, centered=False, bold=None, outline=True):
    """A heading paragraph. Bold by default for numbered levels; the chapter,
    front-matter and back-matter headers are set with bold=False."""
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.line_spacing_rule = WD_LINE_SPACING.DOUBLE
    pf.space_before = Pt(0)
    pf.space_after = Pt(0)
    pf.first_line_indent = Inches(0)
    pf.keep_with_next = True
    _take_break(p)
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER if centered else WD_ALIGN_PARAGRAPH.LEFT
    lines = text.split("\n")
    for i, ln in enumerate(lines):
        r = _run(p, ln, size=BODY_PT, bold=(level <= 4) if bold is None else bold)
        if i < len(lines) - 1:
            r.add_break()
    p.style = doc.styles["Normal"]
    if outline:
        # outline level, used for the PDF bookmarks
        ppr = p._element.get_or_add_pPr()
        ol = OxmlElement("w:outlineLvl")
        ol.set(qn("w:val"), str(level - 1))
        ppr.append(ol)
    return p


CHAPTER_RE = re.compile(r"^CHAPTER ([IVX]+):\s*(.+)$")
APPENDIX_RE = re.compile(r"^APPENDIX ([A-Z]):\s*(.+)$")


def _two_line(text):
    """'CHAPTER I: INTRODUCTION' -> 'CHAPTER I\\nINTRODUCTION', no punctuation."""
    for rx, word in ((CHAPTER_RE, "CHAPTER"), (APPENDIX_RE, "APPENDIX")):
        m = rx.match(text)
        if m:
            return f"{word} {m.group(1)}\n{m.group(2).upper()}"
    return text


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
        left=round(0.5 * 72 - box_w / 2, 1),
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


# ------------------------------------------------------------------- equations


def _document_properties(doc) -> None:
    """Name the author and the work in the file's properties.

    The python-docx template leaves its own placeholders there, so without
    this the properties pane of a thesis sent to a committee reads author
    "python-docx", created 2013. The page and word counters are left alone;
    Word recomputes them when it opens the file, and a hand-written count
    would only go stale.
    """
    core = doc.core_properties
    core.author = "Salvador Leon Lopez"
    core.title = (
        "Context-Aware Kinase-Substrate Association Prediction in a Heterogeneous "
        "Graph of Liver Cancer Phosphoproteomics"
    )
    core.comments = ""
    core.last_modified_by = "Salvador Leon Lopez"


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


def _caption_text(text):
    """'**Table 3.1.** Title. More.' -> ('Table', '3.1', 'Title. More.')"""
    m = re.match(r"\*\*(Table|Figure)\s+([A-Z]|\d+)\.(\d+)\.?\*\*\s*(.*)", text, re.S)
    if not m:
        return None
    return m.group(1), f"{m.group(2)}.{m.group(3)}", m.group(4).strip()


def _caption(doc, kind, num, rest, *, keep_next=False, space_after=0):
    """A table or figure title: 'Table 3.1: ...', single spaced, 12 pt, not bold."""
    p = _para(doc, double=False, indent=False, space=space_after)
    _take_break(p)
    if keep_next:
        p.paragraph_format.keep_with_next = True
    _run(p, f"{kind} {num}: ", size=BODY_PT)
    _add_inline(p, rest, size=BODY_PT)
    return p


_STATE = {"table_label": None}


def _flush_paragraph(doc, buf, *, size=BODY_PT, indent=True, runin=None):
    if not buf:
        return
    text = " ".join(buf).strip()
    buf.clear()
    if not text:
        return
    cap = _caption_text(text)
    if cap and cap[0] == "Figure":
        _insert_figure(doc, cap[1], cap[2])
        return
    if cap and cap[0] == "Table":
        label = f"Table {cap[1]}"
        _STATE["table_label"] = label
        cuts = _table_splits().get(label, [])
        # a break within the first three rows would strand the title and a row
        # or two at the foot of a page: start the whole table on the next page
        if (cuts and min(cuts) < 3) or label in _index().get("MovedTables", []):
            _PENDING_BREAK["on"] = True
        _caption(doc, "Table", cap[1], cap[2], keep_next=True)
        return
    p = _para(doc, indent=indent, space=0)
    _take_break(p)
    if runin:
        # Level 3: indented, bold, not italic, ends with a period, text on the same line
        p.paragraph_format.first_line_indent = Inches(0.5)
        _run(p, runin.rstrip(".") + ". ", size=size, bold=True)
    _add_inline(p, text, size=size)


# Alternative text for the figures that are rendered pseudocode. Word reads
# wp:docPr/@descr as an image's alt text, and without it the three algorithm
# boxes are unreachable to a screen reader, since their lines are pixels and
# not text. The data figures carry their reading in the caption instead.
FIGURE_ALT = {
    "4.4": (
        "Pseudocode for the spectral embedding with the null-space repair. It forms the "
        "symmetric normalized Laplacian of the embedding graph, takes the smallest "
        "eigenpairs, then drops the vectors that span the connected-component null space, "
        "so the returned coordinates carry graph structure and not component membership."
    ),
    "4.5": (
        "Pseudocode for the pair features, the classifier and the ranking. It labels the "
        "known kinase-substrate associations as positives, caps the negatives at fifty per "
        "site, builds each pair's feature vector from the cosine of the kinase and site "
        "embeddings, the Kinase Library motif percentile and a missing-motif flag, fits a "
        "standardized logistic regression, and scores every candidate kinase at every "
        "target site to give each one a rank within its site."
    ),
    "4.6": (
        "Pseudocode for the null-model shift test and the candidate rule. It takes each "
        "kinase's median rank shift between the healthy and the cancer graph, repeats the "
        "comparison against fifty rewired graphs that preserve every node's degree, and "
        "keeps a kinase only when its observed shift beats every null draw and its "
        "Holm-corrected p value is below 0.05."
    ),
}


def _insert_figure(doc, num, rest):
    chap, n = num.split(".")
    key = f"fig_{chap}_{n}"
    matches = sorted(FIGDIR.glob(f"{key}_*.png")) or sorted(FIGDIR.glob(f"{key}.png"))
    p = _para(doc, double=False, indent=False, align=WD_ALIGN_PARAGRAPH.CENTER)
    _take_break(p)
    p.paragraph_format.keep_with_next = True
    if matches:
        shape = p.add_run().add_picture(str(matches[0]), width=Inches(6.0))
        if num in FIGURE_ALT:
            shape._inline.docPr.set("descr", FIGURE_ALT[num])
    else:
        _run(p, f"[FIGURE TODO: {key}.png not found]", size=SMALL_PT, italic=True)
    cap = _caption(doc, "Figure", num, rest, space_after=12)
    cap.alignment = WD_ALIGN_PARAGRAPH.LEFT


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


def _table_splits():
    import json

    path = BUILD / "page_index.json"
    if not path.exists():
        return {}
    return json.loads(path.read_text(encoding="utf-8")).get("TableSplits", {})


def _one_table(doc, header, body):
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
    return t


def _add_table(doc, rows):
    """A table, split where the previous pass found a page break, with
    'Table X continued' at the top left of each continuation page."""
    header, body = rows[0], rows[2:]
    label = _STATE["table_label"]
    _STATE["table_label"] = None
    cuts = [k for k in _table_splits().get(label or "", []) if 3 <= k < len(body)]
    bounds = [0] + sorted(set(cuts)) + [len(body)]
    for a, b in zip(bounds[:-1], bounds[1:]):
        if a > 0:
            p = _para(doc, double=False, indent=False, space=0)
            p.paragraph_format.page_break_before = True
            p.paragraph_format.keep_with_next = True
            _run(p, f"{label} continued", size=BODY_PT)
        _one_table(doc, header, body[a:b])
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
    """Code listing in a one-cell table at 10 pt.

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
    # Word requires a paragraph after a table; keep it one point tall so a listing
    # that ends at the foot of a page does not spill onto an otherwise empty page.
    after = _para(doc, double=False, indent=False, space=6)
    after.paragraph_format.line_spacing_rule = WD_LINE_SPACING.EXACTLY
    after.paragraph_format.line_spacing = Pt(1)
    after.add_run("").font.size = Pt(1)


def _split_row(line):
    return [c.strip() for c in line.strip().strip("|").split("|")]


def add_markdown(doc, path: Path, *, small=False, first_heading_level=1, text=None, appendix=False):
    """Render one markdown file (or `text`) into the document.

    '#' headings are chapter, appendix or section headers: not bold, centered,
    two lines for a chapter or an appendix. '##' (two-digit numbers, Level 1)
    is centered and bold, '###' (Level 2) left and bold, '####' (Level 3) is
    run in at the start of the next paragraph. In an appendix file every '#'
    header gets its own title page.
    """
    size = SMALL_PT if small else BODY_PT
    lines = _strip(text if text is not None else path.read_text(encoding="utf-8"))
    buf: list[str] = []
    runin = {"text": None}
    first_header = {"done": False}

    def flush():
        had = any(x.strip() for x in buf)
        _flush_paragraph(doc, buf, size=size, runin=runin["text"])
        if had:
            runin["text"] = None

    i = 0
    while i < len(lines):
        line = lines[i]

        if line.strip() == "":
            flush()
            i += 1
            continue

        if line.strip() in (":::landscape", ":::"):
            flush()
            sec = doc.add_section(WD_SECTION.NEW_PAGE)
            landscape = line.strip() == ":::landscape"
            _set_margins(sec, top=1.0, landscape=landscape)
            _page_numbering(sec, fmt="decimal", rotated=landscape)
            i += 1
            continue

        if line.startswith("```"):
            flush()
            j = i + 1
            code = []
            while j < len(lines) and not lines[j].startswith("```"):
                code.append(lines[j])
                j += 1
            _add_code(doc, code)
            i = j + 1
            continue

        if line.startswith("$$") and line.rstrip().endswith("$$") and len(line) > 4:
            flush()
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
            flush()
            rows = []
            j = i
            while j < len(lines) and lines[j].startswith("|"):
                rows.append(_split_row(lines[j]))
                j += 1
            _add_table(doc, rows)
            i = j
            continue

        if line.startswith("#"):
            flush()
            level = len(line) - len(line.lstrip("#"))
            text_h = line.lstrip("#").strip()
            if level >= 4:
                runin["text"] = text_h
            elif level == 1:
                if appendix:
                    # a title page per appendix: header at the 2-inch margin,
                    # two lines, not bold; the content starts on the next page
                    _spacer_one_inch(doc, page_break=True)
                    _heading(doc, _two_line(text_h), 1, centered=True, bold=False)
                    _PENDING_BREAK["on"] = True
                else:
                    _heading(doc, _two_line(text_h), 1, centered=True, bold=False)
                first_header["done"] = True
            elif level == 2:
                _heading(doc, text_h, 2, centered=True, bold=True)
            else:
                _heading(doc, text_h, level, centered=False, bold=True)
            i += 1
            continue

        if line.strip() in ("---", "***"):
            flush()
            i += 1
            continue

        if line.lstrip().startswith(("- ", "* ")):
            flush()
            p = _para(doc, indent=False, space=0)
            _take_break(p)
            p.paragraph_format.left_indent = Inches(0.5)
            p.paragraph_format.first_line_indent = Inches(-0.25)
            _add_inline(p, "•  " + line.lstrip()[2:], size=size)
            i += 1
            continue

        if re.match(r"^\s*\d+\.\s", line):
            flush()
            p = _para(doc, indent=False, space=0)
            _take_break(p)
            p.paragraph_format.left_indent = Inches(0.5)
            p.paragraph_format.first_line_indent = Inches(-0.25)
            _add_inline(p, line.strip(), size=size)
            i += 1
            continue

        buf.append(line.strip())
        i += 1

    flush()


def add_references(doc, path: Path):
    """The reference list: single spaced within an entry, double between, hanging indent."""
    lines = _strip(path.read_text(encoding="utf-8"))
    entries, buf = [], []
    for ln in lines + [""]:
        if ln.startswith("#"):
            _heading(doc, ln.lstrip("#").strip(), 1, centered=True, bold=False)
            continue
        if ln.strip():
            buf.append(ln.strip())
        elif buf:
            entries.append(" ".join(buf))
            buf = []
    for e in entries:
        p = _para(doc, double=False, indent=False, space=12)
        p.paragraph_format.left_indent = Inches(0.5)
        p.paragraph_format.first_line_indent = Inches(-0.5)
        _add_inline(p, e)
    return len(entries)


# ------------------------------------------------- lists of tables and figures

CAPTION_SOURCES = [p for p, _ in CHAPTERS] + [CH / "appendices.md"]
TEXT_W_IN = 6.5  # text width between one-inch margins
NUM_GAP_IN = 0.5  # an entry's text ends this far before the page numbers


def _index():
    import json

    path = BUILD / "page_index.json"
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}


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


def _first_sentence(text):
    """The full first sentence of a caption, its title."""
    text = re.sub(r"\s+", " ", text).strip()
    m = re.match(r"(.+?\.)(\s|$)", text)
    return m.group(1) if m else text


def _caption_index(kind: str):
    """(label, first sentence of the caption, printed page) in document order."""
    pages = _index().get(kind, {})
    pat = re.compile(r"\*\*" + kind + r"\s+([A-Z]|\d+)\.(\d+)\.?\*\*\s*(.*)")
    out, seen = [], set()
    for path in CAPTION_SOURCES:
        if not path.exists():
            continue
        text = HTML_COMMENT_RE.sub("", path.read_text(encoding="utf-8"))
        # join wrapped caption lines so the first sentence is whole
        paras = re.split(r"\n\s*\n", text)
        for para in paras:
            m = pat.match(" ".join(para.split()))
            if not m:
                continue
            label = f"{kind} {m.group(1)}.{m.group(2)}"
            if label in seen:
                continue
            seen.add(label)
            out.append((label, _first_sentence(m.group(3)), pages.get(label)))
    return out


def _entry(doc, text, page, *, indent_in=0.0, hang_in=0.5, after=12):
    """One line of a contents list: hanging indent, text ending half an inch
    before the numbers, dot leader to a page number at the right margin."""
    p = _para(doc, double=False, indent=False, space=after)
    pf = p.paragraph_format
    pf.left_indent = Inches(indent_in + hang_in)
    pf.first_line_indent = Inches(-hang_in)
    pf.right_indent = Inches(NUM_GAP_IN)
    _add_tab_leader(p, TEXT_W_IN)
    _run(p, text, size=BODY_PT)
    _run(p, "\t" + (str(page) if page else "[TODO]"), size=BODY_PT)
    return p


def _page_label(doc):
    p = _para(doc, double=False, indent=False, space=12, align=WD_ALIGN_PARAGRAPH.RIGHT)
    _run(p, "Page", size=BODY_PT)


def _roman(n):
    vals = [(10, "x"), (9, "ix"), (5, "v"), (4, "iv"), (1, "i")]
    out = ""
    for v, s in vals:
        while n >= v:
            out += s
            n -= v
    return out


def _front_starts(counts):
    """Printed roman start of each front-matter section; blank pages are not counted."""
    starts, n = {}, 3
    for key in FRONT_SECTIONS:
        starts[key] = n
        n += max(1, counts.get(key, 1))
    return starts


def _toc_entries():
    """(text, level, key) for every heading the table of contents lists."""
    out = []
    for path in [p for p, _ in CHAPTERS]:
        for ln in HTML_COMMENT_RE.sub("", path.read_text(encoding="utf-8")).splitlines():
            if not ln.startswith("#") or ln.startswith("####"):
                continue
            level = len(ln) - len(ln.lstrip("#"))
            text = ln.lstrip("#").strip()
            m = CHAPTER_RE.match(text)
            if level == 1 and m:
                out.append((f"CHAPTER {m.group(1)}. {m.group(2).upper()}", 0, text))
            elif level in (2, 3):
                out.append((text, level - 1, text))
    out.append(("REFERENCES", 0, "REFERENCES"))
    for ln in (CH / "appendices.md").read_text(encoding="utf-8").splitlines():
        m = APPENDIX_RE.match(ln.lstrip("#").strip()) if ln.startswith("# ") else None
        if m:
            out.append((f"APPENDIX {m.group(1)}. {m.group(2).upper()}", 0, ln.lstrip("#").strip()))
    out.append(("VITA", 0, "VITA"))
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


# exact line heights, so a page's vertical layout can be computed: a double
# spaced line of 12 pt Times is 24 pt, a single spaced one 14 pt
DOUBLE_PT, SINGLE_PT = 24.0, 14.0
# usable height of a page whose header sits at the 2-inch margin: 11 in less
# 2 in at the top and 1 in at the bottom, with a point of slack so Word does
# not push the last line over
PAGE_BODY_PT = (11 - 2 - 1) * 72 - 2


def _line(doc, text, height, *, before=0.0, page_break=False):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.line_spacing_rule = WD_LINE_SPACING.EXACTLY
    pf.line_spacing = Pt(height)
    pf.space_before = Pt(before)
    pf.space_after = Pt(0)
    pf.first_line_indent = Inches(0)
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    if page_break:
        pf.page_break_before = True
    _add_inline(p, text, size=BODY_PT) if text else _run(p, "", size=BODY_PT)
    return p


def _layout(doc, blocks, *, page_break=False):
    """Lay out one page from blocks of (lines, line height, gap_before).

    gap_before is a number of points, or None for an equal share of the space
    left over, so that the last block ends at the bottom one-inch margin.
    """
    fixed = sum(len(ls) * h + (g or 0) for ls, h, g in blocks)
    flex = [i for i, (_, _, g) in enumerate(blocks) if g is None]
    share = max(0.0, (PAGE_BODY_PT - fixed) / max(1, len(flex)))
    first = True
    for ls, h, g in blocks:
        gap = share if g is None else g
        for k, text in enumerate(ls):
            _line(doc, text, h, before=gap if k == 0 else 0, page_break=page_break and first)
            first = False


def _title_page(doc, lines):
    """UTRGV title page: the title as an inverted pyramid, two double spaces
    after the degree, three after the major subject, the university and the
    date single spaced at the bottom margin, and equal spacing above."""
    title = [ln for ln in lines[:3]]
    rest = lines[3:]
    a_thesis, by, name = rest[0], rest[1], rest[2]
    sub = rest[3:6]  # Submitted ... / Requirements ... / MASTER OF SCIENCE
    major, univ, date = rest[6], rest[7], rest[8]
    _layout(
        doc,
        [
            (title, DOUBLE_PT, 0),
            ([a_thesis, by, name], DOUBLE_PT, None),
            (sub, DOUBLE_PT, None),
            ([major], DOUBLE_PT, 2 * DOUBLE_PT),
            ([univ, date], SINGLE_PT, 3 * DOUBLE_PT),
        ],
    )


def _committee_page(doc, lines):
    """UTRGV committee page: the same title, the name block and the committee
    names single spaced, a blank line before COMMITTEE MEMBERS, the date at the
    bottom margin."""
    title = lines[:3]
    a_thesis, by, name = lines[3:6]
    i = lines.index("COMMITTEE MEMBERS")
    members = [ln for ln in lines[i + 1 : -1]]
    date = lines[-1]
    blocks = [
        (title, DOUBLE_PT, 0),
        ([a_thesis, by, name], SINGLE_PT, None),
        (["COMMITTEE MEMBERS"], SINGLE_PT, None),
    ]
    # members come as name, role pairs; a blank line between pairs
    for k in range(0, len(members), 2):
        blocks.append((members[k : k + 2], SINGLE_PT, SINGLE_PT))
    blocks.append(([date], SINGLE_PT, None))
    _layout(doc, blocks)


def _abstract_details(pages, tables, figures, refs):
    """The UTRGV first paragraph of the abstract.

    `pages` is index_pages' count of pages carrying text, which is every page
    of the document except the blank separators: the three unnumbered front
    pages, the roman front matter and the arabic body. It is not the last
    arabic page number, which counts the body alone.
    """
    return (
        "Leon Lopez, Salvador, *Context-Aware Kinase-Substrate Association Prediction in a "
        "Heterogeneous Graph of Liver Cancer Phosphoproteomics*. Master of Science (MS), "
        f"December, 2026, {pages} pp., {tables} tables, {figures} figures, {refs} references."
    )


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
    idx = _index()
    counts = idx.get("FrontPages", {})
    starts = _front_starts(counts)
    n_refs = len(
        [
            b
            for b in re.split(r"\n\s*\n", (CH / "references_list.md").read_text(encoding="utf-8"))
            if b.strip() and not b.strip().startswith("#")
        ]
    )
    stats = idx.get("Counts", {})

    # ---- SECTION 1: title, committee, copyright, each followed by a blank. --
    s1 = doc.sections[0]
    _set_margins(s1, top=1.0)
    _page_numbering(s1, show=False)

    _spacer_one_inch(doc)
    _title_page(doc, [ln for ln in _front_section(fbm, "TITLE PAGE") if ln.strip()])
    _blank_unnumbered(doc)

    _spacer_one_inch(doc, page_break=True)
    _committee_page(doc, [ln for ln in _front_section(fbm, "COMMITTEE PAGE") if ln.strip()])
    _blank_unnumbered(doc)

    _centered_block(doc, _front_section(fbm, "COPYRIGHT PAGE"), blank_before=14, page_break=True)
    _blank_unnumbered(doc)

    # ---- The numbered front matter, roman from iii; blanks are not counted --
    def _abstract():
        _heading(doc, "ABSTRACT", 1, centered=True, bold=False)
        p = _para(doc)
        _add_inline(
            p,
            _abstract_details(
                stats.get("pages", "[TODO]"),
                stats.get("tables", "[TODO]"),
                stats.get("figures", "[TODO]"),
                n_refs,
            ),
        )
        body = (CH / "abstract.md").read_text(encoding="utf-8")
        body = re.sub(r"^# ABSTRACT\s*\n", "", body)
        add_markdown(doc, CH / "abstract.md", text=body)

    def _acknowledgments():
        _heading(doc, "ACKNOWLEDGMENTS", 1, centered=True, bold=False)
        _prose_block(doc, _front_section(fbm, "ACKNOWLEDGMENTS"))

    def _contents():
        # not a heading with an outline level, so it does not list itself
        _heading(doc, "TABLE OF CONTENTS", 1, centered=True, bold=False, outline=False)
        _page_label(doc)
        heads = idx.get("Headings", {})
        for key in ("ABSTRACT", "ACKNOWLEDGMENTS", "LIST OF TABLES", "LIST OF FIGURES"):
            _entry(doc, key, _roman(starts[key]))
        for text, level, key in _toc_entries():
            _entry(doc, text, heads.get(key), indent_in=0.5 * level)

    def _caption_list(title, kind):
        _heading(doc, title, 1, centered=True, bold=False)
        _page_label(doc)
        for label, caption, page in _caption_index(kind):
            _entry(doc, f"{label}: {caption}", page, hang_in=0.5)

    renderers = {
        "ABSTRACT": _abstract,
        "ACKNOWLEDGMENTS": _acknowledgments,
        "TABLE OF CONTENTS": _contents,
        "LIST OF TABLES": lambda: _caption_list("LIST OF TABLES", "Table"),
        "LIST OF FIGURES": lambda: _caption_list("LIST OF FIGURES", "Figure"),
    }

    for key in FRONT_SECTIONS:
        sec = doc.add_section(WD_SECTION.NEW_PAGE)
        _set_margins(sec, top=1.0)
        _page_numbering(sec, fmt=ROMAN, start=starts[key], show=True)
        _spacer_one_inch(doc)
        renderers[key]()
        if counts.get(key, 1) % 2 == 1:
            _blank_numbered(doc)

    # ---- SECTION 3: body, arabic from 1 ------------------------------------
    s3 = doc.add_section(WD_SECTION.NEW_PAGE)
    _set_margins(s3, top=1.0)
    _page_numbering(s3, fmt="decimal", start=1, show=True)

    for idx_c, (path, label) in enumerate(CHAPTERS):
        _spacer_one_inch(doc, page_break=bool(idx_c))
        add_markdown(doc, path)

    _spacer_one_inch(doc, page_break=True)
    add_references(doc, CH / "references_list.md")

    # each appendix opens its own title page, spacer and page break included
    add_markdown(doc, CH / "appendices.md", small=True, appendix=True)

    _spacer_one_inch(doc, page_break=True)
    _heading(doc, "VITA", 1, centered=True, bold=False)
    _prose_block(doc, _front_section(fbm, "VITA"))

    _document_properties(doc)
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
