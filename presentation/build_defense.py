"""Build presentation/defense_deck.pptx, the thesis defense deck (python-pptx).

    .venv312/Scripts/python -m presentation.build_defense
    powershell -NoProfile -File presentation\\render_slides.ps1 -Deck presentation\\defense_deck.pptx -Out presentation\\render_defense

Built on the visual reference thesis/CWRU_results_2026-11-13_short (2).pptx, which
is read and never written: its title slide (re-texted), its CONTENT layout (title
style and the "Leon Lopez and Ayati, UTRGV" footer), its slide-number field, its
icons and its site-rank dot plot. 16:9, Calibri, UTRGV orange C24E10, tint F6ECE6. The thesis
(thesis/build/thesis.pdf) is the source of truth for every number; presentation/DECK_CHECK.md
checks each one against it. The slide 4 histogram comes from outputs_v5/kinase_report.csv, which
the thesis does not tabulate. Prints the body word count of every slide.
"""

from __future__ import annotations

import copy
import sys
import io
import re
from pathlib import Path

from pptx import Presentation
from pptx.chart.data import CategoryChartData
from pptx.dml.color import RGBColor
from pptx.enum.chart import (
    XL_CHART_TYPE,
    XL_LABEL_POSITION,
    XL_LEGEND_POSITION,
    XL_TICK_LABEL_POSITION,
)
from pptx.oxml.ns import qn
from pptx.enum.dml import MSO_LINE
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Inches, Pt

from presentation.build_slides import (
    FONT,
    GREY,
    INK,
    LIGHT,
    ORANGE,
    WHITE,
    _arrow,
    _rect,
    _table,
    _text,
)

REFERENCE = Path("thesis/CWRU_results_2026-11-13_short (2).pptx")
OUT = Path("presentation/defense_deck.pptx")
# icons of the reference deck: (slide number, picture name)
ICON_SRC = {
    "tube": (2, "Image 0"),
    "target": (2, "Image 1"),
    "network": (2, "Image 2"),
    "database": (3, "Image 0"),
    "book": (3, "Image 1"),
    "fingerprint": (3, "Image 2"),
    "layers": (3, "Image 4"),
    "eraser": (3, "Image 5"),
    "dots": (5, "Image 2"),
    "sort": (5, "Image 3"),
    "balance": (5, "Image 4"),
    "ruler": (14, "Image 0"),
    "shuffle": (14, "Image 1"),
    "puzzle": (14, "Image 2"),
    "flask": (14, "Image 3"),
    "question": (14, "Image 4"),
}
ICONS: dict[str, bytes] = {}
REF: dict = {}
FIG_COPHOS = Path("thesis/figures/fig_3_2_cophos.png")
FIG_ACT = Path("thesis/figures/fig_5_7_activity.png")

MID = RGBColor(0x8C, 0x8C, 0x8C)  # healthy / ablation series
PALE = RGBColor(0xD9, 0xD9, 0xD9)  # random baseline, gridlines
TINT2 = RGBColor(0xE8, 0xB8, 0x9C)  # mid orange tint for schematic cells
DARK = RGBColor(0x8E, 0x38, 0x0B)  # dark orange: the answer key (PhosphoSitePlus)
# role colors of the data, used on the data, graph and problem slides
ROLE = {"measured": ORANGE, "key": DARK, "sequence": TINT2, "prior": LIGHT}
I = Inches
WORDS: list[tuple[int, str, int]] = []


# ---------------------------------------------------------------- helpers --
def load_reference() -> Presentation:
    """Open the reference deck, keep its title slide, harvest icons, dot plot and slide-number field."""
    prs = Presentation(str(REFERENCE))
    slides = list(prs.slides)
    for key, (n, name) in ICON_SRC.items():
        ICONS[key] = next(sh for sh in slides[n - 1].shapes if sh.name == name).image.blob
    REF["dotplot"] = next(sh for sh in slides[11].shapes if sh.name == "Image 0").image.blob
    REF["sldnum"] = copy.deepcopy(
        next(sh for sh in slides[1].shapes if sh.name.startswith("Slide Number"))._element
    )
    REF["content"] = next(l for l in prs.slide_layouts if l.name == "CONTENT")
    ids = prs.slides._sldIdLst
    for sid in list(ids)[1:]:
        prs.part.drop_rel(sid.get(qn("r:id")))
        ids.remove(sid)
    return prs


def slide(prs, title, notes, *, backup=False):
    s = prs.slides.add_slide(REF["content"])
    s.placeholders[100].text_frame.text = title
    num = copy.deepcopy(REF["sldnum"])
    num.find(".//" + qn("p:cNvPr")).set(
        "id", str(max(int(e.get("id")) for e in s.shapes._spTree.iter(qn("p:cNvPr"))) + 1)
    )
    s.shapes._spTree.append(num)
    s.notes_slide.notes_text_frame.text = notes
    s._words = 0  # body words, counted by txt()
    s._title = title
    return s


def txt(s, l, t, w, h, paras, count=True, **kw):
    """_text plus a body-word count for the 40-word rule."""
    if count:
        for p in paras:
            s._words += len(re.findall(r"\S+", p if isinstance(p, str) else p[0]))
    return _text(s, l, t, w, h, paras, **kw)


def bul(items, size=18):
    return [(x, {"bullet": True, "size": size, "space": 8}) for x in items]


def card(
    s,
    l,
    t,
    w,
    h,
    head,
    body,
    *,
    fill=LIGHT,
    line=None,
    hsize=17,
    bsize=15,
    icon=None,
    count=True,
    tcolor=INK,
    icon_fill=ORANGE,
):
    sh = s.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, l, t, w, h)
    sh.adjustments[0] = 0.06
    sh.fill.solid()
    sh.fill.fore_color.rgb = fill
    if line is None:
        sh.line.fill.background()
    else:
        sh.line.color.rgb = line
        sh.line.width = Pt(1.25)
    sh.shadow.inherit = False
    x = l + I(0.15)
    if icon:
        badge(s, l + I(0.15), t + I(0.15), I(0.5), icon, fill=icon_fill)
        x = l + I(0.8)
    txt(
        s,
        x,
        t + I(0.12),
        l + w - x - I(0.1),
        I(0.55),
        [(head, {"bold": True, "size": hsize, "color": tcolor})],
        count=count,
        anchor=MSO_ANCHOR.MIDDLE,
    )
    if body:
        paras = body if isinstance(body, list) else [body]
        txt(
            s,
            l + I(0.15),
            t + I(0.72),
            w - I(0.3),
            h - I(0.8),
            [
                p if isinstance(p, tuple) else (p, {"size": bsize, "space": 4, "color": tcolor})
                for p in paras
            ],
            count=count,
        )
    return sh


def badge(s, l, t, d, glyph, *, fill=ORANGE, size=None):
    if glyph in ICONS:  # orange circle with a reference icon, as in the reference deck
        c = s.shapes.add_shape(MSO_SHAPE.OVAL, l, t, d, d)
        c.fill.solid()
        c.fill.fore_color.rgb = fill
        c.line.fill.background()
        c.shadow.inherit = False
        k = int(d * 0.48)
        s.shapes.add_picture(io.BytesIO(ICONS[glyph]), l + (d - k) // 2, t + (d - k) // 2, k, k)
        return c
    c = s.shapes.add_shape(MSO_SHAPE.OVAL, l, t, d, d)
    c.fill.solid()
    c.fill.fore_color.rgb = fill
    c.line.fill.background()
    c.shadow.inherit = False
    tf = c.text_frame
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p = tf.paragraphs[0]
    p.alignment = PP_ALIGN.CENTER
    r = p.add_run()
    r.text = glyph
    r.font.name = FONT
    r.font.bold = True
    r.font.size = Pt(size or max(10, int(d / 12700 * 0.45)))
    r.font.color.rgb = WHITE
    return c


def pill(s, l, t, label, fill):
    """A role chip: rounded label in the role color."""
    sh = s.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, l, t, I(2.9), I(0.42))
    sh.adjustments[0] = 0.5
    sh.fill.solid()
    sh.fill.fore_color.rgb = fill
    sh.line.fill.background()
    sh.shadow.inherit = False
    tf = sh.text_frame
    tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    p_ = tf.paragraphs[0]
    p_.alignment = PP_ALIGN.CENTER
    r = p_.add_run()
    r.text = label
    r.font.name = FONT
    r.font.size = Pt(14)
    r.font.bold = True
    r.font.color.rgb = WHITE if fill in (ORANGE, DARK) else INK
    return sh


def node(s, l, t, d, fill, label="", lsize=11, lcolor=WHITE):
    c = badge(s, l, t, d, label, fill=fill, size=lsize)
    c.text_frame.word_wrap = False
    c.text_frame.paragraphs[0].runs[0].font.color.rgb = lcolor
    return c


def line(s, x1, y1, x2, y2, color=GREY, w=1.5):
    c = s.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, x1, y1, x2, y2)
    c.line.color.rgb = color
    c.line.width = Pt(w)
    return c


def stat(s, l, t, w, number, label, *, nsize=40, color=ORANGE):
    txt(s, l, t, w, I(0.8), [(number, {"size": nsize, "bold": True, "color": color, "space": 0})])
    txt(s, l, t + I(0.78), w, I(0.6), [(label, {"size": 15, "color": INK})])


def chart(
    s,
    kind,
    l,
    t,
    w,
    h,
    cats,
    series,
    colors,
    *,
    labels=True,
    fmt="0",
    legend=False,
    title=None,
    gap=60,
    vmax=None,
    vmin=None,
    font=13,
    point_colors=None,
    reverse=False,
    overlap=None,
    label_pos=XL_LABEL_POSITION.OUTSIDE_END,
    axis_title=None,
):
    cd = CategoryChartData()
    cd.categories = cats
    for name, vals in series:
        cd.add_series(name, vals)
    ch = s.shapes.add_chart(kind, l, t, w, h, cd).chart
    ch.font.size = Pt(font)
    ch.font.name = FONT
    ch.font.color.rgb = INK
    ch.has_legend = legend
    if legend:
        ch.legend.position = XL_LEGEND_POSITION.TOP
        ch.legend.include_in_layout = False
        ch.legend.font.size = Pt(font)
    if title:
        ch.has_title = True
        tf = ch.chart_title.text_frame
        tf.text = title
        for r in tf.paragraphs[0].runs:
            r.font.size = Pt(font + 1)
            r.font.bold = True
            r.font.name = FONT
            r.font.color.rgb = INK
    else:
        ch.has_title = False
    plot = ch.plots[0]
    if kind == XL_CHART_TYPE.DOUGHNUT:
        pts = plot.series[0].points
        for j, c in enumerate(point_colors):
            pts[j].format.fill.solid()
            pts[j].format.fill.fore_color.rgb = c
        return ch
    plot.gap_width = gap
    if overlap is not None:
        plot.overlap = overlap
    for i, ser in enumerate(plot.series):
        ser.format.fill.solid()
        ser.format.fill.fore_color.rgb = colors[i]
        ser.format.line.fill.background()
        ser.invert_if_negative = False
    if point_colors:
        for j, c in enumerate(point_colors):
            pt = plot.series[0].points[j]
            pt.format.fill.solid()
            pt.format.fill.fore_color.rgb = c
    if labels:
        plot.has_data_labels = True
        dl = plot.data_labels
        dl.number_format = fmt
        dl.number_format_is_linked = False
        dl.position = label_pos
        dl.font.size = Pt(font)
        dl.font.color.rgb = INK
    va = ch.value_axis
    va.has_major_gridlines = True
    va.major_gridlines.format.line.color.rgb = PALE
    va.format.line.fill.background()
    va.tick_labels.font.size = Pt(font)
    va.tick_labels.font.color.rgb = GREY
    if vmax is not None:
        va.maximum_scale = vmax
    if vmin is not None:
        va.minimum_scale = vmin
    if axis_title:
        va.has_title = True
        va.axis_title.text_frame.text = axis_title
        for r in va.axis_title.text_frame.paragraphs[0].runs:
            r.font.size = Pt(font)
            r.font.bold = False
            r.font.color.rgb = GREY
    ca = ch.category_axis
    ca.format.line.color.rgb = MID
    ca.tick_labels.font.size = Pt(font)
    ca.has_major_gridlines = False
    if reverse:
        ca.reverse_order = True
    if vmin is not None and vmin < 0:
        ca.tick_label_position = XL_TICK_LABEL_POSITION.LOW
    # a data point needs its own invertIfNegative=0 or PowerPoint draws negative bars hollow
    for dPt in ch._chartSpace.iter(qn("c:dPt")):
        if dPt.find(qn("c:invertIfNegative")) is None:
            el = dPt.makeelement(qn("c:invertIfNegative"), {"val": "0"})
            dPt.insert(1, el)
    return ch


def box(s, l, t, w, h, lines_, *, fill=WHITE, edge=ORANGE, size=15, bold_first=True, count=True):
    sh = s.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, l, t, w, h)
    sh.adjustments[0] = 0.12
    sh.fill.solid()
    sh.fill.fore_color.rgb = fill
    sh.line.color.rgb = edge
    sh.line.width = Pt(1.5)
    sh.shadow.inherit = False
    tf = sh.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    tf.margin_left = tf.margin_right = I(0.06)
    for i, ln in enumerate(lines_):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = PP_ALIGN.CENTER
        r = p.add_run()
        r.text = ln
        r.font.name = FONT
        r.font.size = Pt(size if i == 0 else size - 2)
        r.font.bold = bold_first and i == 0
        r.font.color.rgb = WHITE if fill == ORANGE else INK
        if count:
            s._words += len(ln.split())
    return sh


def arrow(s, x1, y1, x2, y2):
    return _arrow(s, x1, y1, x2, y2)


def done(s):
    WORDS.append((len(WORDS) + 1, s._title, s._words))


# ----------------------------------------------------------------- slides --
def build() -> None:
    prs = load_reference()
    # 1 title: the reference title slide, re-texted ---------------------------
    s = prs.slides[0]

    def retext(shape, lines):
        paras = shape.text_frame.paragraphs
        for i, para in enumerate(paras):
            runs = para.runs
            if i < len(lines):
                runs[0].text = lines[i]
                for r in runs[1:]:
                    r._r.getparent().remove(r._r)
            else:
                para._p.getparent().remove(para._p)

    sh = {x.name: x for x in s.shapes}
    retext(
        sh["Text 1"],
        [
            "Context-Aware Kinase-Substrate Association Prediction in a Heterogeneous Graph of Liver Cancer Phosphoproteomics"
        ],
    )
    retext(sh["Text 2"], ["Master of Science thesis defense"])
    retext(
        sh["Text 3"],
        [
            "Salvador Leon Lopez  |  Advisor: Dr. Marzieh Ayati",
            "Committee: Dr. Marzieh Ayati (Chair), Dr. Hateng Tang, Dr. Sergei Chuprov",
            "Department of Computer Science, UTRGV  |  [DEFENSE DATE]",
        ],
    )
    sh["Text 1"].text_frame.paragraphs[0].runs[0].font.size = Pt(28)
    s.notes_slide.notes_text_frame.text = (
        "Good morning, and thank you for being here. My name is Salvador Leon Lopez, and this is my master's thesis in "
        "computer science, supervised by Dr. Marzieh Ayati. The thesis is about a prediction problem on a graph: given a "
        "spot on a protein, which enzyme is most likely to act on it, and does the answer change in liver cancer. "
        "I will introduce the little biology we need as we go, so no background is assumed. The talk is about 30 minutes."
    )
    s._words, s._title = 0, "Title"
    done(s)

    # 2 the problem ------------------------------------------------------
    s = slide(
        prs,
        "Phosphorylation controls proteins, and cancer changes it",
        (
            "A protein is a chain of amino acids folded into a shape, and a phosphosite is one amino acid on that chain where a small chemical group called a phosphate can attach. "
            "Attaching the phosphate is called phosphorylation, and it works like an on/off signal for the protein: it changes what the protein does. "
            "Kinases are the enzymes that attach the phosphate and phosphatases are the enzymes that remove it. "
            "Tumors have different sites phosphorylated than healthy tissue, and kinases are among the most tractable drug targets in cancer, so it matters which kinase phosphorylates which site. "
            "The catch, and the subject of this thesis, is that for most sites nobody knows which kinase is responsible."
        ),
    )
    steps = [
        (
            "1",
            "Proteins and phosphosites",
            "A protein is a folded chain of amino acids; a phosphosite is a spot where a phosphate attaches",
        ),
        (
            "2",
            "Add and remove",
            "A kinase attaches the phosphate; a phosphatase takes it off",
        ),
        ("3", "Cancer changes the pattern", "Tumors have different sites phosphorylated"),
        ("4", "Drug targets", "Among the most tractable cancer drug targets"),
    ]
    for i, (g, h, b) in enumerate(steps):
        x = I(0.5 + i * 3.15)
        card(s, x, I(1.55), I(2.85), I(2.05), h, b, icon=g, hsize=15, bsize=15)
        if i < 3:
            arrow(s, x + I(2.88), I(2.58), x + I(3.12), I(2.58))
    box(
        s,
        I(1.6),
        I(4.1),
        I(10.1),
        I(1.45),
        [
            "Which kinase phosphorylates which site in liver cancer?",
            "For most sites, nobody knows.",
        ],
        fill=ORANGE,
        edge=ORANGE,
        size=24,
    )
    done(s)

    # 3 biology primer ---------------------------------------------------
    s = slide(
        prs,
        "Biology in one slide: proteins, phosphosites and kinases",
        (
            "A protein is a chain of amino acids, drawn here as beads on a strand, and the chain folds into a shape that sets what the protein does. "
            "A phosphosite is one amino acid on that chain, a serine, threonine or tyrosine, where a small chemical group called a phosphate can attach. "
            "Phosphorylation is attaching that phosphate, which changes what the protein does; a kinase is the enzyme that attaches it and a phosphatase is the enzyme that removes it. "
            "Site names read like addresses: NPM1 S70 means the serine, letter S, at position 70 of the protein NPM1, and T would mean threonine and Y tyrosine. "
            "The human genome has roughly five hundred kinases, and the sites they act on number in the hundreds of thousands."
        ),
    )
    # protein as a wavy strand of amino-acid beads; three sites are larger beads
    import math

    def cy(x):
        return 3.25 + 0.2 * math.sin(2 * math.pi * (x - 1.0) / 1.45)

    sites = [(1.95, "S70", True), (3.40, "T199", False), (4.85, "S254", False)]
    xs = [1.0 + k * 0.24 for k in range(20)]
    xs = [x for x in xs if all(abs(x - sx) > 0.42 for sx, _, _ in sites)]
    pts = sorted(xs + [sx for sx, _, _ in sites])
    for a, b in zip(pts, pts[1:]):
        line(s, I(a), I(cy(a)), I(b), I(cy(b)), color=ORANGE, w=1.5)
    for x in xs:
        node(s, I(x - 0.1), I(cy(x) - 0.1), I(0.2), LIGHT)
        s.shapes[-1].line.color.rgb = ORANGE
    for sx, lab, on in sites:
        node(
            s,
            I(sx - 0.36),
            I(cy(sx) - 0.36),
            I(0.72),
            ORANGE if on else WHITE,
            "P" if on else "",
            lsize=20,
        )
        s.shapes[-1].line.color.rgb = ORANGE
        txt(
            s,
            I(sx - 0.6),
            I(cy(sx) + 0.4),
            I(1.2),
            I(0.4),
            [(lab, {"size": 14, "bold": True, "align": PP_ALIGN.CENTER})],
        )
    txt(
        s,
        I(0.8),
        I(4.05),
        I(5.2),
        I(0.6),
        [
            (
                "Protein NPM1 (a chain of amino acids)",
                {"size": 16, "bold": True, "align": PP_ALIGN.CENTER},
            )
        ],
    )
    card(
        s,
        I(0.6),
        I(1.3),
        I(2.5),
        I(1.15),
        "Kinase",
        "adds P",
        icon="+",
        hsize=17,
        bsize=15,
    )
    card(
        s,
        I(3.6),
        I(1.3),
        I(2.5),
        I(1.15),
        "Phosphatase",
        "removes P",
        icon="-",
        hsize=17,
        bsize=15,
    )
    arrow(s, I(1.85), I(2.45), I(1.95), I(cy(1.95) - 0.36))
    arrow(s, I(4.85), I(2.45), I(4.85), I(cy(4.85) - 0.36))
    txt(
        s,
        I(1.0),
        I(4.65),
        I(4.8),
        I(0.5),
        [("P = phosphate; orange site is phosphorylated", {"size": 13, "color": GREY})],
        count=False,
    )
    gl = [
        ("Protein", "a chain of amino acids folded into a shape"),
        ("Phosphosite", "an amino acid on the chain (S, T or Y) where a phosphate fits"),
        ("Phosphorylation", "attaching the phosphate, which changes what the protein does"),
        ("Kinase", "the enzyme that attaches it"),
        ("Phosphatase", "the enzyme that removes it"),
        ("NPM1 S70", "the serine (S) at position 70 of NPM1"),
    ]
    y = 1.35
    for h, b in gl:
        txt(
            s,
            I(6.9),
            I(y),
            I(6.0),
            I(0.8),
            [(h, {"size": 18, "bold": True, "color": ORANGE, "space": 0}), (b, {"size": 16})],
        )
        y += 0.88
    done(s)

    # 5 streetlight ------------------------------------------------------
    s = slide(
        prs,
        "The streetlight effect: we only know where we looked",
        (
            "The name comes from the story of a man who searches for his lost keys under a streetlight because that is the only place he can see. "
            "Biology has the same problem: a few famous kinases have been studied over and over, so they account for most of the known sites, while most sites have no known kinase at all. "
            "In our cohort only 908 of the 13,051 measured sites, about 7 percent, have a kinase recorded in the main curated database, PhosphoSitePlus. "
            "On the right, the 299 kinases we rank are grouped by how many known substrate sites they have: half have 10 or fewer, while CDK1 alone has 693. "
            "We call kinases with 5 or fewer known sites poor, 6 to 20 average and more than 20 rich, and we report results for each group, because a method that only helps rich kinases does not help with this problem."
        ),
    )
    ch = chart(
        s,
        XL_CHART_TYPE.DOUGHNUT,
        I(0.4),
        I(1.35),
        I(4.6),
        I(4.3),
        ["known kinase", "no known kinase"],
        [("sites", (908, 13051 - 908))],
        None,
        point_colors=[ORANGE, PALE],
    )
    ch.plots[0].has_data_labels = False
    txt(
        s,
        I(1.2),
        I(2.95),
        I(3.0),
        I(1.0),
        [("7.0%", {"size": 36, "bold": True, "color": ORANGE, "align": PP_ALIGN.CENTER})],
        count=False,
    )
    txt(
        s,
        I(0.5),
        I(5.65),
        I(4.5),
        I(1.0),
        [
            (
                "908 of 13,051 measured sites have a known kinase",
                {"size": 16, "align": PP_ALIGN.CENTER},
            )
        ],
    )
    chart(
        s,
        XL_CHART_TYPE.COLUMN_CLUSTERED,
        I(5.4),
        I(1.3),
        I(7.5),
        I(4.6),
        ["0", "1-5", "6-20", "21-50", "51-100", "over 100"],
        [("kinases", (5, 103, 94, 40, 31, 26))],
        [ORANGE],
        gap=40,
        title="The 299 ranked kinases by number of known substrate sites",
        font=14,
        point_colors=[ORANGE, ORANGE, MID, PALE, PALE, PALE],
    )
    txt(
        s,
        I(5.6),
        I(5.95),
        I(7.3),
        I(0.9),
        [
            (
                "Poor (5 or fewer): 108   Average (6-20): 94   Rich (over 20): 97",
                {"size": 15, "bold": True, "space": 2},
            ),
            ("Half the kinases have 10 or fewer known sites; CDK1 alone has 693", {"size": 15}),
        ],
    )
    done(s)

    # 4 measurement ------------------------------------------------------
    s = slide(
        prs,
        "Our data: measuring phosphorylation in liver tissue",
        (
            "Mass spectrometry is the instrument that produces the data. Think of it as a very precise scale that weighs fragments of proteins and tells us how much of each site is phosphorylated in a tissue sample. "
            "The data are the hepatocellular carcinoma measurements of the CoPheeMap study by Jiang et al. (2025), released on Zenodo by Z. Shi (2024): 165 tumor and 165 normal samples of a common and lethal liver cancer. "
            "The result is a table with one row per phosphosite and one column per sample; each cell says how much of that site is phosphorylated. "
            "The table is mostly empty: 63 percent of the cells are missing, because the instrument does not detect every site in every sample. "
            "The same cohort also has protein and RNA tables, which we use to check which kinases are present in the tissue; the missing values are why we filter sites, which comes up shortly."
        ),
    )
    import random

    rnd = random.Random(7)
    rows, cols, cw, x0, y0 = 9, 14, 0.42, 0.7, 1.75
    for r_ in range(rows):
        for c_ in range(cols):
            cell = s.shapes.add_shape(
                MSO_SHAPE.RECTANGLE, I(x0 + c_ * cw), I(y0 + r_ * cw), I(cw - 0.04), I(cw - 0.04)
            )
            cell.shadow.inherit = False
            cell.fill.solid()
            v = rnd.random()
            if v < 0.6:
                cell.fill.fore_color.rgb = WHITE
                cell.line.color.rgb = PALE
            else:
                cell.fill.fore_color.rgb = [LIGHT, TINT2, ORANGE][rnd.randrange(3)]
                cell.line.fill.background()
    txt(
        s,
        I(x0),
        I(1.3),
        I(3.0),
        I(0.4),
        [("tumor samples", {"size": 14, "bold": True})],
        count=False,
    )
    txt(
        s,
        I(x0 + 7 * cw),
        I(1.3),
        I(3.0),
        I(0.4),
        [("normal samples", {"size": 14, "bold": True})],
        count=False,
    )
    line(
        s, I(x0 + 7 * cw - 0.02), I(1.7), I(x0 + 7 * cw - 0.02), I(y0 + rows * cw), color=INK, w=1.5
    )
    txt(
        s,
        I(x0),
        I(y0 + rows * cw + 0.08),
        I(6.0),
        I(0.7),
        [
            (
                "Schematic. Row = one phosphosite, column = one sample, white = missing",
                {"size": 13, "color": GREY},
            )
        ],
        count=False,
    )
    stat(
        s,
        I(7.3),
        I(1.4),
        I(5.4),
        "330",
        "165 tumor and 165 normal samples",
    )
    txt(
        s,
        I(x0),
        I(6.2),
        I(6.4),
        I(0.5),
        [
            (
                "HCC data from the CoPheeMap study (Jiang et al., 2025)",
                {"size": 14, "bold": True, "space": 0},
            ),
            ("Zenodo release (Z. Shi, 2024)", {"size": 14, "bold": True}),
        ],
    )
    stat(s, I(7.3), I(2.95), I(5.4), "57,919", "phosphosites measured")
    stat(s, I(7.3), I(4.5), I(5.4), "63%", "of the table's cells are missing")
    pill(s, I(7.3), I(5.95), "Measured in tissue", ROLE["measured"])
    txt(
        s,
        I(7.3),
        I(6.45),
        I(5.7),
        I(0.4),
        [("also protein (11,175 genes) and RNA (17,733 genes)", {"size": 13, "color": GREY})],
        count=False,
    )
    done(s)

    # 8 data sources, color coded by role ----------------------------------
    s = slide(
        prs,
        "Our data: six sources, each with a job",
        (
            "Each color is a role. Orange is the tissue measurement: the hepatocellular carcinoma data of the CoPheeMap study, the only source that knows anything about this tissue and the only difference between our tumor and normal networks. "
            "Dark orange is the answer key: PhosphoSitePlus, a curated database of kinase-substrate pairs reported in published work, which we use to train and test the model and remove from the network so it cannot leak. "
            "The light orange card is sequence evidence: the Kinase Library tested each kinase on libraries of synthetic peptides, so it can score how well the short sequence around any site fits a kinase, like checking which key shape a lock takes, and it is independent of PhosphoSitePlus. "
            "The pale cards are prior network knowledge: STRING lists protein-protein interactions with a confidence score, MSigDB and PTMsigDB group proteins and sites into pathways and DEPOD lists which phosphatases remove the phosphate from which sites. "
            "UniProt, which is off the slide, gives the standard position numbering, so a site measured in the cohort can be matched to the same site in the databases."
        ),
    )
    legend = [
        ("Measured in tissue", ROLE["measured"]),
        ("Answer key", ROLE["key"]),
        ("Sequence evidence", ROLE["sequence"]),
        ("Prior network", ROLE["prior"]),
    ]
    for i, (lab, col) in enumerate(legend):
        pill(s, I(0.5 + i * 3.1), I(1.2), lab, col)
    cards_ = [
        (
            "CoPheeMap HCC data",
            "database",
            "measured",
            "165 tumor and 165 normal samples; Jiang et al. (2025), Zenodo release (Z. Shi, 2024)",
            "Used for: co-phosphorylation edges",
        ),
        (
            "PhosphoSitePlus",
            "book",
            "key",
            "Curated known pairs: 14,596 kinase-site pairs, 435 kinases",
            "Used for: training and test labels",
        ),
        (
            "Kinase Library",
            "fingerprint",
            "sequence",
            "Each kinase tested on synthetic peptides; scores sequence fit",
            "Used for: motif fit at every site",
        ),
        (
            "STRING",
            "network",
            "prior",
            "Protein-protein interactions, confidence above 700",
            "Used for: proteins that work together",
        ),
        (
            "MSigDB, PTMsigDB",
            "layers",
            "prior",
            "Pathway sets of proteins and of sites",
            "Used for: shared processes",
        ),
        (
            "DEPOD",
            "eraser",
            "prior",
            "Curated phosphatase-substrate pairs",
            "Used for: links for phosphate removal",
        ),
    ]
    for i, (h, ic, role, how, why) in enumerate(cards_):
        r_, c_ = divmod(i, 3)
        dark = role in ("measured", "key")
        card(
            s,
            I(0.5 + c_ * 4.15),
            I(1.85 + r_ * 2.45),
            I(3.9),
            I(2.2),
            h,
            [how, why],
            hsize=19,
            bsize=15,
            icon=ic,
            fill=ROLE[role],
            tcolor=WHITE if dark else INK,
            icon_fill=DARK if role == "measured" else ORANGE,
        )
    done(s)

    # 9 funnels ----------------------------------------------------------
    s = slide(
        prs,
        "From raw data to what we rank",
        (
            "Not everything measured can be used. For sites, we keep a row only if it is measured in at least 70 percent of the 330 samples; requiring it in tumor alone or in each group separately changes the count by at most 15 sites. "
            "We then place each site on the standard UniProt numbering using its surrounding sequence, which leaves 13,051 sites, and 908 of them have a known kinase. "
            "For kinases, PhosphoSitePlus names 435, and we rank the 299 that are actually observed in this cohort, as a protein or through one of their own sites, since the question is which kinases act in this tissue; all 435 are still used for training. "
            "We only rank measured sites, because only they have tumor and normal measurements of their own."
        ),
    )
    txt(
        s,
        I(0.5),
        I(1.2),
        I(6.0),
        I(0.5),
        [("Phosphosites", {"size": 20, "bold": True, "color": ORANGE})],
    )
    fs = [
        ("57,919", "rows measured"),
        ("13,132", "kept: measured in at least 70% of 330 samples"),
        ("13,051", "placed on UniProt positions"),
        ("908", "have a known kinase"),
    ]
    for i, (n, lab) in enumerate(fs):
        w = 5.9 - i * 1.15
        x = 0.5 + (5.9 - w) / 2
        b_ = s.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, I(x), I(1.8 + i * 1.05), I(w), I(0.85))
        b_.fill.solid()
        b_.fill.fore_color.rgb = ORANGE if i == 3 else LIGHT
        b_.line.fill.background()
        b_.shadow.inherit = False
        txt(
            s,
            I(x),
            I(1.8 + i * 1.05),
            I(w),
            I(0.85),
            [
                (
                    f"{n}  {lab}",
                    {
                        "size": 15,
                        "bold": i == 3,
                        "color": WHITE if i == 3 else INK,
                        "align": PP_ALIGN.CENTER,
                    },
                )
            ],
            anchor=MSO_ANCHOR.MIDDLE,
        )
    txt(
        s,
        I(6.9),
        I(1.2),
        I(6.0),
        I(0.5),
        [("Kinases", {"size": 20, "bold": True, "color": ORANGE})],
    )
    ks = [
        ("435", "named in PhosphoSitePlus (all used for training)"),
        ("299", "observed in this cohort: ranked"),
    ]
    for i, (n, lab) in enumerate(ks):
        w = 5.9 - i * 1.6
        x = 6.9 + (5.9 - w) / 2
        b_ = s.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, I(x), I(1.8 + i * 1.05), I(w), I(0.85))
        b_.fill.solid()
        b_.fill.fore_color.rgb = ORANGE if i == 1 else LIGHT
        b_.line.fill.background()
        b_.shadow.inherit = False
        txt(
            s,
            I(x),
            I(1.8 + i * 1.05),
            I(w),
            I(0.85),
            [
                (
                    f"{n}  {lab}",
                    {
                        "size": 15,
                        "bold": i == 1,
                        "color": WHITE if i == 1 else INK,
                        "align": PP_ALIGN.CENTER,
                    },
                )
            ],
            anchor=MSO_ANCHOR.MIDDLE,
        )
    txt(
        s,
        I(6.9),
        I(4.0),
        I(6.0),
        I(2.6),
        bul(
            [
                "Why 70%: other rules change it by 15 sites at most",
                "Why 299: only kinases seen in this tissue",
                "Why measured sites: only they have their own data",
            ],
            size=16,
        ),
    )
    txt(
        s,
        I(0.5),
        I(6.1),
        I(6.0),
        I(0.5),
        [("Bar widths are not to scale", {"size": 12, "color": GREY})],
        count=False,
    )
    done(s)

    # 9b graph diagram ---------------------------------------------------------
    s = slide(
        prs,
        "How our graph looks",
        (
            "Here is what we built. Every node is either a protein or a phosphosite, and kinases and phosphatases are proteins with a label. "
            "The edges keep the colors of the data they come from: grey edges are prior knowledge such as interactions and pathways, thin dark edges attach each site to its protein and orange edges are co-phosphorylation from our measurements. "
            "The dashed dark edges are the known kinase-site pairs from the answer key; they are taken out of the network before the model looks at it and used only as labels. "
            "The real graph has 32,523 nodes, about 2.1 million shared edges and about 1.7 million co-phosphorylation edges. "
            "We built it twice on exactly the same nodes, once with normal and once with tumor co-phosphorylation, so the only difference between the two is the tissue data."
        ),
    )
    P = {
        "A": (1.0, 1.7),
        "B": (1.0, 4.4),
        "K": (3.4, 5.0),
        "S1": (5.0, 1.6),
        "S2": (5.0, 3.6),
        "S3": (6.7, 2.6),
        "S4": (6.6, 4.7),
    }
    D = {"A": 0.85, "B": 0.85, "K": 0.85, "S1": 0.55, "S2": 0.55, "S3": 0.55, "S4": 0.55}

    def edge(a, b, color, w, dash=False):
        c = line(
            s,
            I(P[a][0] + D[a] / 2),
            I(P[a][1] + D[a] / 2),
            I(P[b][0] + D[b] / 2),
            I(P[b][1] + D[b] / 2),
            color=color,
            w=w,
        )
        if dash:
            c.line.dash_style = MSO_LINE.DASH

    for a, b in [("A", "B"), ("A", "K"), ("B", "K")]:
        edge(a, b, MID, 2.5)
    for a, b in [("A", "S1"), ("B", "S2"), ("K", "S4")]:
        edge(a, b, INK, 1.25)
    for a, b in [("S1", "S2"), ("S1", "S3"), ("S2", "S3"), ("S3", "S4")]:
        edge(a, b, ORANGE, 4)
    edge("K", "S2", DARK, 2.5, dash=True)
    for k, lab, col in [("A", "protein", MID), ("B", "protein", MID), ("K", "kinase", DARK)]:
        node(s, I(P[k][0]), I(P[k][1]), I(D[k]), col, lab, lsize=12)
    for k in ("S1", "S2", "S3", "S4"):
        node(s, I(P[k][0]), I(P[k][1]), I(D[k]), TINT2, "site", lsize=12, lcolor=INK)
    leg = [
        (ORANGE, False, 4, "Co-phosphorylation (measured): differs between graphs"),
        (MID, False, 2.5, "Interactions, pathways, phosphatases (prior network)"),
        (INK, False, 1.25, "Site on its protein"),
        (DARK, True, 2.5, "Known pair (answer key): removed, used as label"),
    ]
    for i, (col, dash, w, lab) in enumerate(leg):
        y = 1.45 + i * 0.62
        c = line(s, I(8.0), I(y + 0.2), I(8.8), I(y + 0.2), color=col, w=w)
        if dash:
            c.line.dash_style = MSO_LINE.DASH
        txt(s, I(9.0), I(y), I(4.0), I(0.5), [(lab, {"size": 14})])
    txt(
        s,
        I(8.0),
        I(4.15),
        I(5.0),
        I(1.5),
        [
            ("32,523 nodes", {"size": 20, "bold": True, "color": ORANGE, "space": 0}),
            ("22,445 sites, 10,078 proteins", {"size": 14, "space": 8}),
            ("2.1M shared + 1.7M co-phosphorylation edges per graph", {"size": 15, "bold": True}),
        ],
    )
    box(
        s,
        I(0.5),
        I(6.05),
        I(12.3),
        I(0.75),
        ["What we did: built it twice on one node set, with normal or tumor co-phosphorylation"],
        fill=LIGHT,
        edge=LIGHT,
        size=16,
    )
    done(s)

    # 10 network ---------------------------------------------------------
    s = slide(
        prs,
        "Co-phosphorylation: the tissue signal in the graph",
        (
            "This slide zooms in on the orange edges, the only part of the graph that comes from the tissue. "
            "The new ingredient is co-phosphorylation: two sites that rise and fall together across the samples, like two lights in a building that always go on and off together, probably share a controller. "
            "We compute that correlation for all 85 million pairs of measured sites, once over the normal samples and once over the tumor samples, and keep only the strongest 2 percent in each direction, the 98th percentile. "
            "That gives about 1.7 million edges per graph, and nearly every measured site keeps at least one; one step stricter, at the 99th percentile, about a thousand sites lose all of them. "
            "The two graphs share every other edge, so any difference in predictions comes from co-phosphorylation alone; only 13 percent of their co-phosphorylation edges are the same pair in both."
        ),
    )
    txt(
        s,
        I(0.5),
        I(1.25),
        I(5.2),
        I(4.0),
        [
            ("Normal graph", {"size": 19, "bold": True, "color": ORANGE, "space": 2}),
            ("correlations over the 165 normal samples", {"size": 15, "space": 12}),
            ("Tumor graph", {"size": 19, "bold": True, "color": ORANGE, "space": 2}),
            ("correlations over the 165 tumor samples", {"size": 15, "space": 12}),
            (
                "Co-phosphorylation: 1.7 million per graph",
                {"size": 19, "bold": True, "color": ORANGE, "space": 2},
            ),
            ("sites that rise and fall together", {"size": 15, "space": 12}),
            ("Why the 98th percentile", {"size": 19, "bold": True, "color": ORANGE, "space": 2}),
            ("at the 99th, about 1,000 sites lose every edge", {"size": 15}),
        ],
    )
    s.shapes.add_picture(str(FIG_COPHOS), I(5.85), I(1.2), width=I(7.1))
    box(
        s,
        I(0.5),
        I(5.55),
        I(12.4),
        I(0.95),
        ["The two graphs differ only in co-phosphorylation edges; 13.1% are shared"],
        fill=LIGHT,
        edge=LIGHT,
        size=17,
    )
    done(s)

    # 9c the problem: bias ------------------------------------------------------
    s = slide(
        prs,
        "The problem: the bias carries into the predictions",
        (
            "Now the problem this thesis is about. Because the answer key piles up on a few famous kinases, a model trained on it sees those kinases far more often and learns to predict them. "
            "We measured this in Experiment 1: a curated network and three liver versions of it, built from 18 tumor and 18 adjacent non-tumor samples, tested by hiding known pairs one at a time over 420 kinases. "
            "There, simply ranking kinases by how many known substrates they have, with no network and no model, reached a median rank of 25 against 74 for the best model, over the 6,894 trials that could be ranked. "
            "The network added a second bias: when we rewired the liver edges at random while every node kept its number of connections, 95.8 to 96.2 percent of the rankings stayed exactly the same, because they followed node degree and not the tissue data. "
            "Experiment 2, the rest of this talk, is built to reduce both biases."
        ),
    )
    txt(
        s,
        I(0.5),
        I(1.2),
        I(12.3),
        I(0.7),
        [
            (
                "Experiment 1: a curated network and three liver versions of it, built from 18 tumor and 18 adjacent non-tumor samples, tested by leave-one-out over 420 kinases",
                {"size": 16},
            )
        ],
    )
    probs = [
        (
            "book",
            "The answer key is skewed",
            "Known pairs pile up on a few famous kinases, so the model sees them most",
        ),
        (
            "sort",
            "Models learn fame",
            "Experiment 1: ranking kinases by known-substrate count alone beat every model, median rank 25 vs 74",
        ),
        (
            "shuffle",
            "Structure leaks in",
            "Experiment 1: random rewiring kept 95.8 to 96.2% of ranks; they followed node degree",
        ),
    ]
    for i, (ic, h, b) in enumerate(probs):
        card(s, I(0.5 + i * 4.15), I(2.05), I(3.9), I(2.2), h, b, icon=ic, hsize=19, bsize=17)
    box(
        s,
        I(0.5),
        I(4.6),
        I(12.3),
        I(1.3),
        ["The same famous kinases are predicted at every site,", "whatever the tissue data say"],
        fill=ORANGE,
        edge=ORANGE,
        size=22,
    )
    done(s)

    # 6 goal and RQs -----------------------------------------------------
    s = slide(
        prs,
        "Goal and research questions",
        (
            "The goal is to predict which kinase acts at each site in liver cancer while reducing that bias, so that the tumor and normal measurements carry weight in the answer. "
            "The first question is whether adding liver data to the network changes the predictions at all. "
            "The second is whether a change is real biology or a side effect of how the network is built. "
            "The third is practical: can the pipeline point to specific kinases and sites a lab could test, with the strength of each claim measured."
        ),
    )
    txt(
        s,
        I(0.6),
        I(1.3),
        I(12.1),
        I(0.8),
        [
            (
                "Goal: predict which kinase acts at each site in liver cancer, reducing the bias and giving weight to the tissue data",
                {"size": 19, "bold": True},
            )
        ],
    )
    rq = [
        (
            "RQ1",
            "Does it change?",
            "Does liver co-phosphorylation change which kinases are predicted?",
        ),
        (
            "RQ2",
            "Is the change real?",
            "Does it survive controls for network structure?",
        ),
        ("RQ3", "Is it useful?", "Can it nominate pairs a lab can test?"),
    ]
    for i, (g, h, b) in enumerate(rq):
        card(
            s,
            I(0.6 + i * 4.15),
            I(2.45),
            I(3.85),
            I(2.4),
            f"{g}: {h}",
            b,
            icon=g[-1],
            hsize=19,
            bsize=17,
        )
    done(s)

    # 7 whole project ----------------------------------------------------
    s = slide(
        prs,
        "Our methodology at a glance",
        (
            "Here is the whole pipeline before we go into each step. Measurements and curated databases go in, and we build two networks that are identical except for one kind of edge, learned from tumor or from normal samples. "
            "Each network is turned into coordinates and a model scores every kinase at every site. "
            "We then compare each kinase's ranking between the tumor and the normal network against 50 random networks. "
            "In short, a three-feature model ranks the hidden known pairs at a median of 25 of 299, and 23 kinases shift between tumor and normal more than any of the random networks, with one site where independent evidence agrees. "
            "The next slides take these steps one at a time."
        ),
    )
    steps = [
        ("Data", "330 samples + curated databases"),
        ("Network", "two graphs, 32,523 nodes"),
        ("Embedding", "coordinates per node"),
        ("Scoring", "rank 299 kinases per site"),
        ("Tumor vs normal", "against 50 random networks"),
        ("Results", "23 kinases, site cases"),
    ]
    for i, (h, b) in enumerate(steps):
        x = I(0.45 + i * 2.13)
        box(s, x, I(1.6), I(1.85), I(1.4), [h, b], fill=ORANGE if i in (0, 5) else LIGHT, size=17)
        badge(
            s,
            x + I(0.6),
            I(1.15),
            I(0.65),
            ["database", "network", "dots", "sort", "balance", "target"][i],
            fill=RGBColor(0x8E, 0x38, 0x0B) if i in (0, 5) else ORANGE,
        )
        if i < 5:
            arrow(s, x + I(1.87), I(2.3), x + I(2.11), I(2.3))
    card(
        s,
        I(0.5),
        I(3.25),
        I(12.3),
        I(2.5),
        "In three sentences",
        bul(
            [
                "Two matched networks of liver phosphosites: tumor and normal",
                "A three-feature model finds hidden known pairs at median rank 25 of 299",
                "23 kinases shift beyond 50 random networks; at SQSTM1 S272 the evidence agrees",
            ],
            size=19,
        ),
        hsize=20,
    )
    done(s)

    # 11 embedding -------------------------------------------------------
    s = slide(
        prs,
        "Embedding: turning the network into coordinates",
        (
            "A model cannot work on a network directly, so each node gets a list of 32 numbers, its coordinates. "
            "The analogy is a map of a school drawn only from who knows whom: friends who share many friends end up close together on the map, even if nobody measured distances. "
            "We use a spectral embedding, which reads those coordinates off the network's main patterns of connection. "
            "Two safeguards matter. First, the known kinase-site links are removed before the map is drawn, so the answer key is not hidden in the coordinates. "
            "Second, we fixed a defect that made the map depend on the random seed; embedding the same graph twice now leaves every kinase's median rank unchanged, and only one site of 13,051 shows any change at all."
        ),
    )
    pos = [
        (1.0, 2.0),
        (2.1, 1.6),
        (1.6, 3.0),
        (2.8, 2.7),
        (3.6, 1.9),
        (4.4, 3.2),
        (3.4, 4.0),
        (4.6, 4.3),
    ]
    edges = [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3), (3, 4), (3, 6), (4, 5), (5, 6), (5, 7), (6, 7)]
    cols_ = [ORANGE, ORANGE, ORANGE, MID, MID, TINT2, TINT2, TINT2]
    d = 0.45
    for a, b in edges:
        line(
            s,
            I(pos[a][0] + d / 2),
            I(pos[a][1] + d / 2),
            I(pos[b][0] + d / 2),
            I(pos[b][1] + d / 2),
            color=MID,
            w=1.5,
        )
    for (x, y), c in zip(pos, cols_):
        node(s, I(x), I(y), I(d), c)
    txt(
        s,
        I(0.8),
        I(4.95),
        I(4.6),
        I(0.5),
        [
            (
                "Network: who is connected to whom",
                {"size": 15, "bold": True, "align": PP_ALIGN.CENTER},
            )
        ],
    )
    arrow(s, I(5.5), I(3.1), I(6.6), I(3.1))
    txt(
        s,
        I(5.3),
        I(2.45),
        I(1.6),
        I(0.6),
        [("spectral", {"size": 14, "align": PP_ALIGN.CENTER})],
        count=False,
    )
    ax = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, I(7.0), I(1.5), I(3.4), I(3.3))
    ax.fill.background()
    ax.line.color.rgb = PALE
    ax.shadow.inherit = False
    emb = [
        (7.3, 1.8),
        (7.7, 1.9),
        (7.5, 2.3),
        (8.6, 3.0),
        (8.9, 2.6),
        (9.6, 3.9),
        (9.3, 4.1),
        (9.8, 4.2),
    ]
    for (x, y), c in zip(emb, cols_):
        node(s, I(x), I(y), I(0.38), c)
    txt(
        s,
        I(6.9),
        I(4.95),
        I(3.7),
        I(0.5),
        [
            (
                "Map: close = similar neighborhoods",
                {"size": 15, "bold": True, "align": PP_ALIGN.CENTER},
            )
        ],
    )
    txt(
        s,
        I(10.7),
        I(1.45),
        I(2.4),
        I(4.2),
        [
            ("32", {"size": 40, "bold": True, "color": ORANGE, "space": 0}),
            ("numbers per node", {"size": 15, "space": 14}),
            ("0 of 299", {"size": 30, "bold": True, "color": ORANGE, "space": 0}),
            ("kinases change median rank when the same graph is embedded twice", {"size": 15}),
        ],
    )
    box(
        s,
        I(0.8),
        I(5.7),
        I(11.8),
        I(0.8),
        [
            "Known kinase-site links are removed before embedding, so the map cannot contain the answer"
        ],
        fill=LIGHT,
        edge=LIGHT,
        size=17,
    )
    done(s)

    # 12 scoring ---------------------------------------------------------
    s = slide(
        prs,
        "Scoring a kinase at a site",
        (
            "To score one kinase at one site we use only two pieces of evidence about the pair, plus a flag. "
            "The first is network closeness: how close the kinase and the site sit on the map, measured as the cosine similarity of their coordinates. "
            "The second is motif fit from the Kinase Library: each kinase prefers a particular short sequence around the site, like a key that fits some locks better than others, and the percentile says how well this site fits this kinase. "
            "The flag marks pairs with no motif score, and a logistic regression, a weighted sum turned into a probability, combines them; it learns its weights from the known pairs, and closeness and motif fit both count positively. "
            "The weights shown are for the healthy graph, and the cancer graph's are nearly identical. Every kinase gets a score at the site, and we sort them into a ranking from 1 to 299."
        ),
    )
    box(
        s,
        I(0.5),
        I(2.2),
        I(2.3),
        I(1.3),
        ["Kinase at a site", "e.g. CDKL5 at SQSTM1 S272"],
        fill=LIGHT,
        size=18,
    )
    feats = [
        ("Network closeness", "cosine of coordinates, weight +0.35"),
        ("Motif fit", "Kinase Library percentile, weight +0.67"),
        ("No motif score", "flag, weight -1.41"),
    ]
    for i, (h, b) in enumerate(feats):
        box(s, I(3.4), I(1.35 + i * 1.2), I(3.6), I(1.0), [h, b], size=17)
        arrow(s, I(2.82), I(2.85), I(3.38), I(1.85 + i * 1.2))
        arrow(s, I(7.02), I(1.85 + i * 1.2), I(7.68), I(2.85))
    box(
        s,
        I(7.7),
        I(2.2),
        I(2.3),
        I(1.3),
        ["Logistic regression", "learned from known pairs"],
        fill=ORANGE,
        edge=ORANGE,
        size=17,
    )
    arrow(s, I(10.02), I(2.85), I(10.5), I(2.85))
    box(s, I(10.5), I(2.2), I(2.4), I(1.3), ["Rank 1 to 299", "at this site"], fill=LIGHT, size=17)
    txt(
        s,
        I(0.5),
        I(5.15),
        I(12.4),
        I(1.5),
        bul(
            [
                "Only pair evidence: nothing that scores a kinase the same at every site",
            ],
            size=18,
        ),
    )
    done(s)

    # 13 why pair-only ---------------------------------------------------
    s = slide(
        prs,
        "Removing the fame bias: pair-only features",
        (
            "Our first models also gave the classifier each kinase's own coordinates, and they looked reasonable on paper. "
            "When we split the score into parts, the part that depends only on the kinase explained 99.3 percent of the variation between kinases at a site, on a 500-site sample of the cancer graph, and the pair part only 0.4 percent. "
            "In plain terms the model ranked kinases by fame, like a restaurant guide that puts the same famous places first whatever you ordered. "
            "As a result the same few kinases topped every site: in the cancer graph only 27 of 299 kinases ever reached a top 10 with the first model. "
            "Keeping only the pair features fixed this: 261 kinases reach some site's top 10, and known pairs rank better, at a median of 25 instead of 63."
        ),
    )
    chart(
        s,
        XL_CHART_TYPE.BAR_STACKED,
        I(0.4),
        I(1.3),
        I(5.6),
        I(2.2),
        ["score variance"],
        [("kinase only", (99.3,)), ("pair (cosine, motif)", (0.4,)), ("covariance", (0.3,))],
        [MID, ORANGE, PALE],
        labels=False,
        legend=True,
        gap=30,
        vmax=100,
        vmin=0,
        overlap=100,
        font=13,
        title="Within-site score variance, motif-augmented model (%)",
    )
    txt(
        s,
        I(0.5),
        I(3.55),
        I(5.5),
        I(1.6),
        [
            ("99.3%", {"size": 40, "bold": True, "color": MID, "space": 0}),
            ("of the ranking at a site came from the kinase alone", {"size": 16}),
            ("on a 500-site sample of the cancer graph", {"size": 14}),
        ],
    )
    labels3 = ["Embedding", "Motif", "Pair-only"]
    chart(
        s,
        XL_CHART_TYPE.COLUMN_CLUSTERED,
        I(6.3),
        I(1.3),
        I(3.4),
        I(4.55),
        labels3,
        [("kinases", (27, 90, 261))],
        [ORANGE],
        gap=50,
        point_colors=[MID, MID, ORANGE],
        title="Kinases in any top 10 (of 299)",
        font=13,
        vmax=300,
    )
    chart(
        s,
        XL_CHART_TYPE.COLUMN_CLUSTERED,
        I(9.75),
        I(1.3),
        I(3.3),
        I(4.55),
        labels3,
        [("rank", (63, 32, 25))],
        [ORANGE],
        gap=50,
        point_colors=[MID, MID, ORANGE],
        title="Known-pair median rank (lower is better)",
        font=13,
        vmax=70,
    )
    txt(
        s,
        I(0.5),
        I(5.4),
        I(5.5),
        I(1.2),
        [
            (
                "Cancer graph, 13,051 sites, 1,407 known pairs. Models: embedding-feature, motif-augmented, pair-only (final)",
                {"size": 13, "color": GREY},
            )
        ],
        count=False,
    )
    box(
        s,
        I(0.5),
        I(6.05),
        I(12.4),
        I(0.65),
        ["Dropping the kinase-only features made rankings depend on the site"],
        fill=ORANGE,
        edge=ORANGE,
        size=17,
    )
    done(s)

    # 14 evaluation ------------------------------------------------------
    s = slide(
        prs,
        "How we evaluate: hide known pairs, then find them",
        (
            "To test the model fairly we hide some of the answers. We take the 1,407 known kinase-site pairs at measured sites and split them into five groups; each group in turn is hidden from training and the model is retrained on the rest; then we see where the hidden kinase lands among the 299 at its site. "
            "The median rank is the middle of those ranks: 25 means half the hidden pairs are in the top 25. "
            "Top 10 and top 20 are the share of hidden pairs ranked within the first 10 or 20, which is what a biologist would actually read. "
            "Mean reciprocal rank averages one over the rank, so rank 1 counts 1, rank 2 counts a half and rank 100 almost nothing; it rewards getting the answer near the very top. "
            "A random ordering would score a median of 150, 3.3 percent in the top 10, 6.7 percent in the top 20 and a mean reciprocal rank of 0.021."
        ),
    )
    for k in range(5):
        b_ = s.shapes.add_shape(
            MSO_SHAPE.ROUNDED_RECTANGLE, I(0.5 + k * 1.2), I(1.45), I(1.1), I(0.75)
        )
        b_.fill.solid()
        b_.fill.fore_color.rgb = ORANGE if k == 2 else LIGHT
        b_.line.fill.background()
        b_.shadow.inherit = False
        txt(
            s,
            I(0.5 + k * 1.2),
            I(1.45),
            I(1.1),
            I(0.75),
            [
                (
                    "hidden" if k == 2 else "train",
                    {
                        "size": 14,
                        "bold": k == 2,
                        "color": WHITE if k == 2 else INK,
                        "align": PP_ALIGN.CENTER,
                    },
                )
            ],
            anchor=MSO_ANCHOR.MIDDLE,
            count=False,
        )
    txt(
        s,
        I(0.5),
        I(2.3),
        I(6.0),
        I(0.8),
        [("1,407 known pairs in 5 groups; each group hidden once", {"size": 16})],
    )
    txt(
        s,
        I(0.5),
        I(3.05),
        I(6.0),
        I(0.5),
        [("Example: ranking at NPM1 S70, cancer graph", {"size": 15, "bold": True})],
    )
    for k, name in enumerate(["CDK2", "CDK1", "CDK6", "MTOR", "CDK18"]):
        y = 3.55 + k * 0.5
        b_ = s.shapes.add_shape(MSO_SHAPE.RECTANGLE, I(0.5), I(y), I(4.2), I(0.42))
        b_.fill.solid()
        b_.fill.fore_color.rgb = LIGHT if k < 2 else WHITE
        b_.line.color.rgb = PALE
        b_.shadow.inherit = False
        txt(
            s,
            I(0.6),
            I(y),
            I(4.0),
            I(0.42),
            [
                (
                    f"{k + 1}   {name}" + ("   known kinase" if k < 2 else ""),
                    {"size": 15, "bold": k < 2},
                )
            ],
            anchor=MSO_ANCHOR.MIDDLE,
            count=False,
        )
    txt(
        s,
        I(0.6),
        I(6.05),
        I(4.0),
        I(0.4),
        [("... down to rank 299", {"size": 14, "color": GREY})],
        count=False,
    )
    mets = [
        ("Median rank", "middle rank of the hidden pairs", "random: 150"),
        ("Top 10 / top 20", "share ranked in the first 10 or 20", "random: 3.3% / 6.7%"),
        ("Mean reciprocal rank", "average of 1 / rank", "random: 0.021"),
    ]
    for i, (h, a, b) in enumerate(mets):
        card(s, I(6.9), I(1.4 + i * 1.75), I(6.0), I(1.55), h, [a, b], hsize=18, bsize=15)
    done(s)

    # 16 tumor vs normal -------------------------------------------------
    s = slide(
        prs,
        "Tumor vs normal: is a shift bigger than chance?",
        (
            "Now the main question: does a kinase move between the normal and the tumor network? At each site we subtract its normal rank from its tumor rank; a negative shift means it moved up in tumor. "
            "For example CDKL5 at SQSTM1 S272 is fifth in the normal graph and third in the tumor graph, a shift of minus 2; over all 13,051 sites its median shift is minus 5. "
            "To know whether a shift is bigger than chance, we build 50 fake tumor networks by randomly rewiring the tumor co-phosphorylation edges while every site keeps the same number of edges, like shuffling who is friends with whom while everyone keeps the same number of friends. "
            "A kinase is a candidate only if its real shift beats all 50 fakes and a significance test against them survives Holm correction for testing 299 kinases. "
            "As a sanity check, embedding the same normal graph twice leaves every kinase's median shift at zero, while between the real tumor and normal graphs the absolute rank change of a kinase at a site has a median of 12, taken over every kinase at every site."
        ),
    )
    box(
        s,
        I(0.5),
        I(1.45),
        I(3.6),
        I(1.1),
        ["CDKL5 at SQSTM1 S272", "normal 5, tumor 3"],
        fill=LIGHT,
        size=16,
    )
    box(
        s,
        I(0.5),
        I(2.95),
        I(3.6),
        I(1.1),
        ["Shift = tumor - normal = -2", "negative = up in tumor"],
        fill=LIGHT,
        size=16,
    )
    box(
        s,
        I(0.5),
        I(4.45),
        I(3.6),
        I(1.1),
        ["Median over 13,051 sites", "CDKL5: -5"],
        fill=ORANGE,
        edge=ORANGE,
        size=16,
    )
    arrow(s, I(2.3), I(2.57), I(2.3), I(2.93))
    arrow(s, I(2.3), I(4.07), I(2.3), I(4.43))
    for k in range(50):
        r_, c_ = divmod(k, 10)
        node(s, I(4.7 + c_ * 0.42), I(1.6 + r_ * 0.42), I(0.3), MID)
    txt(
        s,
        I(4.6),
        I(3.8),
        I(4.4),
        I(1.0),
        [
            (
                "50 random tumor networks, same edge counts",
                {"size": 15, "align": PP_ALIGN.CENTER},
            )
        ],
    )
    card(
        s,
        I(9.3),
        I(1.45),
        I(3.6),
        I(2.85),
        "Candidate rule",
        ["Beats all 50 random networks", "and passes a Holm-corrected z test"],
        hsize=18,
        bsize=15,
        icon="balance",
    )
    txt(
        s,
        I(4.6),
        I(4.95),
        I(8.3),
        I(1.6),
        [
            (
                "Seed control: 0 of 299 kinases move",
                {"size": 16, "bold": True, "space": 6},
            ),
            (
                "Tumor vs normal: a kinase's rank at a site changes by a median of 12, over all kinase-site pairs",
                {"size": 16},
            ),
        ],
    )
    done(s)

    # 15 performance -----------------------------------------------------
    s = slide(
        prs,
        "Prediction performance on hidden pairs",
        (
            "Here are the hidden-pair results. The final pair-only model puts the hidden kinase at a median rank of 24 in the healthy graph and 25 in the cancer graph, against 150 for a random order; about a quarter of hidden pairs land in the top 10 and 44.6 percent in the top 20. "
            "These are the same values the model gets on pairs it trained on, so the model is not memorizing the answer key: the known pairs never enter the map, and the model has only three weights. "
            "On the right is the same result by kinase group. Rich kinases are found best, at a median of 22 to 23; average kinases at 44 to 52; and the 23 hidden pairs of poorly studied kinases at 102 and 69. "
            "The streetlight effect is therefore smaller but still present: the hidden pairs of poorly studied kinases rank well above random and well below those of rich kinases."
        ),
    )
    ch = chart(
        s,
        XL_CHART_TYPE.COLUMN_CLUSTERED,
        I(0.4),
        I(1.25),
        I(6.6),
        I(4.6),
        ["Embedding-feature", "Motif-augmented", "Pair-only (final)", "Random order"],
        [("healthy", (68, 29, 24, 150)), ("cancer", (62, 32, 25, 150))],
        [MID, ORANGE],
        legend=True,
        gap=60,
        overlap=-10,
        title="Median rank of hidden pairs (lower is better)",
        vmax=170,
        vmin=0,
        font=13,
    )
    chart(
        s,
        XL_CHART_TYPE.COLUMN_CLUSTERED,
        I(7.2),
        I(1.25),
        I(5.8),
        I(4.6),
        ["Poor (23 pairs)", "Average (119)", "Rich (1,265)"],
        [("healthy", (102, 44, 22)), ("cancer", (69, 52, 23))],
        [MID, ORANGE],
        legend=True,
        gap=60,
        overlap=-10,
        title="Pair-only model by kinase group",
        vmax=170,
        vmin=0,
        font=13,
    )
    txt(
        s,
        I(0.5),
        I(6.0),
        I(12.4),
        I(0.9),
        [
            (
                "Pair-only, hidden: 26.9% / 24.3% in the top 10 (random 3.3%); same median as on training pairs",
                {"size": 16, "bold": True},
            )
        ],
    )
    done(s)

    # 17 candidates ------------------------------------------------------
    cand = [
        ("GAK", -9),
        ("MAP3K3", 9),
        ("CDK16", 8),
        ("TNIK", -9),
        ("FLT1", 7),
        ("AAK1", -6),
        ("FAM20C", -5),
        ("CSF1R", 17),
        ("PRKACB", 7),
        ("MAP4K5", 6),
        ("AXL", 5),
        ("CSK", 5),
        ("ROCK1", -4),
        ("RIPK2", -3),
        ("EIF2AK2", 3),
        ("PIK3C2A", 11),
        ("MAP3K11", -6),
        ("FGR", 6),
        ("CDKL5", -5),
        ("HCK", 5),
        ("PDK4", 4),
        ("MAP3K1", -3),
        ("DAPK3", 2),
    ]
    s = slide(
        prs,
        "Result: 23 kinases shift beyond chance",
        (
            "Twenty-three of the 299 kinases pass the rule. The chart shows each one's median shift; orange bars moved up in tumor, which is 9 of them, and grey bars moved down, 14 of them. "
            "They are listed by margin, how far the real shift beats the strongest of the 50 fake networks, and those margins are small, 1 to 5 ranks. "
            "These are small, consistent shifts spread over the 13,051 sites. "
            "On the right, the candidates come from every annotation group, 8 poor, 10 average and 5 rich, so poorly studied kinases are not left out. "
            "The list also depends on the model: the two designs that kept each kinase's own coordinates as a feature gave 60 and 5 candidates with almost no overlap, so a list like this should be reported with the model that made it."
        ),
    )
    ch = chart(
        s,
        XL_CHART_TYPE.BAR_CLUSTERED,
        I(0.3),
        I(1.15),
        I(7.4),
        I(5.6),
        [c for c, _ in cand],
        [("median shift", tuple(v for _, v in cand))],
        [MID],
        gap=35,
        reverse=True,
        vmin=-15,
        vmax=20,
        font=12,
        point_colors=[ORANGE if v < 0 else MID for _, v in cand],
        title="Median shift in rank, tumor minus normal (negative = up in tumor)",
        label_pos=XL_LABEL_POSITION.OUTSIDE_END,
    )
    # label every one of the 23 categories: tick-label frequency 1, never automatic skipping
    cat_ax = ch._chartSpace.find(".//" + qn("c:catAx"))
    nmll = cat_ax.find(qn("c:noMultiLvlLbl"))
    for tag in ("c:tickLblSkip", "c:tickMarkSkip"):
        el = cat_ax.makeelement(qn(tag), {"val": "1"})
        if nmll is not None:
            nmll.addprevious(el)
        else:
            cat_ax.append(el)
    chart(
        s,
        XL_CHART_TYPE.COLUMN_CLUSTERED,
        I(7.9),
        I(1.15),
        I(5.1),
        I(3.5),
        ["Poor", "Average", "Rich"],
        [("share", (7.4, 10.6, 5.2))],
        [ORANGE],
        gap=60,
        fmt='0.0"%"',
        title="Share of each group that is a candidate",
        vmax=14,
        font=13,
    )
    txt(
        s,
        I(8.0),
        I(4.7),
        I(5.0),
        I(2.2),
        bul(
            [
                "8 of 108 poor, 10 of 94 average, 5 of 97 rich",
                "Margins over the strongest random network: 1 to 5 ranks",
                "9 move up in tumor, 14 down",
            ],
            size=16,
        ),
    )
    done(s)

    # 18 case studies ----------------------------------------------------
    s = slide(
        prs,
        "Case studies: known kinases found at their sites",
        (
            "These are focus sites selected for this thesis, and the plot shows each known kinase's rank at its site in the normal graph, open circles, and the tumor graph, filled, on a log scale. "
            "At NPM1 S70 the known kinases CDK2 and CDK1 rank first and second of 299 in the tumor graph, and at MCM2 S139 the known kinase CSNK2A1 ranks second; the embedding-feature model had them at 17, 18 and 45. "
            "The clearest case is CDKL5 at SQSTM1 S272, where SQSTM1 is the protein p62, which is necessary and sufficient for liver tumor induction in mice, and this site rises 1.58 log2 units in tumor; CDKL5, one of the 23 candidates, ranks third there in tumor, up from fifth in normal. "
            "Independently, RokaiXplorer, a tool that infers a kinase's activity from how its known sites change, gives CDKL5 the highest activity of any kinase, +0.448 at a z score of 24.15, and a 2024 study reports that CDKL5 phosphorylates p62 at T269 and S272. "
            "CDK2 and CDK1 have larger z scores, on backup slide 30, because the z score is the mean of a kinase's substrate z values times the square root of their number, so it grows with the number of substrate sites. "
            "One caution: the activity score and the site's own rise share two of the same five sites, so they are not fully independent."
        ),
    )
    s.shapes.add_picture(io.BytesIO(REF["dotplot"]), I(0.35), I(1.4), width=I(6.45))
    txt(
        s,
        I(0.45),
        I(5.0),
        I(6.3),
        I(0.8),
        [
            (
                "Focus sites selected for this thesis. Rank of each known kinase at its site, normal and tumor graph (log scale). Grey labels: known pairs the model ranks poorly.",
                {"size": 12, "color": GREY},
            )
        ],
        count=False,
    )
    card(
        s,
        I(6.95),
        I(1.35),
        I(6.0),
        I(2.35),
        "CDKL5 at SQSTM1 S272 (p62)",
        [
            "Site up 1.58 log2 units in tumor; CDKL5 ranks 3 (normal: 5)",
            "Highest RokaiXplorer activity of any kinase at two or more substrates, +0.448 (z = 24.15)",
            "Literature: CDKL5 phosphorylates p62 at T269 and S272",
        ],
        icon="1",
        hsize=18,
        bsize=15,
    )
    card(
        s,
        I(6.95),
        I(4.0),
        I(6.0),
        I(1.95),
        "CDK2, CDK1 and CSNK2A1",
        [
            "CDK2 and CDK1: the two largest RokaiXplorer z scores, 64.05 and 63.94, both up in tumor",
            "Embedding-feature model: CDK2, CDK1 and CSNK2A1 at 17, 18 and 45",
        ],
        icon="2",
        hsize=18,
        bsize=15,
    )
    done(s)

    # 19 what did not work -----------------------------------------------
    s = slide(
        prs,
        "What did not work, and what it taught us",
        (
            "The final design is the result of several approaches that failed their tests. "
            "In Experiment 1 the liver networks looked better than the curated one, but randomly rewired networks reproduced 95.8 to 96.2 percent of the rankings exactly, and the ranking turned out to be node degree, how many connections a node has. "
            "In Experiment 2 the first models ranked kinases by fame, as we saw. "
            "Residual2Vec, an embedding designed to remove degree bias, failed its seed control in both forms: rerunning the stochastic form on the same graph moved a kinase's median rank by 65 ranks, against 80 between the healthy and the cancer graph, and the matrix factorization form still moved it by 42. "
            "Adding pathway nodes made rankings less site-specific than linking pathway members directly, so the pathway cliques were kept."
        ),
    )
    fails = [
        (
            "Experiment 1 networks",
            "Random rewiring kept 95.8 to 96.2% of ranks: the ranking was node degree",
        ),
        ("Kinase-only features", "Only 27 of 299 kinases ever reached a top 10"),
        (
            "Residual2Vec embedding",
            "Rerun on the same graph: median ranks move 65, against 80 for healthy vs cancer; 42 in the matrix factorization form",
        ),
        (
            "Pathway nodes",
            "Adding pathway nodes made rankings less site-specific than linking pathway members directly",
        ),
    ]
    for i, (h, b) in enumerate(fails):
        r_, c_ = divmod(i, 2)
        card(
            s,
            I(0.5 + c_ * 6.3),
            I(1.4 + r_ * 1.95),
            I(6.0),
            I(1.7),
            h,
            b,
            icon=["shuffle", "sort", "dots", "network"][i],
            hsize=19,
            bsize=15,
        )
    box(
        s,
        I(0.5),
        I(5.45),
        I(12.3),
        I(0.75),
        ["Each apparent gain was tested against a control that could reproduce it"],
        fill=ORANGE,
        edge=ORANGE,
        size=18,
    )
    done(s)

    # 20 limitations and future ------------------------------------------
    s = slide(
        prs,
        "Limitations and future work",
        (
            "The thesis lists seven limitations in the order of how much they constrain, and the first five are on the slide. "
            "The candidate margins are 1 to 5 ranks over the strongest of fifty random networks, and more random networks could only remove candidates. "
            "We hid single pairs while the other known kinases of the same site stayed in training, and every result rests on one embedding because Residual2Vec failed its seed control. "
            "The other two are that the correspondence between the normal and the tumor samples is not documented and that all the data come from one study, so nothing is replicated in a second cohort yet. "
            "The future work follows from these: rerun Experiment 1 on the repaired pipeline, hide whole sites and whole kinases, find a stable second embedding and test the top pairs in the laboratory."
        ),
    )
    card(
        s,
        I(0.5),
        I(1.4),
        I(6.0),
        I(3.6),
        "Limitations",
        bul(
            [
                "Small effects: margins of 1 to 5 ranks",
                "Held out by pair, not by site or kinase",
                "One embedding carries every result",
                "No motif matrix for 56 of 299 kinases",
                "No site change is protein-corrected",
            ],
            size=19,
        ),
        hsize=20,
        icon="ruler",
    )
    card(
        s,
        I(6.85),
        I(1.4),
        I(6.0),
        I(3.6),
        "Future work",
        bul(
            [
                "Rerun Experiment 1 on the repaired pipeline",
                "Hide whole sites and whole kinases",
                "A stable second embedding",
                "Lab tests: CDKL5 at SQSTM1 S272, CDK2 and CDK1 at NPM1 S70",
            ],
            size=19,
        ),
        hsize=20,
        icon="target",
    )
    done(s)

    # 21 contributions ---------------------------------------------------
    s = slide(
        prs,
        "Contributions",
        (
            "To close, four contributions. First, a tumor and a normal graph built at cohort scale on one shared node set, so that the only difference between them is co-phosphorylation. "
            "Second, a diagnosis and repair of a defect in the spectral embedding that had placed node degree into the coordinates; after the repair, embedding the same graph twice gives the same ranks. "
            "Third, a validation framework of random rewiring, a seed control, a popularity baseline and a score decomposition, which led to a pair-only model whose rankings are site-specific and that finds hidden known pairs at a median rank of 25 of 299. "
            "Fourth, 23 candidate kinases and the CDKL5 case at SQSTM1 S272, with their weaknesses measured. "
            "Thank you; I am happy to take questions."
        ),
    )
    contrib = [
        (
            "Matched graphs",
            "Tumor and normal graphs on one node set: 32,523 nodes from 330 samples",
        ),
        (
            "Diagnosis and repair",
            "Showed that early rankings followed network structure, not the tissue, and fixed it",
        ),
        (
            "Validation framework",
            "Controls that led to a site-specific model: hidden known pairs at median rank 25 of 299",
        ),
        (
            "Candidates for the lab",
            "23 kinases and CDKL5 at SQSTM1 S272, with their weaknesses measured",
        ),
    ]
    for i, (h, b) in enumerate(contrib):
        card(
            s, I(0.5), I(1.3 + i * 1.33), I(8.2), I(1.18), h, b, icon=str(i + 1), hsize=18, bsize=15
        )
    box(
        s,
        I(9.1),
        I(2.3),
        I(3.8),
        I(3.0),
        ["Questions?", "Thank you"],
        fill=ORANGE,
        edge=ORANGE,
        size=36,
    )
    done(s)

    # ============================== BACKUP ==============================
    s = slide(
        prs,
        "Backup: metric definitions",
        (
            "Backup slide for questions about the metrics. Rank is the position of the known kinase among the 299 ranked kinases at its site, 1 being best, with no other kinase removed. "
            "The shift is the tumor rank minus the normal rank at the same site, summarized per kinase by the median over 13,051 sites. "
            "Margin is the real absolute median shift minus the largest absolute shift over the 50 random networks; it is an upper bound, since more random networks can only raise that maximum."
        ),
        backup=True,
    )
    _table(
        s,
        I(0.5),
        I(1.35),
        I(12.3),
        [
            ["Metric", "Definition", "Random order"],
            [
                "Rank",
                "Position of the known kinase among 299 at its site (1 = best)",
                "uniform 1 to 299",
            ],
            ["Median rank", "Middle of the ranks of all evaluated pairs", "150"],
            [
                "Top 10 / top 20",
                "Share of pairs ranked at 10 or better / 20 or better",
                "3.3% / 6.7%",
            ],
            ["Mean reciprocal rank", "Average of 1 / rank", "0.021"],
            [
                "Shift d",
                "Tumor rank minus normal rank at the same site; negative = up in tumor",
                "",
            ],
            ["Median shift", "Median of d over the 13,051 measured sites", ""],
            ["Margin", "|real median shift| minus the largest |null median shift| of 50", ""],
            ["Sites improved", "Share of sites with d below 0", ""],
        ],
        col_w=[2.4, 7.4, 2.5],
        size=15,
        row_h=0.55,
    )
    s._words = 0
    done(s)

    s = slide(
        prs,
        "Backup: the null model and the candidate rule",
        (
            "The null rewires only the tumor co-phosphorylation edges, positive and negative separately, by degree-preserving double edge swaps, one swap per edge on average, with seeds 1 to 50; the normal graph is untouched. "
            "Each rewired graph goes through the whole pipeline: embedding, training, scoring and ranking. "
            "Of 299 kinases, 32 beat every null; 3 of those have a degenerate null, all 50 values equal, and are held out of the z test; 6 fail Holm; 23 are candidates. Margins are upper bounds at fifty nulls, since a maximum over more draws can only rise."
        ),
        backup=True,
    )
    txt(
        s,
        I(0.5),
        I(1.35),
        I(6.2),
        I(5.0),
        bul(
            [
                "Rewire tumor co-phosphorylation edges 50 times; every site keeps its degree",
                "Full pipeline per rewiring: embed, train, score, rank",
                "Candidate: beats all 50 and one-sided z test, Holm p below 0.05",
                "Degenerate nulls (all 50 equal) held out of the z test",
            ],
            size=17,
        ),
    )
    chart(
        s,
        XL_CHART_TYPE.BAR_CLUSTERED,
        I(7.0),
        I(1.3),
        I(6.0),
        I(4.0),
        ["Beat all 50 nulls", "Degenerate null", "Fail Holm", "Candidates"],
        [("kinases", (32, 3, 6, 23))],
        [ORANGE],
        gap=50,
        reverse=True,
        point_colors=[MID, PALE, PALE, ORANGE],
        title="Pair-only model, 299 kinases",
        font=14,
        vmax=40,
    )
    txt(
        s,
        I(7.1),
        I(5.4),
        I(5.9),
        I(1.2),
        [("Median |shift| 3 ranks; median null maximum 12 ranks", {"size": 15})],
    )
    done(s)

    s = slide(
        prs,
        "Backup: the 23 candidates",
        (
            "The full candidate table, ordered by margin and then by the size of the shift, as Table 5.7 of the thesis. "
            "A negative median shift means the kinase ranks better in tumor. Holm is the Holm-adjusted p of the z test, and 0.000 means below 0.0005. Margins run from 1 to 5 ranks; 9 candidates gain in tumor and 14 lose."
        ),
        backup=True,
    )
    rowsA = [["Kinase", "Shift", "Improved", "Margin", "Holm", "Group"]]
    full = [
        ("GAK", "-9", "60.3%", "5", "0.000", "poor"),
        ("MAP3K3", "+9", "36.3%", "5", "0.000", "average"),
        ("CDK16", "+8", "33.5%", "5", "0.000", "poor"),
        ("TNIK", "-9", "57.0%", "4", "0.000", "poor"),
        ("FLT1", "+7", "35.2%", "4", "0.000", "average"),
        ("AAK1", "-6", "58.5%", "4", "0.000", "poor"),
        ("FAM20C", "-5", "59.1%", "4", "0.000", "average"),
        ("CSF1R", "+17", "39.9%", "3", "0.000", "poor"),
        ("PRKACB", "+7", "35.8%", "3", "0.044", "average"),
        ("MAP4K5", "+6", "34.4%", "3", "0.000", "poor"),
        ("AXL", "+5", "37.3%", "3", "0.000", "average"),
        ("CSK", "+5", "41.0%", "2", "0.000", "average"),
        ("ROCK1", "-4", "56.4%", "2", "0.000", "rich"),
        ("RIPK2", "-3", "55.8%", "2", "0.000", "average"),
        ("EIF2AK2", "+3", "35.7%", "2", "0.000", "rich"),
        ("PIK3C2A", "+11", "40.4%", "1", "0.027", "poor"),
        ("MAP3K11", "-6", "57.4%", "1", "0.000", "average"),
        ("FGR", "+6", "36.9%", "1", "0.001", "average"),
        ("CDKL5", "-5", "56.0%", "1", "0.000", "rich"),
        ("HCK", "+5", "37.1%", "1", "0.000", "rich"),
        ("PDK4", "+4", "36.4%", "1", "0.000", "poor"),
        ("MAP3K1", "-3", "55.8%", "1", "0.038", "average"),
        ("DAPK3", "+2", "39.3%", "1", "0.000", "rich"),
    ]
    _table(s, I(0.4), I(1.2), I(6.2), rowsA + [list(r) for r in full[:12]], size=12, row_h=0.42)
    _table(s, I(6.8), I(1.2), I(6.2), rowsA + [list(r) for r in full[12:]], size=12, row_h=0.42)
    s._words = 0
    done(s)

    s = slide(
        prs,
        "Backup: hidden-pair results, all models and groups",
        (
            "Five-fold cross-validation by pair over the 1,407 known pairs, split with a fixed seed. The training-recovery median is shown for comparison and equals the held-out median within one rank for every model. "
            "Under the pair-only model 84 percent of hidden pairs in the healthy graph and 77 percent in the cancer graph keep exactly their training rank, and none moves by more than 4. "
            "Per-fold numbers are not reported in the thesis or the results summary, so they are not shown here."
        ),
        backup=True,
    )
    _table(
        s,
        I(0.4),
        I(1.25),
        I(12.5),
        [
            ["Model", "Graph", "Median, training", "Median, hidden", "Top 10", "Top 20", "MRR"],
            ["Embedding-feature", "healthy", "69", "68", "4.2%", "11.3%", "0.028"],
            ["Embedding-feature", "cancer", "63", "62", "3.9%", "12.4%", "0.029"],
            ["Motif-augmented", "healthy", "29", "29", "17.8%", "36.8%", "0.054"],
            ["Motif-augmented", "cancer", "32", "32", "16.6%", "31.6%", "0.056"],
            ["Pair-only", "healthy", "24", "24", "26.9%", "44.6%", "0.110"],
            ["Pair-only", "cancer", "25", "25", "24.3%", "44.6%", "0.097"],
            ["Random order", "", "", "150", "3.3%", "6.7%", "0.021"],
        ],
        col_w=[2.6, 1.4, 1.9, 1.9, 1.5, 1.5, 1.4],
        size=14,
        row_h=0.42,
        highlight=(5, 6),
    )
    _table(
        s,
        I(0.4),
        I(4.85),
        I(12.5),
        [
            [
                "Hidden median rank, healthy / cancer",
                "Poor (23 pairs)",
                "Average (119)",
                "Rich (1,265)",
            ],
            ["Embedding-feature", "207 / 191", "146 / 139", "61 / 56"],
            ["Motif-augmented", "157 / 134", "105 / 93", "27 / 31"],
            ["Pair-only", "102 / 69", "44 / 52", "22 / 23"],
        ],
        col_w=[4.4, 2.7, 2.7, 2.7],
        size=14,
        row_h=0.42,
        highlight=(3,),
    )
    s._words = 0
    done(s)

    s = slide(
        prs,
        "Backup: data processing details",
        (
            "Details of the site processing. A row is kept when measured in at least 70 percent of the 330 samples pooled; the tumor-only rule keeps 13,130 sites and the per-group rule 13,117. "
            "Rows are placed on UniProt canonical positions by searching their 15-residue window; 13,062 match exactly, 6 by position only and 64 are unmapped. "
            "Correlations use pairs with at least six shared samples, which every pair meets; the 98th percentile cutoffs are r of 0.476 and -0.414 in normal and 0.428 and -0.372 in tumor."
        ),
        backup=True,
    )
    _table(
        s,
        I(0.4),
        I(1.3),
        I(12.5),
        [
            ["Step", "Result"],
            [
                "Coverage filter: measured in at least 70% of 330 samples",
                "13,132 sites (tumor-only rule 13,130; per-group 13,117)",
            ],
            ["UniProt mapping by 15-residue window", "13,062 exact, 6 position only, 64 unmapped"],
            ["Measured site nodes", "13,051; 908 with a known kinase"],
            ["Site pairs correlated (at least 6 shared samples)", "85,157,775"],
            ["98th percentile cutoffs, normal", "r at or above 0.476, at or below -0.414"],
            ["98th percentile cutoffs, tumor", "r at or above 0.428, at or below -0.372"],
            ["Co-phosphorylation edges", "1,703,156 normal, 1,703,157 tumor; 13.1% shared"],
            ["Components, each embedding graph", "15; giant component 32,348 of 32,384 nodes"],
            ["Classifier training pairs", "511,744 (known pairs and up to 50 negatives per site)"],
        ],
        col_w=[6.0, 6.5],
        size=15,
        row_h=0.52,
    )
    s._words = 0
    done(s)

    s = slide(
        prs,
        "Backup: controls of both experiments",
        (
            "Experiment 1 used 18 tumor and 18 adjacent samples, four networks and 6,909 leave-one-out trials over 420 kinases. "
            "Each apparent gain failed a control: the degree-preserving null reproduced 95.8 to 96.2 percent of ranks, node2vec seed noise was larger than the effect, a popularity baseline beat every model and kinase identity explained almost all rank variance. "
            "The mechanism was graph degree from pathway cliques promoted by a spectral embedding defect, which Experiment 2 repairs. In Experiment 2 the spectral seed control and the site-specificity check pass, and 23 kinases pass the per-kinase null."
        ),
        backup=True,
    )
    _table(
        s,
        I(0.4),
        I(1.3),
        I(12.5),
        [
            ["Control", "Pipeline", "Outcome"],
            [
                "Degree-preserving null",
                "Experiment 1, leave-one-out",
                "failed, 95.8 to 96.2% identical ranks",
            ],
            ["Seed control", "Experiment 1, node2vec", "failed, noise 0.373 against effect 0.249"],
            ["Popularity baseline", "Experiment 1, all models", "model loses, 25.0 against 74.0"],
            [
                "Site dependence",
                "Experiment 1, spectral on context",
                "effect removed, eta squared 0.9997",
            ],
            ["Seed control", "Experiment 2, spectral, all three models", "passed, 0 of 299"],
            ["Site specificity", "Experiment 2, pair-only", "passed, 261 of 299 reach a top 10"],
            [
                "Degree-preserving null, per kinase",
                "Experiment 2, pair-only",
                "23 candidates, margins 1 to 5",
            ],
            ["Seed control", "Experiment 2, Residual2Vec", "failed, 299 of 299 flagged"],
        ],
        col_w=[3.6, 4.4, 4.5],
        size=15,
        row_h=0.55,
        highlight=(5, 6, 7),
    )
    s._words = 0
    done(s)

    s = slide(
        prs,
        "Backup: activity and expression",
        (
            "RokaiXplorer scores 162 kinases at a minimum of two substrates; the largest z scores are CDK2 64.05, CDK1 63.94 and CDC7 42.67, all up in tumor. "
            "Of the 23 candidates, 6 are scored at two substrates and 2 of them agree in direction with the network shift, CDKL5 and HCK. "
            "For expression, protein is measured for 19 candidates and 18 differ; RNA for all 23 and 19 differ, which only says the candidates are expressed and regulated in this cohort. "
            "The scatter compares activity from known substrates with activity from motif-predicted substrates: 41 of 108 kinases change direction, and 39 of those have an absolute curated-substrate z below 1.96."
        ),
        backup=True,
    )
    txt(
        s,
        I(0.5),
        I(1.3),
        I(6.1),
        I(5.3),
        bul(
            [
                "RokaiXplorer: 162 kinases scored at 2 or more substrates",
                "Largest z: CDK2 64.05, CDK1 63.94, CDC7 42.67 (up in tumor)",
                "Candidates scored: 6; 2 agree in direction (CDKL5, HCK)",
                "Candidate expression: protein differs for 18 of 19, RNA for 19 of 23",
            ],
            size=16,
        ),
        count=False,
    )
    s.shapes.add_picture(str(FIG_ACT), I(7.0), I(1.2), height=I(5.55))
    done(s)

    s = slide(
        prs,
        "Backup: related work, CoPheeMap and CoPheeKSA",
        (
            "The closest precedent for using co-phosphorylation to assign kinases is CoPheeMap, by Jiang et al. (2025). "
            "They trained a machine learning model on phosphoproteomic data from eleven cancer types, hepatocellular carcinoma among them, to predict which phosphosite pairs are co-regulated, and the resulting network connects 26,280 phosphosites. "
            "A second model, CoPheeKSA, predicts 24,015 associations between 9,399 phosphosites and 104 serine/threonine kinases. "
            "This thesis differs in four respects: co-phosphorylation sits in a heterogeneous graph beside curated evidence, a tumor and a normal graph are compared against degree-preserving nulls, 299 kinases are ranked with tyrosine kinases among them and the work is restricted to liver cancer. "
            "The hepatocellular carcinoma data used here are the release of that same study, on Zenodo (Z. Shi, 2024)."
        ),
        backup=True,
    )
    card(
        s,
        I(0.5),
        I(1.35),
        I(5.9),
        I(3.9),
        "What Jiang et al. (2025) built",
        bul(
            [
                "CoPheeMap: a machine-learned network of co-regulated phosphosites, 26,280 sites",
                "Trained on phosphoproteomes of eleven cancer types, hepatocellular carcinoma among them",
                "CoPheeKSA: 24,015 associations between 9,399 phosphosites and 104 serine/threonine kinases",
            ],
            size=17,
        ),
        hsize=19,
        icon="network",
        count=False,
    )
    card(
        s,
        I(6.75),
        I(1.35),
        I(6.1),
        I(3.9),
        "How this thesis differs",
        bul(
            [
                "Co-phosphorylation in a heterogeneous graph beside curated kinase-substrate, phosphatase-substrate, pathway and interaction evidence",
                "A tumor and a normal graph on one node set; each kinase's shift tested against degree-preserving nulls",
                "Ranks 299 kinases, tyrosine kinases among them",
                "Liver cancer only, using the HCC data released with that study (Z. Shi, 2024)",
            ],
            size=17,
        ),
        hsize=19,
        icon="target",
        count=False,
    )
    txt(
        s,
        I(0.5),
        I(5.4),
        I(12.3),
        I(0.4),
        [("Thesis Section 2.4.3", {"size": 13, "color": GREY})],
        count=False,
    )
    done(s)

    out = Path(sys.argv[1]) if len(sys.argv) > 1 else OUT
    prs.save(str(out))
    print(f"wrote {out} ({len(prs.slides)} slides)")
    for n, t, w in WORDS:
        flag = "  <-- over 40" if w > 40 else ""
        print(f"  {n:>2} {w:>3} words  {t}{flag}")


if __name__ == "__main__":
    build()
