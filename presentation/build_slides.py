"""Build presentation/CWRU_results_2026-11-13.pptx (python-pptx).

    .venv312/Scripts/python -m presentation.build_slides

Style taken from the project deck "Advisor meeting - project status.pptx":
16:9, Calibri, UTRGV orange top bar, orange title with a rule under it, the
UTRGV logo on the title slide. Every number comes from
outputs_v3/RESULTS_SUMMARY.md (sections 1 to 16), REDO_PLAN.md or the saved
output tables (thesis/analysis/out/v5_candidates.csv, v5_focus_sites.csv).
"""

from __future__ import annotations

from pathlib import Path

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_CONNECTOR, MSO_SHAPE
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.oxml.ns import qn
from pptx.util import Emu, Inches, Pt

TEMPLATE = Path("Advisor meeting - project status.pptx")
OUT = Path("presentation/CWRU_results_2026-11-13.pptx")
FIG_COPHOS = Path("outputs_v3/figures/cophos_distribution.png")
FIG_ACT = Path("outputs_v3/figures/activity_v1_v2.png")

ORANGE = RGBColor(0xC2, 0x4E, 0x10)
INK = RGBColor(0x23, 0x23, 0x23)
GREY = RGBColor(0x77, 0x77, 0x77)
LIGHT = RGBColor(0xF6, 0xEC, 0xE6)
RULE = RGBColor(0xD9, 0xD9, 0xD9)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
FONT = "Calibri"


# ---------------------------------------------------------------- helpers --
def _clear(prs: Presentation) -> bytes:
    """Remove the template's slides; return the logo image from its title slide."""
    logo = None
    for sh in prs.slides[0].shapes:
        if sh.shape_type == 13:
            logo = sh.image.blob
    ids = prs.slides._sldIdLst
    for sid in list(ids):
        prs.part.drop_rel(sid.get(qn("r:id")))
        ids.remove(sid)
    return logo


def _rect(slide, l, t, w, h, color):
    s = slide.shapes.add_shape(MSO_SHAPE.RECTANGLE, l, t, w, h)
    s.fill.solid()
    s.fill.fore_color.rgb = color
    s.line.fill.background()
    s.shadow.inherit = False
    return s


def _text(
    slide,
    l,
    t,
    w,
    h,
    paras,
    *,
    size=18,
    color=INK,
    bold=False,
    align=PP_ALIGN.LEFT,
    anchor=MSO_ANCHOR.TOP,
    space=6,
):
    """paras: list of str or (str, dict) with keys size, color, bold, level, bullet, italic."""
    tb = slide.shapes.add_textbox(l, t, w, h)
    tf = tb.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = anchor
    tf.margin_left = tf.margin_right = Inches(0.05)
    for i, p in enumerate(paras):
        txt, o = (p, {}) if isinstance(p, str) else p
        para = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        para.alignment = o.get("align", align)
        para.space_after = Pt(o.get("space", space))
        lvl = o.get("level", 0)
        bullet = o.get("bullet", False)
        if bullet:
            # a real bullet with a hanging indent, so wrapped lines align with the text
            pPr = para._p.get_or_add_pPr()
            mar, ind = (Inches(0.3), Inches(-0.3)) if lvl == 0 else (Inches(0.75), Inches(-0.25))
            pPr.set("marL", str(int(mar)))
            pPr.set("indent", str(int(ind)))
            bu = pPr.makeelement(qn("a:buChar"), {"char": "•" if lvl == 0 else "–"})
            pPr.append(bu)
        r = para.add_run()
        r.text = txt
        f = r.font
        f.name = FONT
        f.size = Pt(o.get("size", size - (1 if lvl else 0)))
        f.bold = o.get("bold", bold)
        f.italic = o.get("italic", False)
        f.color.rgb = o.get("color", GREY if lvl else color)
    return tb


def _bullets(items):
    """items: str (level 0) or ('-', str) for level 1."""
    out = []
    for it in items:
        if isinstance(it, tuple) and it[0] == "-":
            out.append((it[1], {"bullet": True, "level": 1}))
        elif isinstance(it, tuple):
            out.append(it)
        else:
            out.append((it, {"bullet": True}))
    return out


def _slide(prs, title, notes):
    s = prs.slides.add_slide(prs.slide_layouts[6])
    _rect(s, 0, 0, prs.slide_width, Inches(0.18), ORANGE)
    _text(
        s,
        Inches(0.35),
        Inches(0.26),
        Inches(12.56),
        Inches(0.75),
        [title],
        size=28,
        color=ORANGE,
        bold=True,
        anchor=MSO_ANCHOR.MIDDLE,
    )
    _rect(s, Inches(0.37), Inches(1.0), Inches(12.52), Inches(0.03), ORANGE)
    s.notes_slide.notes_text_frame.text = notes
    return s


def _table(
    slide, l, t, w, rows, *, col_w=None, size=14, row_h=0.38, bold_first_col=False, highlight=()
):
    nr, nc = len(rows), len(rows[0])
    shp = slide.shapes.add_table(nr, nc, l, t, w, Inches(row_h * nr))
    tbl = shp.table
    tblpr = shp._element.graphic.graphicData.tbl.tblPr
    style = tblpr.find(qn("a:tableStyleId"))
    if style is not None:  # plain table, no banding from the theme style
        style.text = "{5940675A-B579-460E-94D1-54222C63F5DA}"
    if col_w:
        tot = sum(col_w)
        for j, cw in enumerate(col_w):
            tbl.columns[j].width = Emu(int(w * cw / tot))
    for i in range(nr):
        tbl.rows[i].height = Inches(row_h)
        for j in range(nc):
            c = tbl.cell(i, j)
            c.margin_left = c.margin_right = Inches(0.06)
            c.margin_top = c.margin_bottom = Inches(0.02)
            c.vertical_anchor = MSO_ANCHOR.MIDDLE
            c.fill.solid()
            c.fill.fore_color.rgb = ORANGE if i == 0 else (LIGHT if i in highlight else WHITE)
            tf = c.text_frame
            tf.word_wrap = True
            p = tf.paragraphs[0]
            p.alignment = PP_ALIGN.LEFT if j == 0 else PP_ALIGN.CENTER
            r = p.add_run()
            r.text = str(rows[i][j])
            f = r.font
            f.name = FONT
            f.size = Pt(size)
            f.bold = i == 0 or (bold_first_col and j == 0) or i in highlight
            f.color.rgb = WHITE if i == 0 else INK
    return tbl


def _box(slide, l, t, w, h, lines, *, fill=LIGHT, line=ORANGE, size=15, bold_first=True):
    s = slide.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, l, t, w, h)
    s.adjustments[0] = 0.08
    s.fill.solid()
    s.fill.fore_color.rgb = fill
    s.line.color.rgb = line
    s.line.width = Pt(1.25)
    s.shadow.inherit = False
    tf = s.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    tf.margin_left = tf.margin_right = Inches(0.08)
    for i, ln in enumerate(lines):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = PP_ALIGN.CENTER
        r = p.add_run()
        r.text = ln
        r.font.name = FONT
        r.font.size = Pt(size if i == 0 else size - 2)
        r.font.bold = bold_first and i == 0
        r.font.color.rgb = INK
    return s


def _arrow(slide, x1, y1, x2, y2):
    c = slide.shapes.add_connector(MSO_CONNECTOR.STRAIGHT, x1, y1, x2, y2)
    c.line.color.rgb = GREY
    c.line.width = Pt(2)
    ln = c.line._get_or_add_ln()
    tail = ln.makeelement(qn("a:tailEnd"), {"type": "triangle", "w": "med", "len": "med"})
    ln.append(tail)
    return c


def _picture(slide, path, l, t, *, w=None, h=None):
    return slide.shapes.add_picture(str(path), l, t, width=w, height=h)


def _foot(slide, text):
    _text(slide, Inches(0.4), Inches(6.95), Inches(12.5), Inches(0.4), [text], size=11, color=GREY)


# ----------------------------------------------------------------- slides --
def build() -> None:
    prs = Presentation(str(TEMPLATE))
    logo = _clear(prs)
    I = Inches

    # 1 title
    s = prs.slides.add_slide(prs.slide_layouts[6])
    _rect(s, 0, 0, prs.slide_width, I(0.18), ORANGE)
    if logo:
        import io

        s.shapes.add_picture(io.BytesIO(logo), I(0.39), I(0.47), width=I(1.5))
    _text(
        s,
        I(0.6),
        I(2.25),
        I(12.13),
        I(3.2),
        [
            (
                "Context-Aware Kinase-Substrate Association Prediction",
                {"size": 32, "bold": True, "color": ORANGE, "space": 0},
            ),
            (
                "in Liver Cancer Phosphoproteomics",
                {"size": 32, "bold": True, "color": ORANGE, "space": 14},
            ),
            ("Methods and final findings", {"size": 21, "space": 18}),
            (
                "Salvador Leon Lopez     |     Advisor: Dr. Marzieh Ayati",
                {"size": 19, "bold": True, "space": 6},
            ),
            (
                "Department of Computer Science, The University of Texas Rio Grande Valley",
                {"size": 15, "color": GREY, "space": 2},
            ),
            (
                "Presented to collaborators at Case Western Reserve University, November 13, 2026",
                {"size": 15, "color": GREY},
            ),
        ],
        align=PP_ALIGN.CENTER,
    )
    s.notes_slide.notes_text_frame.text = (
        "Thank you for having me. I am Salvador Leon Lopez, a master's student in computer science at UTRGV "
        "working with Dr. Marzieh Ayati. The project asks which kinases phosphorylate which sites in liver cancer, "
        "and how that answer changes between tumor and normal tissue. I will cover the data, the network model, "
        "how we measure a tumor-specific shift, and the kinases and sites that came out of it."
    )

    # 2 problem
    s = _slide(
        prs,
        "The problem: most phosphosites have no known kinase",
        (
            "Phosphoproteomics measures thousands of sites, but kinase annotation covers only a small fraction of them. "
            "In this cohort only about 7 percent of the measured sites have a kinase in PhosphoSitePlus. "
            "Annotation is also uneven across kinases, so a model trained on known pairs tends to favor the "
            "well-studied kinases, which is the streetlight effect. On top of that, which kinase acts at a site depends "
            "on tissue and disease state, and a generic network has no way to represent that."
        ),
    )
    _text(
        s,
        I(0.35),
        I(1.25),
        I(12.4),
        I(4.4),
        _bullets(
            [
                "Phosphorylation switches signaling on and off; kinases write it, but for most measured sites the kinase is unknown",
                (
                    "-",
                    "In this HCC cohort: 908 of 13,051 measured phosphosites (7.0%) have a kinase in PhosphoSitePlus",
                ),
                "Streetlight effect: annotation concentrates on well-studied kinases",
                (
                    "-",
                    "Of the 299 kinases detected in the cohort, 108 have 5 or fewer known substrate sites in the graph",
                ),
                (
                    "-",
                    "Predictors trained on known pairs inherit this bias and rank the same hub kinases everywhere",
                ),
                "Context dependence: the active kinase at a site differs between tissues and between tumor and normal",
                ("-", "Generic kinase-substrate maps carry no disease context"),
            ]
        ),
    )
    _box(
        s,
        I(1.4),
        I(5.55),
        I(10.5),
        I(1.0),
        [
            "Question",
            "Can tumor and normal co-phosphorylation networks rank kinases at each site, and show which kinases gain or lose relevance in tumor?",
        ],
        size=17,
    )

    # 3 data
    s = _slide(
        prs,
        "Data: CoPheeMap HCC cohort",
        (
            "The data are the CoPheeMap release of the hepatocellular carcinoma cohort of Gao and colleagues, "
            "165 tumor samples and 165 adjacent normal samples, paired by sample numbering. "
            "We keep a site when it is measured in at least 70 percent of the 330 samples, which leaves about 13 thousand sites. "
            "Site positions were moved onto UniProt canonical sequences by matching the 15-residue window. "
            "Known pairs come from PhosphoSitePlus, human rows only, and phosphatase pairs from DEPOD."
        ),
    )
    _text(
        s,
        I(0.35),
        I(1.25),
        I(7.2),
        I(5.6),
        _bullets(
            [
                "CoPheeMap HCC release (Shi, 2024) of the Gao et al. (2019) cohort",
                (
                    "-",
                    "165 tumor and 165 adjacent normal samples, paired one to one by sample number",
                ),
                ("-", "Phosphoproteome: 57,919 sites, 63% of cells missing"),
                "Coverage filter: measured in at least 70% of the 330 samples",
                ("-", "13,132 sites on 8,369 proteins"),
                "Site mapping to UniProt canonical positions by the 15-residue window",
                ("-", "13,062 exact window matches, 6 by position, 64 unmapped: 13,051 site nodes"),
                "Prior knowledge",
                (
                    "-",
                    "PhosphoSitePlus, human only: 14,596 kinase-site pairs (audited: no edge changes)",
                ),
                ("-", "DEPOD phosphatase-site pairs: 946; STRING protein interactions: 146,338"),
                ("-", "MSigDB and PTMsigDB pathway memberships"),
            ]
        ),
        size=17,
    )
    _table(
        s,
        I(7.9),
        I(1.45),
        I(5.0),
        [
            ["Table", "Rows", "Normal / tumor"],
            ["Phosphosites", "57,919", "165 / 165"],
            ["Proteins", "11,175", "165 / 165"],
            ["RNA-seq genes", "17,733", "159 / 159"],
            ["Sites after filter", "13,132", "330 pooled"],
            ["Measured site nodes", "13,051", ""],
        ],
        col_w=[2.2, 1.2, 1.6],
        size=14,
        row_h=0.42,
    )
    _text(
        s,
        I(7.9),
        I(4.15),
        I(5.0),
        I(1.6),
        [
            (
                "Values are log2 intensities. Tumor and normal sample numbers differ by one in every pair (for example 111 and 112), "
                "which reads as one patient per pair; the files do not state it.",
                {"size": 13, "color": GREY},
            ),
        ],
    )

    # 4 graph
    s = _slide(
        prs,
        "Graph: shared nodes, condition-specific co-phosphorylation",
        (
            "Both graphs share the same 32 thousand nodes and the same prior-knowledge edges; they differ only in their "
            "co-phosphorylation edges. We computed the Pearson correlation for all 85 million site pairs and kept the "
            "top 2 percent of positive and negative correlations within each condition. The figure shows the two "
            "distributions; the tumor distribution is narrower, so the same percentile gives lower cutoffs. "
            "Known kinase-substrate edges are removed before embedding, because they are the labels."
        ),
    )
    _text(
        s,
        I(0.35),
        I(1.25),
        I(5.6),
        I(5.6),
        _bullets(
            [
                "32,523 nodes: 22,445 sites and 10,078 proteins",
                "Co-phosphorylation: Pearson r for all 85,157,775 site pairs (at least 6 shared samples)",
                "98th percentile rule, per condition",
                ("-", "Healthy graph (normal): r ≥ 0.476 or r ≤ −0.414"),
                ("-", "Cancer graph (tumor): r ≥ 0.428 or r ≤ −0.372"),
                ("-", "About 1.70 million correlation edges in each"),
                "Shared edges: protein interactions, pathways, site-to-protein",
                "PhosphoSitePlus edges removed before embedding (they are the labels)",
                "Embedding graph: 32,384 nodes, 15 components, giant 32,348",
            ]
        ),
        size=17,
    )
    _picture(s, FIG_COPHOS, I(6.15), I(1.3), w=I(6.9))
    _foot(
        s,
        "Figure: distribution of co-phosphorylation r over all site pairs, normal and tumor, with the 98th percentile cutoffs.",
    )

    # 5 model
    s = _slide(
        prs,
        "Model: from network to per-site kinase ranking",
        (
            "Each graph is embedded with a 32-dimensional spectral embedding, with the null space of the Laplacian removed. "
            "For every kinase and site we build three pair features: the cosine similarity of their embeddings, the "
            "Kinase Library motif percentile of the site's sequence for that kinase, and a flag when no motif score exists. "
            "A class-balanced logistic regression is trained on the PhosphoSitePlus pairs against non-annotated kinases. "
            "Then every one of 299 kinases is ranked at every one of 13,051 measured sites, once per graph."
        ),
    )
    xs = [0.45, 3.6, 6.75, 9.9]
    boxes = [
        ["1. Embed", "Spectral, 32 dimensions,", "per graph, null space removed"],
        ["2. Pair features", "cosine(kinase, site)", "motif percentile, motif missing"],
        [
            "3. Train",
            "Logistic regression",
            "PhosphoSitePlus pairs vs up to",
            "50 non-annotated kinases per site",
        ],
        [
            "4. Rank",
            "299 kinases at each of",
            "13,051 measured sites,",
            "healthy and cancer graphs",
        ],
    ]
    for x, b in zip(xs, boxes):
        _box(s, I(x), I(1.45), I(2.85), I(1.55), b, size=17)
    for x in xs[:-1]:
        _arrow(s, I(x + 2.87), I(2.22), I(x + 3.13), I(2.22))
    _text(
        s,
        I(0.35),
        I(3.35),
        I(12.5),
        I(3.5),
        _bullets(
            [
                "Kinase Library (Johnson et al., 2023; Yaron-Barir et al., 2024): substrate motifs from peptide libraries",
                (
                    "-",
                    "Independent of PhosphoSitePlus, so no label leakage; 243 of the 299 kinases have a matrix",
                ),
                "Training: 511,744 kinase-site pairs; features standardized; balanced class weights",
                "Ranked kinases: the 299 kinases detected in this cohort (protein or phosphosite measured)",
                (
                    "-",
                    "All 435 candidate kinases are used for training; detection labels results and does not change training",
                ),
            ]
        ),
        size=17,
    )

    # 6 why pair-only
    s = _slide(
        prs,
        "Why pair-only features: removing the hub bias",
        (
            "Within one site, any feature that depends only on the site adds the same amount to every kinase, and any "
            "feature that depends only on the kinase is the same at every site. When the kinase embedding was a feature, "
            "it explained 99.3 percent of the score differences between kinases at a site, so every site got nearly the "
            "same top kinases. Dropping the site and kinase embeddings and keeping only pair features fixed that. "
            "The number of distinct kinases reaching some top 10 went from 27 to 261, and known pairs ranked better."
        ),
    )
    _text(
        s,
        I(0.35),
        I(1.25),
        I(6.3),
        I(5.2),
        _bullets(
            [
                "A site-only feature shifts every kinase at that site equally: it cannot change the ranking",
                "A kinase-only feature is identical at every site: it gives every site the same order",
                "Measured on 500 sites with kinase embeddings as features:",
                ("-", "kinase-only term: 99.3% of the score variance across kinases at a site"),
                ("-", "cosine and motif terms: 0.4%"),
                "Result: the same top kinases at every site, and each kinase shifting the same way at nearly every site",
                "Pair-only model keeps cosine similarity, motif percentile and motif missing",
            ]
        ),
        size=17,
    )
    _table(
        s,
        I(6.95),
        I(1.5),
        I(6.0),
        [
            [
                "Model (cancer graph)",
                "Distinct kinases in any top 10",
                "Median rank of known pairs",
            ],
            ["Embedding only", "27", "63"],
            ["Embedding + motif", "90", "32"],
            ["Pair-only (final)", "261", "25"],
        ],
        col_w=[2.3, 1.9, 1.8],
        size=15,
        row_h=0.62,
        highlight=(3,),
    )
    _text(
        s,
        I(6.95),
        I(4.2),
        I(6.0),
        I(1.3),
        [
            (
                "All 13,051 measured sites; 1,407 known PhosphoSitePlus pairs; ranks out of 299.",
                {"size": 13, "color": GREY},
            ),
        ],
    )

    # 7 performance
    s = _slide(
        prs,
        "Prediction performance of the final model",
        (
            "Over the 1,407 known PhosphoSitePlus pairs among the 13,051 measured sites, the known kinase has a median rank "
            "of 24 out of 299 in the healthy graph and 25 in the cancer graph. About a quarter of known pairs are in the top 10 "
            "and about 45 percent in the top 20, against 3 and 7 percent for a random order. "
            "These pairs were also the training labels, so we repeated the test by five-fold cross-validation, where each pair "
            "is ranked by a model that never saw it. The held-out median rank is the same, 24 and 25, so the training numbers "
            "are not memorization: the known pairs never enter the embedding, and the classifier has only three coefficients."
        ),
    )
    _table(
        s,
        I(1.4),
        I(1.5),
        I(10.5),
        [
            ["Known pairs (1,407)", "Healthy graph", "Cancer graph", "Random order"],
            ["Median rank, training labels (of 299)", "24", "25", "150"],
            ["Median rank, held out (5-fold CV)", "24", "25", "150"],
            ["Held out in the top 10", "379 (26.9%)", "342 (24.3%)", "3.3%"],
            ["Held out in the top 20", "627 (44.6%)", "627 (44.6%)", "6.7%"],
            ["Distinct kinases in any top 10", "267", "261", ""],
        ],
        col_w=[4.2, 2.1, 2.1, 2.1],
        size=17,
        row_h=0.52,
    )
    _text(
        s,
        I(1.4),
        I(4.85),
        I(10.5),
        I(1.8),
        _bullets(
            [
                "Held out by pair, the median rank equals the training value",
                "Same pairs, embedding-only model: median rank 63 training, 62 held out (cancer)",
            ]
        ),
        size=17,
    )

    # 8 tumor context
    s = _slide(
        prs,
        "Measuring tumor context: paired per-site shift",
        (
            "For every kinase and site we take the kinase's rank in the cancer graph minus its rank in the healthy graph. "
            "A negative shift means the kinase moved up in tumor. Per kinase we summarize the median shift over all 13,051 "
            "sites and the share of sites where it improved. To ask whether a shift is larger than chance, we rewire the tumor "
            "co-phosphorylation edges 50 times keeping every node's degree, and recompute. A kinase is a candidate only if its "
            "shift beats all 50 rewired networks and the z-test against them passes Holm correction."
        ),
    )
    W, H = I(2.75), I(1.05)
    _box(s, I(0.5), I(1.4), W, H, ["Healthy graph", "rank r_H(k, s)"], size=17)
    _box(s, I(0.5), I(2.85), W, H, ["Cancer graph", "rank r_C(k, s)"], size=17)
    _box(s, I(4.15), I(2.1), I(3.0), H, ["Per site", "d = r_C − r_H"], size=17)
    _box(
        s,
        I(8.05),
        I(2.1),
        I(4.8),
        H,
        ["Per kinase", "median d over 13,051 sites, % sites improved"],
        size=17,
    )
    _arrow(s, I(3.27), I(1.93), I(4.13), I(2.5))
    _arrow(s, I(3.27), I(3.37), I(4.13), I(2.85))
    _arrow(s, I(7.17), I(2.62), I(8.03), I(2.62))
    _box(
        s,
        I(0.5),
        I(4.3),
        I(6.65),
        I(1.15),
        [
            "50 degree-preserving random networks",
            "tumor co-phosphorylation edges rewired, degrees kept; same pipeline",
        ],
        fill=WHITE,
        size=17,
    )
    _box(
        s,
        I(8.05),
        I(4.3),
        I(4.8),
        I(1.15),
        ["Candidate rule", "|median d| beats all 50 nulls AND z-test vs nulls, Holm < 0.05"],
        size=17,
    )
    _arrow(s, I(7.17), I(4.87), I(8.03), I(4.87))
    _text(
        s,
        I(0.5),
        I(5.75),
        I(12.4),
        I(1.1),
        _bullets(
            [
                "Seed control (healthy graph embedded twice with different seeds): 0 of 299 kinases shift; one site of 13,051 differs",
                "Real healthy vs cancer shift per pair: median |d| 12 ranks, 90th percentile 57",
            ]
        ),
        size=16,
    )

    # 9 kinase results
    s = _slide(
        prs,
        "Kinase results: 23 candidates",
        (
            "Twenty-three kinases pass the rule; nine gain relevance in tumor and fourteen lose it. Twenty-two are catalytic "
            "by our UniProt domain rule; FAM20C is flagged only because UniProt annotates no kinase domain for it. "
            "Candidates come from all three annotation strata, so the result is not limited to well-studied kinases. "
            "I want to be clear about the size: these shifts are 1 to 5 ranks beyond the strongest of the 50 random networks, "
            "and a kinase improves at 34 to 60 percent of sites, so they are consistent but modest shifts."
        ),
    )
    c = [
        ["GAK", "−9", "60%", "4", "5", "poor"],
        ["MAP3K3", "+9", "36%", "4", "5", "average"],
        ["CDK16", "+8", "34%", "3", "5", "poor"],
        ["TNIK", "−9", "57%", "5", "4", "poor"],
        ["FLT1", "+7", "35%", "3", "4", "average"],
        ["AAK1", "−6", "59%", "2", "4", "poor"],
        ["FAM20C*", "−5", "59%", "1", "4", "average"],
        ["CSF1R", "+17", "40%", "14", "3", "poor"],
        ["PRKACB", "+7", "36%", "4", "3", "average"],
        ["MAP4K5", "+6", "34%", "3", "3", "poor"],
        ["AXL", "+5", "37%", "2", "3", "average"],
    ]
    _table(
        s,
        I(0.4),
        I(1.3),
        I(7.4),
        [["Kinase", "Median shift", "% sites improved", "Null max", "Margin", "Stratum"]] + c,
        col_w=[1.4, 1.3, 1.5, 1.1, 1.0, 1.2],
        size=13,
        row_h=0.43,
    )
    _text(
        s,
        I(0.4),
        I(6.5),
        I(7.4),
        I(0.5),
        [
            (
                "Candidates with a margin of 3 or more (11 of 23). Negative shift = higher rank in tumor. *Non-catalytic by the domain rule.",
                {"size": 11, "color": GREY},
            ),
        ],
    )
    _text(
        s,
        I(8.1),
        I(1.3),
        I(4.9),
        I(5.6),
        _bullets(
            [
                "23 of 299 kinases pass; 8 with degenerate nulls held out",
                "9 gain relevance in tumor, 14 lose it",
                "22 catalytic; FAM20C flagged (no annotated domain)",
                "Strata (candidates / tested):",
                ("-", "poor 8 / 108 (7.4%)"),
                ("-", "average 10 / 94 (10.6%)"),
                ("-", "rich 5 / 97 (5.2%)"),
                ("Size of the effect", {"bold": True, "space": 4}),
                ("-", "Margins are 1 to 5 ranks beyond the strongest null"),
                ("-", "Improved at 34% to 60% of sites: consistent, modest shifts"),
            ]
        ),
        size=16,
    )

    # 10 focus sites
    s = _slide(
        prs,
        "Focus sites: known kinases recovered at the site level",
        (
            "These are sites the advisor's group follows, with the rank of each PhosphoSitePlus kinase out of 299. "
            "At NPM1 S70 the model puts CDK2 first and CDK1 second in tumor; at MCM2 S139 casein kinase 2 alpha is second. "
            "SQSTM1 S272 rises 1.58 log2 units in tumor, and its known kinase CDKL5 ranks third; RokaiXplorer independently "
            "calls CDKL5 the most activated kinase in this cohort. Not every pair improves: CDK1 at SQSTM1 T269 and CDK2 at MCM2 S139 rank poorly. "
            "The last column shows how badly the embedding-only model did on the same pairs."
        ),
    )
    rows = [
        ["Site", "Known kinase", "Healthy", "Cancer", "Embedding-only (cancer)"],
        ["NPM1 S70", "CDK2", "1", "1", "17"],
        ["NPM1 S70", "CDK1", "3", "2", "18"],
        ["NPM1 T199", "CDK2 / CDK1 / CDK6", "11 / 19 / 20", "8 / 14 / 17", "20 / 18 / 57"],
        ["SQSTM1 S272", "CDKL5", "5", "3", "222"],
        ["SQSTM1 S272", "MAPK13", "9", "12", "128"],
        ["SQSTM1 T269", "CDKL5 / CDK1", "84 / 148", "68 / 139", "221 / 14"],
        ["MCM2 S139", "CSNK2A1", "1", "2", "45"],
        ["MCM2 S139", "CDK2", "119", "108", "17"],
        ["TPX2 S738", "CDK1", "6", "17", "49"],
    ]
    _table(
        s,
        I(0.4),
        I(1.3),
        I(8.2),
        rows,
        col_w=[1.6, 2.3, 1.4, 1.4, 1.9],
        size=14,
        row_h=0.47,
        highlight=(1, 2, 4, 7),
    )
    _text(
        s,
        I(8.85),
        I(1.3),
        I(4.15),
        I(5.6),
        _bullets(
            [
                ("SQSTM1 S272 and CDKL5", {"bold": True, "space": 4}),
                ("-", "Site up in tumor: log2FC 1.58 (BH 2.9e−30)"),
                ("-", "CDKL5 rank 3 in tumor (5 in normal)"),
                (
                    "-",
                    "RokaiXplorer: highest activity of all kinases (+0.448, z = 24.15, 5 substrates, all up in tumor)",
                ),
                ("-", "CDKL5 is also a candidate: higher rank in tumor at 56% of sites"),
                ("Caveats", {"bold": True, "space": 4}),
                ("-", "Known pairs were training labels"),
                ("-", "CDK1 at SQSTM1 T269 and CDK2 at MCM2 S139 rank poorly"),
            ]
        ),
        size=15,
    )
    _foot(
        s,
        "Ranks out of 299 kinases at the site (1 = best). Highlighted rows: known kinase in the top 5 in tumor.",
    )

    # 11 supporting evidence
    s = _slide(
        prs,
        "Supporting evidence: activity and expression",
        (
            "RokaiXplorer, run locally on the same 165 tumor and 165 normal samples, scores kinase activity from substrate abundance. "
            "With a minimum of one substrate it scores 12 of our 23 candidates, and 5 agree in direction with the network shift. "
            "Most candidates are also differentially expressed at the protein and RNA level. The figure compares kinase "
            "activity computed from PhosphoSitePlus substrates with activity from motif-predicted substrates: "
            "41 of 108 kinases change direction, and 39 of those were not significant to begin with."
        ),
    )
    _text(
        s,
        I(0.35),
        I(1.25),
        I(6.2),
        I(5.6),
        _bullets(
            [
                (
                    "RokaiXplorer v1.0.0 (local), 165 tumor vs 165 normal",
                    {"bold": True, "space": 4},
                ),
                ("-", "Kinases scored: 162 at minimum 2 substrates, 234 at minimum 1"),
                (
                    "-",
                    "Candidates scored: 6 at min 2 (2 agree in direction), 12 at min 1 (5 agree)",
                ),
                ("-", "Agreement: gain in tumor with activity up, or loss with activity down"),
                ("Expression of the 23 candidates (Welch, BH)", {"bold": True, "space": 4}),
                ("-", "Protein measured for 19: 18 differ at BH < 0.05"),
                ("-", "RNA measured for 23: 19 differ at BH < 0.05"),
                ("-", "All 299 kinases: protein vs RNA log2FC Spearman 0.753"),
                ("Activity from motif-predicted substrates (right)", {"bold": True, "space": 4}),
                ("-", "41 of 108 kinases change direction; 39 of those have |v1 z| < 1.96"),
            ]
        ),
        size=16,
    )
    _picture(s, FIG_ACT, I(6.75), I(1.2), h=I(5.7))

    # 12 limitations
    s = _slide(
        prs,
        "Limitations and alternatives tested",
        (
            "The main limitation is effect size: the candidate shifts are real by the null test but small. "
            "The kinase-level list also depends on model design, which I count as a finding: the embedding-only model gave 60 "
            "candidates and the motif model 5, with very little overlap. Two alternatives were tested and not adopted. "
            "Pathway nodes reduced site specificity, and Residual2Vec, the debiased embedding, changed rankings between random "
            "seeds as much as tumor changed them. A solver detail also affects all versions equally and is listed for completeness."
        ),
    )
    _text(
        s,
        I(0.35),
        I(1.25),
        I(6.3),
        I(5.6),
        _bullets(
            [
                ("Limitations", {"bold": True, "space": 4}),
                "Shifts are 1 to 5 ranks beyond the strongest null",
                "Kinase-level candidates depend on model design",
                ("-", "Embedding-only: 60; embedding + motif: 5; pair-only: 23"),
                ("-", "Shared with pair-only: 3 of 60 (all opposite direction), 0 of 5"),
                "Known-pair recovery is measured on training labels",
                "56 of 299 kinases have no motif matrix (flagged, not dropped)",
                "Spectral solver returns 7 of the 15 expected zero eigenvalues, so 8 informative vectors are dropped; same in every version",
            ]
        ),
        size=16,
    )
    _text(
        s,
        I(6.9),
        I(1.25),
        I(6.1),
        I(5.6),
        _bullets(
            [
                ("Alternatives tested, not adopted", {"bold": True, "space": 4}),
                "Pathway nodes instead of pathway cliques (500 sites)",
                ("-", "Distinct top-10 kinases 11 vs 18; known-pair median rank 59.5 vs 55"),
                ("-", "With the motif feature: 38 vs 63 and 26 vs 23"),
                "Residual2Vec (Kojaku et al., 2021)",
                (
                    "-",
                    "Seed control far from zero: SGD 299 of 299 kinases shift, median |shift| 65",
                ),
                ("-", "Matrix factorization: 432 of 432, median |shift| 42"),
                ("-", "Healthy vs cancer (SGD) median |shift| 80: not separable from seed noise"),
            ]
        ),
        size=16,
    )

    # 13 next steps
    s = _slide(
        prs,
        "Next steps and questions for you",
        (
            "Three things come next: a seed-stable debiased embedding that is also site specific, a held-out evaluation of the "
            "final model, and experimental checks of the strongest site-level pairs. "
            "I would value your view on which of these pairs are worth testing and whether your groups have cohorts for replication. "
            "Thank you, and I am happy to take questions."
        ),
    )
    _text(
        s,
        I(0.35),
        I(1.25),
        I(6.3),
        I(5.6),
        _bullets(
            [
                ("Next steps", {"bold": True, "space": 4}),
                "Site-specific debiased embeddings that are stable across seeds",
                ("-", "Seed-averaged Residual2Vec, or fixed blocks for its factorization"),
                "Held-out evaluation by site and by kinase (pair-level done)",
                "Experimental validation of top pairs",
                ("-", "CDKL5 at SQSTM1 S272; CDK2 and CDK1 at NPM1 S70; CSNK2A1 at MCM2 S139"),
                "Thesis completion, December 2026",
            ]
        ),
        size=17,
    )
    panel = s.shapes.add_shape(MSO_SHAPE.ROUNDED_RECTANGLE, I(6.95), I(1.35), I(5.95), I(4.3))
    panel.adjustments[0] = 0.05
    panel.fill.solid()
    panel.fill.fore_color.rgb = LIGHT
    panel.line.color.rgb = ORANGE
    panel.shadow.inherit = False
    _text(
        s,
        I(7.2),
        I(1.55),
        I(5.5),
        I(4.0),
        [("Questions for collaborators", {"bold": True, "space": 10})]
        + _bullets(
            [
                "Which kinase-site pairs could be tested in your systems?",
                "Are there HCC or other liver phosphoproteomics cohorts for replication?",
                "Is a kinase-level or a site-level tumor shift more useful to you?",
                "How should non-catalytic or pseudokinase candidates be treated?",
            ]
        ),
        size=18,
        space=12,
    )

    OUT.parent.mkdir(parents=True, exist_ok=True)
    prs.save(str(OUT))
    print(f"wrote {OUT} ({len(prs.slides)} slides)")


if __name__ == "__main__":
    build()
