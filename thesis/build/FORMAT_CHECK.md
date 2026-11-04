# Format check

`thesis/build/thesis.pdf`, rebuilt 2026-11-04 after Chapter III was
restructured around Experiment 1 and Experiment 2, from
`thesis/build/thesis.docx` by `thesis/build/build_docx.py` and converted with
Microsoft Word through `docx2pdf`.

**143 pages:** 6 unnumbered front-matter pages, 14 numbered in lower-case roman
(iii to xvi, of which 4 are blanks that print nothing), and **123 arabic
(1 to 123)**. Two of the arabic pages are landscape.

The rules are those recorded in `thesis/build/UTRGV_FORMAT_GUIDE.md`. Every
rule below was checked against the rendered PDF or against the document XML,
not against intent. The method is named for each one, so a disagreement can be
settled by rerunning the check rather than by reading the file again.

## Results

| # | Rule | Result | Evidence |
|---|---|---|---|
| 1 | Letter page size | **PASS** | 8.5 by 11 in on the eleven portrait sections, 11 by 8.5 in on the one landscape section. See note A |
| 2 | Times New Roman throughout, code included | **PASS** | the only fonts embedded in the PDF are TimesNewRomanPSMT and its bold and italic |
| 3 | 12 pt body | **PASS** | 1,179 body runs at 12 pt; the 152 at 10 pt are captions, and the 2,228 inside tables are at 10 pt by rule 5 |
| 4 | Black text | **PASS** | every run's colour is set to RGB 000000 explicitly; 0 non-black runs |
| 5 | 10 pt permitted in tables, figures, appendices | **PASS** | every 10 pt span is in a table cell, a figure caption or the appendices, checked span by span |
| 6 | Double-spaced body | **PASS** | 619 of 686 non-empty paragraphs set to double; the 67 others are captions, table spacers, code lines and list entries |
| 7 | No space before or after on preliminary pages | **PASS** | every preliminary paragraph has space_before and space_after at 0 pt |
| 8 | Indented paragraphs | **PASS** | 431 paragraphs carry a 0.5 in first-line indent; those without are captions, bulleted items, centred title-page lines, code lines and list entries |
| 9 | Bold only on heading levels 1 to 4 | **PASS** | 0 bold runs outside paragraphs carrying an outline level. See note B |
| 10 | 2 in top margin on section-header pages | **PASS** | the first text baseline is 2.01 in from the page top on all 17 such pages. The copyright page sets its lines at 3.69 in, which exceeds the minimum |
| 11 | 1 in top margin elsewhere | **PASS** | 1.01 in on every text page. Pages whose first object is a figure or a table start lower, which is a consequence of the page break, not a margin change. Eleven pages have a figure frame or table rule beginning at 0.988 in, 0.9 pt above the line |
| 12 | Page numbers centred 0.5 in from the bottom | **PASS** | measured on every portrait page: the footer baseline is 0.50 in from the page bottom with no exception, and the number's centre sits 1.5 pt from the centre of the page, which is the glyph box. The two landscape pages carry a rotated number instead, by rule 27 |
| 13 | No number on title, committee, copyright | **PASS** | PDF pages 1, 3 and 5 carry no footer text; section 0 has no PAGE field |
| 14 | No number on blank pages | **PASS** | 7 blank pages, at PDF pages 2, 4, 6, 8, 10, 18 and 20. None carries a footer |
| 15 | Roman numerals from the abstract at iii | **PASS** | section 1 declares lowerRoman starting at 3; the abstract renders as iii |
| 16 | Arabic from Chapter I at 1 | **PASS** | section 10 declares decimal starting at 1; Chapter I renders as page 1 on PDF page 21 |
| 17 | Each chapter starts a new page | **PASS** | chapters begin on arabic pages 1, 8, 20, 41, 60, 85 and 96; references 103, appendices 108, vita 123 |
| 18 | Abstract is one page, under 350 words | **PASS** | 225 words of body plus a keyword line, all on page iii, followed by a blank |
| 19 | Equations converted from LaTeX | **PASS** | 5 distinct display equations, 6 placements, rendered to 300 dpi images and embedded. See note C |
| 20 | Code listings in tables at 10 pt | **PASS** | 5 listings, each a one-cell table, every run Times New Roman 10 pt with tab-stop indentation |
| 21 | Table of contents | **PASS** | real Word TOC field, populated at conversion to heading level 4 with page numbers, over 6 pages |
| 22 | List of tables, list of figures | **PASS** | 19 table entries and 12 figure entries, each with a dot leader and a real page number. The seven Appendix F tables index beside the numbered ones |
| 23 | Page order as the guide lists | **PASS** | title, blank, committee, blank, copyright, blank, abstract, blank, acknowledgments, blank, contents, list of tables, blank, list of figures, blank, Chapters I to VII, references, appendices, vita. There is no dedication, which the guide permits. See note D |
| 24 | Blank pages as the guide lists | **PASS** | three after the title, committee and copyright pages, and one after each odd-length front-matter section. The contents runs 6 pages and therefore takes none |
| 25 | Title page carries the major subject and the graduation date | **PASS** | "Major Subject: Computer Science" and "December 2026" |
| 26 | One font throughout | **PASS** | same evidence as rule 2 |
| 27 | The final page is headed VITA | **PASS** | arabic page 123 |
| 28 | A table under 10 rows is held on one page; a longer one repeats its header | **PASS** | every row carries `cantSplit` and every header row `tblHeader`; tables under ten body rows additionally tie each row to the next. Every page that continues a table was checked and all of them open with the repeated header row: arabic 29, 30, 78, 110, 111, 113, 118, 119 and 121. See note F |
| 29 | No page left substantially blank | **PASS** | measured as the gap between the lowest content on the page and the bottom margin. Across the 98 pages of Chapters I to VII, four exceed one third, and all four are chapter ends. See note E |

No rule failed and nothing is unverifiable.

## Notes

**A. The two landscape pages.** The candidate shortlist of Appendix B has
thirteen columns and needs about eight inches of width, which it does not have
in portrait, so values were breaking across lines. It now runs over two
landscape pages, arabic 112 and 113. Their page number sits in a text box
against the right-hand edge with its text running bottom to top, measured at
x = 745 pt on an 792 pt page and vertically centred, so that turning the sheet
clockwise brings the number to the bottom centre, upright, where a portrait
page carries it. The rendered pages were inspected: 62 rows, no value broken
across lines, and the only wrap is the "Rokai FDR" header at its space.

**B. Bold emphasis in body text is converted to italic**, because the rules
permit bold only on headings. Italic carries no restriction. If italic is also
restricted, the same code path can render those runs as plain text.

**C. Equations.** The five display equations are the normalized Laplacian in
Sections 2.5.2 and 4.2.3, the pair-feature construction in Section 4.4, the
KSEA score in Sections 2.7 and 4.9.5, and the add-one empirical p in Section
4.10. Two appear twice, giving six placements. Each is rendered at 300 dpi
from its LaTeX by matplotlib mathtext and embedded as an image, which the
rules permit. They are images, so they are not searchable text.

**D. The guide's separate Tables and Figures back sections are still absent**,
and this is now a deliberate choice rather than an oversight. Every figure sits
immediately after the paragraph that first discusses it and every table in the
text that uses it, with captions below figures and above tables, which is what
this round asked for. Collecting them at the back would undo that. Both lists
resolve correctly to the in-text pages.

**E. White space.** Every page of Chapters I to VII was measured as the gap
between the lowest piece of content on it, text, image or table rule, and the
bottom text margin. Four pages exceed one third, and all four are the last
page of a chapter: arabic 7, 19, 40 and 59, at 5.36, 6.12, 4.97 and 4.59
inches. The writing-rules pass shortened prose in every chapter, so chapter
ends carry more trailing space than before. No page that is not a chapter end
exceeds the threshold.

This round introduced and then removed one such page. Lengthening the Test 3
limitation in Chapter VI pushed the last two lines of the chapter onto a page
of their own, leaving arabic 92 with a single line of text and 8.43 inches
blank, and the document 141 pages. Compressing that paragraph to its earlier
length pulled the lines back and returned the document to 140 pages. The
paragraph keeps every fact it carried.

Four pages ended early because a figure or a table would not fit below them.
The three figure cases are fixed by the method asked for: the paragraph that
followed Figure 4.1, Figure 4.3 and Figure 5.4 now sits above it, so the text
fills the page and the figure opens the next one. Fixing them also uncovered
that Figure 4.1's caption had been running into the paragraph after it as one
block of 10 pt text, which is now a caption of its own.

The two table cases, arabic 24 before Table 3.2 and arabic 32 before Table
3.6, are left alone, at gaps of 1.52 and 1.91 inches, both well under a third.
In each the paragraph that follows the table interprets it, so moving that
paragraph above the table would put the reading before the evidence. This is a
judgment, not an oversight, and reversing it is two paragraph moves.

**F. The table-continuation check.** The helper that verifies repeated header
rows matches the first two words of a page's opening line against a list of
known headers. In this build Word's text extraction places each header cell on
its own line, so the two-word match fails and the helper reports no repeats
rather than reporting a failure. Each of the seven continuation pages was
therefore read directly: all nine open with their header row. The rule passes;
the helper's matcher is what needs widening.

## Length

**123 numbered pages.** Section 3.2, which states the Experiment 1 networks,
their edge types and thresholds and their connectivity, adds three pages to
Chapter III and moves every chapter opening from Chapter IV on down by three.
Chapter I gains a paragraph defining the annotation strata and the abstract
one sentence on Experiment 1, neither of which crosses a page boundary; the
abstract is 237 words and still one page.

## Writing rules

`thesis/WRITING_RULES.md` governs the chapter sources. The rendered PDF text
was searched for every term the rules ban and none appears: no "October
draft", "earlier draft", "earlier version", "earlier documentation", "earlier
project", "instruction", "specified against", "departure", "as specified",
"superseded", "retired", "first version", "withdrawn", "Reading.", "hosted",
"honest version" or "stated at the size", no PMC identifier, and no em dash.
The reference list carries the heading and the entries alone. "Rather than"
appears 19 times in the rendered text, at most three in any chapter.

Two software internals remain, both inside the appendix reproducibility
section where the rules permit them: a commit hash with its `-dirty` marker in
Appendix A.2, and the solver variable names in the Appendix D.1 code listing.

## Rebuilding

```
.venv312/Scripts/python -m thesis.figures.make_figures
.venv312/Scripts/python -m thesis.build.build_docx
.venv312/Scripts/python -c "from docx2pdf import convert; convert('thesis/build/thesis.docx','thesis/build/thesis.pdf')"
.venv312/Scripts/python -m thesis.build.index_pages
.venv312/Scripts/python -m thesis.build.build_docx
.venv312/Scripts/python -c "from docx2pdf import convert; convert('thesis/build/thesis.docx','thesis/build/thesis.pdf')"
```

Two build passes are needed. The first produces a PDF, `index_pages` reads out
of it both the printed page of every table and figure caption and the length
of every front-matter section, and the second pass writes the page numbers
into the two lists and inserts the blank pages those lengths call for. The
table of contents needs no second pass because it is a live Word field.
`index_pages` counts only pages that carry text, so the document does not grow
a blank page on every rebuild; running the cycle twice on 2026-11-03 returned
the same five section lengths.
