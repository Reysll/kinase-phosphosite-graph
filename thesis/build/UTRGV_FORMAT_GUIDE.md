# UTRGV Graduate College formatting rules, as given

The rules this thesis is built and checked against. Recorded here on
2026-11-03 so that `FORMAT_CHECK.md` can cite a rule rather than an intention,
and so the two rules previously marked UNVERIFIABLE can be checked.

`thesis/build/build_docx.py` implements them. `FORMAT_CHECK.md` reports the
result of checking the rendered PDF against each one.

## 1. Page order

1. Title page
2. blank, no page number
3. Committee page
4. blank
5. Copyright page
6. blank
7. Abstract, the first numbered page, iii
8. blank, only if the abstract is one page
9. Dedication, optional, then blank
10. Acknowledgments, optional, then blank
11. Table of Contents, then blank only if its page count is odd
12. List of Tables, only if there is more than one table, then blank only if odd
13. List of Figures, only if there is more than one figure, then blank only if odd
14. Chapters, each starting on a new page
15. Tables
16. Figures
17. References
18. Appendices
19. Vita

## 2. Numbering

- Blank pages carry no page number.
- The title, committee and copyright pages carry no page number.
- Lower-case roman numerals begin on the abstract at iii.
- Arabic numerals begin on the first page of Chapter I at 1.
- Page numbers are centred, half an inch from the bottom of the page.

## 3. Title page content

The title page lists the major subject, Computer Science, and the graduation
month and year, December 2026.

## 4. Type

- Letter page size, 8.5 by 11 inches.
- Times New Roman, 12 pt, black.
- 10 pt is permitted in tables, figures and appendices.
- The same font is used throughout, which includes code listings.
- Body text is double spaced with indented first lines.
- Preliminary pages carry no space before or after their paragraphs.
- Bold is permitted only on heading levels 1 to 4.
- A two-inch top margin on any page carrying a section header, one inch
  elsewhere.
- Equations are set as Word equations or as clean images.
- Code listings are set in tables at 10 pt.

## How the blank-page rules are implemented

Three of the blank-page rules are conditional, and they state the same
condition three ways: a blank follows the abstract if the abstract is one page,
and follows the Table of Contents and each list if its page count is odd. The
build applies the general form of that rule to every front-matter section after
the copyright page, adding a blank page when the section occupies an odd number
of pages, so each front-matter section begins on a recto. A one-page abstract is
the odd case the rule names explicitly, so the two readings agree wherever the
guide is explicit.

Section page counts are not known until the document has been rendered, so the
build takes them from the previous pass's PDF. `index_pages.py` records them in
`page_index.json` alongside the table and figure page numbers, and the next
pass inserts the blanks. Blank pages carry no extractable text, so they are
skipped when the counts are recomputed, which makes the measurement stable
across rebuilds rather than growing a blank page on every pass.

A blank page needs an empty footer, and in Word a footer belongs to a section,
so each blank page in the numbered front matter is its own Word section with
page numbering suppressed. The page still consumes a number in the sequence; it
simply does not print one. In the unnumbered front matter, before the abstract,
no section break is needed because nothing in that region prints a number at
all.

For the abstract to print iii, the two pages before it in the sequence must be
i and ii. The build counts the title page as i and the committee page as ii.
This is the only assignment consistent with the rule that the abstract is the
first numbered page and that it is iii, given that the copyright page and the
blanks print nothing.

## Two points where the thesis departs from the order above, by the author's choice

**Items 15 and 16, Tables and Figures as separate sections.** The order above
places a Tables section and a Figures section between the last chapter and the
references, which is the layout for a thesis that collects all of its tables
and all of its figures at the back. This thesis does not. Its tables are set in
the text that discusses them, and each of Chapters III, IV and V ends with a
numbered section collecting that chapter's figures. The List of Tables and the
List of Figures resolve correctly to those pages. Nothing is missing, but the
two back sections the order names are absent because their content is
distributed. This is recorded rather than silently resolved, because moving
every table and figure to the back is a presentational decision for the author
and the chair, not a build setting.

**Item 9, the dedication.** Omitted. The guide marks it optional and the author
elected to omit it, so neither the dedication page nor its following blank is
present.

## ProQuest Rev 1 notes (added 2026-11-12)

These refine the rules above; where they differ, these govern. `format_check.py`
checks each one on the rendered PDF.

- Front-matter headers (ABSTRACT, ACKNOWLEDGMENTS, TABLE OF CONTENTS, LIST OF
  TABLES, LIST OF FIGURES) are not bold.
- Blank pages are neither numbered nor counted: the section after a blank page
  continues the numbering as if the blank were absent.
- Title page: the title as an inverted pyramid of three lines; two double
  spaces after the degree, three after the major subject; the university and
  the date, the last two lines, single spaced; equal spacing above, so the date
  sits at the bottom one-inch margin.
- Committee page: the same title, the name block and the committee names
  single spaced, a blank line before COMMITTEE MEMBERS, the date at the bottom
  margin.
- Abstract: a first paragraph with the thesis details, "Leon Lopez, Salvador,
  Title. Master of Science (MS), December, 2026, N pp., N tables, N figures, N
  references.", computed from the built document. No blank page follows a
  two-page abstract.
- Table of contents and the two lists: "Page" above the numbers at the right
  margin; no bold; numbers at the right one-inch margin; no TABLE OF CONTENTS
  self-entry; roman numbering continuing correctly (v or vi); the full first
  sentence of each title; a hanging indent, with each entry's text ending about
  half an inch before the numbers; figures numbered in order of appearance.
- Chapter headers: not bold, two lines, uppercase, double spaced, no
  punctuation ("CHAPTER I" then "INTRODUCTION").
- Level 1 headings (two-digit numbers) centered and bold, and every chapter
  starts with one. Level 2 (three-digit) left and bold. Level 3 indented, bold,
  not italic, ending with a period, with the text on the same line, used only
  after a Level 2.
- Every table and figure is titled "Table 3.1:" or "Figure 3.1:", with a
  colon; titles single spaced and at one font size; figures centered; table
  columns fitted to their content; "Table X continued" at the top left of a
  continuation page; no blank line at the top of a page.
- References single spaced within an entry, double spaced between entries,
  with a hanging indent.
- Appendices: no summary paragraph; a title page per appendix with its header
  at the two-inch top margin, two lines, not bold ("APPENDIX A" then the
  title); every appendix table titled and listed; landscape page numbers on
  the left margin.
- Vita: the degree stated as earned (Master of Science in Computer Science,
  The University of Texas Rio Grande Valley, December 2026).
