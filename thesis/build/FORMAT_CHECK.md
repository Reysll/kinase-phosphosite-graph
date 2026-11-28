# Format check

`thesis/build/thesis.pdf`, built 2026-11-27 by `thesis/build/rebuild.sh`
(three passes of `build_docx.py`, Word through `docx2pdf`, and `index_pages.py`),
checked by `thesis/build/format_check.py`. 183 PDF pages: 6 blank, roman iii to 17, arabic 1 to 159.

The rules are those of `thesis/build/UTRGV_FORMAT_GUIDE.md`, including the ProQuest
Rev 1 notes. Every rule is measured on the rendered PDF or on the document XML.

| # | Rule | Result | Evidence |
|---|---|---|---|
| 1 | Letter page size | PASS | page sizes in points: [(612, 792), (792, 612)] |
| 2 | Times New Roman throughout | PASS | embedded fonts: ['TimesNewRomanPS-BoldMT', 'TimesNewRomanPS-ItalicMT', 'TimesNewRomanPSMT'] |
| 3 | Front-matter headers not bold | PASS | 5 headers found, bold: none |
| 4 | Blank pages unnumbered | PASS | 6 blank pages, none with text |
| 5 | Roman numbering from iii, blank pages not counted | PASS | roman pages iii to 17 in sequence: True |
| 6 | Arabic from Chapter I at 1, continuous | PASS | arabic 1 to 159, 159 pages |
| 7 | Title page: inverted pyramid, last two lines single spaced, date at the bottom margin | PASS | title line widths [384, 234, 185] pt; date bottom at 718 pt (margin 720); university-to-date line pitch 14 pt |
| 8 | Committee page: blank line before COMMITTEE MEMBERS, date at the bottom margin | PASS | PDF page 3; gap above COMMITTEE MEMBERS 103 pt; date bottom 718 pt |
| 9 | Abstract opens with the UTRGV details paragraph, counts from the built document | PASS | Leon Lopez, Salvador, Context-Aware Kinase-Substrate Associa...; document: 177 pages with text, 51 tables, 13 figures |
| 10 | No blank page after a two-page abstract | PASS | abstract 2 page(s); next page has text |
| 11 | Contents: 'Page' label at the right margin, no self-entry, numbers at the right margin, no bold | PASS | 'Page' right edge 543 pt (margin 540); self-entry False; 161 entries, number right edges 543 to 543 pt |
| 12 | Contents begins at roman v or vi | PASS | contents begins on page 6 |
| 13 | LIST OF TABLES: 'Page' label, entries 'X.Y: first sentence', hanging indent, numbered in order | PASS | 51 entries of 51 captions; in order of appearance: True |
| 14 | LIST OF FIGURES: 'Page' label, entries 'X.Y: first sentence', hanging indent, numbered in order | PASS | 13 entries of 13 captions; in order of appearance: True |
| 15 | Chapter headers: two lines, uppercase, not bold, no punctuation | PASS | 7 chapters; e.g. 'CHAPTER I' / 'INTRODUCTION' |
| 16 | Level 1 headings centered and bold | PASS | 78 Level 1 headings, centered: 78 |
| 17 | Level 3 headings indented, bold, not italic, ending with a period, run in | PASS | run-in Level 3 headings found: ['The defect.', 'The repair.', 'A remaining limitation.'] |
| 18 | Every table and figure titled 'Table X.Y:' or 'Figure X.Y:' | PASS | 51 tables, 13 figures; old-style captions: none |
| 19 | Figures centered | PASS | 14 figure images, max offset from center 0.0 pt |
| 20 | 'Table X continued' at the top left of each continuation page | PASS | continuation pages: {'Table 5.13': [126], 'Table 5.14': [130, 131]}; splits recorded: ['Table 5.13', 'Table 5.14'] |
| 21 | References single spaced within, double between, hanging indent | PASS | 32 entries; hanging indent 0.5 in, single spacing, 12 pt after: True |
| 22 | A title page per appendix: two lines at the 2-inch margin, not bold | PASS | 7 of 7 appendices; header tops at [144] pt (2 in = 144) |
| 23 | Landscape page numbers on the left margin | PASS | landscape pages [165]; number x [25] |
| 24 | Vita states the degree as earned | PASS | Master of Science in Computer Science, The University of Texas Rio Grande Valley, December 2026 |
| 25 | No blank line at the top of a page | PASS | pages whose first line sits one line low: none |

25 of 25 rules pass.

## Rebuilding

```
bash thesis/build/rebuild.sh
.venv312/Scripts/python -m thesis.build.format_check
.venv312/Scripts/python -m thesis.build.text_check
```

Three passes are needed: each pass reads the previous PDF for the printed page of
every caption and heading, the front-matter section lengths (which set the blank
pages and the roman start of each section), the rows at which tables break, and
the page, table and figure counts quoted in the abstract.
