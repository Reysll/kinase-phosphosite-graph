"""Check that every cross-reference in the thesis resolves to something that exists.

    .venv312/Scripts/python -m thesis.build.xref_check

Reads the chapter sources the build uses and reports any reference to a
section, table, figure or appendix that has no target. Written for the
restructure, where sections and tables were renumbered several times, so a
dangling reference is the likely failure and the format check cannot see it.

Exits non-zero when anything dangles.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

CH = Path("thesis/chapters")
FILES = [
    "abstract.md",
    "chapter_01_introduction.md",
    "chapter_02_background.md",
    "chapter_03_data_and_graph_v2.md",
    "chapter_04_methods_v2.md",
    "chapter_05_results_v2.md",
    "chapter_06_discussion.md",
    "chapter_07_conclusion.md",
    "appendices.md",
]

HEADING_RE = re.compile(r"^#{1,4}\s+([A-Z]?\.?[\d.]+|APPENDIX [A-Z])[: ]", re.M)
SECTION_DEF_RE = re.compile(r"^#{2,4}\s+([A-Z]\.\d+(?:\.\d+)*|\d+(?:\.\d+)+)\s", re.M)
APPENDIX_DEF_RE = re.compile(r"^#\s+APPENDIX ([A-Z]):", re.M)
TABLE_DEF_RE = re.compile(r"^\*\*Table ([A-Z]|\d+)\.(\d+)\.?\*\*", re.M)
FIGURE_DEF_RE = re.compile(r"^\*\*Figure ([A-Z]|\d+)\.(\d+)\.?\*\*", re.M)

SECTION_REF_RE = re.compile(r"\bSections?\s+((?:[A-Z]\.)?\d+(?:\.\d+)*)")
TABLE_REF_RE = re.compile(r"\bTables?\s+([A-Z]|\d+)\.(\d+)")
FIGURE_REF_RE = re.compile(r"\bFigures?\s+([A-Z]|\d+)\.(\d+)")
APPENDIX_REF_RE = re.compile(r"\bAppendix ([A-Z])\b")


def main() -> None:
    text = {f: (CH / f).read_text(encoding="utf-8") for f in FILES}
    whole = "\n".join(text.values())

    sections = set(SECTION_DEF_RE.findall(whole))
    # a chapter heading defines its own number, so "Section 5" style refs resolve
    sections |= {s.split(".")[0] for s in sections}
    appendices = set(APPENDIX_DEF_RE.findall(whole))
    sections |= {f"{a}.{n}" for a in appendices for n in range(1, 20) if f"{a}.{n}" in sections}
    tables = {f"{a}.{b}" for a, b in TABLE_DEF_RE.findall(whole)}
    figures = {f"{a}.{b}" for a, b in FIGURE_DEF_RE.findall(whole)}

    print(
        f"defined: {len(sections)} sections, {len(tables)} tables, "
        f"{len(figures)} figures, {len(appendices)} appendices"
    )

    bad: list[str] = []
    for f, t in text.items():
        for ln_no, line in enumerate(t.splitlines(), 1):
            for m in SECTION_REF_RE.finditer(line):
                if m.group(1) not in sections:
                    bad.append(f"{f}:{ln_no}: Section {m.group(1)} has no heading")
            for m in TABLE_REF_RE.finditer(line):
                key = f"{m.group(1)}.{m.group(2)}"
                if key not in tables:
                    bad.append(f"{f}:{ln_no}: Table {key} has no caption")
            for m in FIGURE_REF_RE.finditer(line):
                key = f"{m.group(1)}.{m.group(2)}"
                if key not in figures:
                    bad.append(f"{f}:{ln_no}: Figure {key} has no caption")
            for m in APPENDIX_REF_RE.finditer(line):
                if m.group(1) not in appendices:
                    bad.append(f"{f}:{ln_no}: Appendix {m.group(1)} does not exist")

    if bad:
        print(f"\n{len(bad)} dangling references:")
        for b in bad:
            print("  " + b)
        sys.exit(1)
    print("every cross-reference resolves")


if __name__ == "__main__":
    main()
