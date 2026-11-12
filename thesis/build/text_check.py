"""Search the rendered PDF (and the chapter sources) for terms WRITING_RULES.md bans.

    .venv312/Scripts/python -m thesis.build.text_check [--chapters III IV]

Reports, per chapter of the PDF, every hit of: em dash, banned history and
instruction words, "Part A" to "Part D", missing-figure placeholders, file
paths and software internals, and the count of "rather than". The Oxford comma
is checked in the markdown sources, where list structure is visible: a comma
directly before "and" or "or" that closes a list of three or more items.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import sys

import pymupdf

sys.stdout.reconfigure(encoding="utf-8")

PDF = Path("thesis/build/thesis.pdf")
CH = Path("thesis/chapters")
BANNED = [
    "—",
    "October draft",
    "earlier draft",
    "earlier version",
    "earlier documentation",
    "earlier project",
    "instruction",
    "specified against",
    "departure from",
    "as specified",
    "superseded",
    "Supersedes",
    "retired",
    "first version",
    "withdrawn",
    "Reading.",
    "hosted",
    "honest version",
    "stated at the size",
    "a check rather than",
    "Draft 2026",
    "Part A",
    "Part B",
    "Part C",
    "Part D",
    "PART A",
    "PART B",
    "PART C",
    "PART D",
    "FIGURE TODO",
    "[TODO]",
    "outputs_v",
    "outputs/",
    ".py",
    ".csv",
    "src_prediction",
    "--",
    "v3 ",
    "v4 ",
    "v5 ",
    "commit ",
]
ROMAN = ["I", "II", "III", "IV", "V", "VI", "VII"]
# an Oxford comma: ", and" or ", or" after at least two earlier commas in the same sentence
OXFORD = re.compile(r"[^.;:]*,[^.;:,]*,[^.;:]*?, (and|or) ")


def chapters_text() -> dict[str, str]:
    doc = pymupdf.open(PDF)
    out, cur = {"front": ""}, "front"
    for page in doc:
        t = page.get_text()
        m = re.search(r"^CHAPTER ([IVX]+)\b", t, re.M)
        if m:
            cur = m.group(1)
        if re.search(r"^REFERENCES\s*$", t, re.M):
            cur = "references"
        if re.search(r"^APPENDIX A\b|^APPENDICES\s*$", t, re.M) and cur == "references":
            cur = "appendices"
        if re.search(r"^VITA\s*$", t, re.M):
            cur = "vita"
        out[cur] = out.get(cur, "") + t
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--chapters", nargs="*", default=None)
    a = ap.parse_args()
    txt = chapters_text()
    keys = a.chapters or list(txt)
    bad = 0
    for k in keys:
        t = txt.get(k, "")
        hits = {b: t.count(b) for b in BANNED if b in t}
        if k == "appendices":  # software internals are allowed in the reproducibility appendix
            hits = {
                b: n
                for b, n in hits.items()
                if b in ("—", "FIGURE TODO", "[TODO]")
                or b.startswith(("Part", "PART", "Draft", "Super"))
            }
        ra = t.count("rather than")
        print(
            f"{k:<12} rather than: {ra:>2}; "
            + ("; ".join(f"{b!r} x{n}" for b, n in hits.items()) or "clean")
        )
        bad += sum(hits.values())
    for f in sorted(CH.glob("*.md")):
        if f.stem.startswith(("chapter_0", "abstract", "appendices", "front")) and (
            f.stem in ("abstract", "appendices", "front_back_matter")
            or f.stem.endswith(("_v2", "discussion", "conclusion", "introduction", "background"))
        ):
            body = re.sub(r"<!--.*?-->", "", f.read_text(encoding="utf-8"), flags=re.S)
            body = re.sub(r"\n(?!\n)", " ", body)
            n = [m.group(0)[-80:] for m in OXFORD.finditer(body) if "|" not in m.group(0)]
            if n:
                print(f"possible Oxford commas in {f.name}: {len(n)}")
                for x in n[:6]:
                    print("    ..." + x.strip())
    print(f"total banned hits: {bad}")


if __name__ == "__main__":
    main()
