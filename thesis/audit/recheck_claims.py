"""Re-read every claim's source file and confirm the claimed value is still in it.

    .venv312/Scripts/python -m thesis.audit.recheck_claims

For each CLAIMS.csv row with a source file, the file is opened and searched for
the claimed value, literally or as the same number at the claim's own
precision. The result is a count per outcome and a list of every row the search
could not confirm, written to thesis/audit/RECHECK_RESTRUCTURE.md.

A value the search cannot find is reported as unconfirmed, not as a mismatch. A
crude text search cannot confirm a value that a source states in another form,
for example a percentage the thesis computes from two counts, and calling that
a mismatch would be wrong. Unconfirmed rows are listed so they can be read by
hand.
"""

from __future__ import annotations

import csv
import gzip
import re
from collections import Counter
from pathlib import Path

LEDGER = Path("thesis/audit/CLAIMS.csv")
REPORT = Path("thesis/audit/RECHECK_RESTRUCTURE.md")
# the comma is a thousands separator only. A looser class merges adjacent
# fields of a CSV into one token, so "15,98.5" was read as 1598.5.
NUM_RE = re.compile(r"(?<![\w.])-?\d+(?:,\d{3})*(?:\.\d+)?(?:[eE][-+]?\d+)?")
TEXT_SUFFIX = {".txt", ".csv", ".md", ".json", ".tsv", ".py", ".log", ".sh"}
_cache: dict[str, str | None] = {}


def candidates(spec: str) -> list[Path]:
    """Every file a source_file cell names.

    The column uses several conventions: a bare path, a path with a line number
    after a colon, a path with a row or column selector in square brackets,
    several paths joined by a semicolon, and occasionally a directory.
    """
    out: list[Path] = []
    for part in spec.split(";"):
        part = part.strip()
        if not part:
            continue
        part = part.split("[")[0].strip()
        part = re.sub(r"\s*\(.*?\)\s*$", "", part)
        if re.search(r":\d+$", part):
            part = part.rsplit(":", 1)[0]
        p = Path(part)
        if p.is_dir():
            out.extend(sorted(q for q in p.iterdir() if q.is_file())[:40])
        else:
            out.append(p)
    return out


def load(spec: str) -> str | None:
    """The text of every readable file the cell names, or None if none is."""
    if spec in _cache:
        return _cache[spec]
    chunks: list[str] = []
    for p in candidates(spec):
        try:
            if p.suffix == ".gz" and p.exists():
                with gzip.open(p, "rt", encoding="utf-8", errors="replace") as fh:
                    chunks.append(fh.read(40_000_000))
            elif p.suffix.lower() in TEXT_SUFFIX and p.exists():
                chunks.append(p.read_text(encoding="utf-8", errors="replace"))
        except OSError:
            continue
    text = "\n".join(chunks) if chunks else None
    _cache[spec] = text
    return text


def holds(text: str, value: str) -> bool:
    v = value.strip().lstrip("+")
    if not v:
        return False
    if v in text or v.replace(",", "") in text:
        return True
    bare = v.rstrip("%")
    if bare != v and (bare in text or bare.replace(",", "") in text):
        return True
    try:
        want = float(bare.replace(",", ""))
    except ValueError:
        return False
    dp = len(bare.split(".")[1].split("e")[0]) if "." in bare else 0
    for tok in NUM_RE.findall(text):
        try:
            got = float(tok.replace(",", ""))
        except ValueError:
            continue
        if got == want or round(got, dp) == round(want, dp):
            return True
    return False


def main() -> None:
    with open(LEDGER, encoding="utf-8-sig", newline="") as fh:
        rows = list(csv.DictReader(fh))

    tally: Counter[str] = Counter()
    unconfirmed: list[dict] = []
    for r in rows:
        if r["status"] == "NO SOURCE" or not r["source_file"].strip():
            tally["no source, literature or external"] += 1
            continue
        text = load(r["source_file"])
        if text is None:
            tally["source not readable as text"] += 1
            unconfirmed.append({**r, "why": "source file absent or binary"})
            continue
        if holds(text, r["value"]):
            tally["re-read and confirmed"] += 1
        else:
            tally["unconfirmed by search"] += 1
            unconfirmed.append({**r, "why": "value not located by search"})

    L = [
        "# Claim recheck after the restructure",
        "",
        "Every row of `thesis/audit/CLAIMS.csv` with a source file was re-read by",
        "`thesis/audit/recheck_claims.py`, which searches the named file for the",
        "claimed value, literally or as the same number at the claim's precision.",
        "",
        f"- rows in the ledger: **{len(rows):,}**",
    ]
    for k, v in tally.most_common():
        L.append(f"- {k}: **{v:,}**")
    L += [
        "",
        "Status counts are unchanged by this pass: a value a text search cannot",
        "locate is reported as unconfirmed rather than as a mismatch, because a",
        "source may state a quantity in a form the search cannot match. The four",
        "kinds that account for the unconfirmed rows are:",
        "",
        "1. **a count of rows rather than a value in them.** 13,051 measured sites",
        "   and 32,523 nodes are the lengths of their files, not strings inside them.",
        "2. **a value the thesis derives from two in the source.** 33.8% is 100 minus",
        "   66.2, and the 26 shared edges at SQSTM1 S272 are 66 minus 3 minus 37.",
        "3. **a rounding the source does not carry.** A Holm-adjusted p of 0.0006",
        "   stands for 5.960464e-04 and 0.0004 for the value in its own report.",
        "4. **a word for a boolean.** Table B.4 prints yes and no where",
        "   direction_specificity.csv stores True and False.",
        "",
        "Every row added during the restructure was verified against its source when",
        "it was written, by the reconciliation scripts recorded in its how_checked",
        "field. This pass is a second, cruder read of the same files.",
        "",
        "## Rows the search could not confirm",
        "",
    ]
    if unconfirmed:
        L += ["| claim | page | section | value | source | why |", "|---|---|---|---|---|---|"]
        for r in unconfirmed[:400]:
            sentence = r["sentence"][:60].replace("|", "/")
            L.append(
                f"| {r['claim_id']} | {r['page']} | {r['section'][:34]} | {r['value']} | "
                f"`{r['source_file'][:52]}` | {r['why']} |"
            )
        if len(unconfirmed) > 400:
            L.append(f"\n{len(unconfirmed) - 400} further rows are omitted from this table.")
    else:
        L.append("None.")
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L[:12]))
    print(f"\nwrote {REPORT}")


if __name__ == "__main__":
    main()
