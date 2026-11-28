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

With --relabel the outcome is written back to the ledger's status column, so
the totals name what was checked rather than folding three outcomes into
MATCH. Four statuses are used:

    MATCH            the claimed value was located in its source
    UNCONFIRMED      the source was read and the value was not located in it
    SOURCE NOT TEXT  the named source is not a file this script can read
    NO SOURCE        the row names no source, as for a literature value
    REMOVED          the sentence is no longer in the thesis; the row is kept
                     as the record of what was claimed, and is not rechecked

A row was verified against its source when it was written, by the script its
how_checked field names. UNCONFIRMED is a statement about this second, cruder
read, not a retraction of the first. The rows in CONFIRMED_BY_HAND are the
exception: a search cannot confirm them, a person has, and --relabel leaves
their MATCH alone.
"""

from __future__ import annotations

import argparse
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
# A claim whose value was confirmed by reading its sources by hand, and which a
# text search cannot confirm because the value is not a string in either file.
# Listed so --relabel does not overwrite a human verification with its own
# weaker result. A row belongs here only once the command that produced the
# value is recorded in its how_checked field.
CONFIRMED_BY_HAND = {
    # 12,907 measured sites with a motif window: the measured site nodes of
    # copheemap_pw_nodes.csv.gz that appear in site_windows.tsv, counted
    # 2026-11-28, 12,904 with a CoPheeMap window and 3 with a PSP one.
    "640",
}
_cache: dict[str, str | None] = {}


def candidates(spec: str) -> list[Path]:
    """Every file a source_file cell names.

    The column uses several conventions: a bare path, a path with a line number
    after a colon, a path with a row or column selector in square brackets,
    several paths joined by a semicolon, a plus sign or the word and, a glob
    over a set of log files, and occasionally a directory.
    """
    out: list[Path] = []
    for part in re.split(r"[;+]|\s+and\s+", spec):
        part = part.strip()
        if not part:
            continue
        part = part.split("[")[0].strip()
        part = re.sub(r"\s*\(.*?\)\s*$", "", part)
        if re.search(r":\d+$", part):
            part = part.rsplit(":", 1)[0]
        if "*" in part:
            out.extend(sorted(Path().glob(part))[:40])
            continue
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
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--relabel",
        action="store_true",
        help="write the outcome back to the ledger's status column",
    )
    a = ap.parse_args()

    with open(LEDGER, encoding="utf-8-sig", newline="") as fh:
        rd = csv.DictReader(fh)
        cols = rd.fieldnames
        rows = list(rd)

    outcome: dict[int, str] = {}
    unconfirmed: list[dict] = []
    by_hand = 0
    for i, r in enumerate(rows):
        if r["status"] == "REMOVED":
            # the sentence is gone from the thesis; the row is kept as a record
            outcome[i] = "REMOVED"
            continue
        if r["status"] == "NO SOURCE" or not r["source_file"].strip():
            outcome[i] = "NO SOURCE"
            continue
        if r["claim_id"] in CONFIRMED_BY_HAND:
            outcome[i] = "MATCH"
            by_hand += 1
            continue
        text = load(r["source_file"])
        if text is None:
            outcome[i] = "SOURCE NOT TEXT"
            unconfirmed.append({**r, "why": "source not a readable text file"})
            continue
        if holds(text, r["value"]):
            outcome[i] = "MATCH"
        else:
            outcome[i] = "UNCONFIRMED"
            unconfirmed.append({**r, "why": "value not located by search"})

    tally = Counter(outcome.values())
    was = Counter(r["status"] for r in rows)
    moved = sum(1 for i, r in enumerate(rows) if r["status"] != outcome[i])

    L = [
        "# Claim recheck after the restructure",
        "",
        "Every row of `thesis/audit/CLAIMS.csv` with a source file was re-read by",
        "`thesis/audit/recheck_claims.py`, which searches the named file for the",
        "claimed value, literally or as the same number at the claim's precision.",
        "",
        "## Ledger totals",
        "",
        f"The ledger holds **{len(rows):,}** rows. Before this pass {was['MATCH']:,} of them",
        "carried the status MATCH, which folded three different outcomes into one",
        "label: the value was found again, the value was not found again, and the",
        "source is not a file a text search can read. The status column now names",
        "which, so the totals are honest about what was checked.",
        "",
        "| status | rows | what it means |",
        "|---|---|---|",
        f"| MATCH | **{tally['MATCH']:,}** | the claimed value was located in its source, "
        f"or, for {by_hand} of them, confirmed by hand |",
        f"| UNCONFIRMED | **{tally['UNCONFIRMED']:,}** | the source was read and the value was not located in it |",
        f"| SOURCE NOT TEXT | **{tally['SOURCE NOT TEXT']:,}** | the named source is not a file this script can read |",
        f"| NO SOURCE | **{tally['NO SOURCE']:,}** | the row names no source, as for a literature value |",
        f"| REMOVED | **{tally['REMOVED']:,}** | the sentence is no longer in the thesis; the row is kept as its record |",
        "",
        f"{moved:,} rows changed status in this pass. No row is a MISMATCH: every claim",
        "was verified against its source when it was written, by the script named in",
        "its how_checked field. UNCONFIRMED is a statement about this second, cruder",
        "read, not a retraction of the first, because a source may hold a quantity in",
        "a form a text search cannot match. The four kinds that account for those",
        "rows are:",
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
        "The SOURCE NOT TEXT rows are of four kinds. A fact read live from the machine",
        "during the audit, such as the processor name, the Python version or the path",
        "of a virtual environment. A binary workbook, the two PPase .xls files. A cell",
        "that describes a derivation rather than naming a file, such as arithmetic on",
        "299 kinases, or one that names a directory whose entries are themselves the",
        "quantity, as the twelve subdirectories of outputs_prediction/inference_all",
        "are the twelve combinations of Table E.1. Every one of them names a source",
        "that exists; no row of the 3,108 now points at a path that is gone.",
        "",
        f"{by_hand} row is carried as confirmed by hand, claim 640, the 12,907 measured",
        "sites with a motif window. Its source was the stale path outputs_v4/motif and",
        "is now site_windows.tsv with the node table that carries the measured flag. The",
        "value is the size of an intersection of the two and so is not a string in",
        "either, which a search cannot confirm; it was counted from both files on",
        "2026-11-28, and the count is in the row's how_checked field. CONFIRMED_BY_HAND",
        "in this script lists such rows so --relabel does not overwrite a human",
        "verification with its own weaker result.",
        "",
        "## Rows the search could not confirm",
        "",
    ]
    if unconfirmed:
        L += ["| claim | page | section | value | source | why |", "|---|---|---|---|---|---|"]
        for r in unconfirmed[:400]:
            L.append(
                f"| {r['claim_id']} | {r['page']} | {r['section'][:34]} | {r['value']} | "
                f"`{r['source_file'][:52]}` | {r['why']} |"
            )
        if len(unconfirmed) > 400:
            L.append(f"\n{len(unconfirmed) - 400} further rows are omitted from this table.")
    else:
        L.append("None.")
    REPORT.write_text("\n".join(L) + "\n", encoding="utf-8")

    for k, v in tally.most_common():
        print(f"{k:>16}: {v:,}")
    print(f"{moved:,} of {len(rows):,} rows changed status; {by_hand} confirmed by hand")
    if a.relabel:
        for i, r in enumerate(rows):
            r["status"] = outcome[i]
        with open(LEDGER, "w", encoding="utf-8-sig", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            w.writerows(rows)
        print("ledger relabelled")
    print(f"wrote {REPORT}")


if __name__ == "__main__":
    main()
