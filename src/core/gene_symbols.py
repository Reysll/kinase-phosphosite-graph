"""STRING identifiers to this project's gene symbols.

Replaces `data/raw/gene_protein.csv`, which was truncated at the Excel row
limit of 1,048,575 and so could not map 1,875 of the 16,185 ENSP ids in the
PPI file, losing 25,618 of 472,000 PPI rows. The replacement is STRING's own
`9606.protein.info.v12.5.txt.gz`, one row per protein, which maps every id.

Swapping the file in is not enough on its own. STRING's `preferred_name` and
the old file disagree on 261 symbols, in both directions, and node ids here are
`PROTEIN:GENENAME`, so an unresolved disagreement silently moves a node. The
convention, per Salvador 2026-11-03:

    use the gene symbol PhosphoSitePlus uses for the same protein, and where
    PSP has no entry, the symbol from the liver data's UniProt accession

"the same protein" is decided by UniProt accession, not by matching symbol
strings, so `9606.protein.aliases.v12.5.txt.gz` is read as well: it carries
`UniProt_AC` for 19,399 of the 19,699 proteins. A protein no accession resolves
keeps STRING's preferred_name, and anything that resolves two ways is reported
as ambiguous rather than guessed at.
"""

from __future__ import annotations

import gzip
from collections import defaultdict
from pathlib import Path
from typing import Dict, Tuple

import pandas as pd

from src.core.io_utils import read_table
from src.core.normalize import normalize_protein


def _open_text(path):
    p = str(path)
    if p.endswith(".gz"):
        return gzip.open(p, "rt", encoding="utf-8", errors="ignore")
    return open(p, "r", encoding="utf-8", errors="ignore")


def read_string_protein_info(path: str | Path) -> Dict[str, str]:
    """ENSP id to gene symbol, from STRING's protein.info table.

    Columns: #string_protein_id, preferred_name, protein_size, annotation.
    Keyed both with and without the "9606." prefix, because PTMcode2 rows carry
    the bare form.
    """
    out: Dict[str, str] = {}
    with _open_text(path) as fh:
        header = fh.readline()
        if "string_protein_id" not in header:
            raise ValueError(f"{path} does not look like a STRING protein.info file")
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            ensp, name = parts[0].strip(), normalize_protein(parts[1])
            if not ensp or not name:
                continue
            out[ensp] = name
            if "." in ensp:
                out[ensp.split(".", 1)[1]] = name
    return out


def _ensp_to_accessions(aliases_path: str | Path) -> Dict[str, list]:
    """ENSP id to its UniProt accessions, in file order."""
    out: Dict[str, list] = defaultdict(list)
    with _open_text(aliases_path) as fh:
        fh.readline()
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3 or parts[2] != "UniProt_AC":
                continue
            out[parts[0].strip()].append(parts[1].strip())
    return dict(out)


def _psp_accession_symbols(psp_path: str | Path) -> Dict[str, str]:
    """UniProt accession to gene symbol, human rows of PhosphoSitePlus only.

    Both sides of each row are used: a kinase by GENE/KIN_ACC_ID and a
    substrate by SUB_GENE/SUB_ACC_ID.

    GENE, not KINASE. KINASE holds PhosphoSitePlus display names, MEK2 for
    MAP2K2 and CK2A1 for CSNK2A1, while GENE holds the gene symbol, which is
    what `all_kinases` builds kinase node ids from. Reading KINASE here would
    rename 174 kinases away from the ids the rest of the graph uses.
    """
    df = read_table(psp_path)
    out: Dict[str, str] = {}
    pairs = (
        ("KIN_ACC_ID", "GENE", "KIN_ORGANISM"),
        ("SUB_ACC_ID", "SUB_GENE", "SUB_ORGANISM"),
    )
    for acc_col, gene_col, org_col in pairs:
        sub = df.loc[df[org_col].astype(str).str.strip().str.lower() == "human"]
        for acc, gene in zip(sub[acc_col], sub[gene_col]):
            if pd.isna(acc) or pd.isna(gene):
                continue
            a = str(acc).strip().split("-")[0]
            g = normalize_protein(gene)
            if a and g and g != "NAN":
                out.setdefault(a, g)
    return out


def _liver_accession_symbols(liver_xlsx: str | Path) -> Dict[str, str]:
    """UniProt accession to gene symbol, from both liver sheets."""
    out: Dict[str, str] = {}
    for sheet, acc_col in (
        ("Phosphorylation", "Protein Accession"),
        ("ProteinExpression", "Accession"),
    ):
        df = pd.read_excel(liver_xlsx, sheet_name=sheet, header=1)
        for acc, gene in zip(df[acc_col], df["Gene Symbol"]):
            if pd.isna(acc) or pd.isna(gene):
                continue
            a = str(acc).strip().split(";")[0].split("-")[0]
            g = normalize_protein(gene)
            if a and g and g != "NAN":
                out.setdefault(a, g)
    return out


def build_symbol_aliases(
    info_path: str | Path,
    aliases_path: str | Path,
    psp_path: str | Path,
    liver_xlsx: str | Path | None = None,
    accession_symbols: Dict[str, str] | None = None,
) -> Tuple[Dict[str, str], Dict[str, list], set, dict]:
    """STRING preferred_name to the symbol this project uses for that protein.

    Returns (aliases, ambiguous, confirmed, stats). `aliases` holds only the
    symbols that actually change. `ambiguous` holds every STRING symbol that
    resolved two different ways, left unchanged and reported rather than
    guessed. `confirmed` holds the symbols an accession lookup resolved to
    themselves, so a symbol that is neither renamed nor confirmed is one no
    accession reached.

    The second source, used where PhosphoSitePlus has no entry, is the data's
    own accession-to-symbol map: read from `liver_xlsx`, or passed directly as
    `accession_symbols` for data that is not that workbook. It keeps the
    "liver" names in `stats` either way.
    """
    if (liver_xlsx is None) == (accession_symbols is None):
        raise ValueError("give exactly one of liver_xlsx and accession_symbols")
    info = read_string_protein_info(info_path)
    accessions = _ensp_to_accessions(aliases_path)
    psp = _psp_accession_symbols(psp_path)
    if accession_symbols is not None:
        liver = {a: normalize_protein(g) for a, g in accession_symbols.items() if a and g}
    else:
        liver = _liver_accession_symbols(liver_xlsx)

    resolved: Dict[str, set] = defaultdict(set)
    source: Dict[str, set] = defaultdict(set)

    for ensp, preferred in info.items():
        if "." not in ensp:  # the prefixed key is enough; skip the bare duplicate
            continue
        accs = accessions.get(ensp, [])
        # Every accession is consulted, not just the first to hit, so that an
        # ENSP whose accessions disagree surfaces as ambiguous instead of
        # resolving to whichever one the file happened to list first. PSP wins
        # over the liver data when both have an entry, per the convention.
        hits = {psp[a] for a in accs if a in psp}
        which = "psp"
        if not hits:
            hits = {liver[a] for a in accs if a in liver}
            which = "liver"
        if not hits:
            continue
        resolved[preferred] |= hits
        source[preferred].add(which)

    aliases: Dict[str, str] = {}
    ambiguous: Dict[str, list] = {}
    confirmed: set = set()
    from_psp = 0
    from_liver = 0
    for preferred, targets in resolved.items():
        if len(targets) > 1:
            ambiguous[preferred] = sorted(targets)
            continue
        target = next(iter(targets))
        if target == preferred:
            confirmed.add(preferred)
            continue
        aliases[preferred] = target
        if "psp" in source[preferred]:
            from_psp += 1
        else:
            from_liver += 1

    stats = {
        "string_proteins": len({e for e in info if "." in e}),
        "ensp_with_accession": len(accessions),
        "psp_accessions": len(psp),
        "liver_accessions": len(liver),
        "symbols_confirmed_unchanged": len(confirmed),
        "symbols_renamed": len(aliases),
        "renamed_from_psp": from_psp,
        "renamed_from_liver": from_liver,
        "ambiguous": len(ambiguous),
    }
    return aliases, ambiguous, confirmed, stats
