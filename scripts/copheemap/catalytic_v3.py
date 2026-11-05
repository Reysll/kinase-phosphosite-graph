"""Flag candidate kinases with no kinase catalytic domain.

    .venv312/Scripts/python -I scripts/copheemap/catalytic_v3.py

Run with -I: it reads a downloaded UniProt table. It imports only pandas.

A candidate kinase (is_kinase in the CoPheeMap graph, 435) is catalytic = yes
when its reviewed UniProt entry has

  - Pfam PF00069 (Pkinase) or PF07714 (PK_Tyr_Ser-Thr), or
  - the UniProt keyword "Kinase" together with a kinase domain feature: a
    DOMAIN note containing "kinase" (Protein kinase, Alpha-type protein
    kinase, Histidine kinase, Phosphagen kinase), or "PI3K/PI4K catalytic"
    or "PIPK". The last two are added because they are the catalytic domains
    of ATM, ATR, MTOR, PRKDC, SMG1, the PI3Ks and PIP4K2A, which carry no
    domain note with the word kinase in it.

Otherwise catalytic = no. The basis column says which test was met or why
none was.

Gene names are matched to the primary gene name, then a synonym, then the
reference proteome's ID mapping (data/processed/copheemap/uniprot). A fusion
such as BCR/ABL is catalytic when either partner is. A name matching more
than one reviewed entry is catalytic when any of them is.

Input, downloaded on 2026-11-05 (UniProt release 2026_04) into its own
directory:

    curl -sS -f --compressed -o data/processed/copheemap/uniprot_features/human_reviewed_features.tsv.gz \\
      "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=tsv&fields=accession,id,gene_primary,gene_synonym,xref_pfam,ft_domain,keyword&query=%28organism_id%3A9606%29%20AND%20%28reviewed%3Atrue%29"

Writes outputs_v3/catalytic/kinases_catalytic.csv and catalytic_report.txt.
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path

import pandas as pd

FEATURES = Path("data/processed/copheemap/uniprot_features/human_reviewed_features.tsv.gz")
IDMAP = Path("data/processed/copheemap/uniprot/UP000005640_9606.idmapping.gz")
NODES = Path("outputs_v3/graph/copheemap_nodes.csv.gz")
OUT = Path("outputs_v3/catalytic")

KINASE_PFAM = ("PF00069", "PF07714")
EXTRA_DOMAINS = ("PI3K/PI4K catalytic", "PIPK")


def _entry_call(r: pd.Series) -> tuple[bool, str]:
    pfam = [x for x in r["Pfam"].split(";") if x]
    hit = [p for p in KINASE_PFAM if p in pfam]
    if hit:
        return True, "Pfam " + "+".join(hit)
    keyword = "Kinase" in r["Keywords"].split(";")
    domains = list(dict.fromkeys(re.findall(r'/note="([^"]+)"', r["Domain [FT]"])))
    kdom = [d for d in domains if "kinase" in d.lower() or d in EXTRA_DOMAINS]
    if keyword and kdom:
        return True, "keyword Kinase + domain " + kdom[0]
    if keyword:
        return False, "keyword Kinase, no kinase domain"
    return False, "no Kinase keyword, no kinase domain"


def main() -> None:
    u = pd.read_csv(FEATURES, sep="\t", dtype=str).fillna("")
    u = u.set_index("Entry", drop=False)

    primary: dict[str, list[str]] = {}
    synonym: dict[str, list[str]] = {}
    for acc, p, s in zip(u["Entry"], u["Gene Names (primary)"], u["Gene Names (synonym)"]):
        for g in p.split(";"):
            if g.strip():
                primary.setdefault(g.strip(), []).append(acc)
        for g in s.split():
            synonym.setdefault(g, []).append(acc)

    genes = (
        pd.read_csv(NODES)
        .loc[lambda n: n["is_kinase"] == 1, "node_id"]
        .str.split(":", n=1)
        .str[1]
        .tolist()
    )
    parts = {g: g.split("/") for g in genes}
    names = {p for ps in parts.values() for p in ps}

    # last resort: any symbol the reference proteome maps to a reviewed entry
    idmap: dict[str, list[str]] = {}
    unresolved = {g for g in names if g not in primary and g not in synonym}
    if unresolved:
        with gzip.open(IDMAP, "rt", encoding="utf-8") as fh:
            for line in fh:
                acc, _, value = line.rstrip("\n").split("\t")
                if value in unresolved and acc in u.index:
                    idmap.setdefault(value, []).append(acc)

    rows = []
    for g in genes:
        accs, how, calls = [], [], []
        for p in parts[g]:
            hits = primary.get(p) or synonym.get(p) or idmap.get(p) or []
            src = "primary" if p in primary else "synonym" if p in synonym else "idmapping"
            for a in dict.fromkeys(hits):
                accs.append(a)
                how.append(src)
                calls.append(_entry_call(u.loc[a]))
        if not accs:
            rows.append((g, "", "", "no", "no reviewed UniProt entry"))
            continue
        yes = [c for c in calls if c[0]]
        basis = yes[0][1] if yes else calls[0][1]
        if len(parts[g]) > 1:
            basis += " (fusion)"
        rows.append(
            (g, ";".join(accs), ";".join(dict.fromkeys(how)), "yes" if yes else "no", basis)
        )

    df = pd.DataFrame(
        rows, columns=["kinase", "uniprot", "matched_by", "catalytic", "catalytic_basis"]
    )
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / "kinases_catalytic.csv", index=False)

    no = df.loc[df["catalytic"] == "no"]
    lines = [
        "Catalytic kinase domain, CoPheeMap candidate kinases",
        "Generated by scripts/copheemap/catalytic_v3.py (UniProt release 2026_04, reviewed human)",
        "",
        f"candidate kinases  : {len(df)}",
        f"  catalytic yes    : {int((df['catalytic'] == 'yes').sum())}",
        f"  catalytic no     : {len(no)}",
        "",
        "catalytic yes, by basis:",
    ]
    for b, n in df.loc[df["catalytic"] == "yes", "catalytic_basis"].value_counts().items():
        lines.append(f"  {n:>4}  {b}")
    lines += ["", "catalytic no:"]
    for b, grp in no.groupby("catalytic_basis", sort=False):
        lines.append(f"  {b} ({len(grp)}):")
        lines.append("    " + ", ".join(sorted(grp["kinase"])))
    text = "\n".join(lines)
    (OUT / "catalytic_report.txt").write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
