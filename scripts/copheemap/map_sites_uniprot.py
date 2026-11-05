"""Map CoPheeMap phosphosites to UniProt canonical positions by sequence window.

    .venv312/Scripts/python -I scripts/copheemap/map_sites_uniprot.py

CoPheeMap numbers each site on the Ensembl protein it was measured on, which
is often not the UniProt canonical isoform that PhosphoSitePlus numbers on.
Every CoPheeMap row also carries the 15-residue window centred on the site
(7 either side, '_' past a terminus), the same window PhosphoSitePlus uses to
define a site. This script places each window on UniProt canonical sequence.

Candidate UniProt entries for a row are the canonical entries whose Ensembl
protein matches the row's ENSP (any isoform of the entry), else whose Ensembl
gene matches the row's ENSG. Each row gets one method:

  window    the window occurs in a candidate canonical sequence; the site
            position is read from where it occurs (first hit if several,
            with the hit count kept)
  position  no window hit, but the canonical sequence has the site's residue
            at the Ensembl position
  unmapped  neither

The site node keeps the STRING symbol from preprocess_copheemap.py and takes
the UniProt position: SITE:<SYMBOL>-<residue><position>. Unmapped rows keep
their Ensembl position, flagged as such.

Inputs: filtered/phospho_ids.tsv.gz from preprocess_copheemap.py; UniProt
reference proteome UP000005640 (one canonical sequence per gene) FASTA and
idmapping files, release 2026_03. Output: filtered/phospho_sites_uniprot.tsv.gz
and filtered/site_mapping_report.txt, which also compares the site nodes
before and after the fix against the current graph's sites and against the
sites PhosphoSitePlus gives a human kinase for (matched by node and by window).
"""

from __future__ import annotations

import argparse
import gzip
from collections import defaultdict
from pathlib import Path

import pandas as pd

F = Path("data/processed/copheemap/filtered")
UNI = Path("data/processed/copheemap/uniprot")
GRAPH_NODES = Path("outputs/rebuild_union_nodes.csv.gz")
GRAPH_EDGES = Path("outputs/rebuild_union_edges.csv.gz")
PSP = Path("data/raw/Kinase_Substrate_Dataset.tsv")


def read_fasta(path: Path) -> dict[str, str]:
    seqs, acc, buf = {}, None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if acc:
                    seqs[acc] = "".join(buf)
                acc, buf = line.split("|")[1], []
            else:
                buf.append(line.strip())
    if acc:
        seqs[acc] = "".join(buf)
    return seqs


def ensembl_index(path: Path, canonical: set[str]) -> tuple[dict, dict]:
    """Unversioned ENSP and ENSG to the canonical accessions they belong to."""
    by_ensp, by_ensg = defaultdict(set), defaultdict(set)
    with gzip.open(path, "rt") as fh:
        for line in fh:
            acc, kind, val = line.rstrip("\n").split("\t")
            if kind not in ("Ensembl_PRO", "Ensembl"):
                continue
            base = acc.split("-")[0]
            if base not in canonical:
                continue
            key = val.split(".")[0]
            (by_ensp if kind == "Ensembl_PRO" else by_ensg)[key].add(base)
    return by_ensp, by_ensg


def place(flank: str, residue: str, ens_pos: int, accs: list[str], seqs: dict) -> tuple:
    """(method, accession, position, hits) for one window."""
    core = flank.strip("_")
    centre = 7 - (len(flank) - len(flank.lstrip("_")))
    hits = []
    for a in accs:
        s, start = seqs[a], seqs[a].find(core)
        while start != -1:
            hits.append((a, start + centre + 1))
            start = s.find(core, start + 1)
    if hits:
        return "window", hits[0][0], hits[0][1], len(hits)
    for a in accs:
        s = seqs[a]
        if 0 < ens_pos <= len(s) and s[ens_pos - 1] == residue:
            return "position", a, ens_pos, 0
    return "unmapped", "", ens_pos, 0


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--filtered", type=Path, default=F)
    ap.add_argument("--fasta", type=Path, default=UNI / "UP000005640_9606.fasta.gz")
    ap.add_argument("--idmapping", type=Path, default=UNI / "UP000005640_9606.idmapping.gz")
    args = ap.parse_args()

    seqs = read_fasta(args.fasta)
    by_ensp, by_ensg = ensembl_index(args.idmapping, set(seqs))
    ids = pd.read_csv(args.filtered / "phospho_ids.tsv.gz", sep="\t")

    rows = []
    for r in ids.itertuples(index=False):
        residue, ens_pos = r.site[0], int(r.site[1:])
        accs = sorted(by_ensp.get(r.ensp, ())) or sorted(by_ensg.get(r.ensg, ()))
        method, acc, pos, hits = place(r.flank, residue, ens_pos, accs, seqs)
        rows.append((r.row_id, acc, residue, pos, method, hits))
    m = pd.DataFrame(rows, columns=["row_id", "accession", "residue", "uniprot_pos", "method", "window_hits"])
    out = ids.merge(m, on="row_id")
    out["site_node_ensembl"] = out["site_node"]
    has = out["symbol"].notna()
    out.loc[has, "site_node"] = "SITE:" + out["symbol"] + "-" + out["residue"] + out["uniprot_pos"].astype(str)
    out.to_csv(args.filtered / "phospho_sites_uniprot.tsv.gz", sep="\t", index=False)

    # comparisons against the current graph and PhosphoSitePlus
    nodes = pd.read_csv(GRAPH_NODES, usecols=["node_id", "node_type"])
    g_sites = set(nodes.loc[nodes.node_type == "site", "node_id"])
    e = pd.read_csv(GRAPH_EDGES, usecols=["target", "relation"])
    known = set(e.loc[e.relation == "phosphorylates", "target"])
    psp = pd.read_csv(PSP, sep="\t", usecols=["KIN_ORGANISM", "SUB_ORGANISM", "SITE_+/-7_AA"])
    psp = psp[(psp.KIN_ORGANISM == "human") & (psp.SUB_ORGANISM == "human")]
    psp_win = set(psp["SITE_+/-7_AA"].astype(str).str.upper())

    mapped = out[has]
    before, after = set(mapped["site_node_ensembl"]), set(mapped["site_node"])
    win = set(mapped["flank"])
    cnt = out["method"].value_counts()
    L = [
        "CoPheeMap site mapping to UniProt canonical (UP000005640, %d sequences)" % len(seqs),
        "rows %d, with a STRING symbol %d" % (len(out), has.sum()),
        "",
        "method      rows",
    ]
    for k in ("window", "position", "unmapped"):
        L.append("  %-9s %6d" % (k, cnt.get(k, 0)))
    w = out[out.method == "window"]
    L += [
        "  window rows hitting more than once %d (first hit used)" % (w.window_hits > 1).sum(),
        "  window rows whose position differs from Ensembl %d"
        % (w.uniprot_pos != w.site.str[1:].astype(int)).sum(),
        "  rows with no candidate UniProt entry %d"
        % sum(1 for r in ids.itertuples() if not by_ensp.get(r.ensp) and not by_ensg.get(r.ensg)),
        "",
        "                                         before   after",
        "  distinct site nodes                   %6d  %6d" % (len(before), len(after)),
        "  in current graph (%d sites)        %6d  %6d" % (len(g_sites), len(before & g_sites), len(after & g_sites)),
        "  with a known kinase in the graph      %6d  %6d" % (len(before & known), len(after & known)),
        "  windows equal to a PSP human KSA window   %d (does not depend on numbering)"
        % len(win & psp_win),
        "  PSP human KSA windows                     %d" % len(psp_win),
    ]
    report = "\n".join(L) + "\n"
    (args.filtered / "site_mapping_report.txt").write_text(report, encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
