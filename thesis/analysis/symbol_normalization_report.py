"""Symbol normalization: how the STRING file swap resolves, and what it moves.

Read-only. Answers Salvador's step 2 (2026-11-03):

  node ids must use one convention. Use the gene symbol PhosphoSitePlus uses
  for the same protein, and where PSP has no entry, the symbol from the liver
  data's UniProt accession. For the 261 disagreements, report how many resolve
  each way, list the 3 kinases with the final id, and confirm no kinase or
  labeled site changes node id silently.

Run:
    .venv312/Scripts/python -m thesis.analysis.symbol_normalization_report
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from src.core.config import (
    GENE_PROTEIN_MAP,
    KINASE_SUBSTRATE_FILE,
    STRING_ALIASES_FILE,
)
from src.core.gene_symbols import build_symbol_aliases, read_string_protein_info
from src.core.normalize import normalize_protein
from src.graph.rebuild_network import all_kinases, psp_substrate_sites

ARCHIVED_MAP = Path("data/raw/archive/gene_protein.csv")
LIVER_XLSX = Path("data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx")
WATCHED = ["PRP4K", "PRPF4B", "CSNK2B", "CSNK2B-2", "CILK1", "ICK"]


def _archived_map() -> dict:
    """The old pair table's ENSP to gene vote, exactly as the retired builder did.

    Deliberately the slow iterrows-and-Counter form lifted from the retired
    `src/builders/ppi.py:_build_ensp_to_gene_map`, rather than a faster pandas
    equivalent. 10,476 of these ENSP ids carried more than one gene symbol, so
    the tie-break decides the winner, and `Counter.most_common(1)` breaks ties
    by insertion order. A groupby with a different tie-break reports 6,970
    disagreements where the real builder's map gives 261.
    """
    from collections import Counter

    df = pd.read_csv(ARCHIVED_MAP)
    pairs = []
    for _, row in df.iterrows():
        p1 = str(row["protein1"]).strip()
        p2 = str(row["protein2"]).strip()
        g1 = str(row["gene1"]).strip()
        g2 = str(row["gene2"]).strip()
        if p1 and g1 and p1 != "nan" and g1 != "nan":
            pairs.append((p1, g1))
        if p2 and g2 and p2 != "nan" and g2 != "nan":
            pairs.append((p2, g2))

    counts: dict = {}
    for ensp, gene in pairs:
        counts.setdefault(ensp, Counter())[gene] += 1
    return {ensp: normalize_protein(ctr.most_common(1)[0][0]) for ensp, ctr in counts.items()}


def main() -> None:
    print("=" * 72)
    print("SYMBOL NORMALIZATION REPORT")
    print("=" * 72)

    info = read_string_protein_info(GENE_PROTEIN_MAP)
    aliases, ambiguous, confirmed, stats = build_symbol_aliases(
        GENE_PROTEIN_MAP, STRING_ALIASES_FILE, KINASE_SUBSTRATE_FILE, LIVER_XLSX
    )
    print("\nalias map:")
    for k, v in stats.items():
        print(f"  {k:42s} {v:,}")

    old = _archived_map()
    print(f"\narchived gene_protein.csv: {len(old):,} ENSP ids mapped")

    # ---- section 1: the disagreements -------------------------------------
    print("\n" + "=" * 72)
    print("1  THE DISAGREEMENTS BETWEEN THE TWO FILES")
    print("=" * 72)

    rows = []
    for ensp, old_sym in old.items():
        new_sym = info.get(ensp)
        if new_sym is None or new_sym == old_sym:
            continue
        final = aliases.get(new_sym, new_sym)
        if final == old_sym:
            verdict = "resolves to the archived symbol"
        elif final == new_sym:
            verdict = "resolves to the STRING symbol"
        else:
            verdict = "resolves to a third symbol"
        rows.append(
            {
                "ensp": ensp,
                "archived": old_sym,
                "string": new_sym,
                "final": final,
                "verdict": verdict,
                "confirmed": new_sym in confirmed,
            }
        )
    dis = pd.DataFrame(rows)
    print(f"\ndisagreements: {len(dis):,}")
    print()
    for verdict, grp in dis.groupby("verdict"):
        print(f"  {verdict:34s} {len(grp):>5,}")
    print()
    print("  of the ones resolving to the STRING symbol, how many did so because")
    print("  an accession lookup confirmed it, rather than by default:")
    kept = dis.loc[dis["verdict"] == "resolves to the STRING symbol"]
    print(f"    confirmed by PSP or the liver data: {int(kept['confirmed'].sum()):,}")
    print(f"    kept by default, no accession hit : {int((~kept['confirmed']).sum()):,}")

    # ---- section 2: the three kinases -------------------------------------
    print("\n" + "=" * 72)
    print("2  THE THREE KINASES")
    print("=" * 72)
    kinases = {k.split(":", 1)[1] for k in all_kinases(KINASE_SUBSTRATE_FILE)}
    print()
    print(f"  {'symbol':<12} {'in PSP kinases':<16} {'renamed to':<14} final node id")
    for sym in WATCHED:
        target = aliases.get(sym, sym)
        print(
            f"  {sym:<12} {('yes' if sym in kinases else 'no'):<16} "
            f"{(target if target != sym else '-'):<14} PROTEIN:{target}"
        )
    print()
    sub = dis.loc[dis["archived"].isin(WATCHED) | dis["string"].isin(WATCHED)]
    if not sub.empty:
        print("  as they appear in the disagreement table:")
        for _, r in sub.iterrows():
            print(
                f"    {r['ensp']:<24} archived={r['archived']:<10} "
                f"string={r['string']:<12} final={r['final']:<10} {r['verdict']}"
            )

    # ---- section 3: does anything move silently ---------------------------
    print("\n" + "=" * 72)
    print("3  DOES ANY KINASE OR LABELED SITE CHANGE NODE ID")
    print("=" * 72)
    psp_sites, psp_prots = psp_substrate_sites(KINASE_SUBSTRATE_FILE)
    labeled_proteins = {p.split(":", 1)[1] for p in psp_prots}

    print()
    print("Kinase and labeled-site node ids come from PhosphoSitePlus directly,")
    print("not through the STRING map, so the swap cannot rename them. Checked")
    print("rather than assumed:")
    renamed_sources = set(aliases)
    k_hit = sorted(renamed_sources & kinases)
    p_hit = sorted(renamed_sources & labeled_proteins)
    print(f"  PSP kinases                        : {len(kinases):,}")
    print(f"  PSP labeled substrate proteins     : {len(labeled_proteins):,}")
    print(f"  renames whose SOURCE is a kinase   : {len(k_hit):,}")
    print(f"  renames whose SOURCE is a labeled substrate: {len(p_hit):,}")
    if k_hit:
        print("    " + ", ".join(f"{s}->{aliases[s]}" for s in k_hit))
    if p_hit:
        print("    " + ", ".join(f"{s}->{aliases[s]}" for s in p_hit[:20]))

    print()
    print("Renames move PPI endpoints ONTO these node ids, which is the point.")
    print("A rename whose source is itself a PSP symbol would move one away, so")
    print("the two counts above are the ones that must be zero or explained.")

    print()
    print(f"ambiguous, left unchanged: {len(ambiguous):,}")
    for sym, targets in list(ambiguous.items())[:20]:
        print(f"  {sym} -> {targets}")


if __name__ == "__main__":
    main()
