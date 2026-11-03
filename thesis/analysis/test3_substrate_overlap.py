"""What each Test 3 / KSEA / RokaiXplorer agreement actually rests on.

Read only. For every kinase that agrees in all three tests, list the
phosphosites its KSEA score and its RokaiXplorer activity are computed from,
and group the kinases that share sites.

    .venv312/Scripts/python -m thesis.analysis.test3_substrate_overlap

The point of the listing is that neither cross-reference is independent of the
other, or of itself across kinases. KSEA scores a kinase from the mean log2FC
of its known substrates present in this dataset, and RokaiXplorer scores it
from its annotated targets' z scores. Both therefore read the same liver
phospho measurements, and a site annotated to several kinases contributes to
all of them. A kinase can agree with Test 3 on three measured sites, one of
which it shares with four other agreeing kinases, and the agreement is then
much less evidence than the count of agreeing tests suggests.

Grouping is over ALL kinases, not only the agreeing ones, so a site shared
with a kinase that failed the Test 3 rule is still visible.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from src_prediction.analysis.ksea import load_site_fc_values
from src_prediction.core.config import GENERIC_EDGES
from src_prediction.core.io_utils import read_csv_auto

SHORTLIST = Path("thesis/analysis/out/test3_candidates_shortlist.csv")
ROKAI_TARGETS = Path("scripts/rokai/data/rokaixplorer_targets.csv.csv")
LIVER_EXCEL = Path("data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx")
OUT = Path("thesis/analysis/out/test3_substrate_overlap.txt")

MIN_SUBSTRATES = 3  # the KSEA threshold, repeated here only to report it

_LINES: list[str] = []


def say(line: str = "") -> None:
    print(line)
    _LINES.append(line)


def _ksea_substrate_sites(fc: pd.Series) -> dict[str, list[str]]:
    """kinase -> the sites KSEA scored it from, in this dataset.

    The same construction run_ksea.py uses: PhosphoSitePlus edges from the
    generic graph, intersected with the sites that have an FC value.
    """
    edges = read_csv_auto(GENERIC_EDGES)
    psp = edges.loc[edges["relation"] == "phosphorylates"]
    out: dict[str, list[str]] = {}
    for kinase, group in psp.groupby("source"):
        present = sorted(s for s in set(group["target"]) if s in fc.index)
        if present:
            out[str(kinase).split(":", 1)[-1]] = present
    return out


def _rokai_target_sites(path: Path) -> dict[str, pd.DataFrame]:
    """kinase -> the rows RokaiXplorer scored it from.

    Its site label is gene and position with no residue letter, so it is kept
    as exported and matched to the KSEA ids on gene and position only.
    """
    t = pd.read_csv(path)
    t["site"] = t["SubsProtein"].astype(str) + "-" + t["Position"].astype(str)
    return {str(g): d for g, d in t.groupby("Gene")}


def _as_gene_pos(site_node_id: str) -> str:
    """SITE:SQSTM1-T269 -> SQSTM1-269, the form RokaiXplorer labels sites in."""
    body = site_node_id.split(":", 1)[-1]
    gene, _, residue = body.rpartition("-")
    return "{}-{}".format(gene, residue[1:])


def _per_kinase(
    kinases: list[str],
    ksea_sites: dict[str, list[str]],
    rokai_sites: dict[str, pd.DataFrame],
    fc: pd.Series,
) -> pd.DataFrame:
    rows = []
    for k in kinases:
        say("")
        say("-" * 76)
        say(k)
        say("-" * 76)

        ks = ksea_sites.get(k, [])
        say("")
        say(
            "KSEA, {} substrate sites measured here (threshold {}):".format(len(ks), MIN_SUBSTRATES)
        )
        if not ks:
            say("  none, so KSEA did not score it")
        for s in ks:
            say("  {:<22}log2FC {:>7.2f}".format(s.split(":", 1)[-1], float(fc[s])))
            rows.append(
                {
                    "kinase": k,
                    "source": "ksea",
                    "site": s.split(":", 1)[-1],
                    "gene_pos": _as_gene_pos(s),
                    "value": float(fc[s]),
                    "value_name": "log2FC",
                    "fdr": pd.NA,
                }
            )

        rk = rokai_sites.get(k)
        say("")
        if rk is None:
            say("RokaiXplorer did not score it")
        else:
            say("RokaiXplorer, {} target sites:".format(len(rk)))
            for _, r in rk.sort_values("FDR").iterrows():
                say(
                    "  {:<22}z {:>7.2f}   FDR {:>9.2e}   {:<16}{}".format(
                        r["site"],
                        float(r["ZScore"]),
                        float(r["FDR"]),
                        str(r["DataSource"])[:16],
                        "significant" if bool(r["isSignificant"]) else "",
                    )
                )
                rows.append(
                    {
                        "kinase": k,
                        "source": "rokaixplorer",
                        "site": r["site"],
                        "gene_pos": r["site"],
                        "value": float(r["ZScore"]),
                        "value_name": "zscore",
                        "fdr": float(r["FDR"]),
                    }
                )

        if ks and rk is not None:
            a = {_as_gene_pos(s) for s in ks}
            b = set(rk["site"])
            say("")
            say("  both tests use: {}".format(", ".join(sorted(a & b)) or "nothing in common"))
            only_k = sorted(a - b)
            only_r = sorted(b - a)
            if only_k:
                say("  KSEA only    : {}".format(", ".join(only_k)))
            if only_r:
                say("  Rokai only   : {}".format(", ".join(only_r)))
    return pd.DataFrame(rows)


def _sharing(
    kinases: list[str],
    long: pd.DataFrame,
    ksea_sites: dict[str, list[str]],
    rokai_sites: dict[str, pd.DataFrame],
) -> None:
    """Which sites the agreeing kinases share, and with whom."""
    # every kinase either test scores, by gene and position
    users: dict[str, set[str]] = {}
    for k, sites in ksea_sites.items():
        for s in sites:
            users.setdefault(_as_gene_pos(s), set()).add(k)
    for k, rk in rokai_sites.items():
        for s in rk["site"]:
            users.setdefault(str(s), set()).add(k)

    say("")
    say("=" * 76)
    say("SITES THE AGREEING KINASES REST ON, AND WHO ELSE RESTS ON THEM")
    say("=" * 76)
    say("")
    say("'agreeing' counts only the kinases listed above. 'any' counts every")
    say("kinase either cross-reference scores, so a site shared with a kinase")
    say("that failed the Test 3 rule still shows up.")
    say("")
    say("{:<20}{:>9}{:>7}  {}".format("site", "agreeing", "any", "the agreeing kinases on it"))
    seen = sorted(set(long["gene_pos"]))
    shared_rows = []
    for s in seen:
        on_it = sorted(set(long.loc[long["gene_pos"] == s, "kinase"]))
        all_on_it = sorted(users.get(s, set()))
        shared_rows.append((len(on_it), s, on_it, all_on_it))
    for n, s, on_it, all_on_it in sorted(shared_rows, key=lambda r: (-r[0], r[1])):
        say("{:<20}{:>9}{:>7}  {}".format(s, n, len(all_on_it), ", ".join(on_it)))

    say("")
    say("Groups of agreeing kinases that share at least one site:")
    say("")
    multi = [(s, on_it) for n, s, on_it, _ in shared_rows if n > 1]
    if not multi:
        say("  none: no site is used by two of them")
    for s, on_it in sorted(multi, key=lambda r: (-len(r[1]), r[0])):
        say("  {:<20}{}".format(s, ", ".join(on_it)))

    say("")
    say("Pairwise: how many sites each pair of agreeing kinases has in common.")
    say("")
    per: dict[str, set[str]] = {k: set(long.loc[long["kinase"] == k, "gene_pos"]) for k in kinases}
    say("{:<11}{}".format("", "".join("{:>9}".format(k[:8]) for k in kinases)))
    for a in kinases:
        cells = []
        for b in kinases:
            cells.append("{:>9}".format("-" if a == b else len(per[a] & per[b])))
        say("{:<11}{}".format(a[:10], "".join(cells)))


def _args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--shortlist", type=Path, default=SHORTLIST)
    ap.add_argument(
        "--agree-col",
        default="agree_all3",
        help="shortlist column whose 'yes' rows are reported (default agree_all3)",
    )
    ap.add_argument("--rokai-targets", type=Path, default=ROKAI_TARGETS)
    ap.add_argument("--liver-excel", type=Path, default=LIVER_EXCEL)
    ap.add_argument("--out", type=Path, default=OUT, help="report path; the CSV goes beside it")
    return ap.parse_args()


def main() -> None:
    args = _args()

    sl = pd.read_csv(args.shortlist)
    if args.agree_col not in sl.columns:
        raise SystemExit(
            "{} has no column {}. Rerun thesis.analysis.test3_candidates first.".format(
                args.shortlist, args.agree_col
            )
        )
    kinases = sl.loc[sl[args.agree_col] == "yes", "kinase"].tolist()

    say("What the three-way agreements rest on")
    say("Generated by thesis/analysis/test3_substrate_overlap.py. Read only.")
    say("")
    say("shortlist      : {}".format(args.shortlist))
    say("agreement      : {} == yes, {} kinases".format(args.agree_col, len(kinases)))
    say(
        "KSEA substrates: {} relation=phosphorylates, kept if the site has an FC".format(
            GENERIC_EDGES
        )
    )
    say("Rokai targets  : {}".format(args.rokai_targets))
    say("")
    if not kinases:
        say("No kinase agrees in all three tests, so there is nothing to list.")
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text("\n".join(_LINES) + "\n", encoding="utf-8")
        print("\nwrote {}".format(args.out))
        return
    say("kinases        : {}".format(", ".join(kinases)))

    fc = load_site_fc_values(args.liver_excel)
    ksea_sites = _ksea_substrate_sites(fc)
    rokai_sites = _rokai_target_sites(args.rokai_targets)

    say("")
    say("{} sites have an FC value in this dataset.".format(len(fc)))

    long = _per_kinase(kinases, ksea_sites, rokai_sites, fc)
    _sharing(kinases, long, ksea_sites, rokai_sites)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("\n".join(_LINES) + "\n", encoding="utf-8")
    table = args.out.with_name(args.out.stem + ".csv")
    long.to_csv(table, index=False)
    print("\nwrote {}".format(args.out))
    print("wrote {}".format(table))


if __name__ == "__main__":
    main()
