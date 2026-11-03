"""SQSTM1 T269 and S272 in the raw liver data, batch by batch.

Read only. These two sites are the whole of CDKL5's KSEA score bar one
non-significant site, and they also carry MAPK12, MAPK13 and CDK1, so what
they look like per sample decides how much any of those four candidates is
worth. Nothing here depends on a model run.

    .venv312/Scripts/python -m thesis.analysis.sqstm1_lead_site

Residue note. PhosphoSitePlus, RokaiXplorer and most of the literature label
the pair S269/S272 or 269/272 with no residue letter. This dataset localises
position 269 to a THREONINE, "T269(100)", so the site id built from it is
SITE:SQSTM1-T269 and that is the form used here. The position is the same.

The 3+3 batch grouping is inferred from the channel numbering, which runs in
consecutive blocks of six, three Control then three Sample, in both sheets.
The sheets number their channels differently, so a given F number is a
different physical channel in each: F46 is a tumour channel in the
phosphorylation sheet and a control channel in the protein sheet.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

LIVER_EXCEL = Path("data/liver/LiverCancer_ProtExp_Phospho_casecntrl.xlsx")
OUT = Path("thesis/analysis/out/sqstm1_lead_site.txt")

GENE = "SQSTM1"
POSITIONS = ("269", "272")

# the same regex load_site_fc_values uses, so the rows picked here are the
# rows KSEA scored
_SITE_RE = re.compile(r"([STY])\s*([0-9]+)")

# control channels, tumour channels, per TMT plex, in channel order
PHOSPHO_BATCHES = [
    (["F1", "F2", "F3"], ["F4", "F5", "F6"]),
    (["F7", "F8", "F9"], ["F10", "F11", "F12"]),
    (["F13", "F14", "F15"], ["F16", "F17", "F18"]),
    (["F19", "F20", "F21"], ["F22", "F23", "F24"]),
    (["F31", "F32", "F33"], ["F34", "F35", "F36"]),
    (["F43", "F44", "F45"], ["F46", "F47", "F48"]),
]
PROTEIN_BATCHES = [
    (["F26", "F27", "F28"], ["F29", "F30", "F31"]),
    (["F32", "F33", "F34"], ["F35", "F36", "F37"]),
    (["F38", "F39", "F40"], ["F41", "F42", "F43"]),
    (["F44", "F45", "F46"], ["F47", "F48", "F49"]),
    (["F50", "F51", "F52"], ["F53", "F54", "F55"]),
    (["F56", "F57", "F58"], ["F59", "F60", "F61"]),
]

_LINES: list[str] = []


def say(line: str = "") -> None:
    print(line)
    _LINES.append(line)


def _channel(col: str) -> str:
    """'Abundance: F46: Sample' -> 'F46'."""
    parts = [p.strip() for p in str(col).split(":")]
    for p in parts:
        if re.fullmatch(r"F[0-9]+", p):
            return p
    return ""


def _col_map(df: pd.DataFrame) -> dict[str, str]:
    out = {}
    for c in df.columns:
        ch = _channel(c)
        if ch:
            out[ch] = c
    return out


def _batch_label(tumour: list[str]) -> str:
    return "{}-{}".format(tumour[0], tumour[-1])


# --------------------------------------------------------------------------
# which peptide rows carry these positions, and which ones KSEA used
# --------------------------------------------------------------------------


def _site_rows(ph: pd.DataFrame) -> pd.DataFrame:
    rows = []
    gene = ph["Gene Symbol"].astype(str).str.strip()
    for i, mod in zip(
        ph.index[gene == GENE], ph.loc[gene == GENE, "Modifications in Master Proteins"]
    ):
        hits = _SITE_RE.findall(str(mod))
        if not any(p in POSITIONS for _, p in hits):
            continue
        rows.append(
            {
                "row": i,
                "modifications": str(mod).replace("Q13501 ", ""),
                "n_localised": len(hits),
                # KSEA keeps a row only when exactly one site is localised,
                # and then calls the whole peptide that site
                "ksea_site": (
                    "SITE:{}-{}{}".format(GENE, hits[0][0], hits[0][1]) if len(hits) == 1 else ""
                ),
            }
        )
    return pd.DataFrame(rows)


def _n_measured(ph: pd.DataFrame, row: int, cmap: dict[str, str]) -> int:
    cols = [cmap[c] for b in PHOSPHO_BATCHES for side in b for c in side if c in cmap]
    return int(pd.to_numeric(ph.loc[row, cols], errors="coerce").notna().sum())


def _row_log2fc(ph: pd.DataFrame, row: int, cmap: dict[str, str], min_identified: int = 6):
    """log2(mean tumour / mean control) for one peptide row, as KSEA computes it.

    Returns (log2fc, n_control, n_tumour) with log2fc None when the row fails
    the identification filter KSEA applies.
    """
    ctrl = [cmap[c] for b in PHOSPHO_BATCHES for c in b[0] if c in cmap]
    tum = [cmap[c] for b in PHOSPHO_BATCHES for c in b[1] if c in cmap]
    cv = pd.to_numeric(ph.loc[row, ctrl], errors="coerce")
    tv = pd.to_numeric(ph.loc[row, tum], errors="coerce")
    n_c, n_t = int(cv.notna().sum()), int(tv.notna().sum())
    if n_c < 1 or n_t < min_identified:
        return None, n_c, n_t
    cm = cv.mean()
    if not cm or np.isnan(cm):
        return None, n_c, n_t
    return float(np.log2(tv.mean() / cm)), n_c, n_t


# --------------------------------------------------------------------------
# per sample, per batch
# --------------------------------------------------------------------------


def _per_sample_table(ph: pd.DataFrame, row: int, cmap: dict[str, str], label: str) -> None:
    say("")
    say("-" * 76)
    say("{}   peptide row {}".format(label, row))
    say("-" * 76)
    say("")
    say(
        "{:<12}{:>16}{:>16}{:>16}{:>10}".format(
            "batch", "control mean", "tumour mean", "ratio", "log2"
        )
    )
    for ctrl_ch, tum_ch in PHOSPHO_BATCHES:
        cv = pd.to_numeric(ph.loc[row, [cmap[c] for c in ctrl_ch if c in cmap]], errors="coerce")
        tv = pd.to_numeric(ph.loc[row, [cmap[c] for c in tum_ch if c in cmap]], errors="coerce")
        cm, tm = cv.mean(), tv.mean()
        ratio = tm / cm if cm and not np.isnan(cm) and not np.isnan(tm) else np.nan
        say(
            "{:<12}{:>16}{:>16}{:>16}{:>10}".format(
                _batch_label(tum_ch),
                "{:,.0f}".format(cm) if pd.notna(cm) else "-",
                "{:,.0f}".format(tm) if pd.notna(tm) else "-",
                "{:,.1f}x".format(ratio) if pd.notna(ratio) else "-",
                "{:+.2f}".format(np.log2(ratio)) if pd.notna(ratio) and ratio > 0 else "-",
            )
        )
    say("")
    say("Every channel:")
    say("")
    for ctrl_ch, tum_ch in PHOSPHO_BATCHES:
        for kind, chans in (("control", ctrl_ch), ("tumour ", tum_ch)):
            vals = []
            for c in chans:
                v = pd.to_numeric(ph.loc[row, cmap[c]], errors="coerce") if c in cmap else np.nan
                vals.append(
                    "{} {:>18}".format(c, "{:,.0f}".format(v) if pd.notna(v) else "missing")
                )
            say("  {:<10}{} {}".format(_batch_label(tum_ch), kind, "   ".join(vals)))


# --------------------------------------------------------------------------
# condition + batch
# --------------------------------------------------------------------------


def _fit(values: pd.DataFrame, drop_batch: str | None = None) -> dict | None:
    """log2(abundance) ~ condition + batch, by least squares.

    values has columns batch, condition (0 control, 1 tumour) and abundance.
    Returns the condition coefficient with its standard error, which is the
    batch-adjusted log2 fold change, or None when the design is too thin.
    """
    d = values.dropna(subset=["abundance"])
    d = d.loc[d["abundance"] > 0]
    if drop_batch is not None:
        d = d.loc[d["batch"] != drop_batch]
    batches = sorted(set(d["batch"]))
    if d.empty or len(set(d["condition"])) < 2 or len(d) <= len(batches) + 1:
        return None
    y = np.log2(d["abundance"].to_numpy(dtype=float))
    # intercept, condition, then one dummy per batch after the first
    X = [np.ones(len(d)), d["condition"].to_numpy(dtype=float)]
    for b in batches[1:]:
        X.append((d["batch"] == b).to_numpy(dtype=float))
    X = np.column_stack(X)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    dof = len(y) - np.linalg.matrix_rank(X)
    if dof <= 0:
        return None
    sigma2 = float(resid @ resid) / dof
    xtx_inv = np.linalg.pinv(X.T @ X)
    se = float(np.sqrt(sigma2 * xtx_inv[1, 1]))
    t = float(beta[1]) / se if se else np.nan
    return {
        "log2fc": float(beta[1]),
        "se": se,
        "t": t,
        "p": float(2 * stats.t.sf(abs(t), dof)) if se else np.nan,
        "dof": int(dof),
        "n": int(len(d)),
        "n_batches": len(batches),
    }


def _long(ph: pd.DataFrame, row: int, cmap: dict[str, str]) -> pd.DataFrame:
    rows = []
    for ctrl_ch, tum_ch in PHOSPHO_BATCHES:
        label = _batch_label(tum_ch)
        for cond, chans in ((0, ctrl_ch), (1, tum_ch)):
            for c in chans:
                v = pd.to_numeric(ph.loc[row, cmap[c]], errors="coerce") if c in cmap else np.nan
                rows.append(
                    {"batch": label, "condition": cond, "channel": c, "abundance": float(v)}
                )
    return pd.DataFrame(rows)


def _model_block(ph: pd.DataFrame, row: int, cmap: dict[str, str], label: str) -> None:
    long = _long(ph, row, cmap)
    say("")
    say("{}, log2(abundance) ~ condition + batch:".format(label))
    say("")
    fits = [("all 6 plexes", _fit(long))]
    for ctrl_ch, tum_ch in PHOSPHO_BATCHES:
        b = _batch_label(tum_ch)
        fits.append(("without {}".format(b), _fit(long, drop_batch=b)))
    say(
        "{:<20}{:>10}{:>9}{:>9}{:>11}{:>6}{:>6}".format(
            "model", "log2FC", "SE", "t", "p", "n", "dof"
        )
    )
    for name, f in fits:
        if f is None:
            say("{:<20}{:>10}".format(name, "not estimable"))
            continue
        say(
            "{:<20}{:>10.2f}{:>9.2f}{:>9.2f}{:>11.2e}{:>6}{:>6}".format(
                name, f["log2fc"], f["se"], f["t"], f["p"], f["n"], f["dof"]
            )
        )
    say("")
    say("The condition coefficient is the batch-adjusted log2 fold change. The")
    say("leave-one-plex-out rows are there to show how much of it comes from a")
    say("single plex, which is the question the magnitudes above raise.")


# --------------------------------------------------------------------------
# the floor question
# --------------------------------------------------------------------------


def _floor_block(ph: pd.DataFrame, rows: dict[str, int], cmap: dict[str, str]) -> None:
    ctrl_ch, tum_ch = PHOSPHO_BATCHES[-1]
    say("")
    say("=" * 76)
    say("THE {} PLEX: ARE ITS CONTROLS MISSING OR NEAR THE FLOOR?".format(_batch_label(tum_ch)))
    say("=" * 76)
    say("")
    say(
        "Its control channels are {}. Each value is given with where it sits in".format(
            ", ".join(ctrl_ch)
        )
    )
    say("that channel's whole distribution over the sheet, and with the channel's")
    say("smallest recorded value, so 'near the floor' can be judged rather than")
    say("asserted.")
    say("")
    say(
        "{:<22}{:>8}{:>16}{:>10}{:>16}".format(
            "site", "channel", "value", "pctile", "channel minimum"
        )
    )
    for label, row in rows.items():
        for c in ctrl_ch + tum_ch:
            col = cmap[c]
            full = pd.to_numeric(ph[col], errors="coerce").dropna()
            v = pd.to_numeric(ph.loc[row, col], errors="coerce")
            if pd.isna(v):
                say(
                    "{:<22}{:>8}{:>16}{:>10}{:>16,.0f}".format(label, c, "MISSING", "-", full.min())
                )
                continue
            pct = float((full <= v).mean() * 100)
            say("{:<22}{:>8}{:>16,.0f}{:>9.1f}%{:>16,.0f}".format(label, c, v, pct, full.min()))
        say("")


# --------------------------------------------------------------------------
# the protein sheet
# --------------------------------------------------------------------------


def _protein_block(prot: pd.DataFrame) -> dict | None:
    say("")
    say("=" * 76)
    say("SQSTM1 IN THE PROTEINEXPRESSION SHEET")
    say("=" * 76)
    say("")
    gene = prot["Gene Symbol"].astype(str).str.strip()
    hit = prot.loc[gene == GENE]
    say("Sheet holds {} rows. SQSTM1 rows: {}.".format(len(prot), len(hit)))
    if hit.empty:
        say("")
        say("Not present, so the phospho change cannot be put beside a protein")
        say("change from this dataset, and a rise in phosphorylation cannot be")
        say("separated here from a rise in SQSTM1 itself.")
        return None

    cmap = _col_map(prot)
    out: dict | None = None
    for i, r in hit.iterrows():
        say("")
        say("row {}  {}  {}".format(i, r.get("Accession", ""), str(r.get("Description", ""))[:70]))
        say("")
        say(
            "{:<14}{:>16}{:>16}{:>12}{:>10}".format(
                "batch", "control mean", "tumour mean", "ratio", "log2"
            )
        )
        long_rows = []
        for ctrl_ch, tum_ch in PROTEIN_BATCHES:
            cv = pd.to_numeric(r[[cmap[c] for c in ctrl_ch if c in cmap]], errors="coerce")
            tv = pd.to_numeric(r[[cmap[c] for c in tum_ch if c in cmap]], errors="coerce")
            cm, tm = cv.mean(), tv.mean()
            ratio = tm / cm if cm and pd.notna(cm) and pd.notna(tm) else np.nan
            say(
                "{:<14}{:>16}{:>16}{:>12}{:>10}".format(
                    "{}-{}".format(tum_ch[0], tum_ch[-1]),
                    "{:,.0f}".format(cm) if pd.notna(cm) else "-",
                    "{:,.0f}".format(tm) if pd.notna(tm) else "-",
                    "{:,.2f}x".format(ratio) if pd.notna(ratio) else "-",
                    "{:+.2f}".format(np.log2(ratio)) if pd.notna(ratio) and ratio > 0 else "-",
                )
            )
            for cond, chans in ((0, ctrl_ch), (1, tum_ch)):
                for c in chans:
                    v = pd.to_numeric(r[cmap[c]], errors="coerce") if c in cmap else np.nan
                    long_rows.append(
                        {
                            "batch": "{}-{}".format(tum_ch[0], tum_ch[-1]),
                            "condition": cond,
                            "abundance": float(v),
                        }
                    )
        all_c = [cmap[c] for b in PROTEIN_BATCHES for c in b[0] if c in cmap]
        all_t = [cmap[c] for b in PROTEIN_BATCHES for c in b[1] if c in cmap]
        cv = pd.to_numeric(r[all_c], errors="coerce")
        tv = pd.to_numeric(r[all_t], errors="coerce")
        say("")
        say(
            "pooled    log2(mean tumour / mean control) = {:+.2f}   "
            "({} control and {} tumour channels measured)".format(
                float(np.log2(tv.mean() / cv.mean())), int(cv.notna().sum()), int(tv.notna().sum())
            )
        )
        f = _fit(pd.DataFrame(long_rows))
        if f is None:
            say("batch-aware model not estimable")
        else:
            say(
                "batch-aware log2FC = {:+.2f}  SE {:.2f}  t {:.2f}  p {:.2e}  n {}  dof {}".format(
                    f["log2fc"], f["se"], f["t"], f["p"], f["n"], f["dof"]
                )
            )
        out = {
            "pooled": float(np.log2(tv.mean() / cv.mean())),
            "adjusted": f["log2fc"] if f else None,
        }
    return out


def _compare_block(
    ph: pd.DataFrame,
    rows: dict[str, int],
    cmap: dict[str, str],
    protein: dict | None,
) -> None:
    """Does the phospho change exceed the protein change?"""
    say("")
    say("=" * 76)
    say("PHOSPHO CHANGE AGAINST PROTEIN CHANGE")
    say("=" * 76)
    say("")
    if protein is None:
        say("No protein measurement for SQSTM1, so this cannot be answered from")
        say("this dataset. A phosphosite rising with its protein is the ordinary")
        say("confounder here and it stays open.")
        return
    say("{:<22}{:>14}{:>14}{:>14}".format("quantity", "pooled log2", "batch-adj", "minus protein"))
    for label, row in rows.items():
        fc, _, _ = _row_log2fc(ph, row, cmap)
        f = _fit(_long(ph, row, cmap))
        adj = f["log2fc"] if f else None
        say(
            "{:<22}{:>14}{:>14}{:>14}".format(
                label,
                "{:+.2f}".format(fc) if fc is not None else "-",
                "{:+.2f}".format(adj) if adj is not None else "-",
                "{:+.2f}".format(adj - protein["adjusted"])
                if adj is not None and protein["adjusted"] is not None
                else "-",
            )
        )
    say(
        "{:<22}{:>14}{:>14}".format(
            "SQSTM1 protein",
            "{:+.2f}".format(protein["pooled"]),
            "{:+.2f}".format(protein["adjusted"]) if protein["adjusted"] is not None else "-",
        )
    )
    say("")
    say("The protein and phospho sheets are separate runs on separate channels,")
    say("so the batch terms are not the same batches and the difference of the")
    say("two adjusted estimates is an indication rather than a contrast within")
    say("one model.")


def _args() -> argparse.Namespace:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--xlsx", type=Path, default=LIVER_EXCEL)
    ap.add_argument("--out", type=Path, default=OUT)
    return ap.parse_args()


def main() -> None:
    args = _args()
    ph = pd.read_excel(args.xlsx, sheet_name="Phosphorylation", header=1)
    prot = pd.read_excel(args.xlsx, sheet_name="ProteinExpression", header=1)
    cmap = _col_map(ph)

    say("SQSTM1 T269 and S272 in the raw liver data")
    say("Generated by thesis/analysis/sqstm1_lead_site.py. Read only.")
    say("")
    say("source: {}".format(args.xlsx))
    say("")
    say("Position 269 is localised to a threonine in this dataset, T269(100),")
    say("so it appears as SITE:SQSTM1-T269. PhosphoSitePlus and RokaiXplorer")
    say("label the pair 269/272 with no residue letter.")

    say("")
    say("=" * 76)
    say("WHICH PEPTIDE ROWS CARRY THESE POSITIONS")
    say("=" * 76)
    say("")
    rows = _site_rows(ph)
    say("{} rows in the sheet mention position 269 or 272.".format(len(rows)))
    say("")
    say("A row enters KSEA only when exactly one site is localised on it, and the")
    say("whole peptide's abundance is then credited to that site. Rows reading")
    say("'2xPhospho [T269(100); S/T]' therefore count as T269 even though a second")
    say("phosphate sits somewhere unlocalised on the same peptide.")
    say("")
    say(
        "{:<6}{:>6}  {:<42}{:>9}{:>8}{:>8}".format(
            "row", "n_loc", "modifications", "log2FC", "n_ctl", "n_tum"
        )
    )
    used: dict[str, list[int]] = {}
    for _, r in rows.iterrows():
        fc, n_c, n_t = _row_log2fc(ph, int(r["row"]), cmap)
        if r["ksea_site"] and fc is not None:
            used.setdefault(r["ksea_site"], []).append(int(r["row"]))
        say(
            "{:<6}{:>6}  {:<42}{:>9}{:>8}{:>8}".format(
                int(r["row"]),
                int(r["n_localised"]),
                r["modifications"][:42],
                "{:+.2f}".format(fc) if fc is not None else "-",
                n_c,
                n_t,
            )
        )
    say("")
    say("Rows that reach KSEA, and the value each site ends up with:")
    say("")
    for site in sorted(used):
        fcs = [_row_log2fc(ph, rr, cmap)[0] for rr in used[site]]
        say(
            "  {:<22}{} row(s) {}  ->  mean log2FC {:+.2f}".format(
                site.split(":", 1)[-1],
                len(fcs),
                used[site],
                float(np.mean(fcs)),
            )
        )
    say("")
    say("A row with '-' failed KSEA's filter of at least 6 measured tumour")
    say("channels and is not in the mean.")

    # the primary evidence for a position is the row carrying ONE phosphate,
    # localised to it, so the abundance is that site's and not a peptide's
    # with a second phosphate somewhere unlocalised. Where there are several
    # such rows, the one measured in the most channels.
    primary: dict[str, int] = {}
    for _, r in rows.iterrows():
        if int(r["n_localised"]) != 1 or not r["modifications"].startswith("1xPhospho"):
            continue
        site = r["ksea_site"].split(":", 1)[-1]
        row = int(r["row"])
        if site not in primary or _n_measured(ph, row, cmap) > _n_measured(ph, primary[site], cmap):
            primary[site] = row

    say("")
    say("=" * 76)
    say("PER SAMPLE AND PER BATCH, THE SINGLY PHOSPHORYLATED ROWS")
    say("=" * 76)
    say("")
    say("3 control and 3 tumour channels per plex, grouped by the channel")
    say("numbering. One row per position, the one carrying that site alone.")
    for site, row in primary.items():
        _per_sample_table(ph, row, cmap, site)
        _model_block(ph, row, cmap, site)

    _floor_block(ph, primary, cmap)
    protein = _protein_block(prot)
    _compare_block(ph, primary, cmap, protein)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text("\n".join(_LINES) + "\n", encoding="utf-8")
    print("\nwrote {}".format(args.out))


if __name__ == "__main__":
    main()
