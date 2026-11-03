# Test 1: kinase activity inference with RokaiXplorer

Dr. Ayati asked for **RokaiXplorer** (<https://github.com/serhan-yilmaz/RokaiXplorer>),
not the RoKAI library. RokaiXplorer is a Shiny app: it takes per-sample
intensities plus a case/control annotation and does the differential analysis
and kinase activity inference itself.

R 4.6.2 is already installed per-user at
`C:\Users\chavy\AppData\Local\Programs\R\R-4.6.2`. It is **not** on PATH, so the
commands below use the full path. Nothing here has been run: the sandbox
declines to execute `Rscript` against a script that installs from the network,
so the install and launch are left for you.

## (a) Commands to run

**Step 1, install the dependencies. Once, around 10 to 20 minutes.**

```bash
# from the project root
git clone https://github.com/serhan-yilmaz/RokaiXplorer.git ../RokaiXplorer
cd ../RokaiXplorer
"C:/Users/chavy/AppData/Local/Programs/R/R-4.6.2/bin/x64/Rscript.exe" install_dependencies.R
```

`install_dependencies.R` installs two Bioconductor packages (`preprocessCore`,
`limma`) and about 110 CRAN packages, the shiny/tidyverse stack among them. It
skips anything already present, and wraps each install in `tryCatch(..., error=warning)`,
so a single failure warns rather than aborting. Check the tail of its output
for warnings before moving on.

**Step 2, launch the app.**

```bash
"C:/Users/chavy/AppData/Local/Programs/R/R-4.6.2/bin/x64/Rscript.exe" -e "options(shiny.maxRequestSize = 1000*1024^2); library(shiny); runGitHub('rokaixplorer', 'serhan-yilmaz')"
```

The `shiny.maxRequestSize` line is from the project README and is needed for
uploads of this size. `runGitHub` fetches the app each time; to pin the version
the README documents `runGitHub('rokaixplorer', 'serhan-yilmaz', ref = 'v0.6.0')`.

**Step 3, in the browser.** Select the correct reference proteome *before*
uploading, which the tutorial calls out explicitly, then upload from
`scripts/rokai/data/`:

| upload slot | file |
|---|---|
| phosphoproteomics | `phospho.csv` |
| sample metadata | `phospho_metadata.csv` |
| protein expression (optional) | `protein.csv` + `protein_metadata.csv`, but see the warning below |

Regenerate the inputs at any time with:

```bash
.venv312/Scripts/python -m src_prediction.runners.run_rokai_prep
```

## (b) Converted data

In `scripts/rokai/data/`, matching the formats in the project's `tutorial.md`:

- **`phospho.csv`** — `Protein`, `Position`, then 18 `Control_F*` and 18 `Case_F*`
  intensity columns. 5,157 distinct sites.
- **`phospho_metadata.csv`** — first column `RowName` holding `Group`, then one
  column per sample with `Control` or `Case`.
- **`protein.csv`** — `Protein`, then 18 `Control_F*` and 18 `Case_F*` columns.
  444 proteins.
- **`protein_metadata.csv`** — same shape, for the protein samples.
- **`site_residues.csv`** — `Protein`, `Position`, `Residue`, `Gene`. Not an
  input. RokaiXplorer keys sites on position alone, so this keeps the residue
  and gene recoverable.
- **`mapping_report.txt`** — the full counts.

## (c) Identifiers, coverage, and one unresolved problem

**Identifiers: UniProt accession plus integer position.** Both liver sheets
already carry accessions, `Protein Accession` in the Phosphorylation sheet and
`Accession` in ProteinExpression, and 100% of them match the UniProt accession
pattern. So no gene-symbol mapping is involved:

| | count |
|---|---|
| phospho rows | 6,571 |
| rejected, no UniProt accession | **0** |
| rejected, no parseable site | 3 |
| site rows emitted | 8,149 |
| distinct sites after averaging duplicates | **5,157** |
| protein rows / rejected / distinct proteins | 444 / 0 / 444 |

An earlier note in this project put site coverage at 48.4%. That was wrong: it
came from mapping gene symbols through PhosphoSitePlus when the accessions were
in the file all along. Coverage is effectively complete.

**Multi-site peptides.** 1,319 peptide rows carry more than one phosphosite.
Each site receives that peptide's intensities, so those sites share a single
measurement and RokaiXplorer cannot tell them apart. This matches how the
graphs are built, so the two analyses see the same site population.

**Unresolved: the phospho and protein samples cannot be paired.** The
Phosphorylation sheet labels its fractions F1 to F48 and ProteinExpression
labels its own F26 to F61. Only 12 labels appear in both, and that is
coincidence of numbering, not correspondence: there is nothing in the file
linking phospho sample *i* to protein sample *i*.

RokaiXplorer's combined phospho-plus-expression mode needs that pairing, so
until someone who generated the data supplies it:

- **run phospho.csv with phospho_metadata.csv alone**, which is well defined, and
- treat `protein.csv` as provided-but-unaligned.

This also bears on Test 2, the filter for kinases present in the protein
expression data: that sheet holds 444 proteins in total, of which 20 are among
the 435 candidate kinases, and 2 survive the usual six-sample identification
filter.
