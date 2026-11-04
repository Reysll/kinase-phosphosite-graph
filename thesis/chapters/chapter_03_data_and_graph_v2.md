# CHAPTER III: DATA AND GRAPH CONSTRUCTION

> Draft 2026-11-03, written against the rebuilt network. Supersedes
> `chapter_03_data_and_graph.md`, which describes the earlier two-file,
> four-network construction. That earlier graph appears here only in Section
> 3.6, as the motivation for the rebuild. Every count was recomputed from the
> artefacts named in the HTML comments rather than copied from project
> documentation.

## 3.1 Overview

The modelling substrate is a pair of heterogeneous graphs whose nodes are
proteins and phosphorylation sites and whose edges carry several distinct kinds
of biological evidence. The two graphs are built in one pass, they share an
identical node set, and they share every edge except one relation. That single
difference is co-phosphorylation: one graph takes the correlation structure of
the eighteen non-tumour samples, the other takes the correlation structure of
the eighteen tumour samples. Everything else, the curated interactions, the
pathway memberships, the kinase and phosphatase labels and the site-to-protein
relations, is identical by construction.

The design follows from a defect in the earlier construction rather than from
an abstract preference. Previously a context-free graph was built from curated
resources and a second, larger graph added liver-observed entities on top, so
the two graphs differed in their node sets as well as in their edges. Any
difference measured between them therefore confounded the effect of context
with the effect of coverage. The rebuilt construction removes that confound by
deriving one node set first and giving both graphs all of it.

This chapter describes the raw inputs in Section 3.2, the shared node set in
Section 3.3, the edge relations in Section 3.4 and identifier handling in
Section 3.5. Section 3.6 states the three defects of the previous builder that
the rebuild was written to fix, which is also the argument for why a rebuild
was necessary rather than a patch. Sections 3.7 and 3.8 cover a correction to
the phosphatase source and the audit and reproducibility checks.

## 3.2 Raw Sources

<!-- source: data/raw/, row counts recomputed 2026-11-03 -->

Six curated resources and one proteomics workbook supply the graphs. A seventh
curated resource, PTMcode2, is read and counted but is not enabled by default,
for the reason given in Section 3.4.

**Table 3.1.** Raw sources, with the row count of each file as supplied and
the contribution each makes to the graphs.

| Source | File | Rows | Contributes |
|---|---|---|---|
| PhosphoSitePlus | `Kinase_Substrate_Dataset.tsv` | 23,820 | kinase-substrate edges, kinase labels, substrate site definitions |
| DEPOD | `PPase_protSubtrates_201903.xls` | 1,000 | phosphatase-substrate edges, phosphatase labels |
| MSigDB | `MsigDB.txt` | 4,762 | protein-level pathway co-membership |
| PTMsigDB | `PTMsigDB.txt` | 688 | site-level pathway co-membership |
| STRING, interactions | `high_confidence_score.csv` | 472,000 | protein-protein interaction edges |
| STRING, protein info | `9606.protein.info.v12.5.txt.gz` | 19,699 | identifier map, Ensembl protein to gene symbol |
| STRING, aliases | `9606.protein.aliases.v12.5.txt.gz` | 3,889,207 | UniProt accessions for symbol resolution |
| PTMcode2 | `PTMcode2_associations_between_proteins.txt.gz` | not enabled | site-site co-evolution, 30,793 edges available |
| Liver proteomics | `LiverCancer_ProtExp_Phospho_casecntrl.xlsx` | 444 + 6,571 | the node set, co-phosphorylation edges |

PhosphoSitePlus (Hornbeck et al., 2012) supplies both the prediction target and
the kinase vocabulary. Of its 23,820 rows, 14,676 have a human kinase acting on
a human substrate, 14,663 of those give the modified residue in a parseable
form such as `S473`, and those reduce to **14,596 distinct kinase, substrate,
site triples**, which is exactly the number of `phosphorylates` edges in the
built graph. The thirteen rows lost carry a residue designation the parser does
not accept. The kinase vocabulary is taken more broadly, as every distinct gene
symbol appearing as a human kinase anywhere in the file regardless of whether
its substrate row is usable, which gives **435** kinases.

<!-- source: data/raw/Kinase_Substrate_Dataset.tsv; src/graph/rebuild_network.py:all_kinases -->

DEPOD (Damle & Köhn, 2019) supplies dephosphorylation. The file is the
phosphatase to protein-substrate table of the 2019 release, downloaded from
`https://depod.zellbiologie.uni-bonn.de/download.php` and named for its version,
`201903`. Section 3.7 describes a correction applied to one of its rows and the
multi-site expansion that raised its edge count.

MSigDB (Liberzon et al., 2011) and PTMsigDB (Krug et al., 2019) supply pathway
co-membership at the protein and the site level respectively. Both are expanded
into cliques, subject to the size limits in Section 3.4. The MSigDB file is a
curated-collection export of 4,762 gene sets. Of these, 1,273 carry the name of
a source pathway database, 674 from Reactome (Milacic et al., 2024), 217 from
BioCarta, 196 from the Pathway Interaction Database and 186 from KEGG, and the
remaining 3,489 are expression-derived sets named after their first author. The
file records no release version, and 75 of its rows still use the superseded
symbol `PKM2`, which places the export in the early 2010s rather than at any
current release. [TODO: MSigDB release version, from the file's supplier.]

The interaction source is STRING (Szklarczyk et al., 2023). Its provenance was
recorded as unknown in earlier versions of this project's documentation, with
an instruction not to cite it as STRING. That instruction is withdrawn, on
three pieces of evidence from the file itself: its identifiers are of the form
`9606.ENSP00000337194`, which is STRING's own format for human Ensembl
proteins; its `confidence_score` column runs from 701 to 999 across all 472,000
rows with no value at or below 700, so the file is already filtered above the
700 cutoff that was asked for; and it contains no non-human identifiers. The
identifier map used to be a spreadsheet export that was silently truncated, and
Section 3.5 describes its replacement by STRING's own distribution files.

### 3.2.1 The Liver Proteomics Workbook

<!-- source: thesis/analysis/out/graph_protein_audit_rebuild.txt, section 5 -->

The workbook provides protein expression and phosphorylation measurements for
eighteen tumour and eighteen adjacent non-tumour tissue samples of
hepatocellular carcinoma. It holds two sheets. `ProteinExpression` has 444 rows
covering 439 gene symbols, of which 96 rows and 95 symbols have at least six
measured abundances. `Phosphorylation` has 6,571 rows covering 2,310 gene
symbols, of which 6,106 rows and 2,226 symbols clear the same threshold. Only
the phosphorylation sheet is used to build edges, because 444 rows is too few
to support protein co-expression correlation and the surviving 96 are fewer
still.

The sample columns are identified by name, those ending in `Control` and those
ending in `Sample`. Their numbering falls into six consecutive blocks of three
controls followed by three tumours, which is the layout of a six-batch
multiplexed acquisition with three of each condition per batch. That grouping
is an inference from the numbering and not a statement the file makes. The two
sheets number their channels differently, so a given channel label denotes a
different physical channel in each sheet. The workbook does not record which
control channel is paired with which tumour channel, so no paired analysis is
possible on it.

The measurements originate with Gao et al. (2019), an integrated proteogenomic
characterization of HBV-related hepatocellular carcinoma. The workbook used
here is a processed subset of 18 tumour and 18 control samples prepared by
Dr. Marzieh Ayati. Both sheets carry their original captions, "Table S4
Detailed information of unique proteins identified in HCC tumour tissues" and
"Table S11 Identified and quantified phosphopeptides, phosphosites and
corresponding phosphoproteins in HCC tumour and adjacent non-tumour tissues".
The published cohort is 159 patients, so the eighteen pairs here are a
selection from it rather than the whole study. [TODO: selection criteria for
the 18 pairs, from advisor.]

The phosphorylation sheet is not normalized. Per-channel medians span a factor
of 6.13, which is 2.62 on a log2 scale, so any analysis comparing channels
directly requires centering first.

<!-- source: thesis/analysis/out/diffsites/normalization_check.txt -->

## 3.3 The Shared Node Set

The node set is derived once and is identical in both graphs. Two variants were
built and both are retained.

The **strict** variant takes only what the liver data observes, namely every
phosphosite identified in the phosphorylation sheet with multi-site peptides
expanded, the protein each of those sites resides on, all human kinases named
in PhosphoSitePlus and all phosphatases named in DEPOD. The **union** variant
adds the PhosphoSitePlus substrate sites and their parent proteins.

Union was chosen, and the reason is a measurement rather than a preference. The
strict variant retains only **923 of the 14,596** known kinase-site labels,
which is 6.3%, and only 503 of its 5,126 sites carry any known kinase at all.
A graph with 923 positive labels cannot support the evaluation in Chapter IV:
it leaves 40 kinases with five or more labels, against 275 in the union
variant. The union variant also closes the coverage gap in the direction that
the rebuild was asked to close it, by adding to the smaller graph rather than
by cutting the larger one.

<!-- source: outputs/rebuild_strict_meta.json, outputs/rebuild_union_meta.json -->

**Table 3.2.** The two node-set variants compared. Union is used throughout
this thesis; strict is retained for reference.

| | strict | union |
|---|---|---|
| nodes | 7,859 | **19,480** |
| sites | 5,126 | **14,930** |
| proteins | 2,733 | **4,550** |
| known kinase-site labels | 923 | **14,596** |
| sites carrying at least one label | 503 | 10,146 |
| kinases with five or more labels | 40 | 275 |

**Table 3.3.** Composition of the union node set, from the node table itself.

| Node type | Count |
|---|---|
| phosphosite | 14,930 |
| protein, no kinase or phosphatase role | 4,001 |
| protein, kinase | 435 |
| protein, phosphatase | 114 |
| **total** | **19,480** |

<!-- source: outputs/rebuild_union_nodes.csv.gz, recomputed 2026-11-03 -->

No node carries both a kinase and a phosphatase role. Node identifiers follow
the project convention, `PROTEIN:GENESYMBOL` for proteins and
`SITE:GENESYMBOL-RESIDUEPOSITION` for sites, so `SITE:SQSTM1-T269` denotes
threonine 269 of SQSTM1.

Keeping the PhosphoSitePlus sites is a design decision and is recorded as
one. Taken literally, the instruction that prompted the rebuild restricts the
nodes to liver-detected sites, which is the strict variant. The union variant
departs from that reading, and the reason is the label count above: the stated
problem was that the context-free graph was missing nodes, so the gap is
closed by adding to the smaller graph rather than by cutting the larger one,
which keeps all 14,596 labels instead of 923. The strict variant is built and
retained so the alternative can be inspected rather than argued about.

## 3.4 Edge Construction

<!-- source: outputs/rebuild_union_meta.json -->

Seven relations are built. Five are shared by both graphs and two are the
co-phosphorylation sets that distinguish them. All of them live in one edge
file, so a downstream experiment selects its graph by naming the relations it
admits and the graph is never rebuilt per experiment.

**Table 3.4.** Relation counts in the union build. The healthy graph is the
shared block plus the two control correlation sets; the cancer graph is the
shared block plus the two cancer sets.

| Relation | Edges | In healthy | In cancer |
|---|---|---|---|
| `protein_same_pathway` | 1,297,328 | yes | yes |
| `ppi_high_confidence` | 50,500 | yes | yes |
| `site_same_pathway` | 18,459 | yes | yes |
| `has_site` | 14,930 | yes | yes |
| `phosphorylates` | 14,596 | yes | yes |
| `dephosphorylates` | 946 | yes | yes |
| shared subtotal | **1,396,759** | | |
| `site_corr_ctrl_pos` | 1,421,408 | yes | no |
| `site_corr_ctrl_neg` | 252,943 | yes | no |
| `site_corr_cancer_pos` | 1,329,541 | no | yes |
| `site_corr_cancer_neg` | 503,225 | no | yes |
| **file total** | **4,903,876** | | |
| **healthy graph** | | **3,071,110** | |
| **cancer graph** | | | **3,229,525** |

`has_site` links a site to the protein it resides on and is therefore exactly
as numerous as the sites. `phosphorylates` is the prediction target and is
stripped before any embedding is computed, for the reason given in Section 4.3.

### 3.4.1 Co-Phosphorylation Edges

The two correlation sets are built identically and differ only in which
eighteen channels they read. For each condition the phosphorylation sheet is
reduced to an abundance matrix over the sites of the node set, with multi-site
peptides expanded so that a peptide carrying three localised sites contributes
a row for each. A site is retained when at least six of its eighteen channels
are measured. Pearson correlation is then computed between every retained pair
of sites using pairwise complete observations, so each pair uses only the
channels where both of its sites were quantified, subject to a minimum of six
channels in common. Edges are emitted for the pairs whose absolute correlation
falls above the **80th percentile** of the pooled distribution, signed into a
positive and a negative relation.

<!-- source: src/graph/rebuild_network.py, defaults min_identified=6, min_common=6, percentile=80.0 -->

Two properties of this construction matter for Chapter VI and are stated here
rather than there.

First, the threshold is a percentile of the pooled distribution and takes no
account of how many channels each correlation rests on. A correlation of 0.9
computed from six channels competes on the same scale as one computed from
eighteen, and no significance control is applied anywhere. Measured over all
3,507,117 stored correlation edges of this build, the sample count behind an
edge has its mode at the minimum of six.

| Channels in common | Edges | Share | Mean absolute r |
|---|---|---|---|
| 6 | 575,318 | 16.4% | 0.868 |
| 7 to 11 | 1,482,199 | 42.3% | |
| 12 to 17 | 1,116,641 | 31.8% | |
| 18 | 332,959 | 9.5% | 0.898 |

Mean absolute correlation varies only between 0.857 and 0.898 across the whole
range, so the filter does not preferentially admit low-count pairs, which was
a concern raised earlier in the project and is not supported. What it does do
is treat a correlation from six observations as equally trustworthy as one
from eighteen. Figure 3.2 gives the full distribution.

<!-- source: thesis/figures/fig_3_2_ncommon_counts.csv, fig_3_2_ncommon_meanr.csv,
     computed from outputs/rebuild_union_edges.csv.gz -->

Second, expanding multi-site peptides assigns one measurement to several sites,
which forces those sites to correlate perfectly for a reason that is about the
measurement and not about the biology. Such pairs are suppressed explicitly
when the two sites rest on exactly the same peptide measurements. **618** edges
were removed on this ground, against 4.9 million retained, so the concern was
real but the magnitude is negligible.

### 3.4.2 Pathway Cliques and Their Size Limits

A pathway row is expanded into a clique over its members that are present in
the node set. Two caps apply, `MAX_SITE_CLIQUE = 50` for PTMsigDB and
`MAX_PROTEIN_CLIQUE = 100` for MSigDB, and a row whose membership exceeds its
cap is dropped whole rather than truncated.

<!-- source: src/core/config.py -->

The caps have a consequence that is easy to misread and is therefore recorded.
Pathway edge counts are **not monotone in the node set**. Adding one member to
a pathway that sits just under its cap pushes it over, and every edge that
pathway contributed is then lost. This was observed directly: enabling the
phosphatase multi-site expansion of Section 3.7 adds 113 sites and 3 proteins
to the node set, and `site_same_pathway` falls by 703 edges while
`protein_same_pathway` falls by 932, because exactly one row crosses each cap.
The three proteins responsible are HIST1H3A, RHO and SLC9A3R1. A future reader
comparing two builds should not read a fall in pathway edges as a loss of data.

<!-- source: thesis/RESEARCH_LOG.md, 2026-11-03 later, step 3 -->

### 3.4.3 Relations Not Enabled

PTMcode2 site-site co-evolution (Minguez et al., 2015) is read and its edge
count is reported, 30,793 edges available in the union node set, but it is not
enabled in the builds used in this thesis. It was absent from the relation list
the rebuild was specified against, and it is left as a command-line option so
the decision is visible rather than buried. Protein co-expression edges are not
built at all, for the reason in Section 3.2.1.

## 3.5 Identifier Handling

Two kinds of identifier work are needed. STRING names proteins by Ensembl
protein identifier, so an interaction edge cannot be attached to a graph node
without a map from `9606.ENSP...` to a gene symbol. And three sources name the
same protein by different symbols, so a decision is needed about which symbol
the graph uses.

### 3.5.1 The Identifier Map

The map was previously a spreadsheet export, `gene_protein.csv`, which was
**silently truncated at 1,048,576 lines**, exactly the row limit of the
spreadsheet application that produced it. The consequence was measured on the
earlier graph: 1,664 of 16,185 PPI proteins were unmapped, 10.3%, costing 6,960
of 472,000 candidate interaction rows, 1.5%.

<!-- source: thesis/GRAPH_WALKTHROUGH.md section 3.5 -->

That file was retired to `data/raw/archive/` rather than deleted and replaced
by STRING's own distribution files for release 12.5, `protein.info` with 19,699
human proteins and `protein.aliases` with 3,889,207 rows. The aliases file is
used in addition to the instruction's requirement because `protein.info` has no
accession column, and deciding whether two gene symbols name the same protein
requires one. It supplies a UniProt accession for 19,399 of the 19,699
proteins.

Replacing the map recovered **955** interaction edges, raising
`ppi_high_confidence` from 49,545 to 50,500. These are edges between proteins
that were already declared as nodes and whose identifiers the truncated file
could not resolve.

### 3.5.2 Symbol Normalization

The convention adopted is that the graph uses the gene symbol PhosphoSitePlus
uses for a protein, and where PhosphoSitePlus has no entry, the symbol implied
by the liver data's UniProt accession. Resolution is always by accession and
never by matching symbol strings. Every accession attached to an Ensembl
protein is consulted rather than the first one found, so an identifier whose
accessions disagree is reported as ambiguous instead of resolving to whichever
the file happened to list first.

**Table 3.5.** Symbol resolution over the STRING protein set.

| | Count |
|---|---|
| STRING proteins | 19,699 |
| with at least one UniProt accession | 19,399 |
| PhosphoSitePlus accessions available | 3,124 |
| liver accessions available | 2,685 |
| symbols confirmed unchanged by an accession lookup | 4,707 |
| **symbols renamed** | **53** |
| ambiguous, left unchanged | 1 |

<!-- source: src/core/gene_symbols.py; thesis/RESEARCH_LOG.md 2026-11-03 later, step 2 -->

Of the 53 renames, 29 resolve to a PhosphoSitePlus symbol and 24 to a liver
symbol. Where the retired map and the new STRING file disagree on a symbol,
261 cases, 221 resolve to the STRING symbol, 36 to the retired file's symbol
and 4 to a third symbol that neither file proposes. Only 6 of the 221 are
confirmed by an accession lookup; the remaining 215 keep STRING's symbol by
default because no PhosphoSitePlus or liver accession reaches them, which is to
say they are proteins this project has no opinion about.

Three kinases were affected, and all three land on the symbol PhosphoSitePlus
uses, which is the symbol the graph already used, so their interaction edges
now attach to the existing kinase nodes instead of to a near-miss variant.
`ENSP00000337194` resolves from `PRP4K` to `PRPF4B`, `ENSP00000349458` from
`ICK` to `CILK1`, and `ENSP00000483989` keeps `CSNK2B-2`. That last one is a
loose end rather than a success: it is a separate STRING protein whose only
accession is not carried by PhosphoSitePlus, so it cannot be merged onto
`CSNK2B` without guessing, and as an undeclared node its interaction edges are
dropped as they always were. The single ambiguous case is `UBA52`, which
resolves to both `UBA52` and `UBA52-RPS27A-UBB-UBC`, the second being a merged
gene-symbol cell in the liver data of the kind that arises when a peptide is
shared between ubiquitin genes.

A check rather than an assertion: **no kinase and no labelled site moves.**
Kinase and labelled-site node identifiers are built from PhosphoSitePlus
directly rather than through the STRING map, so the swap cannot rename them. Of
the 53 renames, 0 have a PhosphoSitePlus kinase as their source and 0 have a
PhosphoSitePlus labelled substrate as their source. A rename only ever moves a
STRING endpoint onto an existing node identifier; it never moves a node
identifier off itself.

That check caught a defect in the resolver's first version, which read
PhosphoSitePlus's display-name column rather than its gene-symbol column and so
proposed renaming 174 kinases away from the symbols the graph uses. The count
of renames whose source is a kinase was 174 and is now 0.

## 3.6 What the Rebuild Fixed

The previous construction is described here only as the motivation for the
rebuild. Three defects were found by audit, and all three are structural rather
than marginal.

**The protein node set and the edge set disagreed.** Protein nodes were drawn
only from the `ProteinExpression` sheet, 444 rows of which 95 survived the
identification filter, while `has_site` edges were emitted from the
`Phosphorylation` sheet, which covers 2,310 symbols. **1,133 parent proteins
were therefore referenced by edges but never declared as nodes.** The node
table was then passed to the pathway and interaction builders as the set of
allowed proteins, so those 1,133 proteins received no pathway and no
interaction edges at all. Their median degree was 1, mean 1.6 and maximum 21, against a median of
631 and a mean of 670.3 for the 3,195 declared proteins. They carried
`has_site` edges and nothing else, so they entered the graph as degree-one
leaves with no pathway and no interaction context, and they were the parents
of 1,859 of that graph's 13,410 sites, 13.9%.

**A missing gene symbol became a node.** A blank cell arrived as the string
`"nan"`, which passed an emptiness guard, creating a node called `PROTEIN:nan`
carrying 21 sites and roughly 26,900 correlation edges.

**Only single-site peptides were parsed.** A peptide carrying more than one
localised phosphosite was skipped entirely rather than expanded, so the sites
on it were absent from the graph.

**Table 3.6.** The three defects before and after. The previous column is the
audit of the earlier liver graph; the rebuilt column is the same audit rerun
against the union build.

| Check | Previous graph | Rebuilt |
|---|---|---|
| `has_site` parents missing from the node table | 1,133 | **0** |
| proteins at degree 1 or below | 1,133 of 3,195, median degree 1 | 33 of 4,550, median degree 525 |
| `PROTEIN:nan` and its sites | 1 protein, 21 sites | **0** |
| known kinase-site labels retained | 14,596 | 14,596 |
| components, embedding graph | 122 with correlation edges, 998 base only | 21 healthy, 24 cancer, 70 base only |
| largest component | 17,463 of 17,731, 98.5% | 19,423 of 19,476, 99.7% |

<!-- source: thesis/analysis/out/graph_protein_audit.txt sections 2-4,
     graph_protein_audit_rebuild.txt sections 2-4. The rebuilt degree row is
     recomputed over the healthy graph's relations from
     outputs/rebuild_union_{nodes,edges}.csv.gz, since the audit's section 3
     measures only the defect, which is 0 here and so prints nothing. -->

Wiring the previously undeclared proteins into pathway and interaction edges is
what collapsed the fragmentation. The component count matters beyond tidiness.
The spectral embedding of Section 4.2.3 fails in proportion to the number of
connected components, so a graph with 122 components and a graph with 21 are
not merely cosmetically different; the first makes the embedding
irreproducible and the second does not.

The rebuild was written as a new module rather than as a patch to the previous
builder because fixing the first defect requires deriving the protein node set
after the site parents are known, which reverses the order the previous builder
is organised around.

## 3.7 The Phosphatase Source: A Correction and an Expansion

Two changes were made to the DEPOD input, both of which affect a relation that
is 946 of 4.9 million edges and neither of which can change any measured
result. They are recorded because the first is a data error.

**The correction.** One row of the supplied file had the phosphatase and
substrate entry names the wrong way round, naming ERBB2 as acting on a PTPN11
site. The file itself establishes the direction: another row already carries
PTPN11 acting on ERBB2, and the dephosphosite in question is tyrosine 1023,
which cannot be a PTPN11 residue because PTPN11 is 593 amino acids long where
ERBB2 is 1,255. The accession columns were pointing the other way from the
entry names, so they were aligned too, although the builder reads entry names
only. After the correction the graph states that ERBB2 autophosphorylates
tyrosine 1023, which PhosphoSitePlus already held, and that PTPN11 removes that
phosphate.

A supplementary file of new pairs was appended, giving the 1,000 rows in Table
3.1. It contains the same reversed row, so appending it unmodified would have
reinstated the error, and the correction was applied there as well. At the
level of phosphatase, substrate and site, **all 62 of its rows were already
present** in the original 938, so it contributes no new pairs. The builder diff
confirms this: 500 edges before and 500 after, with exactly four changes, all
of them the swapped row.

**The expansion.** The builder previously dropped any row naming more than one
dephosphosite, which is the same treatment the liver multi-site peptides used
to receive. Expanding such a row into one edge per site raises
`dephosphorylates` from 329 to **946**.

The file names 115 distinct phosphatases and 114 reach the node table. An
earlier count of 250 phosphatases, reported by a previous student, is not
reproducible from this file.

<!-- source: thesis/RESEARCH_LOG.md 2026-11-02; src/builders/ppase_substrate.py -->

## 3.8 Audit and Reproducibility

### 3.8.1 Referential Integrity

The audit that found the defects in Section 3.6 was rerun against the rebuilt
graph. All four conditions hold.

| Check | Result |
|---|---|
| edge-referenced but undeclared nodes | 0 |
| `has_site` parents missing from the node table | 0 |
| sites with no `has_site` edge | 0 |
| `PROTEIN:nan` or any nan-like identifier, in the node table or either edge endpoint column | 0 |

<!-- source: thesis/analysis/out/graph_protein_audit_rebuild.txt -->

### 3.8.2 Component Counts

Component counts are reported on the 19,476 nodes carrying at least one edge;
four nodes carry none.

| Embedding graph | Components | Largest |
|---|---|---|
| base relations only | 70 | 19,271 |
| base plus control correlation, the healthy graph | 21 | 19,423 |
| base plus cancer correlation, the cancer graph | 24 | 19,417 |

<!-- source: thesis/analysis/out/graph_protein_audit_rebuild.txt, section 4 -->

### 3.8.3 Reproducibility

The union graph was built twice from the same inputs. Every relation count is
identical, and the check is stronger than counts: the two builds are
**byte-identical once decompressed**, with md5 `ba81c5282503a4b317f6d20a5b3dc450`
for the node file and `75a91dbbbc9ecda7650a0adbfba9f257` for the edge file in
both runs.

The build records its own provenance in a metadata file, including the node set
selected, the options in force, every relation count and a git commit hash.
Two caveats attach to that record. Both builds reported the commit hash with a
`-dirty` marker, correctly, because an analysis script unrelated to the build
was modified and uncommitted at the time; the graph is the product of that
commit exactly, but the hash alone does not say so, which is what the marker is
for. And the metadata file is itself tracked and is written by the build, so a
build dirties the working tree as a side effect of running and the next build
will report `-dirty` even from a clean checkout. [TODO: decide whether to
untrack the metadata files or to exclude them from the dirty test.]

The build also records a read audit, a list of every file it opened, which
confirms that nothing under `data/processed/` is consulted and that the graph
is a function of `data/raw/` and the liver workbook alone. The audit is clean
in both builds.

<!-- source: outputs/rebuild_union_meta.json; thesis/RESEARCH_LOG.md 2026-11-03 later, step 3 -->

## 3.9 Figures and Tables

Figures to be produced for this chapter.

**Figure 3.1.** Schema of the heterogeneous graph. Two node types, protein and
phosphosite, with the relations drawn as labelled edges, co-phosphorylation
distinguished as the only difference between the two graphs, and
`phosphorylates` marked as the prediction target. Source:
`thesis/figures/fig_3_1_schema.png`, drawn from Table 3.4.

**Figure 3.2.** Distribution of the number of channels in common behind each
stored co-phosphorylation edge, as a histogram over six to eighteen, with the
mean absolute correlation per bucket overlaid on a second axis. The point of
the figure is that the mean is flat while the mass sits at the low end. Source:
`thesis/figures/fig_3_2_ncommon.png`, computed from the rebuilt edge file.

**Figure 3.3.** Component-size distribution of the three embedding graphs of
Section 3.8.2, on log axes, showing the giant component and the small
remainder. Source: `thesis/figures/fig_3_3_components.png` and its CSV,
recomputed from the edge file; the component counts agree with
`graph_protein_audit_rebuild.txt` section 4 at 70, 21 and 24.

Tables 3.1 to 3.6 are given in place above.

## 3.10 Summary

The two graphs used in this thesis share 19,480 nodes and 1,396,759 edges and
differ only in which eighteen samples their co-phosphorylation edges are
computed from, 1,674,351 edges for the healthy graph against 1,832,766 for the
cancer graph. All 14,596 known kinase-site labels are retained. The three
structural defects of the previous construction are fixed and verified at zero,
the identifier map is no longer truncated, the interaction source is identified
and the phosphatase source is corrected. The build is byte-reproducible and
records what it read.

Two things in this chapter are open rather than settled. The provenance of the
liver dataset is unresolved and nothing in the thesis cites it. And the
correlation threshold is a pooled percentile with no significance control, which
Chapter VI returns to, because the properties of these correlation edges turn
out to explain more of the results than their biology does.

## References Cited in This Chapter

Damle, N. P., & Köhn, M. (2019). The human DEPhOsphorylation database DEPOD:
2019 update. *Database, 2019*, baz133. https://doi.org/10.1093/database/baz133

Gao, Q., Zhu, H., Dong, L., Shi, W., Chen, R., Song, Z., Huang, C., Li, J.,
Dong, X., Zhou, Y., Liu, Q., Ma, L., Wang, X., Zhou, J., Liu, Y., Boja, E.,
Robles, A. I., Ma, W., Wang, P., ... Fan, J. (2019). Integrated proteogenomic
characterization of HBV-related hepatocellular carcinoma. *Cell, 179*(2),
561-577.e22. https://doi.org/10.1016/j.cell.2019.08.052
https://doi.org/10.1093/nar/gku1009

Hornbeck, P. V., Kornhauser, J. M., Tkachev, S., Zhang, B., Skrzypek, E.,
Murray, B., Latham, V., & Sullivan, M. (2012). PhosphoSitePlus: A comprehensive
resource for investigating the structure and function of experimentally
determined post-translational modifications in man and mouse. *Nucleic Acids
Research, 40*(D1), D261-D270. https://doi.org/10.1093/nar/gkr1122

Krug, K., Mertins, P., Zhang, B., Hornbeck, P., Raju, R., Ahmad, R., ... Carr,
S. A. (2019). A curated resource for phosphosite-specific signature analysis.
*Molecular & Cellular Proteomics, 18*(3), 576-593.
https://doi.org/10.1074/mcp.TIR118.000943

Liberzon, A., Subramanian, A., Pinchback, R., Thorvaldsdóttir, H., Tamayo, P.,
& Mesirov, J. P. (2011). Molecular signatures database (MSigDB) 3.0.
*Bioinformatics, 27*(12), 1739-1740.
https://doi.org/10.1093/bioinformatics/btr260

Milacic, M., Beavers, D., Conley, P., Gong, C., Gillespie, M., Griss, J., Haw,
R., Jassal, B., Matthews, L., May, B., Petryszak, R., Ragueneau, E., Rothfels,
K., Sevilla, C., Shamovsky, V., Stephan, R., Tiwari, K., Varusai, T., Weiser,
J., ... D'Eustachio, P. (2024). The Reactome Pathway Knowledgebase 2024.
*Nucleic Acids Research, 52*(D1), D672-D678.
https://doi.org/10.1093/nar/gkad1025

Minguez, P., Letunic, I., Parca, L., Garcia-Alonso, L., Dopazo, J.,
Huerta-Cepas, J., & Bork, P. (2015). PTMcode v2: A resource for functional
associations of post-translational modifications within and between proteins.
*Nucleic Acids Research, 43*(D1), D494-D502.
https://doi.org/10.1093/nar/gku1081

Szklarczyk, D., Kirsch, R., Koutrouli, M., Nastou, K., Mehryary, F., Hachilif,
R., Gable, A. L., Fang, T., Doncheva, N. T., Pyysalo, S., Bork, P., Jensen, L.
J., & von Mering, C. (2023). The STRING database in 2023: Protein-protein
association networks and functional enrichment analyses. *Nucleic Acids
Research, 51*(D1), D638-D646. https://doi.org/10.1093/nar/gkac1000
