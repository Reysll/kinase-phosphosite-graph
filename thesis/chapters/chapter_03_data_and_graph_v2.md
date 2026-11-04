# CHAPTER III: DATA AND GRAPH CONSTRUCTION

> Draft 2026-11-03, written against the rebuilt network. Supersedes
> `chapter_03_data_and_graph.md`, which describes the earlier two-file,
> four-network construction. That earlier graph appears here only in Section
> 3.6, as the motivation for the rebuild. Every count was recomputed from the
> artifacts named in the HTML comments rather than copied from project
> documentation.

## 3.1 Overview

The modeling substrate is a pair of heterogeneous graphs whose nodes are
proteins and phosphorylation sites and whose edges carry several distinct kinds
of biological evidence. The two graphs are built in one pass, they share an
identical node set, and they share every edge except one relation. That single
difference is co-phosphorylation: one graph takes the correlation structure of
the eighteen non-tumor samples, the other takes the correlation structure of
the eighteen tumor samples. Everything else, the curated interactions, the
pathway memberships, the kinase and phosphatase labels and the site-to-protein
relations, is identical by construction.

This chapter covers two constructions. **Experiment 1** built a curated
network, Generic, and extended it with liver cancer phosphoproteomics into
Control, Cancer and Liver FC. Those four networks carry every result in Part A
of Chapter V, and Section 3.3 describes them. **Experiment 2** rebuilt the
construction around one shared node set, because the Experiment 1 networks
differed in their node sets as well as in their edges, so any difference
measured between them confounded the effect of context with the effect of
coverage. Experiment 2 removes that confound by deriving one node set first and
giving both of its graphs all of it.

Section 3.4 describes the raw inputs, which both experiments draw on.
Section 3.5 gives the Experiment 2 node set, Section 3.6 its edge relations and
Section 3.7 identifier handling. Section 3.8 states the three audit defects of
Experiment 1 that Experiment 2 was built to fix, which is also the argument for
why a rebuild was necessary instead of a patch. Sections 3.9 and 3.10 cover a
correction to the phosphatase source and the audit and reproducibility checks.

## 3.2 Experiment 1: The Original Heterogeneous Network

Experiment 1 built a heterogeneous network of proteins and phosphorylation
sites from curated resources and then extended it with liver cancer
phosphoproteomics. It yielded the four networks that carry every result in
Part A of Chapter V. **Generic** holds the curated relations alone.
**Control**, **Cancer** and **Liver FC** each add one set of
co-phosphorylation edges, computed respectively across the eighteen non-tumor
samples, the eighteen tumor samples, and the ratio of tumor abundance to mean
control abundance. The three liver networks share one node set and one edge
file, so selecting a network means selecting a relation and not rebuilding a
graph.

### 3.2.1 Nodes and Their Roles

The network has two node types and no others. A protein node is
`PROTEIN:GENESYMBOL` and a phosphosite node is
`SITE:GENESYMBOL-RESIDUEPOSITION`, so `SITE:SQSTM1-T269` denotes threonine 269
of SQSTM1. Kinase and phosphatase identity is carried as a node attribute and
not as a node type: a kinase is a protein node flagged as one, and so is a
phosphatase. That choice has a consequence for every result that follows. A
kinase is an ordinary protein in the graph structure, free to accumulate
pathway and interaction edges like any other protein, so the candidate set for
a prediction is a set of attributes over protein nodes and not a separate
partition of the graph. All four networks declare the same 420 candidate
kinases.

**Table 3.1.** The four Experiment 1 networks. Nodes are as the node table
declares them and edges as the edge file stores them. Components and the giant
component follow the embedding-graph convention of Section 3.2.4.

| Network | Declared nodes | Edges | Components | Giant component |
|---|---|---|---|---|
| Generic | 13,317 | 1,095,541 | 34 | 13,222 of 13,312 |
| Control | 16,605 | 2,095,284 | 116 | 17,473 of 17,731 |
| Cancer | 16,605 | 2,149,535 | 110 | 17,487 of 17,731 |
| Liver FC | 16,605 | 2,110,775 | 122 | 17,463 of 17,731 |

The three liver networks share 1,133,920 base edges and differ only in the
correlation set added: 961,364 edges for Control, 1,015,615 for Cancer and
976,855 for Liver FC. One file holds all three sets at once, 4,087,754 rows, so
a network's edge total is the base set plus one correlation set and is never
the row count of the file.

### 3.2.2 Edge Types, Sources and Thresholds

**Table 3.2.** The relations of the Generic network, with the resource each
comes from, the rule that admits an edge and the resulting count.

| Relation | Endpoints | Source | Admission rule | Edges |
|---|---|---|---|---|
| `protein_same_pathway` | protein, protein | MSigDB curated collection | clique over members, capped at 100 | 992,485 |
| `ppi_high_confidence` | protein, protein | STRING | confidence at or above 701 | 36,009 |
| `site_coevolution` | site, site | PTMcode2 | reported co-evolution between sites | 24,005 |
| `site_same_pathway` | site, site | PTMsigDB | clique over members, capped at 50 | 17,922 |
| `phosphorylates` | protein, site | PhosphoSitePlus | curated kinase-substrate pair | 14,596 |
| `has_site` | protein, site | PhosphoSitePlus | the site resides on this protein | 10,195 |
| `dephosphorylates` | protein, site | DEPOD | curated phosphatase-substrate pair | 329 |

Pathway co-membership supplies **90.6%** of the Generic network's edges, which
is the most consequential fact about its structure. A clique makes every member
of a pathway adjacent to every other, so a protein annotated to many pathways
acquires a very high degree for a reason unconnected to phosphorylation.
Chapter V returns to this: graph degree is 95.5% pathway clique membership, and
that is what the spectral embedding of Section 4.2.3 promotes when its null
space is not discarded. The caps, 50 members for sites and 100 for proteins,
keep a single large pathway from dominating the edge count outright.

The liver networks add six correlation relations, a positive and a negative
set for each of control, cancer and fold change. A pair of sites is correlated
pairwise-complete over the samples in which both were quantified, requiring at
least six overlapping measurements, and a site enters the matrix at all only if
it was quantified in at least six of the eighteen samples. Correlations above
the **80th percentile** of the pooled positive distribution become positive
edges and those below the corresponding negative cut become negative edges,
with the same percentile applied to all three types. The threshold is taken
over all pairwise correlations pooled, with no reference to how many samples
each rests on, and no significance test or multiple-testing correction is
applied at any stage of edge selection. Section 6.4 records that as a
limitation.

### 3.2.3 The Node Table and the Graph an Embedding Sees

The declared counts above are not the size of the graph an embedding is fit on.
Generic declares 13,317 nodes, 10,195 sites and 3,122 proteins, and the three
liver networks declare 16,605, namely 13,410 sites and 3,195 proteins. Every
Generic node appears in the liver node table, so Generic is a strict subset of
the liver networks, and all four declare the same 420 candidate kinases. The
liver extension therefore adds 73 proteins and 3,215 sites. The 73 are the
`ProteinExpression` genes that clear the six-sample identification filter, 95
of them, less the 22 already present as Generic protein nodes. The 3,215 are
phosphosites the liver data measures and PhosphoSitePlus does not name.

The liver node table is incomplete with respect to its own edges. Its
`has_site` edges refer to 1,133 parent proteins that it never declares, so
adding those and removing the 7 declared proteins left with no edge once
`phosphorylates` is stripped gives 16,605 plus 1,133 less 7, the 17,731 nodes
of the liver embedding graph. That gap between a node table of 16,605 and an
embedding graph of 17,731 is an audit defect, and Section 3.7 states it in full
alongside the two others that Experiment 2 was built to fix.

### 3.2.4 Connectivity

Connectivity is reported throughout this chapter on one convention, the
embedding graph: `phosphorylates` edges are removed, because they are the
prediction target and no embedding is fit with them, and components are counted
at size two and above. Under that convention no network in either experiment is
a single connected component. Each is one giant component with a small
fragmented remainder. Generic holds 34 components, with 13,222 of its 13,312
nodes in the giant one; Control holds 116, with 17,473 of 17,731; Cancer holds
110, with 17,487; and Liver FC holds 122, with 17,463. Dropping the correlation
edges from the liver networks leaves 998 components. Generic is a single
connected component when every edge is kept, `phosphorylates` included, and it
is the only network here that is. Section 3.9.2 reports the Experiment 2 graphs
on the same convention, and Section 4.2.3 explains why the number of
components, and not merely the presence of a giant component, decides whether
the spectral embedding is reproducible.

<!-- source: thesis/analysis/out/graph_protein_audit.txt sections 1 and 4,
     regenerated 2026-11-04; edge counts per relation and per network from
     outputs/{nodes,edges}.csv.gz and outputs/Liver_network_edges.csv.gz;
     Generic all-edge connectivity from the same files -->

## 3.3 Raw Sources

<!-- source: data/raw/, row counts recomputed 2026-11-03 -->

Six curated resources and one proteomics workbook supply the graphs. A seventh
curated resource, PTMcode2, is read and counted but is not enabled by default,
for the reason given in Section 3.5.

**Table 3.3.** Raw sources, with the row count of each as supplied and
the contribution each makes to the graphs.

| Source | Rows | Contributes |
|---|---|---|
| PhosphoSitePlus | 23,820 | kinase-substrate edges, kinase labels, substrate site definitions |
| DEPOD, version 201903 | 1,000 | phosphatase-substrate edges, phosphatase labels |
| MSigDB | 4,762 | protein-level pathway co-membership |
| PTMsigDB | 688 | site-level pathway co-membership |
| STRING, interactions | 472,000 | protein-protein interaction edges |
| STRING, protein info, release 12.5 | 19,699 | identifier map, Ensembl protein to gene symbol |
| STRING, aliases, release 12.5 | 3,889,207 | UniProt accessions for symbol resolution |
| PTMcode2 | not enabled | site-site co-evolution, 30,793 edges available |
| Liver proteomics | 444 + 6,571 | the node set, co-phosphorylation edges |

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
phosphatase to protein-substrate table of the 2019 release, version 201903.
Section 3.8 describes a correction applied to one of its rows and the
multi-site expansion that raised its edge count.

MSigDB (Liberzon et al., 2011) and PTMsigDB (Krug et al., 2019) supply pathway
co-membership at the protein and the site level respectively. Both are expanded
into cliques, subject to the size limits in Section 3.5. The MSigDB file is a
curated-collection export of 4,762 gene sets. Of these, 1,273 carry the name of
a source pathway database, 674 from Reactome (Milacic et al., 2024), 217 from
BioCarta, 196 from the Pathway Interaction Database and 186 from KEGG, and the
remaining 3,489 are expression-derived sets named after their first author. Pathway
memberships were taken from an MSigDB curated-collection export held by the
research group; the exact release of that export was not recorded. The
collection was identified from the file itself, which is two columns, a set
name and its gene list, with no header line and no version row: the mix of
source-database and author-named sets given above is that of MSigDB's curated
collection and of no other. The set count does not fix the release, since
4,762 matches no published total for that collection, the nearest being 4,722
at release 4.0. The gene symbols date it approximately: 75 rows carry the
obsolete symbol `PKM2` and others carry provisional `LOC` identifiers, which
place the export in the early 2010s. Reactome is therefore cited by its
resource paper and not by a version.

The interaction source is STRING (Szklarczyk et al., 2023). The file carries
no version header, so it is identified from its own contents, on three pieces
of evidence: its identifiers are of the form `9606.ENSP00000337194`, which is
STRING's format for human Ensembl proteins; its confidence column runs from 701
to 999 across all 472,000 rows with no value at or below 700, so the file is
already filtered above the 700 cutoff used here; and it contains no non-human
identifiers. The identifier map is taken from STRING's own distribution files,
as Section 3.6 describes.

### 3.3.1 The Liver Proteomics Workbook

<!-- source: thesis/analysis/out/graph_protein_audit_rebuild.txt, section 5 -->

The workbook provides protein expression and phosphorylation measurements for
eighteen tumor and eighteen adjacent non-tumor tissue samples of
hepatocellular carcinoma. It holds two sheets. `ProteinExpression` has 444 rows
covering 439 gene symbols, of which 96 rows and 95 symbols have at least six
measured abundances. `Phosphorylation` has 6,571 rows covering 2,310 gene
symbols, of which 6,106 rows and 2,226 symbols clear the same threshold. Only
the phosphorylation sheet is used to build edges, because 444 rows is too few
to support protein co-expression correlation and the surviving 96 are fewer
still.

The sample columns are identified by name, those ending in `Control` and those
ending in `Sample`. Their numbering falls into six consecutive blocks of three
controls followed by three tumors, which is the layout of a six-batch
multiplexed acquisition with three of each condition per batch. That grouping
is an inference from the numbering and not a statement the file makes. The two
sheets number their channels differently, so a given channel label denotes a
different physical channel in each sheet. The workbook does not record which
control channel is paired with which tumor channel, so no paired analysis is
possible on it.

The dataset is a processed subset of 18 tumor and 18 matched adjacent
non-tumor samples from Gao et al. (2019), an integrated proteogenomic
characterization of HBV-related hepatocellular carcinoma, selected and
preprocessed by Dr. Marzieh Ayati before this work began. Both sheets carry
their original captions, "Table S4 Detailed information of unique proteins
identified in HCC tumour tissues" and "Table S11 Identified and quantified
phosphopeptides, phosphosites and corresponding phosphoproteins in HCC tumour
and adjacent non-tumour tissues". The published cohort is 159 patients, so the
eighteen pairs here are a subset of it and not the whole study. Every
result in this thesis is computed over the 36 channels the workbook holds, and
none is generalized to the published cohort.

The phosphorylation sheet is not normalized. Per-channel medians span a factor
of 6.13, which is 2.62 on a log2 scale, so any analysis comparing channels
directly requires centering first.

<!-- source: thesis/analysis/out/diffsites/normalization_check.txt -->

## 3.4 Experiment 2: The Shared Node Set

The node set is derived once and is identical in both graphs. Two variants were
built and both are retained.

The **strict** variant takes only what the liver data observes, namely every
phosphosite identified in the phosphorylation sheet with multi-site peptides
expanded, the protein each of those sites resides on, all human kinases named
in PhosphoSitePlus and all phosphatases named in DEPOD. The **union** variant
adds the PhosphoSitePlus substrate sites and their parent proteins.

Union was chosen, and the reason is a measurement and not a preference. The
strict variant retains only **923 of the 14,596** known kinase-site labels,
which is 6.3%, and only 503 of its 5,126 sites carry any known kinase at all.
A graph with 923 positive labels cannot support the evaluation in Chapter IV:
it leaves 40 kinases with five or more labels, against 275 in the union
variant. The union variant also closes the coverage gap between the two
graphs by adding to the smaller graph instead of by cutting the larger one.

<!-- source: outputs/rebuild_strict_meta.json, outputs/rebuild_union_meta.json -->

**Table 3.4.** The two node-set variants compared. Union is used throughout
this thesis; strict is retained for reference.

| | strict | union |
|---|---|---|
| nodes | 7,859 | **19,480** |
| sites | 5,126 | **14,930** |
| proteins | 2,733 | **4,550** |
| known kinase-site labels | 923 | **14,596** |
| sites carrying at least one label | 503 | 10,146 |
| kinases with five or more labels | 40 | 275 |

**Table 3.5.** Composition of the union node set, from the node table itself.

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

Keeping the PhosphoSitePlus sites is a design decision, and the reason is the
label count above. Restricting the nodes to liver-detected sites gives the
strict variant, which retains 923 of the 14,596 kinase-site labels. The union
variant closes the gap between the two graphs by adding to the smaller graph
instead of cutting the larger one, and so keeps all 14,596 labels. Both
variants are built, so the alternative can be inspected.

## 3.5 Edge Construction

<!-- source: outputs/rebuild_union_meta.json -->

Seven relations are built. Five are shared by both graphs and two are the
co-phosphorylation sets that distinguish them. All of them live in one edge
file, so a downstream experiment selects its graph by naming the relations it
admits and the graph is never rebuilt per experiment.

**Table 3.6.** Relation counts in the union build. The healthy graph is the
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

**Figure 3.1.** Schema of the heterogeneous graph. Two node types, protein and phosphosite, with the relations drawn as labeled edges, co-phosphorylation distinguished as the only difference between the two graphs, and `phosphorylates` marked as the prediction target.

### 3.5.1 Co-Phosphorylation Edges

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
and not there.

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
a concern raised earlier in this work and is not supported. What it does do
is treat a correlation from six observations as equally trustworthy as one
from eighteen. Figure 3.2 gives the full distribution.

**Figure 3.2.** Distribution of the number of channels in common behind each stored co-phosphorylation edge, over six to eighteen, with the mean absolute correlation per bucket overlaid on a second axis. The mean is flat while the mass sits at the low end.

<!-- source: thesis/figures/fig_3_2_ncommon_counts.csv, fig_3_2_ncommon_meanr.csv,
     computed from outputs/rebuild_union_edges.csv.gz -->

Second, expanding multi-site peptides assigns one measurement to several sites,
which forces those sites to correlate perfectly for a reason that is about the
measurement and not about the biology. Such pairs are suppressed explicitly
when the two sites rest on exactly the same peptide measurements. In all, **618** edges
were removed on this ground, against 4.9 million retained, so the concern was
real but the magnitude is negligible.

### 3.5.2 Pathway Cliques and Their Size Limits

A pathway row is expanded into a clique over its members that are present in
the node set. Two caps apply, `MAX_SITE_CLIQUE = 50` for PTMsigDB and
`MAX_PROTEIN_CLIQUE = 100` for MSigDB, and a row whose membership exceeds its
cap is dropped whole and not truncated.

<!-- source: src/core/config.py -->

The caps have a consequence that is easy to misread and is therefore recorded.
Pathway edge counts are **not monotone in the node set**. Adding one member to
a pathway that sits just under its cap pushes it over, and every edge that
pathway contributed is then lost. This was observed directly: enabling the
phosphatase multi-site expansion of Section 3.8 adds 113 sites and 3 proteins
to the node set, and `site_same_pathway` falls by 703 edges while
`protein_same_pathway` falls by 932, because exactly one row crosses each cap.
The three proteins responsible are HIST1H3A, RHO and SLC9A3R1. A future reader
comparing two builds should not read a fall in pathway edges as a loss of data.

<!-- source: thesis/RESEARCH_LOG.md, 2026-11-03 later, step 3 -->

### 3.5.3 Relations Not Enabled

PTMcode2 site-site co-evolution (Minguez et al., 2015) is read and its edge
count is reported, 30,793 edges available in the union node set, but it is not
enabled in the builds used in this thesis. Both graphs are built from one
relation set and co-evolution lies outside it, so enabling it would add a
source to both graphs without bearing on the comparison between them. The
relation remains available for a later study. Protein co-expression edges are
not built at all, for the reason in Section 3.3.1.

## 3.6 Identifier Handling

Two kinds of identifier work are needed. STRING names proteins by Ensembl
protein identifier, so an interaction edge cannot be attached to a graph node
without a map from `9606.ENSP...` to a gene symbol. And three sources name the
same protein by different symbols, so a decision is needed about which symbol
the graph uses.

### 3.6.1 The Identifier Map

The map was previously a spreadsheet export, which was
**silently truncated at 1,048,576 lines**, exactly the row limit of the
spreadsheet application that produced it. The consequence was measured on the
Experiment 1 networks: 1,664 of 16,185 PPI proteins were unmapped, 10.3%,
costing 6,960 of 472,000 candidate interaction rows, 1.5%.

<!-- source: thesis/GRAPH_WALKTHROUGH.md section 3.5 -->

That file is replaced by STRING's own distribution files for release 12.5, a
protein information file with 19,699 human proteins and an alias file with
3,889,207 rows. The alias file is used as well because the protein information
file carries no accession column, and deciding whether two gene symbols name
the same protein requires one. It supplies a UniProt accession for 19,399 of
the 19,699 proteins.

Replacing the map recovered **955** interaction edges, raising
`ppi_high_confidence` from 49,545 to 50,500. These are edges between proteins
that were already declared as nodes and whose identifiers the truncated file
could not resolve.

### 3.6.2 Symbol Normalization

The convention adopted is that the graph uses the gene symbol PhosphoSitePlus
uses for a protein, and where PhosphoSitePlus has no entry, the symbol implied
by the liver data's UniProt accession. Resolution is always by accession and
never by matching symbol strings. Every accession attached to an Ensembl
protein is consulted and not only the first one found, so an identifier whose
accessions disagree is reported as ambiguous instead of resolving to whichever
the file happened to list first.

**Table 3.7.** Symbol resolution over the STRING protein set.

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
symbol. Where the spreadsheet map and the STRING file disagree on a symbol,
261 cases, 221 resolve to the STRING symbol, 36 to the spreadsheet symbol
and 4 to a third symbol that neither file proposes. Only 6 of the 221 are
confirmed by an accession lookup; the remaining 215 keep STRING's symbol by
default because no PhosphoSitePlus or liver accession reaches them, which is to
say they are proteins this work has no opinion about.

Three kinases were affected, and all three land on the symbol PhosphoSitePlus
uses, which is the symbol the graph already used, so their interaction edges
now attach to the existing kinase nodes instead of to a near-miss variant.
`ENSP00000337194` resolves from `PRP4K` to `PRPF4B`, `ENSP00000349458` from
`ICK` to `CILK1`, and `ENSP00000483989` keeps `CSNK2B-2`. That last one is a
loose end and not a success: it is a separate STRING protein whose only
accession is not carried by PhosphoSitePlus, so it cannot be merged onto
`CSNK2B` without guessing, and as an undeclared node its interaction edges are
dropped as they always were. The single ambiguous case is `UBA52`, which
resolves to both `UBA52` and `UBA52-RPS27A-UBB-UBC`, the second being a merged
gene-symbol cell in the liver data of the kind that arises when a peptide is
shared between ubiquitin genes.

**No kinase and no labeled site moves.**
Kinase and labeled-site node identifiers are built from PhosphoSitePlus
directly and not through the STRING map, so the swap cannot rename them. Of
the 53 renames, 0 have a PhosphoSitePlus kinase as their source and 0 have a
PhosphoSitePlus labeled substrate as their source. A rename only ever moves a
STRING endpoint onto an existing node identifier; it never moves a node
identifier off itself.

## 3.7 Experiment 2: What the Rebuild Fixed

Section 3.3 describes the Experiment 1 networks and reports their results in
their own right. This section states the three defects an audit of them found,
each of which Experiment 2 was built to fix. All three are structural rather
than marginal.

**The protein node set and the edge set disagreed.** Protein nodes were drawn
only from the `ProteinExpression` sheet, 444 rows of which 95 survived the
identification filter, while `has_site` edges were emitted from the
`Phosphorylation` sheet, which covers 2,310 symbols. In total, **1,133 parent proteins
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
localised phosphosite was skipped entirely instead of expanded, so the sites
on it were absent from the graph.

**Table 3.8.** The three defects before and after. The Experiment 1 column is
the audit of the Liver FC network; the Experiment 2 column is the same audit
rerun against the union build.

| Check | Experiment 1 | Experiment 2 |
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

Experiment 2 was written as a new module instead of as a patch, because fixing
the first defect requires deriving the protein node set after the site parents
are known, which reverses the order the Experiment 1 builder is organized
around.

## 3.8 The Phosphatase Source: A Correction and an Expansion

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

## 3.9 Audit and Reproducibility

### 3.9.1 Referential Integrity

The audit that found the defects in Section 3.7 was rerun against the rebuilt
graph. All four conditions hold.

| Check | Result |
|---|---|
| edge-referenced but undeclared nodes | 0 |
| `has_site` parents missing from the node table | 0 |
| sites with no `has_site` edge | 0 |
| `PROTEIN:nan` or any nan-like identifier, in the node table or either edge endpoint column | 0 |

<!-- source: thesis/analysis/out/graph_protein_audit_rebuild.txt -->

### 3.9.2 Component Counts

Component counts are reported on the 19,476 nodes carrying at least one edge;
four nodes carry none.

| Embedding graph | Components | Largest |
|---|---|---|
| base relations only | 70 | 19,271 |
| base plus control correlation, the healthy graph | 21 | 19,423 |
| base plus cancer correlation, the cancer graph | 24 | 19,417 |

<!-- source: thesis/analysis/out/graph_protein_audit_rebuild.txt, section 4 -->

**Figure 3.3.** Component-size distribution of the three embedding graphs, on log axes, showing the giant component and the small remainder.

### 3.9.3 Reproducibility

The union graph was built twice from the same inputs. Every relation count is
identical, and the check is stronger than counts: the two builds are
**byte-identical once decompressed**, with md5 `ba81c5282503a4b317f6d20a5b3dc450`
for the node file and `75a91dbbbc9ecda7650a0adbfba9f257` for the edge file in
both runs.

The build records its own provenance in a metadata file, including the node
set selected, the settings in force, every relation count and the revision of
the code that produced it. That record identifies the code behind a given
graph, but it cannot on its own establish that two graphs are identical,
because the build writes the metadata file as it runs. The file hashes above
are the reproducibility evidence.

The build also records a read audit, a list of every file it opened, which
confirms that no cached intermediate is consulted and that the graph is a
function of the raw sources and the liver workbook alone. The audit is clean
in both builds.

<!-- source: outputs/rebuild_union_meta.json; thesis/RESEARCH_LOG.md 2026-11-03 later, step 3 -->

## 3.10 Summary

The two graphs used in this thesis share 19,480 nodes and 1,396,759 edges and
differ only in which eighteen samples their co-phosphorylation edges are
computed from, 1,674,351 edges for the healthy graph against 1,832,766 for the
cancer graph. All 14,596 known kinase-site labels are retained. The three
structural defects found in Experiment 1 are fixed and verified at zero,
the identifier map is no longer truncated, the interaction source is identified
and the phosphatase source is corrected. The build is byte-reproducible and
records what it read.

Two things in this chapter are open rather than settled. The provenance of the
liver dataset is unresolved and nothing in the thesis cites it. And the
correlation threshold is a pooled percentile with no significance control, which
Chapter VI returns to, because the properties of these correlation edges turn
out to explain more of the results than their biology does.
