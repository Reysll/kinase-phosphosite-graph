# CHAPTER III: DATA AND GRAPH CONSTRUCTION

## 3.1 Overview

The modeling substrate is a heterogeneous graph whose nodes are proteins and
phosphorylation sites and whose edges carry several distinct kinds of
biological evidence. Two experiments use two constructions of it.

**Experiment 1** built a curated network, Generic, and extended it with liver
cancer phosphoproteomics from a workbook of eighteen tumor and eighteen
adjacent non-tumor samples into three further networks, Control, Cancer and
Liver FC. It is reported in full because its three structural defects and its
measured mechanism are the specification Experiment 2 was built to meet, and
because a reader cannot judge the second construction without seeing what the
first one got wrong. Section 3.2 describes those four networks, and Chapter V
reports their results.

**Experiment 2** builds a pair of graphs from the CoPheeMap release of a
hepatocellular carcinoma cohort of 165 tumor and 165 normal samples.
The two graphs are built in one pass, share an identical node set and share
every edge except one relation. That single difference is co-phosphorylation:
the healthy graph takes the correlation structure of the normal samples and
the cancer graph that of the tumor samples. Everything else, the curated
interactions, the pathway memberships, the kinase and phosphatase labels and
the site-to-protein relations, is identical by construction. The shared node
set addresses a confound in Experiment 1, whose networks differed in their
node sets as well as in their edges, so that any difference measured between
them mixed the effect of context with the effect of coverage.

Section 3.3 describes the raw inputs of both experiments, including the
CoPheeMap cohort and the mapping of its sites onto UniProt positions. Section
3.4 gives the Experiment 2 node set and Section 3.5 its edges, with the rule
that selects co-phosphorylation edges. Section 3.6 covers identifier handling.
Section 3.7 states the audit defects of Experiment 1 and how Experiment 2
avoids them. Sections 3.8 and 3.9 cover a correction to the phosphatase source
and an audit of the kinase-substrate source, and Section 3.10 reports the
integrity, connectivity and reproducibility checks.

## 3.2 Experiment 1: The Original Heterogeneous Network

Experiment 1 built a heterogeneous network of proteins and phosphorylation
sites from curated resources and then extended it with liver cancer
phosphoproteomics. It yielded the four networks that carry every Experiment 1
result in Chapter V. **Generic** holds the curated relations alone.
**Control**, **Cancer** and **Liver FC** each add one set of
co-phosphorylation edges, computed respectively across the eighteen non-tumor
samples, the eighteen tumor samples and the ratio of tumor abundance to mean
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
applied at any stage of edge selection. Section 6.5.1 records that as a limitation.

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
is the only network here that is. Section 3.10.2 reports the Experiment 2 graphs
on the same convention, and Section 4.2.3 explains why the number of
components, and not merely the presence of a giant component, decides whether
the spectral embedding is reproducible.

## 3.3 Raw Sources

Six curated resources, two proteomics datasets and two sequence resources
supply the graphs and the features. A seventh curated resource, PTMcode2, is
read and counted but is not enabled, for the reason given in Section 3.5.3.

**Table 3.3.** Raw sources, with the row count of each as supplied and the
contribution each makes.

| Source | Rows | Contributes |
|---|---|---|
| PhosphoSitePlus | 23,820 | kinase-substrate edges, kinase labels, substrate site definitions |
| DEPOD, version 201903 | 1,000 | phosphatase-substrate edges, phosphatase labels |
| MSigDB | 4,762 | protein-level pathway co-membership |
| PTMsigDB | 688 | site-level pathway co-membership |
| STRING, interactions | 472,000 | protein-protein interaction edges |
| STRING, protein info, release 12.5 | 19,699 | identifier map, Ensembl protein to gene symbol |
| STRING, aliases, release 12.5 | 3,889,207 | UniProt accessions for symbol resolution |
| PTMcode2 | not enabled | site-site co-evolution |
| Liver proteomics workbook | 444 + 6,571 | Experiment 1: node set, co-phosphorylation edges |
| CoPheeMap HCC | 57,919 + 11,175 + 17,733 | Experiment 2: node set, co-phosphorylation edges, expression |
| UniProt reference proteome, release 2026_03 | 20,652 | Experiment 2: canonical site positions |
| Kinase Library, version 1.8.0 | 404 matrices | Experiment 2: motif percentiles (Section 4.4.3) |

PhosphoSitePlus (Hornbeck et al., 2012) supplies both the prediction target and
the kinase vocabulary. Of its 23,820 rows, 14,676 have a human kinase acting on
a human substrate, 14,663 of those give the modified residue in a parseable form such as `S473` and those reduce to **14,596 distinct kinase, substrate,
site triples**, which is exactly the number of `phosphorylates` edges in the
built graph. The thirteen rows lost carry a residue designation the parser does
not accept. The kinase vocabulary is taken more broadly, as every distinct gene
symbol appearing as a human kinase anywhere in the file regardless of whether
its substrate row is usable, which gives **435** kinases. Section 3.9 reports an
audit of how the file is read.

DEPOD (Damle & Köhn, 2019) supplies dephosphorylation. The file is the
phosphatase to protein-substrate table of the 2019 release, version 201903.
Section 3.8 describes a correction applied to one of its rows and the
multi-site expansion that raised its edge count.

MSigDB (Liberzon et al., 2011) and PTMsigDB (Krug et al., 2019) supply pathway
co-membership at the protein and the site level respectively. Both are expanded
into cliques, subject to the size limits in Section 3.5.2. The MSigDB file is a
curated-collection export of 4,762 gene sets. Of these, counted from the export's set names, 1,273 carry the name of a
source pathway database, 674 from Reactome (Milacic et al., 2024), 217 from
BioCarta, 196 from the Pathway Interaction Database and 186 from KEGG, and the
remaining 3,489 are expression-derived sets named after their first author.
Pathway memberships were taken from an MSigDB curated-collection export held by the laboratory of Dr. Marzieh Ayati; the exact release of that export was not recorded. The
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

The Experiment 1 workbook provides protein expression and phosphorylation
measurements for eighteen tumor and eighteen adjacent non-tumor tissue samples
of hepatocellular carcinoma. It holds two sheets. `ProteinExpression` has 444
rows covering 439 gene symbols, of which 96 rows and 95 symbols have at least
six measured abundances. `Phosphorylation` has 6,571 rows covering 2,310 gene
symbols, of which 6,106 rows and 2,226 symbols clear the same threshold. Only
the phosphorylation sheet is used to build edges, because 444 rows is too few
to support protein co-expression correlation and the surviving 96 are fewer
still.

The workbook was provided by Dr. Marzieh Ayati, who selected and preprocessed
the data before this work began and identified it as a subset of 18 tumor and
18 adjacent non-tumor samples from Gao et al. (2019), an integrated
proteogenomic characterization of HBV-related hepatocellular carcinoma. This
identification was not verified independently. Both sheets carry captions
consistent with it, "Table S4 Detailed information of unique proteins
identified in HCC tumour tissues" and "Table S11 Identified and quantified
phosphopeptides, phosphosites and corresponding phosphoproteins in HCC tumour
and adjacent non-tumour tissues." Every Experiment 1 result is computed over the 36 channels the workbook holds.

### 3.3.2 The CoPheeMap HCC Cohort

Experiment 2 uses hepatocellular carcinoma data from the CoPheeMap study. CoPheeMap is a network of co-regulated phosphosites that Jiang et al. (2025) built by machine learning from the phosphoproteomes of eleven cancer types, hepatocellular carcinoma among them, and the study gives its processed hepatocellular carcinoma matrices as the Zenodo record of Z. Shi (2024), the release used here. That record states that the data come from the proteogenomic study of Gao
et al. (2019) and were processed by the CPTAC pipelines. The phosphosite and
protein tables each hold 165 tumor and 165 normal samples, as separate Normal
and Tumor tables. The RNA-seq tables hold 159 samples per condition, the patient
count published by Gao et al. (2019), and all 159 labels are among the 165; the
files do not explain the difference.
<!-- TODO: replace the previous sentence with the advisor's answer on whether the 165 samples per condition are 159 patients plus repeated or extra samples. -->
The archive's checksum was verified on download. Table 3.4 gives the
three tables.

**Table 3.4.** The CoPheeMap HCC tables as supplied.

| Table | Rows | Normal / Tumor samples | Missing cells |
|---|---|---|---|
| phosphosites | 57,919 | 165 / 165 | 63% |
| proteins | 11,175 genes | 165 / 165 | 19% |
| RNA-seq | 17,734 genes normal, 17,733 tumor | 159 / 159 | none |

Values are log2 intensities and not ratios. In the phosphosite table as supplied they range from 7.15 to 38.6, and from 12.45 to 38.6 after the 70% coverage filter described below. The phosphosite tables hold 510 cells with the log2 of
a zero intensity, which are read as missing; no filter count changes because
of them. A phosphosite row is keyed by Ensembl gene, Ensembl protein, residue
and position, and carries the 15-residue sequence window around the site. The
position is on the Ensembl protein the site was measured on, which Section
3.3.3 resolves.

**Coverage filter.** A row is kept when it is measured in at least 70% of the
330 samples pooled. This keeps **13,132 sites and 8,369 proteins**. Two
alternatives were counted: the same threshold over the tumor samples alone
keeps 13,130 sites and 8,370 proteins, and requiring it within the normal and
within the tumor samples separately keeps 13,117 and 8,368. The pooled rule is
used; the alternatives differ from it by at most 15 sites.

**Sample labels.** Normal and tumor sample labels never coincide. Column *i* of
the normal table and column *i* of the tumor table carry labels that differ by
one, for example 111 and 112, in the phosphosite, protein and RNA-seq tables. The
files do not say what this numbering means and they record no patient
identifiers, so this thesis does not state how many patients the samples
represent. Every correlation in the graph is computed within one condition and
does not use the correspondence between columns. It enters only as a check on
the differential-site analysis in Section 4.11.4.

### 3.3.3 Site Mapping to UniProt Canonical Positions

PhosphoSitePlus numbers sites on UniProt canonical sequences, while CoPheeMap
numbers them on the Ensembl protein that was measured, so the two numberings
must be reconciled before a measured site can be matched to a known
kinase-substrate pair. Each kept row is mapped onto the UniProt reference
proteome (UniProt Consortium, 2025), release 2026_03, one canonical sequence
per gene, 20,652 sequences. A row's candidate entries are the canonical entries
whose Ensembl protein matches the row's protein, or failing that whose Ensembl
gene matches its gene. The row's 15-residue window is then searched in those
sequences, with positions past a terminus padded as PhosphoSitePlus pads them.

**Table 3.5.** Mapping of the 13,132 kept phosphosite rows to UniProt
canonical positions.

| Method | Rows |
|---|---|
| exact window match | 13,062 |
| position only: no window hit, residue matches at the Ensembl position | 6 |
| unmapped | 64 |

Of the 64 unmapped rows, 51 have no candidate UniProt entry at all. Among the
window-matched rows, 343 sit at a different position on the canonical sequence
than on the Ensembl protein, which is exactly the case the mapping exists for,
and 22 windows occur more than once in their candidate sequence, where the
first occurrence is used. Seven rows have no gene symbol and are dropped. The
result is **13,051 distinct measured site nodes**, of which 908 carry a known
kinase in PhosphoSitePlus once the graph is built. Counted on the window
itself, which depends neither on numbering nor on gene symbols, 926 measured
sites match a PhosphoSitePlus human kinase-substrate window.

One of those sites is used as a running example from here to Chapter V.
`SITE:SQSTM1-S272` is a measured site on p62, the product of the SQSTM1 gene
introduced in Section 1.3. It is one of the 13,051 measured site nodes, it is
placed on the UniProt canonical position by its fifteen-residue window and it
is one of the 908 that carry a known kinase. Its neighbor T269 is the second
site of the pair and is tracked beside it, because the two sites are three
residues apart and share their annotated kinases, so anything that separates
them has to be a property of the site and not of the protein.

## 3.4 Experiment 2: The Shared Node Set

The node set is derived once and is identical in both graphs. It contains every measured phosphosite and protein that passes the coverage filter, every phosphatase named in DEPOD with its sites and every human kinase named in PhosphoSitePlus together with the substrate sites it names and their proteins.
Keeping the PhosphoSitePlus substrate sites that the cohort does not measure is
a design decision with a measured reason: restricting the nodes to measured
sites would keep only the known kinase-site pairs that fall on measured sites,
1,560 of the 14,596, and the classifier of Chapter IV trains on those labels.
Unmeasured sites are present in both graphs alike and are never ranked.

**Table 3.6.** Composition of the Experiment 2 node set, from the node table.

| Node type | Count |
|---|---|
| phosphosite, measured | 13,051 |
| phosphosite, PhosphoSitePlus or DEPOD only | 9,394 |
| protein, no kinase or phosphatase role | 9,529 |
| protein, kinase | 435 |
| protein, phosphatase | 114 |
| **total** | **32,523** |

Of the 10,078 protein nodes, 8,315 are measured in the protein table. No node
carries both a kinase and a phosphatase role. Node identifiers follow one
convention throughout the thesis, `PROTEIN:GENESYMBOL` for proteins and
`SITE:GENESYMBOL-RESIDUEPOSITION` for sites, so `SITE:SQSTM1-S272` denotes
serine 272 of SQSTM1.

## 3.5 Edge Construction

Ten relations are built. Six are shared by both graphs and four are the
co-phosphorylation sets that distinguish them, a positive and a negative set
for each condition. All of them live in one edge file, so a downstream analysis
selects its graph by naming the relations it admits and the graph is never
rebuilt per analysis.

**Table 3.7.** Relation counts of the Experiment 2 build. The healthy graph is
the shared block plus the two normal correlation sets; the cancer graph is the
shared block plus the two tumor sets.

| Relation | Edges | In healthy | In cancer |
|---|---|---|---|
| `protein_same_pathway` | 1,922,579 | yes | yes |
| `ppi_high_confidence` | 146,338 | yes | yes |
| `has_site` | 22,445 | yes | yes |
| `site_same_pathway` | 20,001 | yes | yes |
| `phosphorylates` | 14,596 | yes | yes |
| `dephosphorylates` | 946 | yes | yes |
| shared subtotal | **2,126,905** | | |
| `site_corr_ctrl_pos` | 849,090 | yes | no |
| `site_corr_ctrl_neg` | 854,066 | yes | no |
| `site_corr_cancer_pos` | 841,756 | no | yes |
| `site_corr_cancer_neg` | 861,401 | no | yes |
| **file total** | **5,533,218** | | |
| **healthy graph** | | **3,830,061** | |
| **cancer graph** | | | **3,830,062** |

`has_site` links a site to the protein it resides on and is therefore exactly
as numerous as the sites. `phosphorylates` is the prediction target and is
removed before any embedding is computed, for the reason given in Section 4.3.

**Figure 3.1.** Schema of the heterogeneous graph. Two node types, protein and phosphosite, with the relations drawn as labeled edges, co-phosphorylation distinguished as the only difference between the two graphs and `phosphorylates` marked as the prediction target.

### 3.5.1 Co-Phosphorylation Edges

The two correlation sets are built identically and differ only in which
samples they read, the 165 normal samples for the healthy graph and the 165
tumor samples for the cancer graph. For every pair of the 13,051 measured
sites, 85,157,775 pairs, the Pearson correlation is computed over the samples
in which both sites are measured, with a minimum of six shared samples; every
pair meets that minimum in both conditions. The matrix of all pairs is never
held in memory: correlations and shared-sample counts are computed by matrix
products over blocks of sites, in one pass that finds the cutoffs and a second
that emits the edges.

The rule is a percentile per sign and per condition. A positive edge is kept
when its correlation is at or above the 98th percentile of the positive
correlations of that condition, and a negative edge when it is at or below the
2nd percentile of the negative correlations. Table 3.8 compares this rule with
seven alternatives, counted over the 13,051 measured sites.

**Table 3.8.** Co-phosphorylation edge rules considered. pXX keeps positive
edges at or above the XXth percentile of positive r and negative edges at or
below the (100 minus XX)th percentile of negative r; topK keeps an edge when it
is among the K largest absolute correlations of either endpoint. Shared edges
are the same site pair in both graphs. The cutoffs of the chosen rule are given
in the text.

| Rule | Normal edges | Normal sites with an edge | Tumor edges | Tumor sites with an edge | Shared | Jaccard |
|---|---|---|---|---|---|---|
| p95 | 4,257,893 | 13,038 | 4,257,890 | 13,049 | 1,119,148 | 0.151 |
| p97 | 2,554,734 | 12,997 | 2,554,734 | 13,032 | 623,093 | 0.139 |
| **p98** | **1,703,156** | **12,834** | **1,703,157** | **12,968** | **395,623** | **0.131** |
| p99 | 851,579 | 12,058 | 851,580 | 12,600 | 185,313 | 0.122 |
| p99.5 | 425,791 | 10,543 | 425,791 | 11,647 | 88,228 | 0.116 |
| top25 | 283,502 | 13,051 | 275,440 | 13,051 | 31,976 | 0.061 |
| top50 | 554,576 | 13,051 | 542,129 | 13,051 | 72,400 | 0.071 |
| top100 | 1,076,988 | 13,051 | 1,059,016 | 13,051 | 162,257 | 0.082 |

The 98th percentile was chosen. It gives each graph about 1.7 million
correlation edges, the same order as the 961,364 to 1,015,615 correlation
edges of the Experiment 1 liver networks, while 12,834 normal and 12,968 tumor
sites keep at least one correlation edge. One step stricter, at the 99th
percentile, about a thousand sites lose every correlation edge in the healthy
graph. The 80th percentile used in Experiment 1 would keep about 17.0 million
edges per graph. The healthy and cancer edge sets overlap in
395,623 site pairs, a Jaccard index of 0.131, so the two graphs differ in most
of their correlation edges.

**Figure 3.2.** Distribution of the Pearson correlation over all 85,157,775 site pairs, for normal and for tumor samples, with the 98th percentile cutoffs used for the graphs and the 80th percentile cutoffs marked for comparison. The tumor distribution is narrower, so the same percentile gives lower cutoffs.

The tumor distribution is narrower than the normal one (Figure 3.2), so the
same percentile corresponds to a lower absolute correlation in tumor: r at or
above 0.428 or at or below -0.372, against 0.476 and -0.414 in normal. Using a
percentile per condition, and not one absolute cutoff, gives the two graphs
the same number of correlation edges, so a difference between them is a
difference in which sites are connected and not in how many edges each graph
has. At the 98th percentile, 217 measured sites have no healthy correlation
edge and 83 no cancer one; all of them keep their `has_site` edge.

The running example shows what that rule does at one site. `SITE:SQSTM1-S272`
carries **3** correlation edges in the healthy graph and **37** in the cancer
graph, read from the edge file. Its other 26 edges, the pathway, `has_site` and
`phosphorylates` ones, are shared by both graphs, so at this site the entire
difference between the two graphs is 3 edges against 37. That asymmetry is
permitted by the rule: the percentile fixes the total number of correlation
edges in each graph, not the number at any one site.

The rule carries no significance test and no multiple-testing correction, as
in Experiment 1.

### 3.5.2 Pathway Cliques and Their Size Limits

A pathway row is expanded into a clique over its members that are present in
the node set. Two caps apply, 50 members for a PTMsigDB set and 100 for an
MSigDB set, and a row whose membership exceeds its cap is dropped whole and not
truncated.

The caps have a consequence that is easy to misread and is therefore recorded.
Pathway edge counts are **not monotone in the node set**. Adding one member to
a pathway that sits just under its cap pushes it over, and every edge that
pathway contributed is then lost, so a larger node set can carry fewer pathway
edges. A reader comparing two builds should not read a fall in pathway edges
as a loss of data. Section 4.12.1 reports an alternative that replaces the
cliques by pathway nodes.

### 3.5.3 Relations Not Enabled

PTMcode2 site-site co-evolution (Minguez et al., 2015) is read but is not
enabled in the builds used in this thesis. Both graphs are built from one
relation set and co-evolution lies outside it, so enabling it would add a
source to both graphs without bearing on the comparison between them. Protein
co-expression edges are not built: the healthy and cancer graphs differ by
design in their site correlations alone.

## 3.6 Identifier Handling

Two kinds of identifier work are needed. STRING names proteins by Ensembl
protein identifier, so an interaction edge cannot be attached to a graph node
without a map from `9606.ENSP...` to a gene symbol. Several sources also name the same protein by different symbols, so a decision is needed about which
symbol the graph uses.

### 3.6.1 The Identifier Map

The map used in Experiment 1 was a spreadsheet export, which was
**silently truncated at 1,048,576 lines**, exactly the row limit of the
spreadsheet application that produced it. The consequence was measured on the
Experiment 1 networks: 1,664 of 16,185 PPI proteins were unmapped, 10.3%,
costing 6,960 of 472,000 candidate interaction rows, 1.5%.

Experiment 2 replaces that file with STRING's own distribution files for
release 12.5, a protein information file with 19,699 human proteins and an
alias file with 3,889,207 rows. The alias file is used as well because the
protein information file carries no accession column, and deciding whether two
gene symbols name the same protein requires one. It supplies a UniProt
accession for 19,399 of the 19,699 proteins.

### 3.6.2 Symbol Normalization

The convention adopted is that the graph uses the gene symbol PhosphoSitePlus
uses for a protein, and where PhosphoSitePlus has no entry, the UniProt gene
name for the protein's accession. Resolution is always by accession and never
by matching symbol strings. Every accession attached to a protein is consulted
and not only the first one found, so an identifier whose accessions disagree
is reported as ambiguous instead of resolving to whichever the file happened
to list first.

CoPheeMap labels its rows with STRING gene symbols, so every one of its symbols
passes through this resolution. On the Experiment 2 build, 153 STRING symbols
are renamed, which changes the name of 147 site rows; one symbol is ambiguous
and left as it is; and three site names merge with another site of the same
name after renaming.

**No kinase and no labeled site moves.** Kinase and labeled-site node
identifiers are built from PhosphoSitePlus directly and not through the STRING
map, so a rename only ever moves a STRING or CoPheeMap symbol onto an existing
node identifier; it never moves a kinase or a labeled site off its own. All
14,596 kinase-site labels are present in the built graph.

## 3.7 What Experiment 2 Fixes

An audit of the Experiment 1 networks found three structural defects. They are
reported here because each is a finding about the Experiment 1 results, and
because the Experiment 2 construction was organized to avoid them.

**The protein node set and the edge set disagreed.** Protein nodes were drawn
only from the `ProteinExpression` sheet, 444 rows of which 95 survived the
identification filter, while `has_site` edges were emitted from the
`Phosphorylation` sheet, which covers 2,310 symbols. In total, **1,133 parent
proteins were therefore referenced by edges but never declared as nodes.** The
node table was then passed to the pathway and interaction builders as the set
of allowed proteins, so those 1,133 proteins received no pathway and no
interaction edges at all. Their median degree was 1, mean 1.6 and maximum 21,
against a median of 631 and a mean of 670.3 for the 3,195 declared proteins.
They carried `has_site` edges and nothing else, so they entered the graph as
degree-one leaves with no pathway and no interaction context, and they were the
parents of 1,859 of that graph's 13,410 sites, 13.9%.

**A missing gene symbol became a node.** A blank cell arrived as the string
`"nan"`, which passed an emptiness guard, creating a node called `PROTEIN:nan`
carrying 21 sites and roughly 26,900 correlation edges.

**Only single-site peptides were parsed.** A peptide carrying more than one
localized phosphosite was skipped entirely instead of expanded, so the sites on
it were absent from the graph. The CoPheeMap tables are site-level, one row per
site, so this defect cannot arise in Experiment 2.

Experiment 2 derives the protein node set after the site parents are known, so
every site's protein is declared before any edge is built, and its audit
finds no nan-like identifier. Table 3.9 sets the audit of the Liver FC network
beside the same audit of the Experiment 2 build.

**Table 3.9.** The Experiment 1 defects and the same checks on the Experiment
2 build.

| Check | Experiment 1, Liver FC | Experiment 2 |
|---|---|---|
| `has_site` parents missing from the node table | 1,133 | **0** |
| proteins at degree 1 or below | 1,133 of 3,195, median degree 1 | 258 of 10,078, median degree 305 |
| `PROTEIN:nan` and its sites | 1 protein, 21 sites | **0** |
| known kinase-site labels retained | 14,596 | 14,596 |
| components, embedding graph | 122 with correlation edges, 998 base only | 15 healthy, 15 cancer, 113 base only |
| largest component | 17,463 of 17,731, 98.5% | 32,348 of 32,384, 99.9% |

The component count affects the embedding. The spectral embedding of Section
4.2.3 has one null dimension per connected component, so a graph with 122
components and a graph with 15 differ in that respect.

## 3.8 The Phosphatase Source: A Correction and an Expansion

Two changes were made to the DEPOD input, both of which affect a relation of
946 edges among 5.5 million and neither of which can change any measured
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
3.3. It contains the same reversed row, so appending it unmodified would have
reinstated the error, and the correction was applied there as well. At the
level of phosphatase, substrate and site, **all 62 of its rows were already
present** in the original 938, so it contributes no new pairs.

**The expansion.** A row naming more than one dephosphosite is expanded into
one edge per site instead of being dropped, which is the same treatment the
liver multi-site peptides required. This raises `dephosphorylates` from 329
to **946**.

The corrected file names 114 distinct phosphatases and all 114 reach the node table. A count of 115 includes ERBB2, which appears as a phosphatase only in the reversed row.

## 3.9 The PhosphoSitePlus Audit

Because PhosphoSitePlus supplies the labels the classifier trains on, the way
the file is read was audited against three possible faults.

**Organism.** The file is not filtered by organism: its 23,820 rows include
mouse, rat and other species. Rows are kept when both organism fields contain
"human", which gives 14,676 rows. An exact match on the organism value gives the
same 14,676, and both parse to the same 14,596 kinase-site pairs, which equals
the number of `phosphorylates` edges in the graph. No edge would change.

**Columns.** Node identifiers are taken from the kinase gene column, the
substrate gene column and the modified-residue column. Isoform suffixes, such
as "iso6", appear only in the free-text substrate and kinase name columns, in
907 and 87 rows, and Greek-letter protein names only in the substrate name
column, in 484 rows. The gene columns the graph reads carry neither.

**Cleaning.** Removing isoform suffixes or translating Greek names would
therefore change **0 node identifiers and 0 edges**, because the graph never
reads the columns that carry them. Had the substrate name column been used
instead, 197 distinct names would have lost a suffix and 135 of them would
have merged into existing protein nodes, so reading the gene columns is what
keeps the labels clean.

## 3.10 Audit and Reproducibility

### 3.10.1 Referential Integrity

The audit that found the Experiment 1 defects was run against the Experiment 2
build. All four conditions hold.

**Table 3.10.** Referential integrity of the Experiment 2 build.

| Check | Result |
|---|---|
| edge-referenced but undeclared nodes | 0 |
| `has_site` parents missing from the node table | 0 |
| sites with no `has_site` edge | 0 |
| `PROTEIN:nan` or any nan-like identifier, in the node table or either edge endpoint column | 0 |

### 3.10.2 Component Counts

Component counts follow the embedding-graph convention of Section 3.2.4 and
cover the 32,384 nodes that carry at least one edge once `phosphorylates` is
removed. The other 139 declared nodes have no edge besides `phosphorylates`
and are outside both embedding graphs.

**Table 3.11.** Components of the Experiment 2 embedding graphs.

| Embedding graph | Edge rows | Components | Largest |
|---|---|---|---|
| shared relations only | 2,112,309 | 113 | 32,023 |
| shared plus normal correlation, the healthy graph | 3,815,465 | 15 | 32,348 |
| shared plus tumor correlation, the cancer graph | 3,815,466 | 15 | 32,348 |

The fourteen components outside the giant one are small, two to four nodes
each, with the same sizes in both graphs. The correlation edges reduce the 113
components of the shared block to 15.

**Figure 3.3.** Component sizes of the three Experiment 2 embedding graphs, largest first, on log axes, showing the giant component and the small remainder.

### 3.10.3 Reproducibility

The block-wise correlation computation of Section 3.5.1 was verified against
the pairwise implementation used before it, on the Experiment 1 workbook at
the 80th percentile: it reproduces that implementation's correlation edges
exactly, with the same ordered pairs, the same relation names, weights within
2e-11 (largest difference 1.79e-11) and identical shared-sample counts. Appendix Table A.2 gives the check and its archived output.

The build records its own provenance in a metadata file: the node set
selected, the settings in force, every relation count and the revision of the
code that produced it. The build is a function of the raw sources of Table 3.3
alone, and Appendix A lists the commands that regenerate it.

## 3.11 Summary

The Experiment 2 graphs share 32,523 nodes and 2,126,905 edges and differ only
in which samples their co-phosphorylation edges are computed from, 1,703,156
edges from 165 normal samples for the healthy graph and 1,703,157 from 165
tumor samples for the cancer graph, selected at the 98th percentile per sign
and per condition and overlapping in 13.1% of their site pairs. The 13,051
measured sites are placed on UniProt canonical positions by their sequence
windows, all 14,596 known kinase-site labels are retained and the structural defects found in Experiment 1 are absent from the build. Each graph has 15
components with a giant component of 32,348 of 32,384 nodes.

Two points in this chapter remain open. The correspondence
between the normal and tumor columns of CoPheeMap is not documented in its files, and the correlation threshold is a percentile with no significance control, which Chapter VI
returns to.
