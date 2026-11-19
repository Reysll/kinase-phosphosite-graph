# Wording review

Read-only review of the chapter sources and the text of `thesis/build/thesis.pdf` (173 pages). Nothing was edited. Page numbers are the printed numbers. `PDF n` marks a page with no printed number. Every quoted passage was matched by script against the PDF text.

The file `thesis/WRITING_RULES.md` allows software details in the reproducibility appendices, so those hits are listed separately from body text.

## Counts

| Item | Count |
|---|---:|
| Part A: true assistant or chat leakage | 0 |
| Part A: benign word matches (you, assistant, user, here is/are) | 7 |
| Part A: process or project-history wording | 24 |
| Part A: printed leftovers (TODO, ??, broken markers, HTML comments) | 0 |
| Part A: HTML comments in sources that do not print | 15 |
| Part A: wrong cross-reference target | 1 |
| Part A: unresolved cross-references | 0 |
| Part A: file paths in chapter text | 0 |
| Part A: file paths in appendices, allowed | 24 |
| Part A: voice breaks | 11 |
| Part A: name mentions reviewed, flagged | 9, 1 |
| Part B: ranked sentence hits | 59 |
| Part B: marked DO NOT APPLY | 7 |
| Part B: document-wide patterns | 4 |
| Additional: Oxford commas still present | 8 |

## Part A: assistant or process leakage

### A.1 Second person and assistant language

No reference to Claude, AI, an assistant in the chatbot sense, a prompt, a session, instructions, the user, a master run or a standing instruction was found. No use of "model" means the writer. No "I will", "I've", "I'll", "Let me", "Note:", "as requested", "per your", "as discussed" or "earlier in this conversation" was found.

| Page | Term | Sentence | Assessment |
|---|---|---|---|
| v | you | Finally, thank you to Lesley Trujillo for her constant support and patience. | Normal in acknowledgments. |
| 149 | assistant | During his graduate studies he worked as a research assistant under Dr. Marzieh Ayati | Job title. |
| 122 | user | per-user install | Software term in Table A.1. |
| 7 | here are | because several results here are significant and negligible at the same time | Adverb, not a chat opener. |
| 10 | here is | The MSigDB export used here is a curated collection | Adverb. |
| 95 | here are | Shifts here are unpaired | Adverb. |
| 107 | here is | No result here is replicated in a second cohort. | Adverb. |

### A.2 Process or project-history wording

These are the passages most likely to read as left over from drafting. They refer to earlier reports, retractions or internal labels that the thesis does not present. The suggestions are not applied.

| Page | Passage | Issue | Suggestion |
|---|---|---|---|
| 72 | The one biologically coherent finding the earlier work produced was a cluster of kinases gaining predicted relevance under the liver networks | Refers to earlier work on this project that the thesis never presents. | The one biologically coherent pattern in the Experiment 1 rankings was a cluster of kinases gaining predicted relevance under the liver networks |
| 72 | One kinase, TTK, was reported as an exception the null did not reproduce; its shift was one rank, a median of 6 to 7, which is too small to evaluate against a null, and the exception is retracted. | A retraction of a statement that does not appear in the thesis. | TTK shifts by one rank, a median of 6 to 7, which is too small to evaluate against a null, so it is not treated as an exception. |
| 77 | for the hub behavior reported earlier as a finding | Reported where? No earlier section reports it as a finding. | for the hub behavior |
| 79 | Eight claims do not survive this evidence and are not made in this thesis. | Lists claims the thesis never made, which reads like a change log. | Decide whether Section 7.1.2 stays. If it stays, say whose claims these are, for example analyses from the development of Experiment 1. |
| 70 | and the hub-monopoly tables describe a property of one seed and not of the method | The tables are not in the thesis. | and the dominance of a few kinases at the top rank is a property of one seed and not of the method |
| 97 | Every node2vec comparison in the earlier reporting of this work was a single seed | "Earlier reporting" points outside the document. | Each node2vec network comparison in Section 5.1 used a single seed. Confirm the section before applying. |
| 98 | coherent cluster identified earlier in this work | Same issue. | coherent cluster of Section 5.3 |
| 100 | And the hub kinases that dominated the top-one tables are simply the highest-degree nodes. | The top-one tables are not in the thesis. | The kinases most often ranked first are the highest-degree nodes. |
| 112 | Eight claims do not hold under the controls of Chapter V and are not made in this thesis: | The most visible case. A reader meets a list of claims nobody in the document made. | Author decision, as above. |
| 112 | Two further statements about spectral embedding do not hold here: | Same pattern. | Author decision, as above. |
| 112 | Two Experiment 2 statements are not made either: | Same pattern. | Author decision, as above. |
| 58 | with 17 of 64 cited once as the original convention | "Original" refers to an earlier analysis. | with 17 of 64 given once for the one-tailed convention |
| 109 | Experiment 1 should be read as an evaluation of the pipeline as it existed | "As it existed" implies a project history the reader has not seen. | Experiment 1 should be read as an evaluation of the unrepaired pipeline |
| 114 | so Experiment 1 evaluates the pipeline as it existed and not the method as such | Same phrase. | so Experiment 1 evaluates the unrepaired pipeline and not the method as such |
| 113 | would have detected the problem at the first reported result | Refers to the project's reporting history. | would have detected the problem in the first comparison |
| 13 | including in the source comments of the implementation used here | A code comment is cited as if it were literature. | Remove the phrase, or describe the claim without its location. |
| 7 | Every number in this thesis is traceable to the output file that produced it | Reads like a project rule, and it is not literally true: literature figures and the approximate sweep time have no output file. | See Part B, item 3. |
| 6 | at sites followed by the research group | Unexplained internal reference. The reader does not know who chose the sites or why. | at eight sites selected for study, among them |
| 88 | Eight sites followed by the research group were examined individually | Same. | Eight sites of interest were examined individually |
| 111 | at the sites the research group follows | Same. | at the eight focus sites |
| 27, 148 | held by the research group | Acceptable as provenance, but the group is never defined. | held by the laboratory of the thesis advisor, if accurate |
| 5 | On the graphs in question this shipped the square root of the degree sequence | "Shipped" is software-release language. It also appears on pages 46, 68, 76, 77, 99 and 110. | On the graphs in question this placed the square root of the degree sequence |
| ix, 60 | 4.10.1 The Strict Set and Test 2 | "Test 1" and "Test 2" are internal labels with no Test 3 in the thesis. | Name them by purpose, for example Kinase Detection Filter and RokaiXplorer Activity. |
| 64 | v1: the kinase's PhosphoSitePlus substrate sites among the measured sites | "v1" and "v2" read like file versions. They recur on pages 90 to 92 and in Figure 5.7. | Call them the curated and motif-predicted substrate sets. |

### A.3 Leftovers and markers

The PDF contains no TODO, TBD, FIXME, XXX, `??`, `[CITATION NEEDED]`, printed HTML comment, `Section ??`, `Table ?` or Word reference error. No backtick, `**`, `##` or table pipe printed as text. The only `#` characters are Python comments in the code listings of Appendix D:

- p.137: Discussed in Section 4.2.3. if self.drop_null_space: n_null = nx.number_connected_components( graph if not graph.is_dire
- p.137: Without it, k stays exactly # dimensions+1: k itself changes the answer, so the default path must # keep the original va
- p.138: ) m = motif.get(kinases, sites) # Kinase Library percentile / 100, NaN if none miss = np.isnan(m) X = np.hstack([S, K, c
- p.138: Discussed in Section 4.10.3. ra, na = real.abs(), nulls.abs() # one row per kinase, one column per null sd = na.std(axis

**Cross-references.** Every Section, Table, Figure and Appendix reference resolves to something that exists. References into Chapter VI were also checked for sense, and one points to the wrong section:

- Page 24, `chapter_03_data_and_graph_v2:114`: "Section 6.4 records that as a limitation." Section 6.4 is What the Candidates Are. The missing significance control on the correlation threshold is discussed in Section 6.5.1, so the reference should read Section 6.5.1. References to other chapters were checked for existence only.

**Print defects in appendix tables.**

- Pages 146 and 147: the narrow first column breaks the headers into `Figur e` and `Tabl e`, and entries such as `5.10 , B.2`.
- Command flags break across lines at the double hyphen: page 126 `--source`; page 147 `--k`.

**HTML comments in sources.** There are 15. The build strips them and none prints. One is a live TODO for the advisor's answer.

| Source | Comment |
|---|---|
| `chapter_01_introduction:31` | source: thesis/references.md, Annotation gap section, verified quotes |
| `chapter_02_background:50` | source: 5,872 of 6,894 trials are in the rich substrate-count category, thesis/analysis/out/null_compare.txt; baseline in thesis/analysis/out/popularity_baseline.txt |
| `chapter_03_data_and_graph_v2:253` | TODO: replace the previous sentence with the advisor's answer on whether the 165 samples per condition are 159 patients plus repeated or extra samples. |
| `chapter_05_results_v2:22` | source: thesis/analysis/out/stat_tests.txt sections 1 and 2; stat_tests_trial_level.csv; stat_tests_kinase_level.csv; t12_spearman.csv; t12_top10_overlap.csv |
| `chapter_05_results_v2:48` | source: thesis/analysis/out/seedvar_compare.txt, seedvar_compare.csv, seed_averaged.txt, seed_averaged_top1.csv, seed_averaged_medians.csv |
| `chapter_05_results_v2:65` | source: thesis/analysis/out/null_compare.txt, null_compare.csv |
| `chapter_05_results_v2:118` | source: thesis/analysis/out/site_dependence.txt, site_dependence.csv |
| `chapter_05_results_v2:141` | source: thesis/analysis/out/popularity_baseline.txt, popularity_baseline_global.csv, popularity_baseline_tests.csv, popularity_parity_stratified.csv, popularity_parity_wi |
| `chapter_05_results_v2:179` | source: thesis/analysis/out/relational_only/degree_rank.txt, degree_rank_{network}.csv, spectral_spectrum.txt, spectral_nullspace.txt, spectral_fix.txt, degree_compositio |
| `chapter_05_results_v2:224` | source: thesis/analysis/out/relational_only/embedding_geometry.txt, corr_edge_variants.txt |
| `chapter_05_results_v2:246` | source: thesis/analysis/out/negative_sampling_audit.txt, negative_sampling_audit.csv; random_negatives/randneg_compare.txt, randneg_vs_original.csv, randneg_context_effec |
| `chapter_06_discussion:13` | source: Chapter V, sections 5.2 to 5.6 |
| `chapter_06_discussion:62` | source: Chapter V, section 5.10 |
| `chapter_06_discussion:83` | source: Chapter V, section 5.6 |
| `chapter_06_discussion:134` | source: Chapter V, section 5.6.1 |

**File paths in the PDF.** None in Chapters I to VII. These appendix hits are allowed by the writing rules:

| Page | First path matched in the sentence |
|---|---|
| 123 | `thesis/analysis/out/verify_blockwise_corr.txt` |
| 123 | `thesis/analysis/out/copheemap_sample_labels.txt` |
| 125 | `thesis/analysis/out/stat_tests_provenance.csv` |
| 126 | `src_prediction` |
| 127 | `scripts/copheemap/run_overnight_v4.ps1` |
| 128 | `scripts/copheemap/after_v5.py` |
| 128 | `thesis/analysis/v5_tables.py` |
| 130 | `thesis/analysis/out/v5_candidates.csv` |
| 132 | `thesis/analysis/out/v5_focus_sites.csv` |
| 133 | `outputs_v3/paired/paired_kinases.csv` |
| 135 | `outputs_v3/diffsites/diffsites_all.csv` |
| 137 | `src_prediction/embeddings/embedding_strategy.py` |
| 137 | `src_prediction/data_prep/pair_features.py` |
| 137 | `src_prediction/engine/inference_v4.py` |
| 138 | `src_prediction/data_prep/negative_sampling.py` |
| 138 | `src_prediction/runners/run_rank_shift.py` |
| 138 | `scripts/copheemap/paired_v3.py` |
| 146 | `thesis/figures/make_figures.py` |
| 146 | `outputs_v3/graph/copheemap_edges.csv.gz` |
| 146 | `outputs/` |
| 147 | `scripts/` |
| 148 | `Kinase_Substrate_Dataset.tsv` |
| 148 | `PTMsigDB.txt` |
| 148 | `copheemap_hcc.tar.gz` |

### A.4 Voice

The dominant voice is impersonal: passive constructions and "this thesis" as subject. The PDF has no "we", "us" or "our". First person singular appears only in the Acknowledgments, which is appropriate, and the Vita is in the third person. These passages break the dominant voice:

| Page | Passage | Break |
|---|---|---|
| 1 | Call it a kinase-substrate association. | Imperative addressed to the reader. |
| 113 | Check, as well, that the solver returns as many zero eigenvalues as there are components. | Imperative. Acceptable inside a recommendation. |
| 115 | immunoblot matched tumor and normal tissue for the phosphosite | Imperative protocol wording in future work. |
| 115 | knock down CDKL5 in a liver line | Imperative protocol wording in future work. |
| 111 | Four things. | Fragment, conversational. |
| 78 | Two points about the KSEA results on the Experiment 1 workbook. | Fragment. |
| 109 | A control suite that any context-aware network comparison can be run through | Fragment, part of a three-fragment list. |
| 111 | At the kinase level, 23 candidates with small, consistent tumor shifts, from all three annotation strata. | Fragment. |
| 116 | A repaired embedding with its verification, two graphs on one shared node set | Long fragment in the closing paragraph. |
| 98 | It took a variance decomposition. | Spoken register. |
| 116 | What the project delivers is a foundation with a first result on it. | Switches from "this thesis" to "the project". |

### A.5 Names

No "previous student" remains. The committee appears only in the front matter. No mention of Dr. Ayati reads like conversation. "The research group" is covered in A.2. CoPheeMap's authors are never named.

| Page | Passage | Note | Status |
|---|---|---|---|
| PDF 3 | Chair of Committee | Committee page. Formal. | OK |
| v | I thank my advisor, Dr. Marzieh Ayati | Acknowledgments. Formal. | OK |
| v | I also thank my committee members | Acknowledgments. Formal. | OK |
| 16 | They were provided by Dr. Marzieh Ayati, who selected and preprocessed them before this work began | Provenance statement. | OK |
| 28 | The workbook was provided by Dr. Marzieh Ayati, who selected and preprocessed the data before this work began | Provenance statement. | OK |
| 107 | provided by Dr. Marzieh Ayati, who identified it as a subset of Gao et al. (2019) | Limitation statement. | OK |
| 148 | and identified by Dr. Ayati as a subset of Gao et al. (2019) | Table G.3. | OK |
| 149 | he worked as a research assistant under Dr. Marzieh Ayati | Vita. | OK |
| 28 | Experiment 2 uses the hepatocellular carcinoma release of CoPheeMap (Shi, 2024). | Names the dataset depositor only. The cited Zenodo record is titled HCC multiomics data and does not use the name CoPheeMap, so no source in the thesis says what CoPheeMap is or who built it. | FLAG |

## Part B: AI-style patterns

No humanizer `SKILL.md` was found locally, so the fallback list in your request was used. The thesis is largely free of inflated vocabulary. Its noticeable pattern is a different one: short aphorisms, "not X but Y" turns and dramatic reveal sentences, concentrated in Chapters I, IV, VI and VII.

| Checklist item | Hits |
|---|---:|
| crucial, pivotal, landscape, tapestry, delve, underscores, testament, groundbreaking | 0 |
| highlights the importance, it is worth noting, plays a key role | 0 |
| robust, comprehensive, novel, leverage, harness, seamless, nuanced | 0 |
| chatbot openers and closers (Certainly, Great question, I hope this helps) | 0 |
| hedging stacks (two hedges within one clause) | 0 |
| trailing -ing clauses (2 found, both factual, no rewrite proposed) | 2 |

### Ranked hits, most noticeable first

Rewrites keep every number, citation and qualifier. A script confirmed this for numbers and citations in all rewrites not marked DO NOT APPLY.

| # | Page | Passage | Pattern | Suggested rewrite | Status |
|---:|---|---|---|---|---|
| 1 | 43 | The methods are presented with their defects in place, because the defects are findings. | Aphoristic closer | The methods are described as they were run, including their defects, because those defects are among the results. | Safe |
| 2 | 43 | The chapter is organized around a claim it has to earn: that a measured difference between two graphs is a property of the biology those graphs encode rather than of the embedding, the features, the classifier, the sampler or the random seed. | Dramatic framing, colon reveal | The chapter is organized around one claim: that a measured difference between two graphs reflects the biology those graphs encode and not the embedding, the features, the classifier, the sampler or the random seed. | Safe |
| 3 | 7 | Every number in this thesis is traceable to the output file that produced it, and an effect size accompanies every p-value, because several results here are significant and negligible at the same time. | Sweeping self-assurance | Every measured result in this thesis is traceable to the output file that produced it, apart from the approximate sweep time in Table E.1, and an effect size accompanies every p-value, because several results here are significant and negligible at the same time. | DO NOT APPLY without your decision: narrows the claim. |
| 4 | 99 | That is the one result in this thesis that is unambiguously a contribution. | Self-evaluation | This repair is a methodological contribution of this thesis. | DO NOT APPLY without your decision: removes "the one" and "unambiguously". As written it also sits oddly beside the four contributions of Section 7.1.1. |
| 5 | 99 | A control applied after the fact is a correction; applied beforehand it is a design. | Balanced aphorism | A control can correct a result after the fact or, applied beforehand, form part of the design. | Safe |
| 6 | 98 | The lesson worth carrying is not that the controls exist but that each one overturned a result that looked sound without it. | Not X but Y, moralizing | Each control overturned a result that looked sound without it. | Safe |
| 7 | 100 | Degree is therefore an annotation-breadth statistic wearing the costume of a network property. | Ornamental metaphor | Degree here therefore measures annotation breadth, although it appears to be a network property. | Safe |
| 8 | 15 | so degree bias and annotation bias are the same bias wearing two names | Ornamental metaphor | so in such a graph degree bias and annotation bias coincide | Safe |
| 9 | 2 | The gap is not merely large; it is unevenly distributed in a way that compounds it. | Not merely X; it is Y | The gap is large, and its uneven distribution makes it worse. | Safe |
| 10 | 9 | The gap is not merely large, it is also structurally uneven. | Not merely X, also Y; comma splice | The gap is large and structurally uneven. | Safe |
| 11 | 116 | What the project delivers is a foundation with a first result on it. A repaired embedding with its verification, two graphs on one shared node set so that the comparison between them is clean, a validation framework that caught a fixed ordering twice, a pair-only model whose rankings vary by site, a short list of candidate kinases with one site-level case where independent evidence agrees, and a differential phosphosite set that depends on no model at all. | Generic closer, fragment list | The project delivers a repaired embedding with its verification, two graphs on one shared node set so that the comparison between them is clean, a validation framework that caught a fixed ordering twice, a pair-only model whose rankings vary by site, a short list of candidate kinases with one site-level case where independent evidence agrees and a differential phosphosite set that depends on no model at all. | Safe |
| 12 | 98 | and no amount of significance testing on the ranking metric would have revealed that. It took a variance decomposition. | Dramatic short sentence | and significance testing on the ranking metric could not reveal that, whereas a variance decomposition did. | Safe |
| 13 | 98 | Significance without an effect size is what that looks like, and the two were reported together precisely so it would be visible. | Rhetorical turn | This is statistical significance without a meaningful effect size, and the two were reported together to show it. | Safe |
| 14 | 111 | Four things. | Fragment opener | This work makes four contributions. | Safe |
| 15 | 109 | Three outputs stand on their own. | Portentous opener | The work has three outputs. | Safe |
| 16 | 2 | That observation has a methodological consequence which this thesis takes seriously and which the field often does not. | Uncited swipe at the field | That observation has a methodological consequence for this thesis. | DO NOT APPLY without your decision: removes the claim about the field. The alternative is to cite evidence for it. |
| 17 | 4 | They are stated in the order they must be answered, because the second is the one the first is usually mistaken for. | Riddling construction | They are stated in the order they must be answered, because an answer to RQ1 is often taken as an answer to RQ2. | Safe |
| 18 | 47 | The defect's severity is a property of the graph and not only of the code, so the same implementation can look broken on one build and nearly sound on another, which is exactly the kind of failure that survives casual testing. | Which is exactly | The defect's severity is a property of the graph and not only of the code, so the same implementation can look broken on one build and nearly sound on another, and casual testing can miss the failure. | Safe |
| 19 | 100 | The edges did their work through their count and not through their endpoints, which is exactly what the degree-preserving null was constructed to detect and did. | Which is exactly | The edges acted through their number and not through their endpoints, which the degree-preserving null was constructed to detect and did detect. | Safe |
| 20 | 47 | The two builds disagree about how bad the unrepaired code is, and the disagreement is informative rather than contradictory. | X rather than Y, informal | The unrepaired code performs worse on build A than on build B, for the reason given next. | Safe |
| 21 | 108 | Three things would overturn conclusions in this thesis, and naming them is more useful than defending against them. | Self-congratulating frame | Three conditions would overturn conclusions in this thesis. | Safe |
| 22 | 99 | The failures of Section 6.1 have one mechanical cause, and tracing it is more useful than cataloguing the failures separately. | Self-congratulating frame | The failures of Section 6.1 have one mechanical cause, traced below. | Safe |
| 23 | 108 | Each is reported with its extent and not with an assurance that it does not matter. | Not X construction | The extent of each is reported. | Safe |
| 24 | 100 | What context actually did is now clear. | Reveal sentence | The effect of context can now be stated. | Safe |
| 25 | 101 | The deeper issue sits one level further back. | Portentous transition | A further cause lies in the graph construction. | Safe |
| 26 | 101 | A site's embedding then says little more than that it is a site. | Epigram | A site's embedding then carries little site-specific information. | Safe |
| 27 | 98 | It is a narrow result, and it is what the pipeline contributes. | Epigram | This narrow result is what the pipeline contributes. | Safe |
| 28 | 98 | and that is the part of the problem the motivation in Chapter I actually cares about. | Informal emphasis | which is the part of the problem that motivates Chapter I. | Safe |
| 29 | 97 | A pipeline that produced a statistically significant, biologically plausible and internally consistent set of findings turned out to be producing them through node degree and not through the hypothesis it was built to test. | Narrative twist, triad | A pipeline that produced a statistically significant, biologically plausible and internally consistent set of findings was found to produce them through node degree and not through the hypothesis it was built to test. | Safe |
| 30 | 97 | The central result of this thesis is about method rather than about biology. | X rather than Y | The central result of this thesis concerns method and not biology. | Safe |
| 31 | 101 | This is the most actionable recommendation the thesis produces, and it is untested on held-out ranks. | Self-evaluation | This is the most directly applicable recommendation in this thesis, and it is untested on held-out ranks. | Safe |
| 32 | 3 | If two phosphosites rise and fall together across a cohort of tumors, that covariation is evidence about the machinery operating in that tissue, and it is evidence no amount of literature curation supplies. | Emphatic repetition | If two phosphosites rise and fall together across a cohort of tumors, that covariation is evidence about the machinery operating in that tissue, which literature curation does not supply. | Safe |
| 33 | 15 | Three points about the diagnostic are worth stating in advance, because this thesis is largely an account of what it returned. | Worth stating | Three points about the diagnostic matter here, because much of this thesis reports what it returned. | Safe |
| 34 | 15 | The diagnostic is cheap and decisive. | Punchy verdict | The diagnostic is inexpensive and gives a clear answer. | Safe |
| 35 | 15 | It is also not a substitute for asking what degree is. | Rhetorical negation | It does not by itself show what degree measures. | Safe |
| 36 | 15 | And a degree-preserving null is a strong control, strong enough that it removes any effect acting through connectivity whether or not that effect is biological. | Sentence-initial And, emphatic repetition | A degree-preserving null is also strong enough to remove any effect acting through connectivity, whether or not that effect is biological. | Safe |
| 37 | 67 | This is arithmetic rather than evidence, and it is why the candidate rule of Section 4.10.3 combines beating every null with a z test and does not rest on an empirical p. | X rather than Y | This limit follows from the number of draws and is not evidence, which is why the candidate rule of Section 4.10.3 combines beating every null with a z test and does not rest on an empirical p. | Safe |
| 38 | 59 | Chunking was verified identical and not assumed equivalent. | X and not Y | Chunked and unchunked scoring were compared and found identical. | Safe |
| 39 | 59 | This is expected from the construction, since the feature builder is row-wise, but it was checked because the alternative was to trust it. | Quip | This is expected from the construction, since the feature builder is row-wise, and it was also checked directly. | Safe |
| 40 | 38 | The component count matters beyond tidiness. The spectral embedding of Section 4.2.3 has one null dimension per connected component, so a graph with 122 components and a graph with 15 are not merely cosmetically different. | Not merely, informal | The component count affects the embedding. The spectral embedding of Section 4.2.3 has one null dimension per connected component, so a graph with 122 components and a graph with 15 differ in that respect. | Safe |
| 41 | 45 | Two settings differ between callers and the difference is not cosmetic. | Litotes | Two settings differ between callers, and the difference affects the results. | Safe |
| 42 | 42 | Two things in this chapter are open rather than settled. | Vague count opener | Two points in this chapter remain open. | Safe |
| 43 | 47 | Two things follow. | Vague count opener | Two conclusions follow. | Safe |
| 44 | 87 | This is a finding about the measurement and not only about the kinases. | X and not only Y | This result concerns the measurement as well as the kinases. | Safe |
| 45 | 80 | So the embedding does not move the ranks, and whatever moves them between the healthy and the cancer graph is the graph. | Sentence-initial So, epigram | The embedding therefore does not move the ranks, and the differences between the healthy and the cancer rankings come from the graphs. | Safe |
| 46 | 77 | Degree itself is pathway annotation. | Overstated epigram | Degree itself largely reflects pathway annotation. | DO NOT APPLY without your decision: adds "largely", which matches the 95.5% figure but changes the statement. |
| 47 | 116 | In Experiment 1 it did not, and the reason is known in full: | Overconfident closer | In Experiment 1 it did not, for three traced reasons: | DO NOT APPLY without your decision: removes "known in full". |
| 48 | 102 | so site specificity was not bought at the expense of the known biology | Commercial metaphor | so site specificity did not reduce the recovery of known pairs | Safe |
| 49 | 19 | The work answers both. | Generic closer | Both are addressed here. | Safe |
| 50 | 4 | and the work answers all three | Generic closer | and this thesis addresses all three | Safe |
| 51 | 5 | The validation framework that answers RQ2 is itself one of the results. | Itself | The validation framework that answers RQ2 is also a result of this thesis. | Safe |
| 52 | 68 | Three implementation facts are load-bearing in Chapter V. | Metaphor | Chapter V depends on three implementation facts. | Safe |
| 53 | 11 | which excludes exactly the understudied kinases that matter most | Emphatic | which excludes the understudied kinases | DO NOT APPLY without your decision: removes "that matter most". |
| 54 | 1 | Call it a kinase-substrate association. | Conversational imperative | This statement is called a kinase-substrate association. | Safe |
| 55 | 1 | The difficulty is that this assignment is largely unknown. | One-sentence dramatic paragraph | This assignment, however, is largely unknown. | Safe |
| 56 | 2 | dense where the literature is dense and empty where it is not | Balanced flourish | dense for well-studied proteins and sparse elsewhere | DO NOT APPLY without your decision: "empty" becomes "sparse". |
| 57 | 113 | The cost of the repair is one count of connected components and a slightly larger eigensolver request, and it is the difference between an embedding that is reproducible across seeds and one that is not. | The difference between | The repair costs one count of connected components and a slightly larger eigensolver request, and it makes the embedding reproducible across seeds. | Safe |
| 58 | 9 | For machine learning the consequence is direct. | Reveal sentence | This imbalance directly affects machine learning. | Safe |
| 59 | 13 | The reason is the null space. | Reveal sentence | The null space explains this. | Safe |

### Document-wide patterns

- Sentence-initial "And": 16 sentences, on pages 15, 18, 19, 35, 42, 47, 49, 58, 68, 78, 94, 100 (two), 107, 108 and 109. Sentence-initial "So": pages 46 and 80. This is the most frequent structural habit. Most can drop the word or join the prior sentence.
- Count-first openers ("Two things", "Three points", "Four controls"): 22 sentences. Keep those that introduce a real list and vary the rest.
- The four bold paragraph leads of Section 6.1 share one template, "The X removed the Y". The parallelism is clear but noticeable. A committee is unlikely to object, so no rewrite is proposed.
- "Shipped" for what the code placed in the embedding: pages 5, 46, 68, 76, 77, 99 and 110. Use "placed" or "retained".

## Additional finding: Oxford commas still present

The last correction pass missed these because the automated check stops at decimal points and prints only the first six hits per file. The list comes from a manual reading of its flagged sentences and the three chapters read in full, so it may not be complete for Chapters II to V. Removing the comma before the final item fixes each.

| Page | Passage |
|---|---|
| 6 | seed noise exceeds the context effect, the baseline reaches a median adjusted rank of 25.0 against the model's 74.0, and kinase identity |
| 7 | the feature design of Experiment 2 with its tumor-shift test and supporting analyses, and the alternatives tested |
| 43 | a logistic regression is trained on known kinase-substrate edges as positives and unlabeled pairs as negatives, and for a given site |
| 42 | all 14,596 known kinase-site labels are retained, and the structural defects |
| 32 | co-phosphorylation distinguished as the only difference between the two graphs, and |
| 92 | 5 under the Welch test only, whose paired fold change falls just below 1, and 1 under the paired test only |
| 116 | a defective spectral embedding promoted degree to a third of its dimensions, and the model ranked |
| 116 | with one site-level case where independent evidence agrees, and a differential phosphosite set |
