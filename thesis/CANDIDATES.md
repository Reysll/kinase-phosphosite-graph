# Candidate finding: SQSTM1 T269/S272 and the kinases annotated to it

Prepared 2026-11-03 from the liver workbook, the Test 3 rank-shift runs, KSEA
and the RokaiXplorer run. Every number here is reproducible from
`thesis/analysis/` and the file that produced it is named beside it.

One phosphosite pair accounts for most of what the three tests agree on.
SQSTM1 T269 and S272 are the top two substrate sites behind the three
highest-scoring KSEA kinases out of 64, they are the 24th and 33rd most
significant of RokaiXplorer's 533 target sites, and one of the four kinases
annotated to them, CDKL5, is the only Test 3 candidate whose direction both
other tests confirm. The pair is genuinely elevated in tumour, but by about
+3 to +4 in log2 rather than the +6.4 that KSEA reports, and one of six
sample plexes supplies most of the magnitude while another moves the opposite
way.

Position 269 is a threonine in this dataset, localised at 100% confidence, and
in PhosphoSitePlus. RokaiXplorer and much of the literature write the pair
without residue letters as 269/272.

## The site in the raw data

Tumour over control for the singly phosphorylated peptide of each site, per
plex of 3 control and 3 tumour channels (`thesis/analysis/sqstm1_lead_site.py`):

| plex | F4-F6 | F10-F12 | F16-F18 | F22-F24 | F34-F36 | F46-F48 |
|---|---|---|---|---|---|---|
| T269 | 25x | 8x | 67x | 0.8x | 5x | 409x |
| S272 | 25x | 11x | 51x | 0.2x | 5x | 438x |

Four estimators of the same change, in log2:

| estimator | T269 | S272 |
|---|---|---|
| ratio of means, which KSEA uses | +6.94 | +6.38 |
| mean of per-sample log2 | +3.12 | +3.47 |
| RokaiXplorer's own estimate | +2.67 | +3.49 |
| log2(abundance) ~ condition + batch | +4.03 | +3.81 |

The batch-aware model is significant for both sites, T269 at p = 3.0e-08
(SE 0.54) and S272 at p = 1.2e-06 (SE 0.62). Dropping the F46-F48 plex leaves
+3.11 and +2.82. Dropping F22-F24 raises them to +4.92 and +5.01.

The F46-F48 control channels are neither missing nor near the detection floor.
F43, F44 and F45 read 1.36e6, 1.28e6 and 1.49e6 for T269 and 1.19e6, 1.29e6
and 1.27e6 for S272, each at the 90th to 92nd percentile of its own channel,
where those channels bottom out near 1.1e3. The asymmetry is entirely in that
plex's tumour channels, which reach 4.5e8 to 6.4e8 where no other channel in
the sheet exceeds about 1e7.

SQSTM1 is absent from the ProteinExpression sheet, 0 of its 444 rows, so
whether the site rises faster than SQSTM1 itself cannot be answered from this
dataset.

## The four kinases annotated to the pair

PhosphoSitePlus annotates T269 and S272 to CDKL5, CDK1, MAPK12 and MAPK13, and
to no other kinase.

| kinase | Test 3 rank, healthy to cancer | margin over null max | KSEA | KSEA adj p | Rokai activity | Rokai FDR | all three agree | Test 2 |
|---|---|---|---|---|---|---|---|---|
| CDKL5 | 290 to 122, gained | +29 | +5.45 | 5.2e-07 | +0.60 | 9.6e-06 | yes | not detected |
| MAPK12 | 17 to 18, lost | +1 | +5.62 | 3.4e-07 | +0.34 | 8.1e-07 | not a candidate | not detected |
| MAPK13 | 144 to 169, lost | +21 | +5.10 | 2.7e-06 | +0.25 | 3.2e-04 | no | not detected |
| CDK1 | 14 to 10, gained | +4 | +1.79 | 0.102 | +0.10 | 1.4e-02 | not a candidate | not detected |

Test 3 selects a kinase when its real rank shift beats every degree-preserving
null by at least 20 ranks in both the 150-site and the all-sites run. CDKL5 and
MAPK13 clear that bar. MAPK12 and CDK1 do not, because both already sit inside
the top 20 ranks in the healthy network and barely move.

MAPK13 is the clearest disagreement in the whole shortlist. Test 3 has it
losing predicted relevance in cancer while KSEA and RokaiXplorer both score it
up.

## What each test actually rests on

KSEA scores a kinase from the mean log2FC of its substrate sites measured here
(`thesis/analysis/test3_substrate_overlap.py`). CDKL5 has three such sites,
S272 at +6.38, T269 at +4.25 and MPLKIP S40 at +1.47. MAPK12 has the same two
plus HSF1 S303 at +1.79. MAPK13 has those three plus MEF2D S251 at +1.09.
Remove the two SQSTM1 sites and all three kinases fall below the
three-substrate threshold and stop being scoreable at all. CDK1 is the
exception, scored from 61 sites with a mean of +0.83 against a global +0.58,
so its KSEA score does not depend on this pair.

RokaiXplorer scores CDKL5 from the same three sites, and MPLKIP S40 is not
significant there either, at FDR 0.78. So for CDKL5 the two cross-references
are not independent evidence. They are two statistics over one pair of
measurements.

Test 3 is independent of both. It reads the network, not the fold changes, and
CDKL5's shift from rank 290 to 122 is a property of its position in the
healthy and cancer correlation graphs.

## Caveats

- **The two cross-references share their evidence.** For CDKL5, MAPK12 and
  MAPK13 the KSEA score and the RokaiXplorer activity both come from T269 and
  S272. Three agreeing tests here is not three independent observations.
- **The other six agreeing kinases share a different site.** BAD S118 carries
  5 of the 7 kinases that agree in all three tests and BAD S75 carries 4, so
  the agreement column across the shortlist is concentrated on two proteins.
- **One plex carries the magnitude.** Without F46-F48 the site effect is +3.11
  and +2.82 rather than +4.03 and +3.81. That plex's tumour values are about
  50 times larger than any other plex's, which is a magnitude worth checking
  against the sample records before it is relied on.
- **One plex moves the other way.** In F22-F24 the tumour values sit below
  their own controls for both sites. Whatever drives the pair up is not
  present in all six tumour samples.
- **The protein level is unknown.** SQSTM1 is not in the protein sheet, and
  p62 abundance is itself the established finding in liver cancer (Umemura et
  al., 2016), so a rise in site abundance tracking a rise in p62 is the
  obvious competing explanation and this dataset cannot exclude it.
- **None of the four kinases is detected in the liver data.** Neither sheet
  carries a row for CDKL5, MAPK12, MAPK13 or CDK1, so Test 2 removes all four
  under either filter (`thesis/analysis/test2_lookup.py`).
- **The all-sites nulls are now 20.** The sweep finished on 2026-11-04 and
  the margins above did not move: CDKL5 holds +29 and MAPK13 +21. They are
  still upper bounds, because a maximum over further draws can only rise, but
  the step from 5 draws to 20 raised the maximum for only 29 of 432 kinases
  and never by more than 3 ranks.

## Literature, checked against DOIs

Recorded in `thesis/references.md` with links. Three of the four kinases have
a primary report of direct phosphorylation at this pair: CDK1 in mitosis
(Linares et al., 2011), p38delta / MAPK13 in amino acid signalling and under
proteasomal stress (Linares et al., 2015; Zhang et al., 2018) and CDKL5 in
antiviral autophagy (Thinwa et al., 2024). Phosphorylation of the pair
inhibits p62's autophagic receptor activity (Zhang et al., 2022).

MAPK12 has no primary report isolating it as a direct kinase on these sites.
PhosphoSitePlus flags it in vivo only, where the other three carry both flags.

No source connects T269/S272 phosphorylation to liver cancer. The site
literature is mitosis, amino acid sensing, proteasomal stress and antiviral
autophagy. The liver cancer literature is about how much p62 is present, not
about this pair. A claim that the pair matters in HCC would be new.

## Suggested validation

A phospho-specific antibody against p62 T269/S272 is commercially available,
which makes the first step cheap and makes it settle two caveats at once.

1. **Immunoblot the matched tumour and normal pairs**, phospho-T269/S272
   beside total p62 and a loading control, on all six plexes with F22-F24 and
   F46-F48 included by name. Reading the two bands on the same lysate answers
   whether the site rises faster than the protein, which the proteomics cannot,
   and reading all six pairs answers whether F46-F48 is a real outlier or a
   quantification artifact. If the phospho signal tracks total p62, the
   candidate finding reduces to the known p62 abundance result.
2. **Attribute the site to a kinase in a liver line.** HepG2 or Huh7, siRNA or
   CRISPR against CDKL5, MAPK13 and CDK1 separately, reading phospho-T269/S272.
   Four annotated kinases on one pair means the proteomics cannot assign it,
   and the three with primary literature were each shown in a different
   stimulus, so which one holds in hepatocytes is open. A p38 inhibitor arm
   (doramapimod was used for this in Zhang et al., 2022) separates the p38
   contribution from the rest.
3. **Only if 1 and 2 hold**, ask whether the site has a function here, by
   comparing wild type p62 against the T269A/S272A mutant used in Linares et
   al. (2011) for growth or autophagic flux in the same line.

Step 1 is the decision point. If the site does not rise independently of total
p62, steps 2 and 3 are not worth running.

## What I am asking

1. Is this worth pursuing, given that CDKL5's agreement across three tests
   reduces to one pair of measurements and that the kinase is not detected in
   the liver data at all?
2. Is the F46-F48 plex trustworthy? Its tumour channels are about 50 times
   any other channel in the sheet for these sites. If there are sample or
   batch records for that plex, they would settle the largest caveat here.
3. MAPK13 disagrees in direction between Test 3 and the two activity methods.
   Should disagreement of that kind drop a kinase from the shortlist, or is it
   a result in its own right?
