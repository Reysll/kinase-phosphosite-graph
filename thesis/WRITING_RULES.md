# Writing rules for the thesis

Read this at the start of every session, before touching any chapter. It
governs `thesis/chapters/*.md`, the abstract and the front matter, which are
the files that become `thesis/build/thesis.pdf`.

## Audience

The thesis is written for a reader, the committee and ProQuest, not for the
author and not for the build process. No notes addressed to the author, to the
build, or to a future working session appear anywhere in the PDF.

## No project history in the body

Do not record how the document came to be. Banned from chapter and
front-matter prose:

- dates of edits, "October draft", "earlier draft", "earlier documentation",
  "earlier version", "earlier project documentation"
- "instruction", "specified against", "departure from the specification",
  "as specified"
- "superseded", "retired", "first version of the script"

Describe methods and results as they are. State a design choice with its
reason, never as a departure from an instruction. If a design was tried and
dropped, say what was measured and why it was dropped.

## Debugging history is not content

The debugging history of helper scripts is not part of the thesis: resolver
bugs, a wrong Holm implementation, a gating flag, an input conversion redone,
CSV naming.

Keep only defects that are scientific findings:

- the spectral null-space defect
- the negative sampler truncation
- the popularity-baseline parity requirement
- the audit defects of the original graph builder

## No software internals in the body

No git, commit hashes, "-dirty", command-line flags, option names, file paths,
script names, worker counts, batch sizes or function names. These are allowed
only in the appendix reproducibility section and in code listings.

## Style

- plain academic prose, American English, APA 7
- no em dashes
- no Oxford comma
- "rather than" sparingly, at most a few per chapter
- do not start a paragraph with a label word such as "Reading."
- no self-evaluating phrases: "the honest version", "stated at the size they
  are", "a check rather than an assertion"

## Reference list

The reference list contains the heading and the entries. No explanatory
paragraph, no PMC numbers. DOIs only.

## Fixed facts

Test 1 was run with RokaiXplorer v1.0.0 locally in R 4.6.2, a local Shiny web
interface. Never describe it as hosted.

## Consistency

Numbers must agree across the abstract, the chapters and the appendix.

## The two experiments

Experiment 1 (the original heterogeneous network, its LOO evaluation,
stratification, KSEA and the necroptosis observation with the controls that
tested it) and Experiment 2 (the rebuilt shared-node network) are both
scientific content, not project history. Use only these two names for the
phases. Call the Experiment 1 graphs Generic, Control, Cancer and Liver FC
everywhere; do not use "context-free graph", "earlier graph", "previous
construction", "old", "superseded" or "retired".
