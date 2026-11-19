# Defense timing

Deck: `presentation/defense_deck.pptx` (23 main slides and 8 backup slides), with its PDF
`presentation/defense_deck.pdf`. Rebuild it with `.venv312/Scripts/python -m presentation.build_defense`.

The talk is 30 minutes. Each slide's target comes from its speaker notes at about 108 words a
minute, which leaves room for pauses and pointing at figures; read at a steady 120 words a minute
the notes take about 27 minutes, so the main deck fits without moving a slide to backup.

| Slide | Part | Title | Notes words | Target minutes |
|---|---|---|---:|---:|
| 1 | Opening | Title | 83 | 0.5 |
| 2 | The research | Phosphorylation controls proteins, and cancer changes it | 116 | 1 |
| 3 | The research | Biology in one slide: proteins, phosphosites and kinases | 127 | 1.25 |
| 4 | The research | The streetlight effect: we only know where we looked | 151 | 1.5 |
| 5 | Data | Our data: measuring phosphorylation in liver tissue | 153 | 1.5 |
| 6 | Data | Our data: six sources, each with a job | 182 | 1.75 |
| 7 | Data | From raw data to what we rank | 130 | 1.25 |
| 8 | Graph | How our graph looks | 137 | 1.25 |
| 9 | Graph | Co-phosphorylation: the tissue signal in the graph | 148 | 1.25 |
| 10 | Problem | The problem: the bias carries into the predictions | 163 | 1.5 |
| 11 | Goal | Goal and research questions | 89 | 0.75 |
| 12 | Methodology | Our methodology at a glance | 119 | 1 |
| 13 | Methodology | Embedding: turning the network into coordinates | 128 | 1.25 |
| 14 | Methodology | Scoring a kinase at a site | 155 | 1.5 |
| 15 | Methodology | Removing the fame bias: pair-only features | 136 | 1.25 |
| 16 | Methodology | How we evaluate: hide known pairs, then find them | 163 | 1.5 |
| 17 | Methodology | Tumor vs normal: is a shift bigger than chance? | 176 | 1.75 |
| 18 | Results | Prediction performance on hidden pairs | 157 | 1.5 |
| 19 | Results | Result: 23 kinases shift beyond chance | 138 | 1.25 |
| 20 | Results | Case studies: known kinases found at their sites | 185 | 1.75 |
| 21 | Results | What did not work, and what it taught us | 134 | 1.25 |
| 22 | Closing | Limitations and future work | 140 | 1.25 |
| 23 | Closing | Contributions | 125 | 1.25 |
| **Total** | | | **3,235** | **30** |

No slide needs to move. If rehearsal runs long, slide 21 (what did not work) is the best one to move
to backup: its Residual2Vec point is also in the slide 22 notes, the details are in Q&A question 10
and it frees about 1.25 minutes.

The backup slides are for questions only:

- metric definitions;
- the null model and the candidate rule;
- the 23 candidates;
- hidden-pair results for all models and groups;
- data processing details;
- controls of both experiments;
- activity and expression;
- related work: CoPheeMap and CoPheeKSA.

Likely committee questions and their answers are in `presentation/defense_QA.md`.
