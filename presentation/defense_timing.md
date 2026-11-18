# Defense timing

Deck: `presentation/defense_deck.pptx` (23 main slides and 7 backup slides). Rebuild it with
`.venv312/Scripts/python -m presentation.build_defense`.

| Slide | Part | Title | Target minutes |
|---|---|---|---|
| 1 | Opening | Title | 0.5 |
| 2 | The research | Cells run on switches, and cancer rewires them | 1.25 |
| 3 | The research | Biology in one slide: machines, switches and hands | 1.75 |
| 4 | The research | The streetlight effect: we only know where we looked | 1.5 |
| 5 | Data | Our data: measuring the switches in liver tissue | 1.5 |
| 6 | Data | Our data: six sources, each with a job | 1.75 |
| 7 | Data | From raw data to what we rank | 1.25 |
| 8 | Graph | How our graph looks | 1.5 |
| 9 | Graph | Co-phosphorylation: the tissue signal in the graph | 1.25 |
| 10 | Problem | The problem: the bias carries into the predictions | 1.5 |
| 11 | Goal | Goal and research questions | 1.0 |
| 12 | Methodology | Our methodology at a glance | 1.25 |
| 13 | Methodology | Embedding: turning the network into coordinates | 1.25 |
| 14 | Methodology | Scoring a kinase at a site | 1.25 |
| 15 | Methodology | Removing the fame bias: pair-only features | 1.25 |
| 16 | Methodology | How we evaluate: hide known pairs, then find them | 1.25 |
| 17 | Methodology | Tumor vs normal: is a shift bigger than chance? | 1.5 |
| 18 | Results | Prediction performance on hidden pairs | 1.25 |
| 19 | Results | Result: 23 kinases shift beyond chance | 1.25 |
| 20 | Results | Case studies: known kinases found at their sites | 1.75 |
| 21 | Results | What did not work, and what it taught us | 1.0 |
| 22 | Closing | Limitations and future work | 1.0 |
| 23 | Closing | Contributions | 1.25 |
| **Total** | | | **30.0** |

The backup slides are for questions only:

- metric definitions;
- the null model and the candidate rule;
- the 23 candidates;
- hidden-pair results for all models and groups;
- data processing details;
- controls of both experiments;
- activity and expression.
