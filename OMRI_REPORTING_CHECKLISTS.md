# OMRI — Reporting checklist drafts (finding P-04)

Locations refer to `OMRI_MANUSCRIPT_SUBMISSION_DRAFT.md`. **Status** is one of:
- **Reported:** fully reported.
- **Partial:** partly reported, with what is missing stated.
- **Author:** needs author input.
- **N/A:** not applicable, with the reason.

## Which guidelines apply, and why

| Guideline | Applies? | Reason |
|---|---|---|
| **STROBE**, cross-sectional version (von Elm 2007) | **Yes** | Observational, cross-sectional analysis of survey data. |
| **TRIPOD+AI** (Collins 2024) | **Yes, for the OMRI-Clinical model and the age × sex + index models** | They are multivariable regression models that estimate the probability of a current condition (a diagnostic, not prognostic, model), developed and then evaluated in a separate sample. TRIPOD+AI covers regression models, not only machine learning, and replaces TRIPOD 2015. |
| TRIPOD-Cluster | No | Data are not clustered by centre or study in the TRIPOD-Cluster sense; survey PSUs are handled as design features. |
| TRIPOD-SRMA, PROBAST | No | Not a systematic review or risk-of-bias appraisal. |
| Complex-survey reporting (no single formal guideline) | Followed | The draft names weights, strata, PSUs, design df, variance method and domain estimation, as recommended by NCHS analytic guidance for NHANES. |

The Participant flow diagram is Figure 1, generated from `audit/post_audit_outputs/s04_missingness/participant_flow.csv`; image at `audit/post_audit_outputs/s04_missingness/participant_flow.png`.

---

## STROBE: cross-sectional studies (22 items)

| # | Item | Location | Status |
|---|---|---|---|
| 1a | Design indicated in title or abstract | Title ("Cross-Sectional Analysis"); Abstract Methods | Reported |
| 1b | Informative, balanced abstract | Abstract | Reported |
| 2 | Scientific background and rationale | §1 | Reported |
| 3 | Objectives and hypotheses | §1 Aims | Reported (objectives; no formal hypotheses) |
| 4 | Key elements of study design early | §2.1 | Reported |
| 5 | Setting, locations, dates of recruitment and data collection | §2.2 (NHANES cycles, dates) | Partial: add NHANES field-period details from refs 20 and 22 if the journal requires |
| 6a | Eligibility criteria, sources and selection | §2.2; Figure 1 | Reported |
| 7 | Define all outcomes, exposures, predictors, confounders, effect modifiers | §2.5, §2.6–2.9; Table 1 | Reported |
| 8 | Data sources and measurement; comparability across groups | §2.4, Table 1 (cross-cycle comparability) | Reported |
| 9 | Efforts to address bias | §2.10–2.14 (frozen validation, IPW, sensitivity analyses) | Reported |
| 10 | Study size | §3.1; Figure 1 | Reported (fixed by survey; no sample-size calculation, stated in TRIPOD 10) |
| 11 | Handling of quantitative variables | §2.5–2.8 (log transforms, splines, thresholds) | Reported |
| 12a | Statistical methods, including confounding control | §2.12 | Reported |
| 12b | Subgroups and interactions | §2.12 (normal BMI), §2.14 (race and Hispanic origin), §3.3 (hip × sex) | Reported |
| 12c | Missing data | §2.13 | Reported |
| 12d | Sampling strategy (survey design) | §2.3, §2.12 | Reported |
| 12e | Sensitivity analyses | §2.14 | Reported |
| 13a | Numbers at each stage | Figure 1; §3.1 | Reported |
| 13b | Reasons for non-participation at each stage | Figure 1; §3.14 (reason codes) | Reported |
| 13c | Flow diagram | Figure 1 | Reported |
| 14a | Participant characteristics | Table 2 | Partial: add income and education if the journal expects them (available in the included-vs-excluded file) |
| 14b | Missing data for each variable | §3.14; Supplementary S6 (item missingness) | Reported (in supplement) |
| 15 | Outcome events or summary measures | Table 2 | Reported |
| 16a | Unadjusted and adjusted estimates with precision | Tables 3–10 | Reported |
| 16b | Category boundaries for categorised continuous variables | §2.5, §2.7 | Reported |
| 16c | Absolute risk translation | Table 9 (observed vs predicted) | Reported |
| 17 | Other analyses (subgroups, interactions, sensitivity) | §3.12–3.14 | Reported |
| 18 | Key results | §4.1 | Reported |
| 19 | Limitations, including bias direction and magnitude | §4.8 | Reported |
| 20 | Cautious overall interpretation | §4.2–4.6, §5 | Reported |
| 21 | Generalisability | §4.8 items 2–3 | Reported |
| 22 | Funding and role of funders | Declarations | **Author** |

---

## TRIPOD+AI (27 main items; abbreviated wording)

| # | Item | Location | Status |
|---|---|---|---|
| 1 | Title: development and/or evaluation, population, outcome | Title | Reported |
| 2 | Abstract (see TRIPOD+AI for Abstracts) | Abstract | Partial: check against the 13-item abstract checklist before submission (registration item N/A) |
| 3a | Healthcare context and rationale | §1 | Reported |
| 3b | Target population and intended purpose | §1, §5 (research tool; not diagnostic) | Reported |
| 3c | Known biases or fairness issues across groups | §1 (hip evidence), §3.13, §4.5 | Reported |
| 4 | Objectives (development and/or validation) | §1 Aims | Reported |
| 5a | Data sources, representativeness | §2.2, §2.3 | Reported |
| 5b | Dates of data collection | §2.2 | Reported |
| 6a | Setting | §2.2 (US national survey) | Reported |
| 6b | Eligibility | §2.2 | Reported |
| 6c | Treatments received | N/A, diagnostic model of current status; medication use is part of outcome definitions (§2.5) | N/A |
| 7 | Data preparation and quality checks | §2.3 (zero weights, fasting eligibility) | Reported |
| 8a | Outcome definition, timing | §2.5 | Reported |
| 8b | Outcome assessment blinded to predictors | Partial: not stated; NHANES laboratory staff were unaware of anthropometry. Add a sentence if the author agrees | Partial |
| 8c | Rationale for outcome choice (and for omitting waist) | §2.5 | Reported |
| 9a | Choice of initial predictors | §1, §2.6–2.8 | Reported |
| 9b | Predictor definition and measurement | §2.4, Table 1 | Reported |
| 9c | Predictor assessment blinded to outcome | Implicit (examination before laboratory results) | Partial |
| 10 | Sample size justification | Not reported | **Gap:** add that the sample size was fixed by NHANES and give events per parameter (1,460 events and 1,271 non-events; 11 parameters in OMRI-Clinical, about 115 outcomes in the smaller class per parameter) |
| 11 | Missing data handling | §2.13 | Reported |
| 12a | Data partitioning (development vs evaluation) | §2.10, §2.11 | Reported |
| 12b | Predictor handling (splines, transforms) | §2.6–2.8 | Reported |
| 12c | Model type, building, internal validation | §2.6–2.10 | Reported |
| 12d | Heterogeneity across clusters (survey PSUs) | §2.3, §2.12 | Reported |
| 12e | Performance measures and model comparison | §2.12 | Reported |
| 12f | Model updating | §3.9 Scenario B (not adopted) | Reported |
| 12g | Estimation of individual predictions | §2.8 | Reported |
| 13 | Class imbalance methods | N/A (none used; prevalence about 48 %) | N/A |
| 14 | Fairness approaches | §2.14 (descriptive subgroup evaluation only) | Reported |
| 15 | Model output and thresholds | §2.7–2.8, §2.12 | Reported |
| 16 | Differences between development and evaluation data | §2.4, Table 1 | Reported |
| 17 | Ethics approval | §2.16 | **Author** |
| 18a | Funding | Declarations | **Author** |
| 18b | Conflicts of interest | Declarations | **Author** |
| 18c | Protocol | None prepared; state "no protocol was registered" | **Author** |
| 18d | Registration | Not registered; state this | **Author** |
| 18e | Data availability | Declarations | Reported (NHANES public) |
| 18f | Code availability | Declarations | **Author:** confirm repository and archive |
| 19 | Patient and public involvement | Not reported | **Author:** state "none" if none |
| 20a | Participant flow | Figure 1 | Reported |
| 20b | Participant characteristics by data source | Table 2 | Reported |
| 20c | Predictor distributions in development vs evaluation | Table 2 (partial); Z_OMRI band shares §3.4 | Partial |
| 21 | Numbers of participants and outcome events | Table 2; Tables 5, 9 | Reported |
| 22 | Full model specification | §2.8 and Supplementary S1/S2 | Reported (traceable to the frozen specification) |
| 23a | Performance estimates with CIs, including key subgroups | Tables 4–10; §3.13 | Reported |
| 23b | Heterogeneity across clusters | Not applicable beyond the design-based variance | N/A |
| 24 | Model updating results | §3.9 | Reported |
| 25 | Interpretation, including fairness | §4 | Reported |
| 26 | Limitations | §4.8 | Reported |
| 27a | Handling of poor-quality or missing input data in use | Calculator rejects missing or implausible inputs (not described in the paper) | Partial: one sentence on calculator input validation optional |
| 27b | User interaction and expertise | §5 (research tool) | Reported |
| 27c | Future research | §5 | Reported |

**Gaps to close before submission:**
- TRIPOD 10: sample-size statement.
- TRIPOD 8b and 9c: blinding sentences.
- TRIPOD 17–19 and STROBE 22: author declarations, protocol, registration and patient involvement statements.
- Abstract checked against the TRIPOD+AI for Abstracts checklist.
