# OMRI — Author Decision Register

**Rule:** silence is not approval. An item changes from **PENDING** only when the author records a decision here, in writing, with a date. Until then the default in the "If no decision" column applies, and nothing in the frozen model, calculators or live application changes.

**Approval status of every item: PENDING** (as of 2026-12-11).

| ID | Decision required | Evidence | Recommendation | Alternatives | Scientific consequences | If no decision | Status |
|---|---|---|---|---|---|---|---|
| **S-01** | Keep OMRI-Clinical v1.1 as primary, or authorise a separately versioned recalibration (v1.2) | `OMRI_CLINICAL_CALIBRATION_DECISION_DOSSIER.md`. 2017–2020 O/E 1.067 as measured and 1.097 TG-harmonised; under-40 1.24 harmonised; a 2017-fitted update gives 2021–2023 O/E 0.912; the age term is not significant | **A: retain v1.1**, calibrated to 2021–2023, with limits disclosed. Do not pursue C | B: v1.2 with pooled intercept a = 0.136 on harmonised TG (or 2017-only a = 0.271); C: age term | A: honest, no new model; probabilities too low outside 2021–2023. B: implicit choice of target population, uses up the validation cohort, two versions. C: over-fits one cycle | v1.1 stays primary; manuscript uses Scenario A wording | PENDING |
| **S-02** | Approve corrected wording that O/E 1.089 belongs to the age × sex + OMRI model re-derived under the laboratory-only (D3) definition, not to deployed v1.1 | Remediation R2 outputs; submission draft §3.14 and abstract | Approve | Remove the 1.089 figure from the abstract altogether (it is already absent from the submission abstract) | Removes an ambiguity that could be read as a v1.1 result; numbers unchanged | `MANUSCRIPT_METHODS_AND_RESULTS.md` keeps the ambiguous wording (abstract line 61, §4.4); the submission draft has the corrected wording | PENDING |
| **S-03** | Include the blood-pressure-medication routing sensitivity analysis in the manuscript | `audit/OMRI_POST_AUDIT_ANALYSES.md` S-03. Routing confirmed; measurement-only O/E 1.092; no conclusion changed | Include as an exploratory sensitivity analysis (draft §2.14, §3.14, §4.8) | Report in the supplement only; omit (not recommended, as the limitation would remain unquantified) | Converts an unquantified limitation into a quantified one; the Holm-6 family must not be read as new superiority | Omitted from `MANUSCRIPT_METHODS_AND_RESULTS.md`; present in the submission draft | PENDING |
| **S-04** | Approve the missing-data approach (complete case + IPW + bounding; no imputation) | S-04 outputs. 6.3 % / 6.1 % excluded; older and sicker; IPW changes ≤ 0.002 AUC; prevalence bound ≤ 0.8 points | Approve | Multiple imputation of anthropometry (not recommended: imputed OMRI scores are not observed values); omit IPW | Discloses selection; cannot address missing-not-at-random | Submission draft includes it | PENDING |
| **S-05** | Approve race and Hispanic origin reporting (Table 2 distribution; descriptive subgroup performance, with limited groups flagged) | S-05 outputs. Non-Hispanic Asian O/E 1.33 (2017–2020) and 1.32 (2021–2023) | Approve, including the Non-Hispanic Asian under-prediction as a limitation and a calculator caveat | Distribution only; supplement only | Discloses a consistent subgroup miscalibration; no fairness or biological claims | Submission draft includes it | PENDING |
| **C-01** | Change the live calculator's calibration caveat | Caveat quotes O/E 1.07; harmonised 1.10; under-40 1.24; Non-Hispanic Asian 1.33 | Update the caveat text to give the harmonised figure and name the two subgroups (wording only; no score change) | Keep as is; remove numbers and say "may under-estimate outside 2021–2023" | Users get an accurate statement of known under-prediction | Live text unchanged | PENDING |
| **C-02** | Change input validation or withhold scores for implausible combinations (e.g., waist and hip swapped gives OMRI-Anthro 100.0 and OMRI-Clinical 94.4 % with only a warning) | Final audit C-02 | Withhold the score (show "check measurements") when waist > hip by a large margin or a residual exceeds a set z-limit; requires defining limits from the reference data | Keep warning only; a stronger visual warning | Prevents confident display of implausible results; does not change the model | Unchanged (warning only) | PENDING |
| **C-03** | Change displayed precision (OMRI-Anthro to 0.1, OMRI-Clinical to 0.1 %) | Final audit C-03. Precision exceeds what calibration supports | Display OMRI-Anthro as an integer and OMRI-Clinical to the nearest 1 % | Keep 0.1 | Avoids implied precision; no model change | Unchanged | PENDING |
| **C-04** | Harmonise terminology and disclaimers between manuscript and calculator ("current probability", "reference quarter", research-tool disclaimer, acronym) | Final audit C-04, P-05 | Adopt the submission draft's terms in the calculator after P-05 is decided | Leave as is | Consistent public message | Unchanged | PENDING |
| **P-01** | Supply author declarations | `OMRI_AUTHOR_INFORMATION_REQUIRED.md` | Supply all fields | — | Submission impossible without them | Placeholders remain | PENDING |
| **P-02** | Confirm unresolved bibliographic details and NHANES citation details | `OMRI_REFERENCE_VERIFICATION_REGISTER.csv`. R1, R4 and R5 verified; R2 (no DOI) and R3 (page citation) need confirmation; NHANES release years and access dates | Confirm the listed items | — | Accurate references | Items flagged in the draft | PENDING |
| **P-03** | Approve the literature-based framing (Introduction and Discussion; hip evidence including contrary studies; no novelty or "protective" claims) | `OMRI_LITERATURE_REVIEW_AND_GAP_ANALYSIS.md` | Approve | Expand to a systematic search (more work, stronger claim of completeness) | Strengthens the rationale without overstating novelty | Submission draft uses this framing | PENDING |
| **P-05** | Choose the definitive OMRI expansion | Title: "Outcome-Informed Allometric Residual Composite Index"; app: "Obesity–Metabolic Risk Composite Index" | "Outcome-Informed Allometric Residual Composite Index": it describes what the score is and avoids implying a validated risk scale | The app's expansion; a new expansion | Consistency across paper, app and repository | Draft title avoids the expansion | PENDING |

## Decision record (author to complete)

| ID | Decision | Date | Signed |
|---|---|---|---|
| S-01 | | | |
| S-02 | | | |
| S-03 | | | |
| S-04 | | | |
| S-05 | | | |
| C-01 | | | |
| C-02 | | | |
| C-03 | | | |
| C-04 | | | |
| P-01 | | | |
| P-02 | | | |
| P-03 | | | |
| P-05 | | | |
