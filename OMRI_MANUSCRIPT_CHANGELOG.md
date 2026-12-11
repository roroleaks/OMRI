# OMRI — Manuscript changelog: `MANUSCRIPT_METHODS_AND_RESULTS.md` → `OMRI_MANUSCRIPT_SUBMISSION_DRAFT.md`

**Scope**
- The working manuscript (`MANUSCRIPT_METHODS_AND_RESULTS.md`, merged at `dd550c0`) is **unchanged** and remains the internal record.
- The submission draft is a new file.
- No previously reported number was altered. New numbers come from the post-audit analyses, and each is traced in the "Support" column.

**"Approval" column:** **Yes** means the change implements a recommendation listed in `OMRI_AUTHOR_DECISION_REGISTER.md` and stays provisional until the author decides; **No** means editorial or a correction of fact.

| # | Original text or section | Change in submission draft | Reason | Support | Approval |
|---|---|---|---|---|---|
| 1 | Title "…Outcome-Informed Allometric Residual Composite Index (OMRI)…" | Title avoids expanding OMRI; acronym flagged | Two different expansions in use (P-05) | Final audit P-05 | **Yes (P-05)** |
| 2 | Status preamble (lines 3–13) with repository paths, commit IDs, audit codes | Removed | Internal development notes do not belong in a submission | — | No |
| 3 | Abstract: bullet lists; O/E 1.089 sentence ("Ignoring cholesterol-medication information … did not remove the under-prediction (O/E 1.089)") | Structured prose abstract. The 1.089 sentence is replaced by "removing medication information did not remove the shortfall", and the 1.089 figure is attributed in §3.14 to the re-derived D3 model | S-02: 1.089 is not a v1.1 result | `audit/remediation_outputs/cholesterol_routing/sensitivity_calibration_frozen_omri_model.csv` (D3, non-waist MetS) | **Yes (S-02)** |
| 4 | Abstract: OMRI-Clinical O/E as measured only | Adds the harmonised O/E 1.097 (1.055–1.141) and the Non-Hispanic Asian O/E 1.33 (1.18–1.50) | Like-for-like calibration figure; new subgroup finding | R3 output; `s05_race_ethnicity/subgroup_performance.csv` | **Yes (S-05)** |
| 5 | Introduction: Hip Index cited to the review [old 3]; no source for hip–risk claim | Hip Index cited to the original paper (R5, verified); hip evidence cited with supporting and contrary studies; BRI, WWI and allometric scaling added | P-02 (R5), P-03 (thin literature) | `OMRI_REFERENCE_VERIFICATION_REGISTER.csv`; literature review | **Yes (P-03)** |
| 6 | Introduction: "Reporting follows the intent of the TRIPOD statement" | STROBE and TRIPOD+AI cited; checklists provided | TRIPOD 2015 superseded; STROBE applies | `OMRI_REPORTING_CHECKLISTS.md` | No |
| 7 | §2.1–2.2: repository paths, file lists by name | Paths removed; data cited to NHANES citations [17, 18] and design documents [20–22] | Submission style; NCHS citation guidance | Register D1, D2, R4a–c | No |
| 8 | §2.2 flow ordering: 6,337 → 5,932 complete → −34 pregnant → 5,898 | Flow ordered pregnancy first: 6,337 → −41 pregnant → 6,296 eligible → −398 missing → 5,898 (same cohort); Figure 1 added | Matches the flow diagram; both orderings are consistent | `s04_missingness/participant_flow.csv` | No |
| 9 | §2.4 cholesterol routing paragraph with audit references | Condensed; same facts; audit codes removed | Readability | R2 report | No |
| 10 | Table 1 BP-medication row: "May shift … not quantified" | "Measurement-only and untreated-only sensitivity analyses" | S-03 analysis now done | `s03_bp_routing/*` | **Yes (S-03)** |
| 11 | Table 1: no race row | Race and Hispanic origin row added | S-05 | S-05 coding check | **Yes (S-05)** |
| 12 | §2.7: one sentence on outcome-informed weights | New "Circularity" paragraph (three consequences) | S-07 | Existing nested-CV result (≤ 0.001 AUC) | No (strengthened disclosure) |
| 13 | §2.8: "The pipeline outputs report no CI for b_Z" | OR 2.66 (95 % CI 2.33–3.04) | CI now computed (Taylor SE, *t*₁₅) | `s03_bp_routing/sensitivity_or_per_sd_z_omri_2021.csv`, B1 row (B1 reproduces v1.1, asserted) | No |
| 14 | No missing-data methods section | §2.13 added | S-04 | `s04_missingness/*` | **Yes (S-04)** |
| 15 | No subgroup or BP-routing methods | §2.14 lists all sensitivity analyses, all labelled exploratory | S-03, S-05 | — | **Yes (S-03, S-05)** |
| 16 | §2.11 "Earlier drafts reported percentile intervals…" | Removed | Development history, not method | — | No |
| 17 | No ethics section | §2.16 placeholder | P-01 | — | **Yes (P-01)** |
| 18 | Table 2: no race | Weighted race and Hispanic origin added | S-05 | `race_ethnicity_distribution.csv` | **Yes (S-05)** |
| 19 | §3.8 bullet "Cholesterol medication. The shortfall persisted when medication information was ignored (non-waist MetS O/E 1.09, 1.04–1.15)" | Moved to §3.14 and explicitly labelled "a model re-derived under that definition, not the deployed OMRI-Clinical v1.1" | S-02 | R2 output | **Yes (S-02)** |
| 20 | §3.8 OMRI-Clinical table (two columns) | Table 9 with a third column: TG-harmonised AUC, O/E, intercept and slope; harmonised age-group O/E added | Like-for-like calibration | `s01_calibration/scenario_A_v1_1_calibration.csv` | **Yes (S-01)** |
| 21 | §3.9 Scenario B table on **as-measured** triglycerides (M1 a = +0.187; pooled a = +0.094; applied-back O/E 0.937) | Replaced with harmonised estimates (M1 a = 0.271; pooled a = 0.136; applied-back O/E 0.912; pooled 1.046 / 0.954); age term reported (not supported) | The earlier text itself said the candidates should be re-estimated on harmonised data | `s01_calibration/scenario_BC_*.csv`; dossier | **Yes (S-01)** |
| 22 | §3.12 Table 10 (normal BMI) in main text | Moved to Supplementary Table S5 (values unchanged); NRI/IDI table becomes Table 10 | Table limit | — | No |
| 23 | No race results | §3.13 descriptive subgroup results | S-05 | `subgroup_performance.csv` | **Yes (S-05)** |
| 24 | §3.13 sensitivity analyses | §3.14: adds missing-data results (profile, bounding, IPW) and BP-medication results; keeps cholesterol, TG, HbA1c, pregnancy; the "audit D11" bootstrap-rescaling bullet and the interval-method bullet removed as development history | S-03, S-04 | `s04_missingness/*`, `s03_bp_routing/*` | **Yes (S-03, S-04)** |
| 25 | §4.2–4.4 | New §4.3 (circularity) and §4.4 (hip dimension with contrary evidence); §4.5 calibration adds transportability framing [36] and the Non-Hispanic Asian finding | S-07, P-03, S-05 | Literature review | **Yes (P-03)** |
| 26 | §4.4 "Ignoring cholesterol-medication information did not remove the shortfall (O/E 1.09)" | "Ignoring medication information did not remove it"; no 1.09 figure | S-02 | — | **Yes (S-02)** |
| 27 | §4.5 "Earlier drafts that presented NRI … have been corrected." | Removed | Development history | — | No |
| 28 | §4.6 strengths "with an independent audit trail" | "A public, reproducible pipeline" | Avoids internal audit language | — | No |
| 29 | §4.7 limitation 11 "The blood-pressure medication question … its effect … was not quantified"; limitation 13 lists race subgroups and BP routing as not performed | BP routing and race analyses moved to "performed"; missing data and subgroup limitations added (items 9, 11) | S-03, S-04, S-05 | — | **Yes** |
| 30 | §4.7 limitation 8 "O/E 1.07 … under 40 (1.17)" | Adds harmonised 1.097 and Non-Hispanic Asian under-prediction | S-01, S-05 | — | **Yes** |
| 31 | Conclusion | Adds Non-Hispanic Asian under-prediction; "diagnostic, screening or prognostic device" | S-05; C-04 consistency | — | **Yes (S-05)** |
| 32 | Figure legends with repository file paths | Paths removed; flow diagram added as Figure 1 | Submission style | — | No |
| 33 | References: 14 verified + R1–R5 "not verifiable" | 38 references, all verified (R1, R4, R5 fully; R2 without DOI; R3 page citation pending), renumbered by first citation; NHANES data citations added; TRIPOD 2015 replaced by TRIPOD+AI | P-02, P-03 | `OMRI_REFERENCE_VERIFICATION_REGISTER.csv` | **Yes (P-02)** |
| 34 | Declarations: brief placeholder | Full placeholder list (contributions, funding, interests, ethics, code, AI disclosure) | P-01 | `OMRI_AUTHOR_INFORMATION_REQUIRED.md` | **Yes (P-01)** |
| 35 | §2.15 Software: listed statsmodels | Lists numpy, pandas, scipy, patsy, pyreadstat and matplotlib; statsmodels is imported by no analysis script and is not in the lock file (the working manuscript still lists it) | Accuracy | `grep statsmodels *.py audit/**/*.py` (no hits); `requirements-analysis.lock.txt` | No |

**Not changed (deliberately)**
- Every number in Tables 3–8 and 10, the abstract discrimination results, and the normal-BMI values.
- The frozen equation, coefficients and spline description.
- All unfavourable findings: WHtR superiority alone; no significant gain over WHtR; non-replication in the normal-BMI subgroup; NRI inflation.
