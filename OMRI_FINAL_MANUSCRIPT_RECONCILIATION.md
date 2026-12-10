# OMRI v1.2 — Final Manuscript Reconciliation and Scientific Consistency Audit

> **Update, 2026-12-10 — remediation R1–R3.** Three items this document leaves open were addressed afterwards; see `audit/OMRI_FINAL_REMEDIATION_REPORT.md`.
> - **Confidence intervals (L1 / "5–9 % too narrow"):** all bootstrap intervals were recomputed as design-based *t* intervals with the design df of each sample. The warning was confirmed in direction but underestimated: intervals widened by a median 11 % (df 15) and 8 % (df 25). Interval values quoted below are the superseded percentile intervals.
> - **Cholesterol-medication routing (C13):** verified against the NHANES codebooks; sensitivity analyses D1s–D4 were run. 2017–2020 also contains 281 treated adults without a reported diagnosis.
> - **Laboratory assay comparability (C8):** checked against CDC/NCHS documentation. The triglyceride method changed between cycles; the official bridging equation was applied as a sensitivity analysis. HDL-C and insulin comparability is not verifiable from the documentation.
>
> The text below is kept as the record of the earlier audit stage.

**Date:** 2026-12-09.

**Scope:**
- Bring `MANUSCRIPT_METHODS_AND_RESULTS.md` into agreement with the audited, reproducible OMRI v1.2 analysis on `main` (`6245f8a`).
- This was a manuscript task. No model, coefficient, frozen parameter, calculator or deployment was changed.
- All work is on the local branch `omri-final-manuscript-reconciliation`. Nothing has been committed, pushed or merged.

**Status labels:**

| Label | Meaning |
|---|---|
| **RESOLVED** | Fixed and verified against the source output. |
| **RESOLVED WITH LIMITATION** | Fixed, with a stated caveat. |
| **AUTHOR DECISION REQUIRED** | Needs a decision that belongs to the authors. |
| **ADDITIONAL ANALYSIS REQUIRED** | Cannot be resolved without an analysis that was not run. |
| **NOT VERIFIABLE** | Could not be checked against the available material. |

---

## 1. Files inspected

**Authoritative pipeline outputs.** Regenerated in a clean-room copy of `main` from the public NHANES files. All 56 preserved files and 4 participant-file hashes were byte-identical (`audit/check_against_preserved.py`).
- `NHANES_2021_2023_feasibility/`: cohort flow, Spearman correlations, eligibility.
- `NHANES_2021_2023_phase2/`:
  - `allometric_design_tests.csv`
  - `allometric_models_comparison.csv`
  - `bootstrap_*_stability.csv`
  - `hip_nonlinearity_and_sex_tests.csv`
  - `metabolic_*`
  - `svy_corr_*`
- `NHANES_2021_2023_phase3/`:
  - `stage3_frozen_validation_metrics.csv`
  - `stage3_external_transported_auc_differences.csv`
  - `stage3_frozen_validation_nri_idi.csv`
  - `stage3_frozen_validation_thresholds.csv`
  - `nested_cv_*.csv`
  - `omri_clinical_calibration_*.csv`
  - `omri_clinical_recalibration_*`
  - `stage2_*_normal_bmi_*.csv`
  - `stage3_omri_risk_tiers_2021.csv`
  - `stage3_composite_weights_comparison.csv`
  - `interpretation_checks.csv`
- `audit/part6_outputs/`: design, eligibility, bootstrap checks, pregnancy sensitivity.

**New outputs from this reconciliation** (`audit/manuscript_reconciliation_analyses.py`, deterministic; a second run was byte-identical):
- `audit/manuscript_outputs/pure_score_paired_auc.csv`: OMRI-Anthro vs WHtR and BMI as pure scores, all adults and normal BMI, both cycles, paired bootstrap with Holm adjustment.
- `audit/manuscript_outputs/omri_clinical_cross_endpoint.csv`: the deployed OMRI-Clinical scored against every endpoint.
- `audit/manuscript_outputs/cohort_characteristics.csv`
- `audit/manuscript_outputs/composite_weight_cosine.csv`

**Documents:**
- `MANUSCRIPT_METHODS_AND_RESULTS.md`
- `OMRI_VALIDATION_RESULTS.md`, generated from the outputs; its values matched the regenerated files.
- `OMRI_INDEPENDENT_AUDIT_REPORT.md`
- `OMRI_REPAIR_CHANGELOG.md`
- `OMRI_REPRODUCIBILITY_GUIDE.md`
- `audit/AUDIT_REPORT.md`
- `README.md`
- `index.html`, for the live-calculator wording.

**Code and specification:**
- `omri_frozen_spec.json`, including the `clinical_spline` block;
- `omri_calculator.py`;
- `phase2_survey_allometric_analysis.py`;
- `phase3_clinical_and_composite.py` (`load_nhanes_cycle`, endpoint definitions, export of the frozen spec).

**Git history:** `main` = `6245f8a` (the audited v1.2 merge); the pre-audit manuscript is `e171b52`.

**References:** 14 citations verified in PubMed (PMIDs and DOIs confirmed).

**Source hierarchy applied:**
1. pipeline outputs;
2. `OMRI_VALIDATION_RESULTS.md`, where it matches the outputs;
3. the audit report and changelog;
4. the manuscript;
5. the README.

---

## 2. Inconsistencies in the previous manuscript

| # | Previous text (commit `6245f8a`) | Problem | Status |
|---|---|---|---|
| I1 | The document had Methods, Results and Limitations only. | No title page elements, abstract, keywords, introduction, discussion, conclusion, figure legends or references. | RESOLVED: full manuscript structure written. |
| I2 | Revision note said "further numeric corrections … are **not** yet applied". | Stale. | RESOLVED: replaced by a status box listing the open decisions. |
| I3 | §2.4: "`AgeSex + OMRI` had the numerically highest AUC on all 7 clinical endpoints", followed directly by the endpoint list. | True as point estimates, but presented without the size of the margins. | RESOLVED: kept as a point-estimate statement and immediately qualified. Significant only vs BMI for full MetS and diabetes; never vs WHtR (all ≤ 0.008). |
| I4 | §2.4: "pure OMRI-Anthro outperformed all raw indices on HOMA-IR ≥ 2.5 (0.818; 0.814)". | It was numerically highest, but no difference was significant in either cycle. "Outperformed" overstates this. | RESOLVED: softened, with paired differences and Holm-adjusted p values. |
| I5 | §2.4: "unadjusted WHtR/WHR retained higher AUC on strongly age-driven conditions (Hypertension, Dysglycemia) by implicitly proxying chronological age". | (a) It under-reports the extent: WHtR beats OMRI-Anthro on **6 of 7** endpoints, not two. (b) The "age proxy" mechanism was never tested. | RESOLVED: full disclosure in Table 7; the mechanism is withdrawn as untested. |
| I6 | §2.4: "Using OMRI-Clinical … resolved this and yielded frozen temporal-validation AUCs of 0.807 (NW MetS), 0.847 (Full MetS), 0.806 (Diabetes)". | The values were correct but untraceable: no output file contained the full-MetS and diabetes values. "Resolved this" implies OMRI-Clinical fixes OMRI-Anthro's deficit against WHtR; that is not what it shows. The 0.847 equals the age × sex + WHtR full-MetS AUC. | RESOLVED: values now traced to `omri_clinical_cross_endpoint.csv`. Reported as cross-endpoint AUCs of a model calibrated only for non-waist MetS. "Resolved this" removed. |
| I7 | §2.4, normal BMI: only OMRI-Anthro and BMI AUCs reported. | Selective: WHtR, which is better than OMRI-Anthro for 3 of the 4 normal-BMI endpoints in both cycles, was omitted. | RESOLVED: Table 10 reports all three indices, both cycles, paired differences and Holm-adjusted p values. |
| I8 | §2.4: "Calibration: good on 5 endpoints". | Not defined. | RESOLVED: intercept CIs include 0 for five endpoints, and slopes are 0.88–1.03 (Table 8). |
| I9 | §1.3: "Spearman r_s = 0.818–0.932". | The range matches no single defined set of variable pairs (audit C11). | RESOLVED: the specific pairs are named (§3.2). |
| I10 | §2.2: "hip nonlinearity was nonsignificant for HDL, HOMA-IR and TG (p ≥ 0.219)". | Correct for the quadratic tests only. The spline test p values (0.447, 0.129, 0.380) and the HbA1c spline result (p = 0.0068) were omitted. | RESOLVED: both tests reported for each trait. |
| I11 | §1.2: "fasted 8.0–23.6 h (2021–2023) or 8.4–23.8 h (2017–2020)". | The source gives 8.35 h, which is ambiguous at one decimal place. | RESOLVED: exact values reported (8.00–23.63 and 8.35–23.77 h). |
| I12 | §1.4: OMRI-Clinical described as "combining f(A, S) and Z_OMRI". | Did not say that OMRI-Clinical uses its own spline basis, centred in the fasting subsample, distinct from the residual equations' basis. Did not give the age cap, the sex terms or the coefficients. | RESOLVED: §2.8 written from the code and the frozen spec. |
| I13 | No harmonisation table. | Cross-cycle differences in the BP-medication and cholesterol-medication questions, the phlebotomy weight and the triglyceride variable name were not disclosed (audit C8, C13). | RESOLVED WITH LIMITATION: Table 1 added. Assay comparability and the effect of the lipid-medication routing remain unmeasured. |
| I14 | Continuous NRI and IDI not reported in the previous draft; earlier drafts used them as evidence of superiority. | Required balanced reporting. | RESOLVED: reported as secondary (Table 9), with an explicit warning about NRI inflation. |
| I15 | Recalibration not mentioned in the manuscript. | The audited proposal existed but was not disclosed. | RESOLVED: Scenario A (primary) and Scenario B (proposal), §3.9. **The decision itself is AUTHOR DECISION REQUIRED.** |
| I16 | Under-40 O/E. | Already corrected to 1.17 (true value 1.17499) in v1.2. | Confirmed correct. |

---

## 3. Numerical reconciliation table

**Method.**
- **Table rows (Tables 4, 5, 6, 8 and 9):** every manuscript row was compared token by token with the matching row of `OMRI_VALIDATION_RESULTS.md`, which is itself generated from the output files. 378 values were checked, with 0 mismatches. A negative control with two values deliberately altered was flagged correctly.
- **Tables 7 and 10:** checked against `pure_score_paired_auc.csv`. 164 values were checked, with 0 mismatches. All p_Holm values were compared individually.
- **Other numbers:** traced individually, as listed below.

**Action labels used in the table:**
- **Retained:** the existing value is correct.
- **Corrected:** the existing value was wrong or imprecise.
- **Reworded:** the number is unchanged but its claim changed.
- **Added:** a new number from an existing or new output.
- **Withdrawn:** removed as unsupported.

### 3.1 Population, design and data quality

| Manuscript section | Existing value | Authoritative value | Action | Source |
|---|---|---|---|---|
| Cohort flow | 11,933 / 8,860 / 6,337 / 5,932 / 34 (41 among all adults) / 5,898 | Same | Retained | `NHANES_2021_2023_feasibility/cohort_flow*.csv`, `phase2/cohort_flow_corrected.csv` |
| Sex split, 2021–2023 | 3,205 F / 2,693 M | Same | Retained | `manuscript_outputs/cohort_characteristics.csv` |
| Validation cohort | 8,338 | 8,338 (4,212 F / 4,126 M) | Retained; sex split added | `cohort_characteristics.csv` |
| Weighted mean age / % women / mean BMI | — | 47.67 / 50.53 / 29.47 (2021); 47.44 / 50.99 / 29.59 (2017) | Added (Table 2) | `cohort_characteristics.csv` |
| Age top-code | 288 (4.0 %); 476 | 288 (4.036 %); 476 (3.929 %) | Retained; 2017 share added | `interpretation_checks.csv` |
| Pregnancy not released / not ascertained | 123 (1.7 %); 19 | Same | Retained | `part6_outputs/eligibility.csv` |
| Design df | 15 strata × 2 PSUs, df 15; 24 strata / 49 PSUs, df 25 | Same | Retained | `part6_outputs/design.csv` |
| SAS-zero artefact | 5.397605346934028e-79 | Same | Retained (≈ 5.4 × 10⁻⁷⁹) | `phase3::_read_xpt`, audit Part 6 |
| Phlebotomy n | HbA1c 5,619; HDL 5,358 | Same | Retained | `phase2/metabolic_*` |
| Fasting n | 2,962 raw − 216 → 2,746; TG 2,772; 2017: 3,672 / 3,687 | Same | Retained | `cohort_flow_corrected.csv`, `part6/design.csv` |
| Fasting hours | 8.0–23.6 h; 8.4–23.8 h | 8.00–23.63 h; 8.35–23.77 h | Corrected (precision) | `part6_outputs/eligibility.csv` |
| Endpoint samples, n (events) | — | Table 2 values | Added | `OMRI_VALIDATION_RESULTS.md` cohort table, `nested_cv_auc.csv`, `stage3_frozen_validation_metrics.csv` |
| Non-waist MetS weighted prevalence | — | 47.7 % (44.6–51.2); 51.2 % (48.7–53.9) | Added | `omri_clinical_calibration_metrics.csv` |
| Bootstrap SE vs Taylor SE | Within 1 % | Ratios 1.005–1.009 | Retained | `part6/bootstrap_checks.csv` |
| B per analysis | 500 / 250 split | Same | Retained | `audit/AUDIT_REPORT.md` D16 |

### 3.2 Allometry and residual architecture (§3.2 of the manuscript)

| Manuscript section | Existing value | Authoritative value | Action | Source |
|---|---|---|---|---|
| Spearman collinearity | r_s 0.818–0.932 (pairs not stated) | Weight–waist 0.881, weight–hip 0.833, waist–hip 0.818, waist–BMI 0.901, waist–WHtR 0.932 (unweighted, n = 5,898) | Reworded / corrected | `feasibility/spearman_correlations_unweighted.csv` |
| Age non-linearity and age × sex F tests | F₃,₁₃ 97.97, p 3.55e-9; 60.27, p 6.96e-8; F₄,₁₂ 56.85, p 1.06e-7 | Same | Retained | `phase2/allometric_design_tests.csv` |
| ln WC in hip equation | F₁,₁₅ 1.02, p 0.328; R² 0.91420 → 0.91423 | Same | Retained | `phase2/allometric_models_comparison.csv` |
| Exponents and CIs | 1.912 (1.726–2.098; bootstrap 1.764–2.083); −0.790; 0.665; −0.359; 0.503 | Same | Retained | `phase2/allometric_*`, `bootstrap_allometric_stability.csv` |
| R² | 0.2279 / 0.9073 / 0.9142 | Same | Retained | Same |
| Residual correlations | ≤ 0.019; −0.019; 2017: 0.012 / 0.019 / −0.002; absolute values 0.06–0.12; without W 0.898–0.952 | Same | Retained | `interpretation_checks.csv`, `phase2/svy_corr_*` |

### 3.3 Metabolic associations (Table 3)

| Manuscript section | Existing value | Authoritative value | Action | Source |
|---|---|---|---|---|
| Table 3 β, p and R² | All values | Same (TG R² 0.2238 / 0.1312 / 0.1689) | Retained | `phase2/metabolic_residual_coefficients.csv`, `metabolic_model_comparison.csv` |
| SBP comparator footnote | 0.2303 / 0.2305 / 0.2314 | Same | Retained | `stage3_external_validation_continuous.csv` |
| Bootstrap sign consistency | 100 % | 100 % for all 12 β | Retained | `phase2/bootstrap_metabolic_stability.csv` |
| Hip × sex p | 0.058–0.247 | Same | Retained | `phase2/hip_nonlinearity_and_sex_tests.csv` |
| Hip non-linearity | "p ≥ 0.219" (HDL, HOMA, TG); HbA1c p_quad 0.024 | Quadratic 0.228 / 0.219 / 0.323; spline 0.447 / 0.129 / 0.380; HbA1c quadratic 0.024, spline 0.0068 | Corrected (completed) | Same |

### 3.4 Composite weights and bands

| Manuscript section | Existing value | Authoritative value | Action | Source |
|---|---|---|---|---|
| Weights | (0.850, +0.440, −0.290) | (0.84986, 0.43975, −0.29044) | Retained; full precision added | `omri_frozen_spec.json` |
| Cosine similarity | 0.9959 | 0.99595 | Retained | `composite_weight_cosine.csv`, spec `cosine_sim_avg_vs_mets` |
| MetS log-odds unit vector | (0.814, 0.445, −0.373) | Same | Retained | `stage3_composite_weights_comparison.csv` |
| Fold weights range | — | 0.825–0.873; 0.373–0.486; −0.349 to −0.238 | Added | `nested_cv_fold_parameters.csv` |
| Band shares | 26.3 / 24.3 / 23.5 / 25.9 %; skewness 0.11; kurtosis 2.74 | Same; 2017: 24.7 / 24.3 / 24.0 / 27.0 % | Retained; 2017 added | `interpretation_checks.csv` |
| Band prevalences | All five rows | Same | Retained | `stage3_omri_risk_tiers_2021.csv` |
| OMRI-Clinical coefficients | Not reported | b₀ 0.4320; spline −0.3138, 0.8929, 2.1672, 1.7339; female −0.5000; interactions −0.0393, −0.1149, 0.4423, 0.6547; b_Z 0.9784 | Added | `omri_frozen_spec.json` → `omri_clinical_logit` |

### 3.5 Internal validation

| Manuscript section | Existing value | Authoritative value | Action | Source |
|---|---|---|---|---|
| Nested AUCs (in §2.4 / README) | 0.733–0.857 | Table 4 | Retained; full table added | `nested_cv_auc.csv` |
| Nested paired differences | — | Table 4 (OMRI > WHtR significant for 3 of 7) | Added | `nested_cv_auc_differences.csv` (t₁₅ Holm) |
| Optimism | ≤ 0.001 (composite leakage) | 0.003–0.010 overall; ≤ 0.001 from the composite (B vs C) | Retained / added | `nested_cv_auc.csv` |
| Internal calibration | — | O/E 1.000; intercept +0.001; slope 0.971 | Added | `nested_cv_calibration.csv` |
| Fold-seed sensitivity | — | Ranges ≤ 0.010; OMRI > WHtR 20 / 20 for 5 endpoints, 2 / 20 for HTN, 0 / 20 for HOMA | Added | `nested_cv_repeated_folds.csv` |

### 3.6 Temporal validation (Tables 5–6)

| Manuscript section | Existing value | Authoritative value | Action | Source |
|---|---|---|---|---|
| Frozen AUCs (Table 5) | §2.4 AUC triplets (OMRI / BMI / WHtR) | Same; CIs and age × sex added | Retained | `stage3_frozen_validation_metrics.csv` |
| "Numerically highest AUC on all 7" | Stated as the lead finding | True as point estimates only | Reworded | `stage3_frozen_validation_metrics.csv` |
| OMRI − BMI p_Holm | 0.007 (full MetS), 0.002 (diabetes); ≈ 0.09 (dyslipidemia, HTN); ≈ 0.04 under z | 0.007, 0.002, 0.091, 0.089; z: 0.045, 0.043 | Retained | `stage3_external_transported_auc_differences.csv` |
| OMRI − WHtR | ≤ 0.008, none significant | Same | Retained; table added | Same |
| Refitted (superseded) AUCs | 0.720–0.861 | Same; 0.003–0.005 above frozen | Retained as contrast only | `stage3_external_validation_auc.csv` |
| OMRI-Clinical cross-endpoint AUCs | 0.807 / 0.847 / 0.806 (untraced) | 0.807 (0.786–0.824), 0.847 (0.827–0.867), 0.806 (0.789–0.821); also 0.787, 0.786, 0.739, 0.705 | Reworded (interpretation), traced, completed | `manuscript_outputs/omri_clinical_cross_endpoint.csv` (new) |

### 3.7 OMRI-Anthro used alone (Table 7)

| Manuscript section | Existing value | Authoritative value | Action | Source |
|---|---|---|---|---|
| HOMA-IR claim | "outperformed all raw indices" (0.818; 0.814) | Numerically highest; vs WHtR +0.009 (p_Holm 0.52) and +0.005 (1.00); vs BMI +0.016 (0.43) and +0.009 (1.00) | Reworded (softened) | `pure_score_paired_auc.csv` (new) |
| WHtR vs OMRI-Anthro | "on hypertension, dysglycemia … by proxying age" | WHtR higher on 6 of 7 in both cycles. 2017: all 6 significant (−0.022 to −0.067). 2021: 5 significant (dyslipidemia −0.006, p 0.53) | Corrected; mechanism withdrawn | Same |
| BMI vs OMRI-Anthro | — | 2017: no significant gain; worse for HTN (−0.019, p_Holm < 0.001). 2021: better for full MetS (p 0.040) and dyslipidemia (p 0.005); worse for HTN (p 0.038) | Added | Same |

### 3.8 Calibration and recalibration

| Manuscript section | Existing value | Authoritative value | Action | Source |
|---|---|---|---|---|
| "Calibration good on 5 endpoints" | Undefined | Intercept CI includes 0 for 5 endpoints; slopes 0.88–1.03 | Reworded | `stage3_frozen_validation_metrics.csv` |
| MetS under-prediction by all models | Stated | Non-waist MetS intercepts 0.19–0.20; full MetS 0.15–0.16 | Retained; quantified | Same |
| OMRI-Clinical | O/E 1.067, intercept +0.19, slope 0.92 | O/E 1.067 (1.030–1.109); intercept 0.187 (0.083–0.309); slope 0.920 (0.832–1.015); Brier 0.180; scaled 0.279 | Retained; CIs added | `omri_clinical_calibration_metrics.csv` |
| Under-40 O/E | 1.17 | 1.17 (1.05–1.28) | Retained | `omri_clinical_calibration_subgroups.csv` |
| Decile shortfall | — | Deciles 2–4: predicted 13.0–32.9 % vs observed 17.5–37.5 % | Added | `omri_clinical_calibration_deciles.csv` |
| Recalibration candidates | Not reported | Scenario B table | Added | `omri_clinical_recalibration_proposal.json`, `omri_clinical_recalibration_evaluation.csv` |
| Scaled Brier ranking | — | OMRI > WHtR > BMI on all 7 endpoints | Added | `stage3_frozen_validation_metrics.csv` |
| README OMRI-Clinical CIs | AUC 0.788–0.827; O/E 1.03–1.11; slope 0.84–1.03 | 0.788–0.825; 1.030–1.109; 0.832–1.015 | Corrected in README (see note) | See note below the table |

**Note on the README CIs.**
- Two pipeline files estimate the same OMRI-Clinical quantities with separate bootstrap runs: `stage3_frozen_omri_clinical_calibration.csv` and `omri_clinical_calibration_metrics.csv`.
- The point estimates are identical, and the CI limits differ by ≤ 0.003 (Monte Carlo variation).
- The manuscript and README now both use the dedicated calibration file, `omri_clinical_calibration_metrics.csv`. The narrower interval was not chosen for being more favourable: the two intervals are equivalent.

### 3.9 Thresholds and reclassification

| Manuscript section | Existing value | Authoritative value | Action | Source |
|---|---|---|---|---|
| Threshold metrics | — | Examples in §3.10; OMRI-Anthro ≥ 75 specificity 0.76–0.93, sensitivity 0.33–0.46; WHtR ≥ 0.5 sensitivity 0.93–0.99, specificity 0.20–0.33 | Added | `stage3_frozen_validation_thresholds.csv` |
| Continuous NRI / IDI | Mentioned only as "superseded" | Table 9 (frozen, t₂₅, Holm) | Added as secondary | `stage3_frozen_validation_nri_idi.csv` |

### 3.10 Normal-BMI subgroup (Table 10)

| Manuscript section | Existing value | Authoritative value | Action | Source |
|---|---|---|---|---|
| AUCs | OMRI-Anthro 0.726 / 0.687; BMI 0.494 / 0.641; nested 0.726 | Same | Retained | `stage2_*_normal_bmi_auc.csv`, `nested_cv_normal_bmi.csv` |
| WHtR AUCs and paired tests | Omitted | Table 10 | Added (selective-reporting fix) | `pure_score_paired_auc.csv` |
| Odds ratios per SD | 4.03 / 4.08 / 3.16; 3.44 / 3.39 / 2.51; p ≤ 0.0006 | Same; dysglycemia 1.73 and 1.45 added (p 0.007) | Retained; completed | `stage2_*_normal_bmi_quartiles.csv` |
| Quartile prevalences | 2.9 → 29.6; 16.6 → 45.7; 18.0 → 49.7 | Same | Retained | Same |

### 3.11 Limitations and sensitivity analyses

| Manuscript section | Existing value | Authoritative value | Action | Source |
|---|---|---|---|---|
| Pregnancy sensitivity | ≤ 0.004 | AUC ≤ 0.0039; O/E ≤ 0.002 | Retained; O/E added | `part6/pregnancy_sensitivity.csv` |
| Composite leakage | ≤ 0.001 | 0.0007 | Retained | `nested_cv_auc.csv` |
| Calibration shortfall | ≈ 3 points, O/E 1.07, < 40 y 1.17, AUC 0.807 | Same | Retained | `omri_clinical_calibration_*` |
| Bootstrap rescaling (D11) | — | CI limits moved ≤ 0.002 | Added | `OMRI_VALIDATION_RESULTS.md` §8.3 |
| CI coverage | — | 5–9 % too narrow (design-df) | Added as limitation | `audit/AUDIT_REPORT.md` §14 |

---

## 4. Corrections made

**`MANUSCRIPT_METHODS_AND_RESULTS.md`** was rewritten as a full manuscript:
- title and status box;
- structured abstract covering all 9 requested elements;
- keywords and introduction;
- Methods §2.1–2.12, including Table 1 (harmonisation) and §2.8 (OMRI-Clinical age basis);
- Results §3.1–3.13, with Tables 2–10, the Scenario A/B recalibration and the NRI/IDI tables;
- Discussion §4.1–4.7, with 14 limitations: all 10 previous ones kept, 4 added;
- conclusion, figure legends, declarations placeholders, and verified references.

**`README.md`:**
- OMRI-Clinical CIs aligned with the manuscript's source;
- under-40 O/E and the pending recalibration decision added;
- WHtR-vs-OMRI-Anthro disclosure and the full normal-BMI picture added;
- NRI caveat added;
- manuscript description updated;
- limitations extended.

**`OMRI_REPRODUCIBILITY_GUIDE.md`:** a §5a step for the new reconciliation script.

**New files:**
- `audit/manuscript_reconciliation_analyses.py`;
- `audit/manuscript_outputs/` (4 CSVs);
- this report.

**Not changed:**
- `omri_frozen_spec.json`, `omri_calculator.py`, `assets/omri.js`, `index.html`;
- all phase scripts, tests and pipeline outputs;
- the deployment.

Running `git diff origin/main` on those paths shows no changes.

---

## 5. The six remaining items

| Item | Resolution | Status |
|---|---|---|
| **1. WHtR vs OMRI-Anthro** | Table 7 reports both cycles with paired CIs and Holm p values. WHtR has the higher AUC on 6 of 7 endpoints in both cycles. The exception is HOMA-IR ≥ 2.5, where OMRI-Anthro is numerically higher but not significantly. The "age proxy" mechanism is withdrawn and no other mechanism is proposed. Discussion §4.2 explains that a single ratio and an age/sex-standardised, size-conditional composite are different tools, and states OMRI's possible incremental value without claiming superiority. | **RESOLVED** |
| **2. Normal-BMI subgroup** | Table 10 reports derivation and temporal results separately for OMRI-Anthro, WHtR and BMI, with CIs and paired Holm tests. The HOMA-IR advantage seen in 2021–2023 did not replicate significantly in 2017–2020. WHtR is better for 3 of the 4 endpoints in both cycles. Detection of current abnormalities is distinguished from prediction (§3.12, §4.3). The odds ratios are labelled as within-cohort associations. | **RESOLVED** |
| **3. OMRI-Clinical age-spline basis** | §2.8 documents the formula, a = min(age, 80), the rejection of ages < 18, and the patsy `cr` df = 4 basis with the same knots but a centring computed in the fasting subsample. It states that this basis is distinct from the residual-equation basis, with its own frozen block. It also gives the sex main effect and the four interactions, all frozen coefficients, and the absence of a separate calibration step. It was checked against `omri_calculator.py` lines 340–344 and the spec. The residual-equation age adjustment is described separately (§2.6). | **RESOLVED** |
| **4. Recalibration** | Scenario A (frozen v1.1, primary) and Scenario B (M1 and M2 candidates, actual results only, labelled as a proposal) are in §3.9. The frozen spec is untouched. The limitations are stated: an update fitted to one cycle mis-calibrates the other; the pooled candidate is apparent-only; an age-specific pattern remains; both cycles come from the same survey. | **AUTHOR DECISION REQUIRED** |
| **5. Cross-cycle harmonisation** | Table 1 covers every variable: source, method, coding, missing-value handling, weights, differences and consequences. The lipid-medication routing (C13) is analysed for its possible effect on dyslipidemia, non-waist MetS and full MetS. The sensitivity analysis is explicitly stated as not run. | **RESOLVED WITH LIMITATION**: assay comparability is **ADDITIONAL ANALYSIS REQUIRED**; the C13 sensitivity analysis is **AUTHOR DECISION REQUIRED** |
| **6. NRI / IDI** | All estimates and CIs were verified against the output file. They are reported in full as secondary measures (Table 9), with the limitations of continuous NRI cited [Kerr 2014; Hilden & Gerds 2014]. AUC, paired differences and calibration are the primary evidence. Statistical improvement is distinguished from clinical improvement, and no decision-curve analysis was run. No valid result was deleted. | **RESOLVED** |

---

## 6. Recalibration decision status

**AUTHOR DECISION REQUIRED.**
- The manuscript and the deployed calculator keep the frozen OMRI-Clinical v1.1 as the primary model.
- Scenario B presents the candidates without recommending adoption.

**What the authors must choose.**
- The target population: pre-pandemic (2017–2020), post-pandemic (2021–2023) or pooled.
- Whether an intercept-only update is acceptable, given the age-specific pattern.

**If an update is adopted,** it should be:
- released as a separately versioned model, such as v1.2-candidate → v2.0;
- described as a model update in the manuscript;
- validated in an independent cohort.

---

## 7. Cross-cycle harmonisation findings

1. **Cholesterol medication (C13).**
   - `BPQ101D` was asked of all 8,150 adults interviewed in 2021–2023.
   - `BPQ100D` was asked only of the 2,747 adults told to take a prescription in 2017–2020 (`BPQ090D = 1`).
   - Unasked participants count as "not on medication" in both cycles.
   - In 2021–2023, 272 adults never told they had high cholesterol reported medication use.
   - The difference can raise lipid-medication prevalence in 2021–2023 relative to 2017–2020, affecting dyslipidemia, non-waist MetS and full MetS.
   - Its size is not measurable from the public files, because 2021–2023 has no `BPQ090D`. The direction of any bias in AUC is not known.
   - **Not interchangeable; sensitivity analysis not run.**
2. **Blood-pressure medication (C8).** `BPQ150` (2021–2023) and `BPQ050A`, asked only if `BPQ040A = 1` (2017–2020), are different questions with different routing. They could shift hypertension and the BP component of MetS. Not quantified.
3. **Phlebotomy weight.** `WTPH2YR` exists only in 2021–2023; the MEC weight is used in 2017–2020.
4. **Triglycerides.** The variable is named `LBXTLG` vs `LBXTR`; units are identical.
5. **Laboratory assays.** Comparability was not verified against CDC laboratory documentation. **ADDITIONAL ANALYSIS REQUIRED.**
6. **Design.** 15 × 2 PSUs (df 15) vs 24 strata / 49 PSUs (df 25). Handled by the design-df t reference.

These differences are a plausible, unquantified contributor to the MetS calibration shift, which affects every model including age × sex alone.

---

## 8. Unresolved limitations

| Limitation | Status |
|---|---|
| Validation in an independent, non-NHANES population | **ADDITIONAL ANALYSIS REQUIRED** (needs external data) |
| Prospective outcomes (incident diabetes, CVD, mortality) | **ADDITIONAL ANALYSIS REQUIRED** (needs longitudinal data) |
| OMRI-Clinical recalibration | **AUTHOR DECISION REQUIRED** |
| Lipid-medication routing sensitivity analysis | **AUTHOR DECISION REQUIRED** (it changes an outcome definition) |
| Cross-cycle laboratory assay comparability | **ADDITIONAL ANALYSIS REQUIRED** |
| Performance by race and ethnicity; decision-curve analysis; bootstrap that refits the derivation models | **ADDITIONAL ANALYSIS REQUIRED** (all feasible with current data) |
| CI for the OMRI-Clinical b_Z coefficient | **ADDITIONAL ANALYSIS REQUIRED** (not in the pipeline outputs; not reported) |
| Statistical-methods references [R1]–[R4] and the original Hip Index paper [R5] | **NOT VERIFIABLE** from the available material (outside PubMed); details must be supplied by the authors |
| Author list, affiliations, funding, competing interests, ethics protocol numbers | **AUTHOR INPUT REQUIRED** |
| Percentile CIs not design-df-adjusted (about 5–9 % narrow) | **RESOLVED WITH LIMITATION** (disclosed) |

---

## 9. Map of major results to source files

All pipeline paths are relative to the repository root after running the pipeline. Phase 3 files are in `NHANES_2021_2023_phase3/`.

| Result (manuscript location) | Source file |
|---|---|
| Cohort flow, n (§2.2, Table 2) | `NHANES_2021_2023_feasibility/`, `NHANES_2021_2023_phase2/cohort_flow_corrected.csv`, `audit/manuscript_outputs/cohort_characteristics.csv` |
| Design, eligibility, fasting hours (§2.3) | `audit/part6_outputs/design.csv`, `eligibility.csv` |
| Spearman correlations (§3.2) | `NHANES_2021_2023_feasibility/spearman_correlations_unweighted.csv` |
| Exponents, F tests (§3.2) | `NHANES_2021_2023_phase2/allometric_*.csv`, `bootstrap_allometric_stability.csv` |
| Residual correlations, band shares, Z shape (§3.2, §3.4) | `interpretation_checks.csv`, `phase2/svy_corr_*.csv` |
| Table 3 | `phase2/metabolic_residual_coefficients.csv`, `metabolic_model_comparison.csv`, `hip_nonlinearity_and_sex_tests.csv`, `bootstrap_metabolic_stability.csv` |
| Weights, cosine (§2.7, §3.4) | `omri_frozen_spec.json`, `stage3_composite_weights_comparison.csv`, `audit/manuscript_outputs/composite_weight_cosine.csv` |
| Band prevalences (§3.4) | `stage3_omri_risk_tiers_2021.csv` |
| OMRI-Clinical coefficients and basis (§2.8) | `omri_frozen_spec.json` (`omri_clinical_logit`, `clinical_spline`), `omri_calculator.py` |
| Table 4 | `nested_cv_auc.csv`, `nested_cv_auc_differences.csv`, `nested_cv_calibration.csv`, `nested_cv_repeated_folds.csv`, `nested_cv_fold_parameters.csv` |
| Table 5, Table 8 | `stage3_frozen_validation_metrics.csv` |
| Table 6 | `stage3_external_transported_auc_differences.csv` |
| Table 7, Table 10 | `audit/manuscript_outputs/pure_score_paired_auc.csv` |
| OMRI-Clinical calibration (§3.8) | `omri_clinical_calibration_metrics.csv`, `_deciles.csv`, `_subgroups.csv` |
| OMRI-Clinical cross-endpoint AUCs (§3.8) | `audit/manuscript_outputs/omri_clinical_cross_endpoint.csv` |
| Recalibration (§3.9) | `omri_clinical_recalibration_proposal.json`, `omri_clinical_recalibration_evaluation.csv` |
| Thresholds (§3.10) | `stage3_frozen_validation_thresholds.csv` |
| Table 9 | `stage3_frozen_validation_nri_idi.csv` |
| Normal-BMI odds ratios (§3.12) | `stage2_2021_normal_bmi_quartiles.csv`, `stage2_2017_normal_bmi_quartiles.csv` |
| Sensitivity analyses (§3.13) | `audit/part6_outputs/pregnancy_sensitivity.csv`, `bootstrap_checks.csv`; `OMRI_VALIDATION_RESULTS.md` §8.3 |
| Figures 1–2 | `audit/part3_outputs/.../calibration_frozen_models_2017_2020.png`, `audit/part4_outputs/.../omri_clinical_calibration.png` |

---

## 10. Validation after editing and readiness assessment

### 10.1 Checks run (Part 8)

| Check | Result |
|---|---|
| Pipeline outputs vs preserved copies (`audit/check_against_preserved.py`) | 56 / 56 identical; 4 / 4 participant-file hashes match |
| Reconciliation script rerun | 4 / 4 output files byte-identical |
| Frozen spec content (`audit/part8_verify_spec.py`) | 29 / 29 checks passed |
| Frozen parameters and code unchanged (`git diff origin/main` on spec, calculators, `assets/`, `index.html`, phase scripts, `tests/`) | No differences |
| Automated tests (`python -m unittest discover -s tests`, analysis environment) | 53 tests, OK |
| Manuscript tables vs `OMRI_VALIDATION_RESULTS.md` (Tables 4, 5, 6, 8, 9; row-matched) | 378 values, 0 mismatches; negative control flagged |
| Tables 7, 10 vs `pure_score_paired_auc.csv` | 164 values, 0 mismatches; all p_Holm checked |
| Search for outdated claims ("outperformed all", "proxy", "externally validated", "global", "future risk", "absolute risk", "not yet applied", old Spearman and fasting ranges, 1.18) | Only negated or withdrawn uses remain |
| Markdown tables | 13 manuscript and 2 README tables, all well formed |
| Consistency with the live calculator (`index.html`) | Consistent: research tool, not diagnostic; temporal validation only; quarters not cut-offs; age capped at 80; O/E 1.07 overall and 1.17 under 40; "not a forecast" |
| README vs manuscript | Aligned; one CI discrepancy corrected (§3.8 note) |

### 10.2 Final checklist

| Requirement | Status | Evidence |
|---|---|---|
| All numerical results reconciled | Done | §3 above; 542 table values machine-checked, the rest traced individually |
| Section 2.4 corrected | Done | Old §2.4 split into manuscript §3.6, §3.7, §3.8 and §3.12; I3–I8 resolved |
| WHtR comparisons disclosed | Done | Tables 4, 6, 7, 10; Abstract; §4.2; Conclusion |
| Normal-BMI subgroup corrected | Done | Table 10 (both cycles, all three indices, paired tests) |
| Age-spline basis documented | Done | §2.8, checked against the code and the spec |
| Recalibration status disclosed | Done (decision pending) | §3.9 Scenario A / B; status box; §6 above |
| NHANES harmonisation documented | Done, with limitation | Table 1; assay check and C13 sensitivity analysis outstanding |
| NRI / IDI interpretation corrected | Done | §3.11, §4.5 |
| Abstract reconciled | Done | Every abstract number appears in Tables 2–10 or the §3 text |
| Conclusion reconciled | Done | §5 answers the five required questions |
| References checked | Done, with flags | 14 verified (PMID and DOI); [R1]–[R5] flagged NOT VERIFIABLE |
| Frozen equation unchanged | Done | `git diff` empty; spec checks 29 / 29 |
| Automated tests passed | Done | 53 / 53 |

### 10.3 Author decisions still required

1. **OMRI-Clinical recalibration:** adopt or not, and which target population (§3.9).
2. **Lipid-medication routing sensitivity analysis (C13):** run it or not. It changes an outcome definition.
3. **Bibliographic details for [R1]–[R5],** or replacement with verifiable citations.
4. **Declarations:** authors, affiliations, funding, competing interests and ethics protocol numbers.
5. **Target journal:** this sets the word limits. The current draft is long, and some tables, such as Table 1 and the Scenario B table, may need to move to supplementary material.

### 10.4 Publication-readiness assessment

**Is the manuscript numerically consistent with OMRI v1.2?** Yes.
- Every number checked traces to a current pipeline output.
- No unsupported claim of superiority, independent validation or prospective prediction remains.

**Is it ready for submission?** **Not yet.** It is scientifically consistent and honest about the evidence, but the following must still be completed:
- the recalibration decision;
- the authors' decision on the C13 sensitivity analysis;
- five unverified methods references;
- the declarations.

Separately, the evidence supports only a modest claim:
- OMRI does not outperform WHtR as a stand-alone index.
- With age and sex modelled, its advantage over WHtR is negligible.
- Validation is temporal within one survey programme.

A journal will judge novelty on the residual architecture and the transparency of the validation, not on superior discrimination. Validation in at least one independent, non-NHANES cohort would substantially strengthen the paper. It is strongly recommended before submission to a clinical journal, and it is essential before any clinical use.
