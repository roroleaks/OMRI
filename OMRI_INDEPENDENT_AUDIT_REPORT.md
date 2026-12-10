# OMRI — Independent Audit Report

> **Update, 2026-12-10 — remediation R1–R3.** Three items this document leaves open were addressed afterwards; see `audit/OMRI_FINAL_REMEDIATION_REPORT.md`.
> - **Confidence intervals (L1 / "5–9 % too narrow"):** all bootstrap intervals were recomputed as design-based *t* intervals with the design df of each sample. The warning was confirmed in direction but underestimated: intervals widened by a median 11 % (df 15) and 8 % (df 25). Interval values quoted below are the superseded percentile intervals.
> - **Cholesterol-medication routing (C13):** verified against the NHANES codebooks; sensitivity analyses D1s–D4 were run. 2017–2020 also contains 281 treated adults without a reported diagnosis.
> - **Laboratory assay comparability (C8):** checked against CDC/NCHS documentation. The triglyceride method changed between cycles; the official bridging equation was applied as a sensitivity analysis. HDL-C and insulin comparability is not verifiable from the documentation.
>
> The text below is kept as the record of the earlier audit stage.

**Project:** Obesity–Metabolic Risk Composite Index (OMRI)
**Repository audited:** `roroleaks/OMRI`, commit `e171b52` (branch `main`), with the deployed calculator at https://omri-five.vercel.app
**Audit date:** 2026-12-09
**Companion documents:**
- [`OMRI_REPAIR_CHANGELOG.md`](OMRI_REPAIR_CHANGELOG.md): every modification.
- [`OMRI_VALIDATION_RESULTS.md`](OMRI_VALIDATION_RESULTS.md): every validation number, generated from the output files.
- [`OMRI_REPRODUCIBILITY_GUIDE.md`](OMRI_REPRODUCIBILITY_GUIDE.md): exact commands.
- [`audit/AUDIT_REPORT.md`](audit/AUDIT_REPORT.md): the working log of all eight audit parts, with full evidence tables.

**Ground rules followed.**
- The OMRI equation, coefficients, frozen parameters and reference distributions were **not** changed. `tests/test_calculator_reference.py::TestRegressionFrozenParameters` hashes every frozen block of `omri_frozen_spec.json` and the hashes are identical to `e171b52`.
- Every number in this report comes from an analysis that was actually executed on the public CDC NHANES files.
- The raw NHANES files were available (24 XPT files, SHA-256 verified). No result was estimated, imputed or simulated.
- Original outputs were preserved before any analytical code changed (`audit/baseline_outputs/`).

---

## 1. Executive summary

The OMRI pipeline reproduces every headline number of the original manuscript draft when run unmodified. The audit found **no CRITICAL defect**: no error invalidates the existing evidence that OMRI discriminates the cardiometabolic endpoints (AUC 0.72–0.86). It did find two **HIGH** defects, five **HIGH** or **MODERATE** problems with claims, and several software and reproducibility defects. All were repaired without touching the frozen equation.

**The most important findings:**

1. **The deployed OMRI-Clinical probability was computed incorrectly (HIGH, D1).** Both calculators evaluated the clinical logit on the wrong age-spline basis. Displayed probabilities differed from the fitted model by up to **3.77 percentage points**. Fixed; Python and JavaScript now agree with the pipeline to ≤ 1e-10.
2. **The "external validation" was not frozen-model validation (HIGH, D2).** Every Age × Sex + index logistic model was refitted inside 2017–2020, and in-sample AUCs were reported as external. Fixed: the 2021–2023 models are now applied unchanged. The frozen AUCs are 0.003–0.005 lower; every ranking is unchanged.
3. **OMRI-Clinical under-predicts in the validation cycle (HIGH, concern C3).** O/E is 1.067 (95 % CI 1.030–1.109), and calibration-in-the-large is +0.187. Adults aged 18–39 show O/E 1.17. All models, including Age × Sex alone, share the metabolic-syndrome intercept shift, which points to a difference between survey cycles. A recalibration was evaluated as a separately versioned proposal and **not applied**.
4. **Superiority claims are not supported against WHtR (HIGH, concern C2).**
   - In frozen temporal validation, OMRI beats BMI after Holm correction and design-df *t* tests only for full MetS (+0.018, p_Holm 0.007) and diabetes (+0.019, p_Holm 0.002).
   - **No advantage over WHtR survives** (largest +0.008).
   - Used alone, OMRI-Anthro is outperformed by WHtR on 6 of 7 endpoints.
5. **The cross-validation was neither PSU-grouped nor nested (MODERATE, D9 and D10).**
   - The original "PSU-grouped" folds put every PSU in every fold.
   - The composite was derived on the full sample before evaluation.
   - After repair (whole-PSU, stratum-aware folds and full nesting), the optimism of the apparent AUCs is 0.003–0.010, and leakage from composite derivation is ≤ 0.0007. The apparent results were therefore only slightly optimistic, but the methods description was wrong.
6. **Bootstrap inference had two flaws (MODERATE, D11 and D12).**
   - The Rao-Wu weight rescaling was missing.
   - Tests used N(0, 1) instead of *t* with the design df (15 and 25).
   - The df correction **changes two published conclusions**: OMRI vs BMI for dyslipidemia and hypertension in 2017–2020 is no longer significant.
7. **The calculators scored impossible inputs (MODERATE, D13).** For example, height entered in metres gave OMRI-Anthro 100. Python scored 19 of 63 invalid reference inputs and JavaScript 15. Both now refuse all 63 with identical error codes.
8. **The terminology overstated the evidence (MODERATE).** The manuscript, README and calculator now use these terms:
   - "outcome-informed anthropometric composite";
   - "near-orthogonal / low residual linear correlation" (two of the three residual correlations are zero *by construction*);
   - "temporal validation in an earlier NHANES cycle";
   - "reference-quarter bands, not clinical thresholds";
   - the 80-year age top-code;
   - "current probability, not a forecast".

**Publication readiness (§12):** **not yet ready for submission.** The code is now reproducible and its results are defensible. Most claim corrections (superiority, calibration, terminology) are already in the manuscript draft. Six items remain (§12.3), and validation in an independent population is still missing.

---

## 2. Repository architecture

```
OMRI/
├── nhanes_2021_2023_feasibility_audit.py   Phase 1: cohort flow, eligibility counts (2021–2023)
├── phase2_survey_allometric_analysis.py    Phase 2: allometric residual models, metabolic associations, PSU bootstrap
├── phase3_clinical_and_composite.py        Phase 3: both cycles; composite derivation, Stage 1 CV, Stage 2 normal-BMI,
│                                           Stage 3 temporal validation, calibration, nested CV, frozen-spec export
├── omri_cv.py                              PSU-grouped, stratum-aware fold assignment (new, stdlib only)
├── download_nhanes.py                      Fetches and checksums the 24 CDC XPT files (new)
├── omri_frozen_spec.json                   Frozen specification (equations, splines, weights, clinical logit)
├── omri_calculator.py                      Reference Python calculator + CLI (v1.2.0)
├── index.html, assets/omri.js              Browser calculator (same engine in JavaScript, v1.2.0)
├── MANUSCRIPT_METHODS_AND_RESULTS.md       Manuscript draft (methods + results)
├── requirements-analysis.txt / .lock.txt   Analysis dependencies (direct / exact environment)
├── tests/                                  53 automated tests + fixtures
└── audit/                                  Audit scripts, preserved original/repaired outputs, evidence per part
```

**Data flow.**
1. **Inputs:** 24 CDC XPT files, read with `pyreadstat` (latin1).
2. **Cohort and endpoints:** `load_nhanes_cycle` builds both cohorts and their outcome definitions.
3. **Residual model:** `fit_and_freeze_allometry` fits three sequential log-log residual equations on 2021–2023, each with a natural-spline age × sex block (`cr(age, df=4)`, knots 18/33.5/49/64.5/80).
4. **Composite:** `derive_and_calibrate_omri` standardises the residuals and derives the unit-norm composite weights (0.8499, 0.4398, −0.2904). The weights are the mean standardised slopes of five metabolic outcomes. Z-OMRI is then standardised, and **OMRI-Anthro = 100·Φ(Z-OMRI)**.
5. **OMRI-Clinical:** a survey-weighted logistic model, Age × Sex (its own spline basis) + Z-OMRI, for non-waist MetS.
6. **Freezing:** `export_frozen_spec_json` writes everything to the spec.
7. **Validation:** internal (`run_nested_psu_cv`), temporal (`run_stage3_frozen_temporal_validation`) and calibration (`run_omri_clinical_calibration_audit`).
8. **Calculators:** both read the frozen constants (Python embeds them, JavaScript embeds them, and tests check both against the JSON).

**Survey design.**
- 2021–2023: 15 strata, 30 PSUs, design df 15.
- 2017–2020: 24 strata, 49 PSUs, design df 25.
- Weights: `WTMEC2YR`/`WTMECPRP` (examination), `WTPH2YR`/`WTMECPRP` (phlebotomy) and `WTSAF2YR`/`WTSAFPRP` (fasting).

---

## 3. Risk classification

| Level | Definition used in this audit |
|---|---|
| **CRITICAL** | Invalidates the main scientific conclusion or makes the deployed tool unsafe for any use. |
| **HIGH** | A user-facing output is wrong, or a headline claim is not supported by the method actually used. |
| **MODERATE** | A methodological or software defect that changes inference, a method description, or robustness, without overturning the main conclusion. |
| **LOW** | A defect with a negligible numerical effect, or a documentation or reproducibility defect with a simple fix. |
| **INFORMATIONAL** | Correct behaviour that was verified, or a limitation to disclose. |

**Count of findings:**

| Level | Confirmed defects (D) | Concerns (C) and other findings | Total |
|---|---|---|---|
| CRITICAL | 0 | 0 | 0 |
| HIGH | 2 (D1, D2) | 3 (C2, C3, T1) | 5 |
| MODERATE | 8 (D3, D9, D10, D12, D13, D15, D18, D11) | 7 (C1, C4, C5, C7, C8, C10, C13) | 15 |
| LOW | 8 (D4–D8, D14, D16, D17) | 4 (C6, C9, C11, P1) | 12 |
| INFORMATIONAL | — | V1–V8 (verified correct), C12, L1, A1 | 11 |

D11 is classified MODERATE: its numerical effect was small, but it is a structural defect in every bootstrap.

---

## 4. Confirmed defects

Each finding lists the original location at `e171b52` and the repaired location. Line numbers refer to the current working tree unless marked "orig".

### D1 — OMRI-Clinical evaluated on the wrong age-spline basis · **HIGH**
- **Where:**
  - `omri_calculator.py::compute_omri` (orig. line 196: `sp = _eval_age_spline(age_eval)` reused for the clinical logit);
  - `assets/omri.js` engine `compute` (orig. `SPLINE_SEGMENTS` used for both);
  - the source model in `phase3_clinical_and_composite.py::export_calibration_spec`.
- **Problem:** the clinical logit was fitted on a patsy `cr()` basis built on the fasting subsample, whose centring constraint differs from the allometry basis. Both calculators fed the clinical coefficients the allometry basis. Displayed OMRI-Clinical was off by up to **3.77 points**.
- **Repair:**
  - The exact basis was exported to the spec as `clinical_spline` (`spline_segments_from_design`).
  - The calculators now use `CLINICAL_SPLINE_SEGMENTS` (`omri_calculator.py:153`, `:342`; `assets/omri.js:46`, `:287`).
  - No coefficient changed.
- **Tests:** `test_omri.TestFrozenSpec.test_clinical_spline_segments`, `TestPipelineReference`, `TestBrowserParity`, and `test_calculator_reference.TestPythonAgainstPipeline`. They were mutation-checked: they fail if the bug is re-introduced.

### D2 — Temporal "external" validation refitted every logistic model in the validation cohort · **HIGH**
- **Where:** `phase3_clinical_and_composite.py::run_stage3_external_validation` (orig. line 752, comment *"apply 2021 logit coefficients too!"*; the code called `svy_logit` on 2017–2020 rows).
- **Problem:** in-sample refitted AUCs and NRI/IDI were reported as external validation. The deployed OMRI-Clinical model was never validated.
- **Repair:**
  - New `run_stage3_frozen_temporal_validation` and `run_stage3_transported_validation` apply the 2021–2023 patsy `design_info` and coefficients unchanged (`_predict_logit`).
  - Refit rows are retained, labelled *"REFIT in validation cohort [contrast only, NOT frozen validation]"*.
- **Effect:** frozen AUCs are 0.003–0.005 lower than the refits, and the ranking is unchanged.
- **Tests:** `test_frozen_validation.TestFrozenTemporalValidation`:
  - `test_no_model_is_fitted_on_validation_rows`;
  - `test_frozen_models_ignore_validation_outcomes`;
  - a mutation check.

### D3 — Frozen specification not regenerable · **MODERATE**
- **Where:** absent from the repository at `e171b52`. No code wrote `omri_frozen_spec.json`.
- **Repair:** `phase3_clinical_and_composite.py::export_frozen_spec_json` (line 1768) regenerates the spec and writes `spec_regeneration_check.csv`. `audit/part8_verify_spec.py --generated` compares all 224 values: max |Δ| 8.7e-11.

### D4 — Phase 1 read XPT with `pandas.read_sas` (SAS zero → 5.4e-79) · **LOW**
- **Where:** `nhanes_2021_2023_feasibility_audit.py::read_xpt` (orig. line 25).
- **Effect:** 216 zero-weight fasting records were counted as HOMA-eligible (2,962 instead of 2,746). Phase 1 counts only.
- **Repair:** `pyreadstat.read_xport(..., encoding='latin1')` (line 29). `phase3::_read_xpt` (line 244) now refuses any weight in (0, 1e-10).
- **Test:** `test_survey_design.test_read_xpt_refuses_sas_zero_artefacts`.

### D5 — Stage 2 quartiles described as "weighted" · **LOW**
- **Where:** `phase3::run_stage2_normal_bmi` (comment).
- **Repair:** the comment was corrected and a `quartile_basis` column added (line 777). The method is unchanged.

### D6 — Zero-phlebotomy-weight records in the dysglycemia and diabetes endpoints · **LOW**
- **Where:** `phase3::load_nhanes_cycle`, endpoint construction (lines 356 and 376–377).
- **Effect:** 35 participants with `WT_PHLEB == 0` inflated *n* and event counts (5,656 → 5,621). Weighted AUCs moved ≤ 2.4e-6.
- **Repair:** these endpoints now require `WT_PHLEB > 0`.

### D7 — Phase 2 flow label claimed an unapplied `WTMEC2YR > 0` filter · **LOW**
- **Where:** `phase2_survey_allometric_analysis.py::load_clean_cohort` (line 71 now applies it; label at line 110).
- **Effect:** none (*n* = 5,898).

### D8 — Merges not checked for duplicate SEQN · **LOW**
- **Where:** `phase3::load_nhanes_cycle` (lines 277–284 and the 2017 equivalents).
- **Repair:** `validate="one_to_one"` was added to all 18 merges. No duplicates were found.

### D9 — "5-fold PSU-grouped" cross-validation was not PSU-grouped · **MODERATE**
- **Where:** `phase3::run_stage1` (orig. lines 445–452: `fold_ids[i] = k % 5` within each PSU).
- **Problem:** every PSU was dealt across all 5 folds. On the real data, all 30 of 30 PSUs appeared in training and test in every fold.
- **Repair:**
  - `omri_cv.py::make_psu_grouped_folds` assigns whole PSUs, stratum by stratum, to distinct, least-loaded folds.
  - `check_psu_grouping` asserts the grouping on every run.
  - `training_weight_factors` rescales training weights to n_h / n_h,train.
  - The wrappers are `phase3::assign_psu_grouped_folds` and `fold_weight_factors` (lines 483–504).
- **Effect:** Stage 1 OOF AUCs moved −0.012 to +0.002, and the rankings are unchanged.
- **Compromises (documented):**
  - Six strata keep one training PSU, so training-fold SEs are not interpretable.
  - Performance is computed on pooled OOF predictions.
  - Sensitivity to the fold assignment was measured over 20 seeds.
- **Tests:** `tests/test_cv.py` (9 tests, including `test_no_psu_in_both_train_and_test`).

### D10 — Information leakage: composite derived on the full 2021–2023 sample before evaluation · **MODERATE**
- **Where:** `phase3::main`. `fit_and_freeze_allometry(raw21)` and `derive_and_calibrate_omri(df21)` run on all rows before Stage 1, Stage 2 and the Stage 3 derivation AUCs.
- **Repair:** `fit_nested_fold`, `apply_nested_fold`, `nested_oof_predictions` and `run_nested_psu_cv` (lines 1570–1737). Residual models, residual means and SDs, composite weights, the 0–100 transform and every logit are estimated in each training fold and applied unchanged to the held-out PSUs.
- **Effect:**
  - Nested OMRI AUCs are 0.733–0.857, against 0.743–0.862 apparent (optimism 0.003–0.010).
  - Leakage from composite derivation alone is ≤ 0.0007.
- **Tests:** `tests/test_nested_cv.py` (4 tests). Scrambling a test fold's outcomes leaves its predictions identical, and a deliberately leaky variant fails.

### D11 — PSU bootstraps omitted the Rao-Wu weight rescaling · **MODERATE**
- **Where:** orig. `phase3::svy_auc_ci`, `svy_nri_idi` and `_psu_boot_index_sets`. The weights were not multiplied by n_h/m_h.
- **Repair:** shared `rao_wu_replicates` (line 106), used by every bootstrap.
- **Effect:**
  - 2021–2023 outputs are byte-identical, because n_h = 2 everywhere.
  - 2017–2020 CI limits moved ≤ 0.013.
- **Tests:** `test_frozen_validation.test_rao_wu_rescaling` and `test_survey_design.test_rao_wu_matches_taylor_for_a_total_with_two_psus`.

### D12 — Bootstrap Wald tests referred to N(0, 1) instead of *t*(design df) · **MODERATE**
- **Where:** orig. `phase3::svy_nri_idi` (lines 175–176, `stats.norm.sf`) and the paired AUC-difference tests in the Stage 3 and nested CV tables.
- **Repair:** `design_df` (line 213) and `boot_wald_p_t` (line 222). New columns `p_value_t_df` and `nri_p_t_df` / `idi_p_t_df` with Holm versions; the original columns are kept.
- **Effect:**
  - 2017–2020, OMRI vs BMI: dyslipidemia p_Holm 0.045 → 0.091, hypertension 0.043 → 0.089. Neither is now significant.
  - Nested, OMRI vs WHtR for diabetes: 0.026 → 0.072.
- **Tests:** `test_survey_design.test_design_df` and `test_boot_wald_p_uses_t_design_df`.

### D13 — Calculators returned scores for impossible input · **MODERATE**
- **Where:**
  - orig. `omri_calculator.py::compute_omri`: it checked only finite, positive, age ≥ 18 and sex 0/1; booleans were accepted, and text gave a raw `TypeError`.
  - orig. `assets/omri.js` `compute`.
- **Effect:** 19 (Python) and 15 (JavaScript) of 63 invalid inputs were scored. Height 1.74 (metres) gave OMRI-Anthro 100.0 and OMRI-Clinical 100 %.
- **Repair:**
  - `OMRIInputError` codes (line 50), `HARD_LIMITS` and `DERIVATION_RANGE`, with identical logic in `assets/omri.js`.
  - Out-of-derivation-range inputs are scored, with a warning.
- **Tests:**
  - `test_calculator_reference.TestPythonInvalid` (3 tests);
  - `TestBrowserEngine.test_js_invalid`;
  - `test_omri.TestCalculator.test_invalid_inputs`.

### D14 — JavaScript `erf` approximation (Abramowitz–Stegun 7.1.26) · **LOW**
- **Where:** orig. `assets/omri.js` line 105, `erf`.
- **Effect:** up to 7.0e-6 OMRI-Anthro points difference from Python.
- **Repair:** port of FDLIBM `erf`. Python and JavaScript now agree to ≤ 8.3e-13.
- **Test:** `TestBrowserEngine.test_erf_matches_python`.

### D15 — Web form could display a score inconsistent with the inputs or tier · **MODERATE**
- **Where:** `index.html`, inline script. The functions are now `update`, `clearResults`, `loadFromUrl` and `fmtEdge` (lines 727–890); the original code was lines 723–790.
- **Problems:**
  - (a) A stale score stayed on screen after an error.
  - (b) `sex=x` in a shared link was scored as male.
  - (c) The HTML `min`/`max` limits were not enforced.
  - (d) `toFixed(1)` printed "50.0" next to the "25–50" tier.
- **Repair:**
  - `clearResults` and `aria-invalid`.
  - An unknown sex is reported as missing.
  - The engine enforces the limits.
  - `fmtEdge` truncates below band edges.
- **Tests:** `TestWebForm.test_html_limits_match_engine` and `TestBrowserEngine.test_format_anthro`.

### D16 — Five tables used B = 250 bootstrap replicates while the text stated B = 500 · **LOW**
- **Where:** `phase3` lines 587, 609 and 618 (`run_stage1`), 752 (`run_stage2_normal_bmi`), and 858, 888, 898 and 899 (`run_stage3_external_validation`).
- **Repair:** documentation only. The manuscript methods now state B per table group, and the code is unchanged so the outputs stay reproducible.

### D17 — Documented calculator-vs-pipeline command failed · **LOW**
- **Where:** `audit/omri_audit_validation.py::_load_module` and `audit/make_reference_fixture.py::main` (`ModuleNotFoundError: omri_cv`); the README documented `--boot 500` where the results used 1000.
- **Repair:** the code folder is put on `sys.path`, and the docs now say `--boot 1000`. All 5 preserved result files reproduce byte for byte.

### D18 — `.gitignore` excluded the preserved audit outputs · **MODERATE**
- **Where:** `.gitignore`. Unanchored `NHANES_2021_2023_phase3/` and similar patterns matched `audit/*_outputs/NHANES_*`.
- **Repair:**
  - The patterns are root-anchored.
  - The four participant-level file names are ignored at any depth.
- **Effect:** without the fix, safeguard 6 (preserve original outputs) would have failed silently on commit.

---

## 5. Potential methodological concerns (no code change; decision for the authors)

| ID | Level | Concern | Location | Evidence and recommendation |
|---|---|---|---|---|
| C1 | MODERATE | 2021–2023 comparisons are apparent (derivation = evaluation) | `phase3::run_stage1`, `run_stage2_normal_bmi`, `run_stage3_external_validation` (2021 rows) | Optimism quantified (D10). Report nested values internally and the frozen 2017–2020 values as primary. |
| C2 | **HIGH** | "Highest AUC on all 7 endpoints" is presented as superiority | `MANUSCRIPT_METHODS_AND_RESULTS.md` §2.4 (original wording) | Paired Holm/*t*₂₅ tests: significant vs BMI only for full MetS and diabetes, and **never vs WHtR**. Continuous NRI (0.32–0.47 vs WHtR) is inflated (C5). |
| C3 | **HIGH** | OMRI-Clinical under-predicts in 2017–2020 | `phase3::run_omri_clinical_calibration_audit` | O/E 1.067; intercept +0.187; slope 0.920; deciles 2–4 under-predicted by 4.5–6.6 points; age 18–39 O/E 1.17. Recalibration candidates (`omri_clinical_recalibration_proposal.json`) evaluated, not applied. Recalibrating to either cycle mis-calibrates the other (O/E 0.937). |
| C4 | MODERATE | Normal-BMI "BMI fails" result did not replicate | `phase3::run_stage2_normal_bmi` | BMI AUC for HOMA-IR is 0.494 (2021–2023) but 0.641 (2017–2020). BMI is range-restricted by design. WHtR beats OMRI-Anthro for non-waist MetS in this subgroup. |
| C5 | MODERATE | Continuous NRI/IDI are hard to interpret | `phase3::svy_nri_idi` | NRI is large where ΔAUC ≤ 0.008. Replace with categorical NRI or decision-curve analysis. |
| C6 | LOW | CIs condition on fitted models (predictions fixed across replicates) | `svy_auc_ci` | Correct for a frozen published model; for derivation models, refit in each replicate (not run). |
| C7 | MODERATE | Validation is temporal, not independent | Study design | Same survey, protocol and frame. Terminology corrected everywhere; independent-population validation is outstanding. |
| C8 | MODERATE | Cross-cycle harmonisation and laboratory assays not verified | `phase3::load_nhanes_cycle` | Variable pairs verified from XPT labels; assay changes (insulin, HbA1c, lipids) **not** checked against the CDC lab documentation. |
| C9 | LOW | Phase 2 multiplicity | `phase2::run_metabolic_models`, `svy_wald_test` | Many unadjusted Wald tests; label as exploratory or adjust. |
| C10 | MODERATE | No race/ethnicity subgroup performance | `RIDRETH3` loaded in `load_nhanes_cycle`, unused | Feasible with current data; not run (beyond repair scope). |
| C11 | LOW | Collinearity range unweighted and pairs unnamed | `phase2` correlations; manuscript §1.3 | Wording fixed ("unweighted Spearman"); naming the pairs is left to the authors. |
| C12 | INFORMATIONAL | Wald F denominator df = design df − q + 1 | `phase2::svy_wald_test` | One of several conventions; state it. No conclusion depends on it. |
| C13 | MODERATE | Lipid-medication question routed differently between cycles | `phase3::load_nhanes_cycle` lines 272–273 (`BPQ101D`, asked of all adults) vs 300–301 (`BPQ100D`, asked only if `BPQ090D = 1`) | Affects `on_lipid_meds`, and so dyslipidemia and both MetS endpoints. Size not measurable from public files. A sensitivity analysis would change an outcome definition, so it was not run. |

**Other findings**

| ID | Level | Finding | Location |
|---|---|---|---|
| T1 | **HIGH** | Terminology overstated the evidence: "external validation", "independent" residuals, "protective" hip, "absolute risk", Low/Moderate/Elevated/High tiers | Manuscript, README, `index.html`, both calculators' band labels. Corrected in Part 5 (§9 below). |
| P1 | LOW | Pregnancy status not released for women aged 18–19 (123 in 2021–2023, 178 in 2017–2020), plus 19 and 38 "cannot be ascertained"; 1 self-reported current pregnancy in 2021–2023 | `load_nhanes_cycle` exclusion `RIDEXPRG == 1`. Population unchanged (safeguard 4). Sensitivity: AUC changes −0.0005 to −0.0039. |
| L1 | INFORMATIONAL | Bootstrap CIs are percentile intervals without a small-df correction (a *t*-based interval would be 8.7 % wider for 2021–2023 and 5.1 % for 2017–2020) | All `svy_auc_ci` outputs. Disclosed; the p-values already use *t* (D12). |
| A1 | INFORMATIONAL | The audit's own cross-check bootstrap (`audit/omri_audit_validation.py::psu_bootstrap_indices`) does not apply Rao-Wu rescaling | Used only for the independent calculator-vs-pipeline cross-check; the published CIs come from `phase3::rao_wu_replicates`. Documented, not changed, to keep the preserved audit results reproducible. |

---

## 6. Statistical audit findings

| Topic | Verdict | Evidence |
|---|---|---|
| Reproduction of the original manuscript numbers | **Verified**: every headline number reproduced by the unmodified code | `audit/baseline_outputs/`; `audit/AUDIT_REPORT.md` §2 |
| Implementation of the frozen equation in the pipeline | **Verified** | Fresh refit vs spec: allometry 8.7e-11, weights 8.8e-13, Z-OMRI for 14,236 participants 7.7e-12 |
| Cross-validation (PSU grouping) | **Defect D9, repaired** | `tests/test_cv.py`; `stage1_cv_fold_assignment.csv` |
| Leakage in internal evaluation | **Defect D10, repaired**; quantified as small | `nested_cv_auc.csv` |
| Temporal validation frozen | **Defect D2, repaired** | `stage3_frozen_validation_metrics.csv`; `tests/test_frozen_validation.py` |
| Calibration | **Concern C3** (under-prediction in 2017–2020) | `omri_clinical_calibration_*.csv`; figures in `audit/part4_outputs/` |
| Paired AUC comparisons and multiplicity | **D12 repaired; C2 open** (manuscript claim) | `stage3_external_transported_auc_differences.csv`; `nested_cv_auc_differences.csv` |
| Threshold metrics | Computed at pre-specified thresholds only; no tuning | `stage3_frozen_validation_thresholds.csv` |
| Fold-seed sensitivity | Robust: nested AUC range ≤ 0.010 over 20 seeds | `nested_cv_repeated_folds.csv` |

All numerical results are tabulated in [`OMRI_VALIDATION_RESULTS.md`](OMRI_VALIDATION_RESULTS.md).

---

## 7. Data quality findings

| ID | Item | Verdict | Evidence (`audit/part6_outputs/`) |
|---|---|---|---|
| V1 | SAS XPORT decoding: `pyreadstat` keeps genuine SAS zeros as 0.0 (`pandas.read_sas` gives 5.4e-79); otherwise the two readers agree on every value | **Verified** (D4 fixed in Phase 1) | `xpt_decoding.csv` |
| V2 | Zero or missing fasting weights (`WTSAF2YR`, `WTSAFPRP`) excluded from every fasting endpoint; every included participant fasted 8–24 h (`PHAFSTHR`) | **Verified** (0 violations) | `weight_files.csv`, `eligibility.csv` |
| V3 | `WTPH2YR` identical in `GHB_L` and `HDL_L`; 2017–2020 uses `WTMECPRP` (no phlebotomy weight exists) | **Verified** | `weight_files.csv` |
| V4 | `WTMEC2YR`/`WTMECPRP` > 0 and strata/PSU non-missing for every cohort member | **Verified** | `eligibility.csv` |
| V5 | Age restriction ≥ 18 in every script; both cohorts span 18–80 (top-coded) | **Verified** | `eligibility.csv` |
| V6 | Design df: no analysis sample loses a stratum or PSU (df 15 and 25 throughout) | **Verified** (D12 fixed the tests) | `design.csv` |
| V7 | PSU bootstrap: resamples whole PSUs within strata; with rescaling the replicate totals are unbiased (1.001 and 1.000); SEs match Taylor within 0.1–3.2 % (exact enumeration of all 32,768 replicates for 2021–2023); CIs reproducible with the seeds (±0.002 across seeds) | **Verified after D11** | `bootstrap_checks.csv` |
| V8 | Cross-cycle variable mapping and units (glucose, insulin, HbA1c, lipids, BP) | **Verified from the XPT labels** | `audit/AUDIT_REPORT.md` §16.4 |
| P1 | Pregnancy status gaps | **Concern**, see §5 | `pregnancy.csv`, `pregnancy_sensitivity.csv` |
| C13 | Lipid-medication routing | **Concern**, see §5 | `audit/AUDIT_REPORT.md` §5 |

---

## 8. Software findings

| Area | Verdict | Evidence |
|---|---|---|
| Python vs JavaScript vs pipeline | **Agree** on 245 valid reference cases: Z-OMRI ≤ 8.4e-12, OMRI-Anthro ≤ 2.1e-10 points, OMRI-Clinical ≤ 8.2e-11 points; Python vs JS ≤ 8.3e-13 | `tests/test_calculator_reference.py`; `tests/fixtures/calculator_reference_cases.json` |
| JSON spec interpreted consistently | **Verified**: every JS constant equals the JSON; Python constants equal the JSON | `TestBrowserEngine.test_js_constants_equal_spec_and_python`; `audit/part8_verify_spec.py` (31 of 31 checks) |
| Age spline and top-code | **Verified**: identical at knots ± 0.01 y; > 80 evaluated at 80 with an `age_above_80` warning | `test_age_above_80_equals_80` |
| Rounding | No internal rounding; tier from the unrounded score; display truncation at band edges (D15d) | `test_tier_follows_unrounded_score`, `test_format_anthro` |
| Input validation | **D13 repaired**: 63 of 63 invalid cases refused with identical codes in Python, JS and the CLI | `TestPythonInvalid`, `test_js_invalid` |
| Web interface | **D15 repaired**; 0 axe-core violations (light and dark, desktop and mobile); 0 px overflow at 320 px; research-tool notice above the scores | `audit/AUDIT_REPORT.md` §15.3 |
| Static checks | All 18 Python files parse; pyflakes: no findings; `node --check` passes | `audit/part8_outputs/syntax_checks.txt` |
| Dependencies | All imports covered by `requirements-analysis.txt`; exact environment in `requirements-analysis.lock.txt` | `audit/AUDIT_REPORT.md` §16.2 |
| Reproducibility | Clean-room run: 24 of 24 downloads checksum-verified; 60 pipeline outputs byte-identical; 56 of 56 preserved outputs byte-identical | `audit/part8_outputs/` |

---

## 9. Changes implemented

A full per-change record is in [`OMRI_REPAIR_CHANGELOG.md`](OMRI_REPAIR_CHANGELOG.md). In summary:

- **Analysis code:**
  - `phase3_clinical_and_composite.py`: D2, D3, D6, D8, D9, D10, D11, D12, calibration audit, recalibration proposal, interpretation checks.
  - `phase2_survey_allometric_analysis.py`: D7, bootstrap multiplier.
  - `nhanes_2021_2023_feasibility_audit.py`: D4.
  - New `omri_cv.py` and `download_nhanes.py`.
- **Specification:** `omri_frozen_spec.json` gained the `clinical_spline` block (D1). All existing values are unchanged.
- **Calculators:** `omri_calculator.py` and `assets/omri.js` (v1.2.0): D1, D13, D14, warnings.
- **Web page:** `index.html` (D15, terminology, accessibility).
- **Documents:**
  - `MANUSCRIPT_METHODS_AND_RESULTS.md`: terminology (Part 5), frozen-model §2.4 numbers, design df, pregnancy, B per table (D16).
  - `README.md`.
- **Repository:** `.gitignore` (D18), `.vercelignore`, `requirements-analysis*.txt`.
- **Tests:** 5 new test files plus extended `tests/test_omri.py`, for 53 tests in total.
- **Audit tooling:**
  - `audit/omri_audit_validation.py`;
  - `audit/part6_data_quality.py`;
  - `audit/part8_verify_spec.py`;
  - `audit/compare_outputs.py`;
  - `audit/make_calculator_reference_cases.py`;
  - `audit/make_reference_fixture.py`;
  - `audit/make_validation_results.py`.

**Not changed (by design):**
- the OMRI equations, coefficients, weights, standardisation and reference distributions;
- the study population and outcome definitions;
- the OMRI-Clinical v1.1 model, despite C3;
- the index name.

---

## 10. Tests executed

| Suite | Environment | Result |
|---|---|---|
| `python3 -m unittest discover -s tests -v` | Analysis venv (Python 3.13, `requirements-analysis.lock.txt`) + Node 22 | **53 run, 53 passed** |
| Same | Standard library only | 41 passed, 12 skipped (need numpy/pandas/scipy/pyreadstat) |
| Same | Clean-room venv built from `requirements-analysis.txt` | 53 run, 53 passed |
| `audit/part8_verify_spec.py --generated …` | Analysis venv | 31 of 31 checks passed; regenerated spec max \|Δ\| 8.7e-11 |
| `audit/omri_audit_validation.py --boot 1000` | Analysis venv | Calculator vs pipeline for 14,236 participants: max \|ΔAnthro\| 2.6e-10; OMRI-Clinical 1.0e-12 (was 3.77 before D1) |
| `audit/compare_outputs.py` (clean room vs preserved) | stdlib | 56 of 56 identical |
| `ast.parse`, `pyflakes`, `node --check`, JSON parse | — | All pass |
| Playwright + axe-core on `index.html` | Chromium | 0 violations, no console errors |

| Test file | Tests | Purpose |
|---|---|---|
| `tests/test_omri.py` | 13 | Spec constants, spline continuity, reference case, pipeline and browser parity, invalid inputs |
| `tests/test_calculator_reference.py` | 19 | 308 reference cases, frozen-parameter hashes, error codes, JS engine, web form limits |
| `tests/test_cv.py` | 9 | PSU-grouped folds (no PSU in training and test), stratum handling, training weights |
| `tests/test_nested_cv.py` | 4 | No leakage from test folds, every row predicted once |
| `tests/test_frozen_validation.py` | 4 | No fitting on validation rows, Rao-Wu rescaling, recalibration kept separate |
| `tests/test_survey_design.py` | 4 | SAS-zero guard, design df, *t*-referenced p, bootstrap = Taylor |

---

## 11. Outstanding limitations

| Item | Blocked by | Status |
|---|---|---|
| Validation in an independent (non-NHANES, non-US) population | External cohort data | Not possible here |
| Prospective outcomes (incident diabetes, CVD, mortality) | Longitudinal data, e.g. NHANES–NDI linkage | Not possible here |
| Cross-cycle laboratory assay comparability (C8) | Review of CDC laboratory documentation | Not done |
| Race/ethnicity and sex subgroup performance (C10) | Nothing; feasible | Not run (beyond repair scope) |
| Decision-curve analysis; categorical NRI (C5) | A defined clinical decision | Not run |
| Bootstrap with model refitting in each replicate (C6) | Nothing; feasible | Not run |
| Lipid-medication routing sensitivity (C13) | Authors' decision (it changes an outcome definition) | Not run |
| Adopting a recalibrated OMRI-Clinical (C3) | Authors' decision; a further cohort to validate it | Evaluated, not applied |
| Browser coverage beyond Chromium; screen-reader walkthrough; clinician review of input limits | Devices and users | Not done |

**No analysis in this audit was blocked by unavailable raw NHANES data.**

---

## 12. Publication-readiness assessment

### 12.1 Verdict

| Dimension | Status |
|---|---|
| Code correctness and reproducibility | **Ready.** Defects repaired; clean-room reproduction exact; 53 tests. |
| Internal validation method | **Ready.** PSU-grouped, fully nested, seed sensitivity reported. |
| Temporal validation method | **Ready.** Strictly frozen; refit values only as contrast. |
| Calibration reporting | **Ready to report**; the under-prediction finding must be disclosed. |
| Manuscript claims | **Mostly corrected** (§12.2); six items outstanding (§12.3). |
| Generalisability | **Limitation.** No independent-population validation. |
| Deployed calculator | Corrected in the working tree (v1.2.0). **The live site still runs the pre-audit calculator until the changes are deployed.** |

**Overall:** the analysis is scientifically defensible as a cross-sectional, NHANES-based development and temporal-validation study. Most claim corrections have already been made in the manuscript draft (§12.2). It is **not yet ready for submission** until the items in §12.3 are addressed.

### 12.2 Already corrected in the manuscript draft

These corrections were applied during the audit (`audit/AUDIT_REPORT.md` §13.2, §14.7, §16.5):
- §2.4 now reports the frozen temporal-validation AUCs, with the refitted values marked as superseded (D2).
- The paired comparisons use Holm adjustment and *t*₂₅: the gain over BMI is significant for full MetS and diabetes only, and none against WHtR is significant (C2, D12).
- OMRI-Clinical calibration in 2017–2020 is reported, with limitation 10 and the under-40 finding (C3).
- The methods describe the PSU-grouped, fully nested internal validation, the Rao-Wu bootstrap and the B used per table (D9–D11, D16).
- The normal-BMI section reports BMI's 0.641 in 2017–2020, the range restriction and the nested value 0.726 (C4, D10).
- The terminology from Part 5 is applied (title, methods, results and limitations 5–9), as are the pregnancy counts and the design df (Part 6).

### 12.3 Still required before submission

1. **OMRI-Anthro used alone.** The results paragraph "Pure OMRI-Anthro vs. Unadjusted Indices" reports only that OMRI-Anthro is best for HOMA-IR. It should also state that WHtR has the higher AUC on the other 6 of 7 endpoints in 2017–2020 (`OMRI_VALIDATION_RESULTS.md` §2). The explanation that WHtR "implicitly proxies chronological age" was not tested and should be presented as a hypothesis.
2. **Normal-BMI subgroup.** State that WHtR outperforms OMRI-Anthro for non-waist MetS, dysglycemia and dyslipidemia in this subgroup, in both cycles (for example, non-waist MetS: 0.777 vs 0.657 in 2021–2023).
3. **OMRI-Clinical specification.** State that the OMRI-Clinical logit uses its own centred age-spline basis (published in the spec as `clinical_spline`). Also state that calculator versions before v1.1 differed from the fitted model by up to 3.8 points (D1).
4. **Recalibration decision.** Decide whether to release a recalibrated OMRI-Clinical (v1.2-candidate) and for which population. Either way, say so in the manuscript (C3).
5. **Cross-cycle measurement.** Add a harmonisation table covering variables, weights and laboratory assays (C8), the lipid-medication routing difference (C13), and the Wald-F df convention (C12).
6. **Reclassification.** Either de-emphasise continuous NRI/IDI and state that they are inflated, or replace them with categorical NRI or decision-curve analysis (C5).

### 12.4 Strongly recommended

7. Race/ethnicity subgroup analysis (C10).
8. Lipid-medication routing sensitivity analysis (C13).
9. Validation in at least one independent, non-NHANES cohort.
