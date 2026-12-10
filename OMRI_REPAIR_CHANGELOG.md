# OMRI — Repair Changelog

> **Update, 2026-12-10 — remediation R1–R3.** Three items this document leaves open were addressed afterwards; see `audit/OMRI_FINAL_REMEDIATION_REPORT.md`.
> - **Confidence intervals (L1 / "5–9 % too narrow"):** all bootstrap intervals were recomputed as design-based *t* intervals with the design df of each sample. The warning was confirmed in direction but underestimated: intervals widened by a median 11 % (df 15) and 8 % (df 25). Interval values quoted below are the superseded percentile intervals.
> - **Cholesterol-medication routing (C13):** verified against the NHANES codebooks; sensitivity analyses D1s–D4 were run. 2017–2020 also contains 281 treated adults without a reported diagnosis.
> - **Laboratory assay comparability (C8):** checked against CDC/NCHS documentation. The triglyceride method changed between cycles; the official bridging equation was applied as a sensitivity analysis. HDL-C and insulin comparability is not verifiable from the documentation.
>
> The text below is kept as the record of the earlier audit stage.

**Baseline:** commit `e171b52`. **Audit date:** 2026-12-09.

This file records every modification made during the audit. Finding IDs (D = confirmed defect, C = concern) match [`OMRI_INDEPENDENT_AUDIT_REPORT.md`](OMRI_INDEPENDENT_AUDIT_REPORT.md), where each finding also has its severity and exact code location. The full evidence tables are in [`audit/AUDIT_REPORT.md`](audit/AUDIT_REPORT.md).

**Invariants kept by every change:**
- No OMRI equation, coefficient, composite weight, standardisation constant or reference distribution changed. `TestRegressionFrozenParameters` checks the SHA-256 of every frozen block against `e171b52`.
- The study population and every outcome definition are unchanged.
- Original outputs were preserved before analytical code changed: `audit/baseline_outputs/`, then `audit/repaired_outputs/` and `audit/part2_outputs/` to `audit/part6_outputs/`.

**Test status at the end of the audit:** `python3 -m unittest discover -s tests -v` gives **53 run, 53 passed** in the analysis environment, and 41 passed with 12 skipped using the standard library only. "Passed" in the entries below refers to this final run.

---

## A. Calculator and specification

### A1 — OMRI-Clinical age basis (D1)
| | |
|---|---|
| **Files** | `omri_frozen_spec.json` (new `clinical_spline` block), `omri_calculator.py`, `assets/omri.js`, `phase3_clinical_and_composite.py` (`spline_segments_from_design`, `export_frozen_spec_json`) |
| **Original behaviour** | Both calculators evaluated the OMRI-Clinical logit on the allometry age-spline basis. |
| **Problem** | The logit was fitted on a different patsy `cr()` basis, built on the fasting subsample. The knots are the same but the centring differs, so displayed probabilities deviated from the fitted model by up to 3.77 percentage points. |
| **Corrected behaviour** | The exact clinical basis is exported to the spec and used by both calculators (`CLINICAL_SPLINE_SEGMENTS`). The deviation from the fitted model is now ≤ 1e-10. |
| **Reason** | The calculators must implement the published model exactly. |
| **Scientific implications** | Calculator outputs only. Pipeline AUCs were never affected. The README reference case moves from 54.77 % to 54.16 %. Any OMRI-Clinical value from calculator v1.0 can be off by up to 3.8 points. |
| **Tests added** | `test_omri.TestFrozenSpec.test_clinical_spline_segments`, `TestPipelineReference.test_python_matches_pipeline`, `TestBrowserParity` (2), `test_calculator_reference.TestPythonAgainstPipeline.test_all_valid_cases`, `TestBrowserEngine.test_js_against_pipeline`. A mutation check confirmed these fail if the old basis is restored. |
| **Result** | Passed |

### A2 — Input validation, hard limits and warnings (D13)
| | |
|---|---|
| **Files** | `omri_calculator.py` (`OMRIInputError`, `HARD_LIMITS`, `DERIVATION_RANGE`, `compute_omri`, CLI `main`), `assets/omri.js`, `index.html` |
| **Original behaviour** | The checks covered only finite, positive, age ≥ 18 and sex 0/1. Booleans were accepted as numbers, and text raised a raw `TypeError`. |
| **Problem** | Impossible inputs produced confident scores. Python scored 19 and JavaScript 15 of 63 invalid reference cases; for example, height in metres gave OMRI-Anthro 100. |
| **Corrected behaviour** | The same ordered checks and error codes in both languages: `missing`, `not_a_number`, `not_finite`, `not_positive`, `age_below_18`, `age_above_120`, `{field}_out_of_range`, `sex_unrecognized`, `BMI_/WHtR_/WHR_implausible`. Inputs inside the hard limits but outside the 2021–2023 derivation range are scored with a warning, as are `age_above_80` and `component_beyond_4sd`. |
| **Reason** | The calculator must not generate apparently valid scores from invalid input. |
| **Scientific implications** | None for valid inputs: all 245 valid reference cases give identical results. The hard limits are a software choice, not a study parameter. |
| **Tests added** | `TestPythonInvalid` (3), `TestBrowserEngine.test_js_invalid`, `TestPythonAgainstPipeline.test_warnings`, `test_omri.TestCalculator.test_invalid_inputs` (extended) |
| **Result** | Passed: 63 of 63 invalid cases refused with the expected code in Python, JavaScript and the CLI |

### A3 — JavaScript normal CDF (D14)
| | |
|---|---|
| **Files** | `assets/omri.js` |
| **Original behaviour** | `erf` used the Abramowitz–Stegun 7.1.26 approximation. |
| **Problem** | OMRI-Anthro differed from Python by up to 7.0e-6 points, which could flip a tier within 7e-6 of a band edge. |
| **Corrected behaviour** | A port of the FDLIBM `erf`. JavaScript matches Python's `math.erf` to ≤ 2e-16, and the two calculators agree to ≤ 8.3e-13 points. |
| **Reason** | Cross-platform numerical identity. |
| **Scientific implications** | None visible: no displayed value changed in any reference case. |
| **Tests added** | `TestBrowserEngine.test_erf_matches_python`, `test_js_equals_python` |
| **Result** | Passed |

### A4 — Calculator reference cases and regression tests
| | |
|---|---|
| **Files** | `audit/make_calculator_reference_cases.py` (new), `tests/fixtures/calculator_reference_cases.json` (new: 245 valid, 63 invalid), `audit/make_reference_fixture.py`, `tests/fixtures/pipeline_reference_profiles.json`, `tests/test_calculator_reference.py` (new, 19 tests) |
| **Original behaviour** | One reference case, and no frozen-parameter regression test. |
| **Problem** | Silent changes to coefficients, residuals or probabilities would go undetected. |
| **Corrected behaviour** | Expected values come from the pipeline's own patsy bases and survey-weighted fits, not from either calculator. The cases cover normal BMI, underweight, overweight, obesity classes 1–3, extremes, every age-knot boundary ± 0.01, ages above 80, and the web presets. SHA-256 hashes cover every frozen block, plus explicit snapshot values with tolerances (1e-9 for z-scores, 1e-7 points for scores). |
| **Reason** | Part 7.1 and 7.3 requirements. |
| **Scientific implications** | None. |
| **Tests added** | `TestFixture`, `TestRegressionFrozenParameters` (2), `TestPythonAgainstPipeline` (4), `TestPythonInvalid` (3), `TestBrowserEngine` (6), `TestWebForm` |
| **Result** | Passed |

### A5 — `test_omri.test_age_top_coded_at_80`
| | |
|---|---|
| **Original behaviour** | The test compared the whole result dictionaries for age 80 and age 95. |
| **Problem** | After A2 the age-95 result correctly carries an `age_above_80` warning, so the dictionaries differ. |
| **Corrected behaviour** | The test checks the warnings (`[]` and `["age_above_80"]`) and then compares the scores. |
| **Scientific implications** | None. |
| **Result** | Passed |

---

## B. Web interface (`index.html`)

### B1 — Display consistency (D15)
| | |
|---|---|
| **Original behaviour** | (a) After an error, the previous score stayed on screen. (b) An unrecognised `sex` in a shared link was scored as male. (c) HTML `min`/`max` limits were not enforced by the script. (d) The score was printed with `toFixed(1)` while the tier used the unrounded value, so "50.0" could appear next to "25–50". |
| **Problem** | The page could show a score that did not belong to the inputs or the tier shown. |
| **Corrected behaviour** | `clearResults` shows "—" and "No score" and marks fields `aria-invalid`. An unknown sex is left unselected and reported as missing. The engine enforces the limits. `fmtEdge` truncates within 0.05 below 25, 50 and 75. |
| **Reason** | A displayed score must correspond to the inputs and the tier. |
| **Scientific implications** | Display only; no score value changed. |
| **Tests added** | `TestWebForm.test_html_limits_match_engine`, `TestBrowserEngine.test_format_anthro`, `test_tier_follows_unrounded_score` |
| **Result** | Passed. Checked in Chromium with Playwright, no console errors. |

### B2 — Clarity, accessibility and layout (Part 7.4)
| | |
|---|---|
| **Original behaviour** | Units shown only as suffixes and limits hidden. The research-tool notice appeared only in the footer. The Anthro heading read "peer-relative". Band colours ran green → red. Contrast failures were present. There was 3 px horizontal overflow at 320 px. |
| **Corrected behaviour** | Labels show units and ranges. A "Research tool, not a diagnostic device" notice sits above the scores. The headings read "body-shape score" and "current probability". Bands use a neutral blue scale. Contrast and the `aria-label` were fixed, and grid columns use `minmax(0, 1fr)`. |
| **Reason** | Part 7.4. The colours implied clinical risk levels that Part 5 found are not established. |
| **Scientific implications** | None; the wording keeps the Part 5 meaning. |
| **Tests** | axe-core: 0 violations in light and dark mode on desktop, iPhone SE and Pixel 7. Overflow is 0 px. |
| **Result** | Passed (Chromium only; Safari and Firefox not tested) |

### B3 — Calibration and terminology wording (Parts 4 and 5)
| | |
|---|---|
| **Original behaviour** | "absolute risk", "externally validated", "Validated 2017–2020", "hip … is protective", tiers named Low/Moderate/Elevated/High, and no statement that 80+ is top-coded. |
| **Corrected behaviour** | The page now uses this wording: |
| | • "current probability … not a forecast of diabetes, heart disease or death" |
| | • "temporally validated in an earlier NHANES cycle … not in an independent population" |
| | • "associated with better metabolic traits … not proof that hip size protects" |
| | • "Lowest/Second/Third/Highest quarter" |
| | • the 80+ explanation |
| | • the 3-point under-prediction and the under-40 finding under "Scope & limits" |
| **Reason** | The wording must match what the analyses establish (C3, C7, T1, Part 5.1–5.5). |
| **Scientific implications** | Interpretation only. Each rewording and its reason is listed in `audit/AUDIT_REPORT.md` §13.2. |
| **Tests** | Band-label tests in `test_omri` and `test_calculator_reference` were updated to the new labels. The internal band keys are unchanged. |
| **Result** | Passed |

---

## C. Analysis pipeline

### C1 — Frozen temporal validation (D2)
| | |
|---|---|
| **Files** | `phase3_clinical_and_composite.py`: `run_stage3_external_validation` (relabelled), new `run_stage3_transported_validation`, `run_stage3_frozen_temporal_validation`, `_fit_age_sex_logit`, `_predict_logit`, `_binary_metrics`, `_prob_metrics`, `plot_frozen_calibration` |
| **Original behaviour** | Every Age × Sex + index logit was refitted on 2017–2020, and the in-sample AUCs and NRI/IDI were reported as "external". |
| **Problem** | This was not validation of the frozen model, and the deployed OMRI-Clinical model was never validated. |
| **Corrected behaviour** | All logits are fitted once on 2021–2023 and applied to 2017–2020 through the stored `design_info`. The run reports AUC, CIs, calibration intercept and slope, Brier score, decile plots, sensitivity, specificity, PPV and NPV at pre-specified thresholds, continuous NRI and IDI. Refit rows are kept and labelled as contrast only. |
| **Reason** | Strict frozen-model temporal validation (Part 3). |
| **Scientific implications** | Frozen AUCs are 0.003–0.005 below the refits, and the ranking is unchanged. Calibration problems now become visible (C3). The manuscript's §2.4 numbers were replaced by the frozen values. |
| **Tests added** | `test_frozen_validation.TestFrozenTemporalValidation`: `test_no_model_is_fitted_on_validation_rows`, `test_frozen_models_ignore_validation_outcomes`. A mutation check confirmed both fail for a refitting variant. |
| **Result** | Passed |

### C2 — PSU-grouped folds (D9)
| | |
|---|---|
| **Files** | `omri_cv.py` (new: `make_psu_grouped_folds`, `check_psu_grouping`, `training_weight_factors`); `phase3`: `assign_psu_grouped_folds`, `fold_weight_factors`, `write_fold_table`, `run_stage1` |
| **Original behaviour** | Inside each PSU, rows were dealt round-robin to folds 0–4 (`fold_ids[i] = k % 5`). |
| **Problem** | Every PSU appeared in every fold, the opposite of PSU grouping, while the methods called the folds "PSU-grouped". |
| **Corrected behaviour** | Whole PSUs are assigned stratum by stratum to distinct, least-loaded folds. Every run asserts the grouping. Training weights are rescaled by n_h / n_h,train. The assignment is written to `stage1_cv_fold_assignment.csv`. |
| **Reason** | Part 2.1. |
| **Scientific implications** | Stage 1 OOF AUCs moved −0.012 to +0.002 (mean −0.001), with rankings unchanged. NRI moved ≤ 0.042 and IDI ≤ 0.0015. The compromises are documented in `audit/AUDIT_REPORT.md` §10.1. |
| **Tests added** | `tests/test_cv.py` (9), including `test_no_psu_in_both_train_and_test`, `test_psus_of_a_stratum_go_to_distinct_folds`, `test_every_stratum_keeps_a_training_psu` and `test_nhanes_2021_layout` |
| **Result** | Passed |

### C3 — Fully nested internal validation (D10)
| | |
|---|---|
| **Files** | `phase3`: `fit_nested_fold`, `apply_nested_fold`, `_reweighted_training`, `nested_oof_predictions`, `run_nested_psu_cv` |
| **Original behaviour** | Residual models, standardisation, composite weights and the 0–100 transform were estimated on all of 2021–2023 and then evaluated on the same rows. |
| **Problem** | Possible information leakage into every 2021–2023 evaluation. |
| **Corrected behaviour** | Every quantity is re-estimated in each training fold and applied unchanged to the held-out PSUs. Three evaluations are reported separately: apparent (A), frozen-Z with out-of-fold logit (B) and fully nested (C). The run is repeated over 20 further fold seeds. |
| **Reason** | Part 2.2. |
| **Scientific implications** | Optimism is 0.003–0.010 AUC, and composite-derivation leakage is ≤ 0.0007. Internal calibration is O/E 1.000, slope 0.971. The original outputs are unchanged and now labelled as apparent. |
| **Tests added** | `tests/test_nested_cv.py` (4): `test_test_fold_outcomes_do_not_change_its_predictions`, `test_every_row_predicted_once`, `test_folds_are_psu_grouped`, plus a leaky-variant check |
| **Result** | Passed (skipped without the analysis packages) |

### C4 — Rao-Wu rescaling in every bootstrap (D11)
| | |
|---|---|
| **Files** | `phase3`: new `rao_wu_replicates`; `svy_auc_ci`, `svy_nri_idi`, `_psu_boot_index_sets` and every caller; `phase2_survey_allometric_analysis.py::run_survey_bootstrap` (general n_h/m_h in place of a hard-coded 2.0) |
| **Original behaviour** | The bootstraps drew m_h = n_h − 1 PSUs per stratum without multiplying the weights by n_h/m_h. |
| **Problem** | Replicate totals were biased (0.50 of the population), and strata were mis-weighted when n_h varied (one 3-PSU stratum in 2017–2020). |
| **Corrected behaviour** | Weights are rescaled. The same random draws are kept, so the change is isolated. |
| **Reason** | Correct survey-bootstrap variance. |
| **Scientific implications** | 2021–2023 outputs are byte-identical. 2017–2020 CI limits moved ≤ 0.013, with no change to point estimates (`OMRI_VALIDATION_RESULTS.md` §8.3). |
| **Tests added** | `test_frozen_validation.test_rao_wu_rescaling`, `test_survey_design.test_rao_wu_matches_taylor_for_a_total_with_two_psus` |
| **Result** | Passed |

### C5 — t-referenced bootstrap tests (D12)
| | |
|---|---|
| **Files** | `phase3`: new `design_df`, `boot_wald_p_t`; new columns in `stage3_external_transported_auc_differences.csv`, `stage3_frozen_validation_nri_idi.csv`, `nested_cv_auc_differences.csv` and `stage1_nri_idi_vs_bmi_whtr.csv` |
| **Original behaviour** | The test statistic was the estimate divided by its bootstrap SE, referred to N(0, 1). The NRI/IDI SE used ddof = 0. |
| **Problem** | This ignores the 15 and 25 design degrees of freedom and is anti-conservative. |
| **Corrected behaviour** | New `p_value_t_df` / `nri_p_t_df` / `idi_p_t_df` columns (ddof = 1, *t* with the design df) and their Holm versions. The original columns are kept for traceability. |
| **Reason** | NCHS guidance; consistency with the Taylor-based tests already in the code. |
| **Scientific implications** | **Two published conclusions change.** In 2017–2020, OMRI vs BMI for dyslipidemia (p_Holm 0.045 → 0.091) and hypertension (0.043 → 0.089) is no longer significant. In the nested results, OMRI vs WHtR for diabetes goes from 0.026 to 0.072. |
| **Tests added** | `test_survey_design.test_design_df`, `test_boot_wald_p_uses_t_design_df` |
| **Result** | Passed |

### C6 — Frozen-spec regeneration (D3)
| | |
|---|---|
| **Files** | `phase3`: `export_calibration_spec`, `spline_segments_from_design`, `export_frozen_spec_json`; outputs `omri_frozen_spec_generated.json` and `spec_regeneration_check.csv`; `audit/part8_verify_spec.py` (new) |
| **Original behaviour** | No script produced `omri_frozen_spec.json`. |
| **Corrected behaviour** | The spec is regenerated from the raw data on every Phase 3 run and diffed against the committed file. If the committed spec is missing, the run warns instead of writing an empty check. |
| **Scientific implications** | None: all 224 values reproduce to 8.7e-11. |
| **Tests added** | `audit/part8_verify_spec.py` (31 checks: finiteness, knots, C0/C1/C2 continuity, natural boundary conditions, equation terms, unit-norm weights, Python constants = JSON) |
| **Result** | 31 of 31 passed |

### C7 — XPT reading (D4 and hardening)
| | |
|---|---|
| **Files** | `nhanes_2021_2023_feasibility_audit.py::read_xpt`; `phase3::_read_xpt` |
| **Original behaviour** | Phase 1 used `pandas.read_sas`, which decodes some SAS zero weights as 5.4e-79. |
| **Problem** | 216 zero-weight fasting records were counted as eligible in Phase 1 (2,962 instead of 2,746). |
| **Corrected behaviour** | `pyreadstat` with latin1 everywhere. Phase 3 refuses weights in (0, 1e-10) and duplicated `SEQN`. |
| **Scientific implications** | Phase 1 counts now match Phases 2 and 3 and the manuscript. Nothing else changed. |
| **Tests added** | `test_survey_design.test_read_xpt_refuses_sas_zero_artefacts` (writes a real XPT, checks the guard and that a genuine 0 round-trips) |
| **Result** | Passed |

### C8 — Endpoint weight eligibility (D6)
| | |
|---|---|
| **Files** | `phase3::load_nhanes_cycle` |
| **Original behaviour** | Dysglycemia and diabetes included 35 people with `WT_PHLEB == 0` who qualified through self-reported diabetes. |
| **Corrected behaviour** | These endpoints require `WT_PHLEB > 0`. |
| **Reason** | Records with zero weight inflated the reported *n* and event counts without contributing to the estimates. |
| **Scientific implications** | *n* goes from 5,656 to 5,621. AUCs moved ≤ 2.4e-6. Normal-BMI dysglycemia quartile prevalences moved ≤ 0.47 points, because the unweighted cut-points were recomputed. This is not a change in the study population: these records already had zero weight. |
| **Result** | Passed (covered by `test_survey_design`, the pipeline-reference tests and output comparison) |

### C9 — Minor pipeline repairs (D5, D7, D8)
| Item | Original | Corrected | Implication |
|---|---|---|---|
| D5 `run_stage2_normal_bmi` | A comment said the quartiles were "weighted" | Comment fixed; `quartile_basis` column added | None |
| D7 `phase2::load_clean_cohort` | The flow label claimed a `WTMEC2YR > 0` filter that was not applied | Filter applied | None (*n* stays 5,898) |
| D8 `phase3::load_nhanes_cycle` | Merges were unchecked | `validate="one_to_one"` on all 18 merges | None (no duplicates) |

### C10 — OMRI-Clinical calibration audit and recalibration proposal (Part 4, C3)
| | |
|---|---|
| **Files** | `phase3`: `_lp`, `_clinical_cal_metrics`, `run_omri_clinical_calibration_audit`, `omri_clinical_recalibration_proposal`, `plot_omri_clinical_calibration`; output `omri_clinical_recalibration_proposal.json` |
| **Original behaviour** | No calibration assessment of the deployed model. |
| **Corrected behaviour** | The run reports calibration-in-the-large, slope, Brier score, deciles with CIs, subgroups and plots for both cycles. A separately versioned **"OMRI-Clinical v1.2-candidate"** (intercept-only and intercept + slope updates) is written as a **proposal only**. |
| **Reason** | Part 4: do not silently recalibrate the frozen model. |
| **Scientific implications** | O/E is 1.067 in 2017–2020, and recalibrating to either cycle mis-calibrates the other. The frozen v1.1 model is unchanged. Adopting an update is the authors' decision. |
| **Tests added** | `test_frozen_validation.test_recalibration_is_a_separate_proposal`: the calculators never read the proposal, and the spec is unchanged |
| **Result** | Passed |

### C11 — Interpretation evidence (Part 5)
| | |
|---|---|
| **Files** | `phase3::run_interpretation_checks` → `interpretation_checks.csv` |
| **Corrected behaviour** | Writes residual linear and absolute-value correlations, band shares, Z-OMRI skewness and kurtosis, and the age top-code counts for both cycles. |
| **Reason** | Evidence for the terminology review. |
| **Scientific implications** | Shows that two of the three residual correlations are zero by construction, and that the bands are reference quarters (26/24/24/26 %). |
| **Result** | Executed; earlier outputs byte-identical |

---

## D. Documents

### D1 — `MANUSCRIPT_METHODS_AND_RESULTS.md`
| Change | Reason |
|---|---|
| Title, §1.1, §1.3, §1.4, §2.1–§2.3 and §3 terminology: outcome-informed, near-orthogonal, temporal validation in an earlier NHANES cycle, reference quarters, age top-code, current probability, associations rather than effects | Part 5 (each change and its reason: `audit/AUDIT_REPORT.md` §13.2) |
| §2.4 numbers replaced by the frozen-model temporal values; the refitted values are noted as superseded | D2: the text described a method its numbers did not use |
| Full-MetS OMRI-Clinical AUC 0.846 → 0.847 | Recomputed after D6 |
| §1.1 pregnancy counts; §1.2 design df, fasting verification, *t*-referenced tests; §2.4 BMI comparison; limitations 3 and 5–10 | Part 6, D12, C3, C4 |
| Methods sentence: B = 500 or B = 250 per table group | D16 |

The corrections still required before submission are listed in `OMRI_INDEPENDENT_AUDIT_REPORT.md` §12.3.

### D2 — `README.md`
- Headline results now use the audited, frozen and nested values.
- Terminology follows Part 5.
- Input limits, warnings and version 1.2 are described.
- Verification commands use `--boot 1000` (D17).
- The file table lists the new files and requirements.

### D3 — New audit deliverables
`OMRI_INDEPENDENT_AUDIT_REPORT.md`, `OMRI_REPAIR_CHANGELOG.md`, `OMRI_VALIDATION_RESULTS.md` (generated by `audit/make_validation_results.py` from the output files) and `OMRI_REPRODUCIBILITY_GUIDE.md`.

---

## E. Reproducibility and repository

| Change | Files | Original | Problem | Corrected | Tests / result |
|---|---|---|---|---|---|
| Data download | `download_nhanes.py` (new), `audit/nhanes_xpt_sha256.txt` | Phase 1 fetched only 7 files, unverified; Phase 3's 13 other files had no download route | Analysis could not be reproduced from documented inputs | Fetches all 24 CDC files and verifies SHA-256 | Clean room: 24 of 24 checksums matched |
| Dependencies | `requirements-analysis.txt`, `requirements-analysis.lock.txt` (new) | No requirements file | Environment undefined | Direct dependencies plus the exact frozen environment | Clean-room install; 53 of 53 tests passed |
| Audit import path (D17) | `audit/omri_audit_validation.py::_load_module`, `audit/make_reference_fixture.py::main` | `ModuleNotFoundError: omri_cv`; docs said `--boot 500` | Documented command failed | Code folder put on `sys.path`; docs give `--boot 1000` | 5 of 5 preserved result files reproduced byte for byte |
| Preserved outputs (D18) | `.gitignore` | Unanchored data-folder patterns | `audit/*_outputs/NHANES_*` would be dropped from a commit | Root-anchored patterns; participant-level file names ignored everywhere | `git check-ignore` confirms the evidence is included and participant rows are excluded |
| Deployment hygiene | `.vercelignore` | Excluded `tests/`, `*.zip`, `__pycache__/` | New audit and data-tooling files would be uploaded to the site | Also excludes `audit/`, `requirements-analysis*.txt` and `download_nhanes.py` | — |
| Output comparison | `audit/compare_outputs.py` (new) | — | No tool to compare a rerun with the preserved outputs | Byte and numeric comparison with tolerance | 56 of 56 preserved outputs identical |
| Data-quality audit | `audit/part6_data_quality.py` (new) | — | Weights, decoding, eligibility, pregnancy and bootstrap were unchecked | 11 output files | Executed; two runs byte-identical |
| Validation results | `audit/make_validation_results.py` (new) | — | — | Generates `OMRI_VALIDATION_RESULTS.md` from 26 output files with SHA-256 | Executed |

---

## E2. Late correction (Part 9)

| Change | Files | Original | Corrected | Reason |
|---|---|---|---|---|
| Under-40 O/E for OMRI-Clinical in 2017–2020 | `index.html` ("Scope & limits"), `MANUSCRIPT_METHODS_AND_RESULTS.md` (limitation 10), `audit/AUDIT_REPORT.md` §12 | 1.18 | 1.17 | The computed value is 1.17499 (`omri_clinical_calibration_subgroups.csv`), which rounds to 1.17. "1.18" came from dividing the two rounded percentages. No analysis changed. |

## F. Changes deliberately **not** made

| Not changed | Why |
|---|---|
| OMRI equations, coefficients, weights, standardisation and reference distributions | Frozen (safeguard 1) |
| OMRI-Clinical v1.1 calibration | It would change a frozen parameter; the proposal is kept separate (C10) |
| Pregnancy exclusion rule; lipid-medication routing (C13) | They would change the study population or an outcome definition (safeguard 4) |
| Bootstrap B = 250 in five tables (D16) | Changing it would break exact reproducibility of the preserved outputs; documented instead |
| Percentile CIs without a small-df correction | Disclosed (L1); the p-values already use *t* |
| Audit cross-check bootstrap without Rao-Wu rescaling (`audit/omri_audit_validation.py::psu_bootstrap_indices`) | Used only for the independent cross-check; kept so its preserved results reproduce |
| Index name "Obesity–Metabolic Risk" | Published identifier; a subtitle is suggested instead |
