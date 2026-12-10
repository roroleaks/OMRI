# OMRI — Final Remediation Report: confidence intervals, cholesterol-medication routing, laboratory assays

**Date:** 2026-12-10
**Baseline:** branch `main`, commit `feeafbf` (manuscript reconciliation merged).
**State of this work:** local working tree only. Nothing was committed, pushed, merged or deployed, and the live calculator was not changed.

Detailed reports:
- R1: [`OMRI_CONFIDENCE_INTERVAL_REMEDIATION.md`](OMRI_CONFIDENCE_INTERVAL_REMEDIATION.md)
- R2: [`OMRI_CHOLESTEROL_ROUTING_REMEDIATION.md`](OMRI_CHOLESTEROL_ROUTING_REMEDIATION.md)
- R3: [`OMRI_LAB_ASSAY_COMPARABILITY.md`](OMRI_LAB_ASSAY_COMPARABILITY.md)

Labels used: **Confirmed** (shown by an executed analysis or by the official documentation), **Inference** (a reasoned interpretation of confirmed findings), **Unresolved**, **Not performed**.

---

## 1. Executive summary

| Workstream | Outcome |
|---|---|
| **R1. Confidence intervals and design df** | **Confirmed and corrected.** Every bootstrap interval was a percentile interval that ignored the small design df (15 and 25). All 2,503 bootstrap intervals were recomputed from the stored replicates as design-based *t* intervals on an appropriate scale. They widened by a median 11 % (df 15) and 8 % (df 25), more than the earlier "5–9 %" warning. Point estimates, p values and all Holm-adjusted conclusions are unchanged. Four intervals that had excluded the null value now include it. |
| **R2. Cholesterol-medication routing** | **Confirmed against the codebooks and data.** The routing differs (`BPQ100D` behind `BPQ090D` in 2017–2020; `BPQ101D` asked of everyone in 2021–2023). The 272 discordant 2021–2023 responses were reproduced, and a comparable group of 281 was found in 2017–2020, which the earlier documentation had missed. Four sensitivity definitions were run. The primary definition is **defensible with a stated limitation**. One claim had to be softened: OMRI's temporal advantage over BMI for non-waist MetS is not robust to ignoring medication. |
| **R3. Laboratory assay comparability** | **Partly established.** Glucose: comparable. HbA1c: comparable per NCHS, with a threshold-sensitivity limitation at 5.7 %. Triglycerides: **method changed**, harmonisable with official NCHS equations; with harmonisation, OMRI-Clinical's under-prediction in 2017–2020 is larger (O/E 1.097 vs 1.067). HDL-C and insulin: **not verifiable from the available data or documentation.** |
| **Frozen model** | **Unchanged.** Hashes of `omri_frozen_spec.json`, `omri_calculator.py`, `assets/omri.js` and `omri_cv.py` match the pre-remediation baseline; the spec regenerates from the pipeline (31 of 31 checks). No model was refitted in the temporal-validation cohort. |
| **Readiness** | **Not publication-ready.** The three statistical issues are resolved or bounded, but an author decision on recalibration, unverified references R1–R5, the Declarations and independent external validation remain (§9). |

---

## 2. Phase 0 baseline

- Branch `claude/ui-polish-1796893426`, HEAD `feeafbf`. The only pre-existing uncommitted change was a CSS-only edit to `index.html` (interface polish awaiting your approval); it does not touch any analysis.
- Pre-remediation hashes of the frozen artefacts, analysis scripts and outputs: `audit/remediation_outputs/baseline/file_hashes_before_remediation.sha256`.
- Pre-remediation outputs preserved byte-for-byte: `audit/remediation_outputs/baseline/` (`NHANES_2021_2023_phase2`, `NHANES_2021_2023_phase3`, `manuscript_outputs`).
- The baseline pipeline was reproduced before any change, and its outputs matched the preserved audit copies (56 of 56).
- Authoritative pipeline: `phase2_survey_allometric_analysis.py` (allometry and frozen weights), `phase3_clinical_and_composite.py` (outcomes, models, internal and temporal validation, calibration, all bootstrap CIs), `audit/manuscript_reconciliation_analyses.py` (manuscript-only tables), `audit/part6_data_quality.py` (survey-design checks).
- Outcome construction: `phase3_clinical_and_composite.py`, `load_nhanes_cycle` (`on_lipid_meds`, laboratory variables) and `build_cohort` (`ep_*`).

---

## 3. Work performed

### 3.1 R1 — confidence intervals (code change)
- Added `design_t_ci`, `metric_scale`, `svy_auc_ci_cols` and `ci_extra` to `phase3_clinical_and_composite.py`. Every bootstrap CI now uses g⁻¹(g(θ̂) ± t_df,0.975 · SD_rep[g(θ̂*)]), with g = identity (AUC, differences, intercept, slope, Brier, NRI, IDI), log (O/E, OR) or logit (proportions), and df taken from the sample in which the statistic was computed (15 or 25).
- Every output keeps the superseded percentile limits (`ci_pct_*`) and records `se_rep`, `design_df` and `ci_scale`.
- The Rao–Wu bootstrap itself (PSU resampling within strata, m_h = n_h − 1, weights × n_h/m_h) was re-verified and left unchanged, so the replicates and the p values are identical.
- Taylor-linearised regression intervals (Phase 2 allometric exponents; normal-BMI odds ratios) already used *t*(df) and were left unchanged.
- `audit/manuscript_reconciliation_analyses.py` and `audit/part6_data_quality.py` use the same function; `phase2_survey_allometric_analysis.py` adds `design_df` and a *t* half-width column to its bootstrap summary.
- `audit/remediation_ci_comparison.py` compares all 2,503 intervals before and after, and asserts that no estimate or replicate changed.

### 3.2 R2 — cholesterol-medication routing (analysis; primary definition unchanged)
- Official codebooks `P_BPQ` and `BPQ_L` reviewed; wording, universes and skip patterns tabulated.
- Counts verified from the public files.
- `audit/remediation_cholesterol_routing.py` reconstructs the primary outcomes (asserted identical to the pipeline) and the sensitivity definitions D1s, D2, D3 and D4, fits each comparison model on 2021–2023 under each definition and applies it unchanged to 2017–2020. A routing-comparable subgroup (Analysis 4) was **not created**, because 2021–2023 lacks `BPQ060` and `BPQ090D`.
- No outcome definition in the pipeline was changed.

### 3.3 R3 — laboratory assays (analysis; no correction to the primary data)
- CDC/NCHS laboratory codebooks for both cycles reviewed (URLs in the R3 report).
- `audit/remediation_lab_assay.py` implements the official NCHS triglyceride forward and backward equations as sensitivity scenarios (T1, T2, and T2 at the equation's CI limits), threshold-fragility counts for HbA1c, HDL-C, glucose and TG, and worst-case bounds for the within-2021–2023 HbA1c and HDL-C instrument changes.
- No correction was invented or applied where NCHS recommends none. Original measurements are preserved; the primary analysis remains as measured.

### 3.4 Integration
- Full pipeline re-run (all exit code 0, 243 s): feasibility 1 s; Phase 2 6 s; Phase 3 161 s; data-quality checks 22 s; manuscript analyses 10 s; R1 comparison < 1 s; R2 27 s; R3 16 s.
- The 23 outputs whose intervals changed were preserved in `audit/remediation_outputs/after_remediation/`, and `audit/check_against_preserved.py` now compares against them first.
- `OMRI_VALIDATION_RESULTS.md` was regenerated from the outputs by `audit/make_validation_results.py`.
- Manuscript, README, reproducibility guide and earlier reports updated (§4).

---

## 4. Files changed

**Modified (tracked):**

| File | Change |
|---|---|
| `phase3_clinical_and_composite.py` | R1 interval method at every bootstrap CI site; extra CI columns |
| `phase2_survey_allometric_analysis.py` | `design_df` and *t* half-width columns in the bootstrap summary |
| `audit/manuscript_reconciliation_analyses.py` | R1 interval method |
| `audit/part6_data_quality.py` | R1 interval method in the seed-reproducibility checks; labels |
| `audit/check_against_preserved.py` | Compares against the post-remediation preserved outputs first |
| `audit/make_validation_results.py` | Interval description; R2 and R3 marked done in §9 |
| `audit/manuscript_outputs/omri_clinical_cross_endpoint.csv`, `audit/manuscript_outputs/pure_score_paired_auc.csv`, `audit/part6_outputs/bootstrap_checks.csv` | Regenerated (intervals only) |
| `MANUSCRIPT_METHODS_AND_RESULTS.md` | 164 interval values replaced from the outputs; status header, abstract, §2.4 and Table 1, §2.11, Table 6 caption, §3.8, §3.13, §4.4, limitations 11, 13, 14, Conclusion, figure legends |
| `OMRI_VALIDATION_RESULTS.md` | Regenerated |
| `README.md` | OMRI-Clinical intervals; limitations |
| `OMRI_REPRODUCIBILITY_GUIDE.md` | New §5b with the three remediation commands |
| `OMRI_FINAL_MANUSCRIPT_RECONCILIATION.md`, `OMRI_INDEPENDENT_AUDIT_REPORT.md`, `OMRI_REPAIR_CHANGELOG.md`, `audit/AUDIT_REPORT.md` | Dated update note pointing to this report (historical text kept) |
| `index.html` | **Not part of this task**: the earlier CSS-only interface polish, still awaiting approval |

**Created:**
- `audit/OMRI_CONFIDENCE_INTERVAL_REMEDIATION.md`, `audit/OMRI_CHOLESTEROL_ROUTING_REMEDIATION.md`, `audit/OMRI_LAB_ASSAY_COMPARABILITY.md`, `audit/OMRI_FINAL_REMEDIATION_REPORT.md`
- `audit/remediation_ci_comparison.py`, `audit/remediation_cholesterol_routing.py`, `audit/remediation_lab_assay.py`
- `audit/remediation_outputs/` — `baseline/`, `after_remediation/`, `ci/` (6 CSVs, including `manuscript_ci_replacements.csv`), `cholesterol_routing/` (9 CSVs), `lab_assay/` (10 CSVs)
- `tests/test_remediation.py` (25 tests; 4 added in the PR #2 follow-up)

**Not changed:** `omri_frozen_spec.json`, `omri_calculator.py`, `assets/omri.js`, `omri_cv.py`, `phase1`/feasibility scripts, `download_nhanes.py`, every outcome definition.

The untracked `ui-polish-before-after-mobile.png` in the repository root is a screenshot from the interface task and should not be committed.

---

## 5. Important numerical changes

### 5.1 Intervals (R1) — confirmed
| Quantity | Before (percentile) | After (design *t*) |
|---|---|---|
| Median width change, df 15 / df 25 | — | +11.4 % / +7.8 % (identity scale); range −3.7 % to +82 % |
| OMRI-Clinical AUC, 2017–2020 | 0.807 (0.788–0.825) | 0.807 (0.787–0.826) |
| OMRI-Clinical O/E, 2017–2020 | 1.067 (1.030–1.109) | 1.067 (1.023–1.112) |
| OMRI-Clinical calibration-in-the-large | 0.187 | 0.187 (0.064–0.309) |
| OMRI-Clinical slope | 0.92 (0.83–1.02) | 0.920 (0.823–1.017) |
| O/E, ages 18–39 | 1.17 (1.05–1.28) | 1.17 (1.06–1.30) |

Intervals that no longer exclude the null value:
1. Full MetS calibration intercept, Age×Sex+OMRI, 2017–2020: 0.148 → (−0.002, 0.298).
2. Diabetes slope, Age×Sex only, 2017–2020: 1.099 → (0.981, 1.217).
3. Nested internal dysglycemia OMRI − WHtR: +0.004 → (−0.000, 0.008).
4. 2021–2023 normal-BMI dyslipidemia OMRI-Anthro − WHtR: −0.054 → (−0.112, +0.004).

Holm-adjusted temporal conclusions (14 comparisons) are unchanged: OMRI exceeds BMI only for full MetS (p_Holm 0.007) and diabetes (0.002), and never exceeds WHtR.

### 5.2 Cholesterol medication (R2) — confirmed
- Discordant responses: 272 in 2021–2023 (257 "No", 15 "Don't know" to the diagnosis item); **281 in 2017–2020**.
- Weighted medication use without a reported diagnosis: 3.24 % (2.69–3.90) vs 3.79 % (2.56–5.57).
- D2 (harmonised) changes prevalence by ≤ 1.7 points; AUCs by ≤ 0.014 (OMRI) and ≤ 0.020 (comparators).
- Non-waist MetS excess in 2017–2020: 3.5 points (D1), 4.4 points (D3).
- OMRI − BMI, non-waist MetS, 2017–2020: +0.012 (D1) vs +0.008 (−0.002, +0.019) under D3.
- Age×Sex+OMRI non-waist MetS O/E, 2017–2020: 1.067 (D1), 1.063 (D2), 1.089 (D3), 1.106 (D4).

### 5.3 Laboratory assays (R3) — confirmed
- TG ≥ 150 as measured: 21.1 % (2021–2023, new method) vs 19.5 % (2017–2020, old). New 150 ≡ old 134.6; old 150 ≡ new 165.8 mg/dL.
- T2 (2017–2020 on the new scale, frozen models): OMRI-Clinical O/E **1.097 (1.055–1.141)**, intercept 0.270 (0.152–0.389); full MetS O/E 1.076, intercept 0.208 (0.063–0.353); dyslipidemia O/E 1.049 (1.012–1.087); non-waist MetS gap 5.0 points. AUCs change ≤ 0.004; paired differences ≤ 0.002.
- HbA1c: 14.8 % of each cycle within one reporting unit of 5.7 %; worst-case within-cycle bound raises 2021–2023 dysglycemia from 34.5 % to 42.5 % (a bound, not a correction).
- HDL-C: 3.2 % and 2.7 % of participants would change class if values were 0.91 % lower.

---

## 6. Scientific consequences

- **Confirmed:** the statistical conclusions on discrimination do not depend on the interval method, on the medication definition (except non-waist MetS vs BMI) or on triglyceride harmonisation. OMRI's position relative to WHtR is unchanged: no significant advantage in temporal validation.
- **Confirmed:** OMRI-Clinical's under-prediction in 2017–2020 is not an artefact of medication routing and is **understated** by the as-measured analysis; on a common TG scale it is O/E 1.097.
- **Confirmed:** the full-MetS calibration finding is borderline as measured (intercept CI includes 0) but not after official TG harmonisation (0.063–0.353). The manuscript reports both.
- **Inference:** any recalibration of OMRI-Clinical to 2017–2020 or to pooled data should first harmonise TG; the existing v1.2-candidate proposal was estimated on as-measured values and would partly absorb an assay artefact.
- **Inference:** the remaining cross-cycle calibration gap is consistent with a genuine difference in MetS prevalence at a given age and sex between the pre- and post-pandemic cycles, but these data cannot separate that from unmeasured differences.
- **Manuscript claims softened:** "both MetS definitions under-predicted by every model" (now: non-waist clearly; full MetS borderline as measured); OMRI vs BMI for non-waist MetS (not robust to medication definition); the earlier statement that laboratory comparability was "not verified" replaced by the R3 findings.

---

## 7. Tests and checks executed (all on 2026-12-10, after the final edits)

| Check | Command | Result |
|---|---|---|
| Full test suite, analysis environment | `python -m unittest discover -s tests` (venv with the analysis packages) | **78 tests, OK** (0 skipped; re-run after the PR #2 follow-up) |
| Full test suite, system Python (no analysis packages) | `python3 -m unittest discover -s tests` | **78 tests, OK (36 skipped** for missing pyreadstat/scipy/data) |
| New remediation tests | `tests/test_remediation.py` (25 tests, included above) | Pass: frozen-artefact hashes; *t* interval maths, scales and boundary fallback; agreement of CI with t p value; per-sample df; Rao–Wu PSU-within-stratum draws and weight rescaling; medication status coding in both cycles; missing never coded "no" in D1s; D1–D4 classification; NCHS TG equations and threshold arithmetic; cycle-specific TG variable names; no temporal refitting (O/E 1.0669 reproduced from stage-3 outputs); CI remediation changed only intervals (≤ 1e-12); `design_df` 15/25 in outputs |
| Frozen specification regenerates | `audit/part8_verify_spec.py --generated …` | **31 of 31** (max difference 8.7 × 10⁻¹¹) |
| Frozen artefacts unchanged | `sha256sum -c audit/remediation_outputs/baseline/file_hashes_before_remediation.sha256` | spec, `omri_calculator.py`, `assets/omri.js`, `omri_cv.py`: **OK** |
| Outputs vs preserved copies | `audit/check_against_preserved.py` | **56 of 56 identical**; participant-level hashes **4 of 4** |
| Remediation outputs reproducible | re-run of the three remediation scripts and manuscript analyses | **28 files byte-identical** |
| Code quality | `python3 -m pyflakes *.py tests/*.py audit/*.py`; `py_compile` | **clean**; **OK** |
| JavaScript syntax | `node --check assets/omri.js` | **OK** |

No test was skipped in the analysis environment, and none failed.

---

## 8. Analyses not performed

- **Routing-comparable subgroup (R2 Analysis 4):** not created; the defining items are absent from 2021–2023. *Not verifiable from the available data or documentation.*
- **Blood-pressure medication routing** (`BPQ050A` vs `BPQ150`): documented, not quantified.
- **Laboratory procedure manuals (PDF):** not reviewed; calibrator traceability and drift statements *not verifiable from the documentation reviewed.*
- **Bootstrap that refits the derivation models in each replicate**, decision-curve analysis and race/ethnicity subgroups: not run (outside this remediation's scope).

---

## 9. Unresolved issues and readiness

| Issue | Status |
|---|---|
| Recalibration of OMRI-Clinical (and whether to harmonise TG first) | **AUTHOR DECISION REQUIRED** |
| HDL-C and insulin cross-cycle comparability | **Unresolved — not verifiable from CDC/NCHS documentation** |
| HbA1c within-2021–2023 instrument assignment | **Unresolved — not in the public files** |
| Individual-level equivalence of `BPQ100D` and `BPQ101D` | **Unresolved — not verifiable** |
| Five methods references (R1–R5) not verified in PubMed | **AUTHOR INPUT REQUIRED** |
| Declarations (authors, funding, ethics) | **AUTHOR INPUT REQUIRED** |
| Validation in an independent, non-NHANES population | **Not possible with these data** |
| Live calculator text mentions only the as-measured 3-point under-prediction | Not changed (deployment not authorised) |

**Readiness assessment.** The acceptance criteria for the three workstreams are met: intervals were recalculated from the replicates with design df; the routing discrepancy was verified against the codebooks and the data, and sensitivity analyses were run; assay methods were checked against official documentation, and the only official harmonisation (triglycerides) was implemented as a sensitivity analysis; the pipeline was re-run and every changed number in the manuscript traces to an output file. **The manuscript is nevertheless not ready for submission**, because of the open author decision, the unverified references and declarations, and the absence of independent external validation.

## Follow-up (PR #2 review, 2026-12-10): one primary p value per comparison

**Problem (reviewer finding).** `svy_nri_idi()` in `phase3_clinical_and_composite.py` returned two p values for each NRI and IDI: `nri_p`/`idi_p` (normal reference, bootstrap SD with ddof = 0) and `nri_p_t_df`/`idi_p_t_df` (design-df *t*, ddof = 1). Both were Holm-adjusted, so the outputs held two competing inferential results. The AUC-difference tables had the same pattern (`p_value_wald`, `p_value_holm_14` beside `p_value_t_df`, `p_value_t_df_holm_14`), and the NRI labels in `stage3_external_validation_auc.csv` embedded the normal p value.

**Decision.** The design-df *t* p value is primary. It uses the same bootstrap SE (ddof = 1) and the same *t*(design df) reference as the corrected intervals, so an interval excludes the null exactly when the unadjusted p value is below 0.05. A normal reference ignores the 15 or 25 design df and is anti-conservative.

**Change (code only; no estimate, SE or interval changed).**
- `svy_nri_idi()` now returns `nri_p_t_df`, `idi_p_t_df` (primary), `design_df` and `p_method`; the normal values are kept only as `nri_p_normal_ref_supplementary`, `idi_p_normal_ref_supplementary`.
- Holm columns: primary `nri_p_t_df_holm_14`, `idi_p_t_df_holm_14` (Stage 3, 14 comparisons per cohort) and `nri_p_t_df_holm`, `idi_p_t_df_holm` (Stage 1, 12 comparisons; new); supplementary `*_normal_ref_holm_14_supplementary`.
- AUC-difference tables: `p_value_wald` → `p_value_normal_ref_supplementary`, `p_value_holm_14` → `p_value_normal_ref_holm_14_supplementary`; `p_value_t_df_holm_14` stays primary; `p_method` added.
- NRI labels in `stage3_external_validation_auc.csv` now quote the *t* p value (`p_t25=` / `p_t15=`).
- Every renamed column holds exactly the values it held before (checked cell by cell); all *t* p values and Holm values are unchanged.

**Effect on conclusions.** The manuscript (Table 9) already quoted the *t*-based Holm values, so no manuscript claim changes. Under the supplementary normal reference, one 2017–2020 comparison would have crossed 0.05: NRI of OMRI over BMI for hypertension (p_Holm 0.066 primary vs 0.044 normal). In the 2021–2023 apparent rows, IDI over WHtR for dysglycemia would have crossed (0.074 vs 0.033); the manuscript does not report that row.

**Tests.** `tests/test_remediation.py::TestPrimaryPValuesAreDesignT` (4 tests) checks the returned keys and *t* computation, that normal-reference p values appear in the source only in `*_supplementary` columns, that the outputs contain no obsolete columns and that every Holm column equals `holm_adjust` of its primary column, and that Table 9 quotes the primary values. A deliberate re-introduction of an `nri_p` column was caught.

**Not changed.** `audit/omri_audit_validation.py` (the historical Part 1 script) still uses a normal reference in `paired_auc_diff`; its outputs in `audit/validation_results/` are preserved as a historical record and are not cited by the manuscript.
