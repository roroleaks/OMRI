# OMRI — Remediation R1: confidence intervals and complex-survey degrees of freedom

Status: **implemented, executed and verified** (10 December 2026, working tree based on `main` @ `feeafbf`).
Every number below comes from files written by the analysis code on the real NHANES data. Nothing was widened by a fixed factor.

| Item | Where |
|---|---|
| Corrected interval code | `phase3_clinical_and_composite.py`: `design_t_ci`, `metric_scale`, `svy_auc_ci_cols`, `ci_extra`, `CI_METHOD`; all bootstrap CI call sites |
| Other changed scripts | `phase2_survey_allometric_analysis.py` (`run_survey_bootstrap`), `audit/manuscript_reconciliation_analyses.py` |
| Comparison script | `audit/remediation_ci_comparison.py` |
| Comparison outputs | `audit/remediation_outputs/ci/` (`ci_comparison_all.csv`: 2,503 intervals; `ci_comparison_summary.csv`; `ci_comparison_by_file.csv`; `ci_zero_exclusion_changes.csv`; `ci_identity_checks.csv`) |
| Pre-remediation outputs (preserved) | `audit/remediation_outputs/baseline/` + `file_hashes_before_remediation.sha256` |
| Tests | `tests/test_remediation.py` (design df, t quantiles, scales, boundary behaviour, Rao–Wu strata/PSU handling) |

---

## 1. Original problem

The reconciliation report (`OMRI_FINAL_MANUSCRIPT_RECONCILIATION.md`) and audit §14.5 recorded that every
bootstrap-based 95 % CI in the project was a **percentile** interval of Rao–Wu PSU-bootstrap replicates. A percentile
interval behaves like estimate ± 1.96 × SE. It has no small-sample correction for the design degrees of freedom, which are
only 15 (2021–2023: 15 strata × 2 PSUs) and 25 (2017–2020: 49 PSUs in 24 strata). The bootstrap p-values had already been
moved to t(design df) in audit D12, so the CIs and p-values were inconsistent. The warning estimated the intervals to be
"about 5–9 % too narrow".

## 2. Inventory of the intervals and how each was estimated

| Estimate family | Point estimate | Variance | Strata & PSU | Weights | df / critical value **before** | Status |
|---|---|---|---|---|---|---|
| Phase 2 survey-weighted regression coefficients (allometric exponents, metabolic regressions) | weighted LS / survey logit | Taylor linearisation (`svy_wls`, `svy_logit`) | yes | WT_MEC / WT_FAST / WT_PHLEB | t(15) | **already correct; unchanged** |
| ORs per SD in the normal-BMI subgroup (`stage2_normal_bmi_*_or.csv`) | survey logit | Taylor | yes | fasting / phlebotomy | t(fit df) | **already correct; unchanged** |
| Weighted prevalences in R2/R3 sensitivity tables | survey mean | Taylor | yes | WT_FAST | logit-scale t(df) | new, correct by construction |
| AUCs (apparent, nested CV, OOF, normal-BMI, temporal) | weighted Mann–Whitney | Rao–Wu PSU bootstrap | yes | analysis weight × replicate factor | **percentile** (≈ normal) | **corrected** |
| Paired AUC differences | as above | bootstrap (paired replicates) | yes | as above | percentile | **corrected** |
| Calibration intercept, slope, Brier, scaled Brier | weighted logistic recalibration / weighted mean | bootstrap | yes | as above | percentile | **corrected** |
| O/E ratios | weighted means ratio | bootstrap | yes | as above | percentile | **corrected (log scale)** |
| Observed proportion, mean predicted, sensitivity, specificity, PPV, NPV, decile observed proportions | weighted means | bootstrap | yes | as above | percentile | **corrected (logit scale)** |
| Continuous NRI, IDI | weighted | bootstrap | yes | as above | percentile | **corrected** |
| Recalibration-proposal coefficients (a, b) | weighted logit | bootstrap | yes | as above | percentile | **corrected** |
| Phase 2 bootstrap stability of exponents | — | Phase 2 Rao–Wu bootstrap | yes | WT_MEC | SD only | **t(15) half-width added** |

**Point estimation, weights, strata and PSUs.** These were already verified in audit Part 6 (§14.1–14.6), and this
remediation re-checked them:
- every analysis sample keeps all strata and PSUs (15/30 and 24/49), so subsetting equals domain estimation;
- PSU identity is the (`SDMVSTRA`, `SDMVPSU`) pair;
- replicates draw m_h = n_h − 1 PSUs per stratum and rescale weights by n_h/m_h, giving unbiased totals (1.001 and 1.000);
- the Rao–Wu bootstrap variance matches the Taylor variance within 0.1–3 %. For 2021–2023 this was checked by exact
  enumeration of all 2¹⁵ replicates; for a weighted total with two PSUs per stratum the two are algebraically identical.

The bootstrap therefore estimates the **variance** correctly. What was wrong was only how intervals were formed from it.

**Is the Rao–Wu bootstrap appropriate for each estimator?**
- It is the standard replication method for stratified multistage designs with few PSUs per stratum. It is valid for
  smooth functions of weighted totals: means, ratios, regression and logistic coefficients, Brier, O/E.
- For the AUC it is a smooth-enough U-statistic. For calibration slope and intercept it treats the predictions of the
  frozen models as fixed, which is correct for frozen-model temporal validation: the models are not refitted.
- For nested CV, the fold derivation is repeated inside each fold. The bootstrap then resamples PSUs of the pooled
  out-of-fold predictions, conditional on the fitted fold models. This does not capture the variability of re-deriving
  the model, which is a stated limitation.
- No ordinary participant-level bootstrap is used anywhere (checked: every call goes through `rao_wu_replicates` or
  Phase 2's PSU bootstrap).

**Design df per analysis.** The df are not a single universal value. Each interval uses `design_df(strata, psu)` = number of
PSUs − number of strata computed on **its own analysis sample**, and the value is written to a `design_df` column. In practice every sample has df 15
(2021–2023) or 25 (2017–2020), because no stratum loses a PSU (`audit/part6_outputs/design.csv`).

## 3. Root cause

`np.percentile(replicates, [2.5, 97.5])` was used for every bootstrap interval (`svy_auc_ci` and inline equivalents).
The p-values used t(df) after D12, but the intervals were never changed to match.

## 4. Method selected

A **design-based t interval from the bootstrap standard error, on a suitable scale**:

  CI = g⁻¹( g(θ̂) ± t(df, 0.975) × SD_b[ g(θ̂*_b) ] )

- **g = identity** for AUCs, AUC differences, calibration intercept and slope, Brier, scaled Brier, NRI, IDI and regression coefficients.
- **g = log** for O/E ratios and ORs, which are positive and multiplicative.
- **g = logit** for proportions: observed and predicted prevalence, sensitivity, specificity, PPV, NPV and decile observed proportions.
- **df** is the design df of the analysis sample, and θ*_b are the same Rao–Wu replicates as before (same seeds).
- When a proportion's replicates touch 0 or 1, the logit is undefined. The interval is then computed on the identity
  scale and truncated to [0, 1]; this is labelled "identity (boundary fallback, truncated)" in `ci_scale`.
- The original percentile limits are kept beside the new ones (`*_ci_pct_low/high`). Every output also records `se_rep`,
  `t_crit`, `design_df` and `ci_scale`.

Why this and not a wider percentile interval or a bootstrap-t:
- It matches the inferential rule already used for the p-values, so a CI excludes the null exactly when p < 0.05 (checked).
- It matches the Taylor-based t intervals used for the regressions.
- The studentized bootstrap would need a nested bootstrap inside each of 500–1,000 replicates. With only 15 or 25 df, the
  variance-of-variance it relies on is itself badly estimated.

## 5. Verification that only the intervals changed

`ci_identity_checks.csv`, for all 23 estimate columns in 19 output files:
- **maximum change in any point estimate: 0.0;**
- **maximum difference between the original percentile limits and the percentile limits recomputed from the new run:
  2.2 × 10⁻¹⁶ (floating-point rounding only).**

So the replicates are identical to the pre-remediation run and only the interval construction differs. The script
stops with an error if either check fails.

## 6. Results: original versus corrected

**2,503 intervals** were compared (1,327 at df 15, 1,176 at df 25; 1,013 on the identity scale, 70 log, 1,420 logit). The relative change in width is
(corrected width / original width − 1) × 100:

| design df | scale | n | median | 5th pct | 95th pct | min | max |
|---|---|---|---|---|---|---|---|
| 15 | identity | 582 | +11.4 % | +6.1 % | +19.8 % | +2.3 % | +27.3 % |
| 15 | log | 35 | +10.5 % | +7.4 % | +12.5 % | +4.9 % | +15.2 % |
| 15 | logit | 707 | +11.7 % | +6.5 % | +21.8 % | +1.7 % | +82.1 % |
| 25 | identity | 431 | +7.8 % | +2.2 % | +14.1 % | −1.8 % | +20.4 % |
| 25 | log | 35 | +7.2 % | +2.1 % | +12.0 % | +0.6 % | +12.5 % |
| 25 | logit | 710 | +8.3 % | +3.2 % | +16.6 % | −3.7 % | +73.9 % |

(`ci_comparison_summary.csv`; 3 intervals of zero original width — observed proportion 0 in the lowest decile of three 2021–2023 calibration tables — are excluded from the percentages, so the table covers 2,500. The by-file medians
are in `ci_comparison_by_file.csv`.)

Selected headline intervals:

| Estimate | Point | Original 95 % CI | Corrected 95 % CI | Width change | df |
|---|---|---|---|---|---|
| OMRI-Clinical AUC, 2017–2020 (frozen) | 0.807 | 0.788–0.827 | 0.786–0.828 | +4.9 % | 25 |
| OMRI-Clinical O/E, 2017–2020 | 1.067 | 1.027–1.110 | 1.024–1.111 | +4.6 % | 25 |
| OMRI-Clinical calibration-in-the-large, 2017–2020 | 0.187 | 0.075–0.307 | 0.066–0.307 | +3.9 % | 25 |
| OMRI-Clinical calibration slope, 2017–2020 | 0.920 | 0.839–1.029 | 0.819–1.021 | +6.6 % | 25 |
| OMRI-Clinical AUC, 2021–2023 (apparent) | 0.825 | 0.805–0.841 | 0.805–0.844 | +7.8 % | 15 |
| Age×Sex+OMRI, full MetS AUC, 2017–2020 | 0.856 | 0.837–0.874 | 0.835–0.876 | +9.6 % | 25 |
| Temporal ΔAUC OMRI − BMI, full MetS | +0.018 | +0.009 to +0.026 | +0.009 to +0.027 | +12.1 % | 25 |
| Temporal ΔAUC OMRI − WHtR, non-waist MetS | +0.006 | +0.001 to +0.011 | +0.000 to +0.012 | +9.6 % | 25 |
| Nested ΔAUC OMRI − WHtR, diabetes | +0.011 | +0.004 to +0.017 | +0.003 to +0.018 | +21.9 % | 15 |

(Point estimates and limits are from `ci_comparison_all.csv`, rounded to 3 decimals. In the second-last row both lower
limits are +0.0005 and +0.0004, which round to +0.001 and +0.000.)

**Same estimate, more than one interval.** The OMRI-Clinical 2017–2020 rows above come from
`stage3_frozen_omri_clinical_calibration.csv` (bootstrap seed 17). The same point estimates are also bootstrapped
independently in `omri_clinical_calibration_metrics.csv` (seed 31; AUC 0.787–0.826, O/E 1.023–1.112, intercept
0.064–0.309, slope 0.823–1.017) and in the R2/R3 sensitivity scripts (seed 2031; O/E 1.021–1.114). The differences are
Monte Carlo error of B = 500 (at most 0.008 in any limit: the calibration-intercept lower limit, 0.059 vs 0.066). The manuscript quotes `omri_clinical_calibration_metrics.csv` for
the primary OMRI-Clinical results and the R2/R3 files only when comparing sensitivity definitions with each other.

### 6.1 Intervals whose conclusion changed (null value no longer excluded)

| # | Estimate | Point | Original | Corrected | Consequence |
|---|---|---|---|---|---|
| 1 | Full MetS, 2017–2020, frozen Age×Sex+OMRI, **calibration intercept** | 0.148 | 0.010 to 0.280 | **−0.002 to 0.298** | "Both MetS endpoints are significantly under-predicted" no longer holds for full MetS. O/E 1.054 (1.001–1.111) still excludes 1, narrowly. Non-waist MetS remains clearly under-predicted (0.187, 0.059–0.315). |
| 2 | Diabetes, 2017–2020, Age×Sex-only model, calibration slope | 1.099 | 1.005 to 1.221 | 0.981 to 1.217 | Comparator model only; not interpreted. |
| 3 | Nested CV ΔAUC OMRI − WHtR, dysglycemia | +0.004 | 0.000 to 0.007 | −0.000 to 0.008 | Consistent with its Holm-adjusted p already being > 0.05 (D12); internal advantage over WHtR remains on 3 of 7 endpoints by the Holm criterion. |
| 4 | 2021–2023 normal-BMI, ΔAUC OMRI-Anthro − WHtR, dyslipidemia | −0.054 | −0.101 to −0.002 | −0.112 to +0.004 | WHtR's advantage in this subgroup is no longer nominally significant for dyslipidemia. It remains the point estimate, and the manuscript still states that WHtR is not beaten. |

No interval moved from including to excluding its null value.

## 7. Was the "5–9 %" warning confirmed?

**Confirmed in direction, underestimated in size.**

- The warning used the pure ratio of critical values: t₀.₉₇₅,₁₅ / 1.96 = 2.131/1.960 = **+8.7 %**, and t₀.₉₇₅,₂₅ / 1.96 = 2.060/1.960 = **+5.1 %**.
- The observed median widenings are **+11.4 to +11.7 % (df 15)** and **+7.2 to +8.3 % (df 25)**.
- About 3 percentage points of the excess come from a second effect: the bootstrap distributions of these statistics are
  slightly short-tailed, so their 2.5–97.5 percentile range was narrower than ±1.96 SD.
- For small decile proportions on the logit scale the change is far larger (up to +82 %), because the percentile interval
  of a skewed proportion near 0 is short. There the logit interval is the more appropriate one.
- A few df-25 intervals became slightly narrower (minimum −3.7 %), where the bootstrap distribution was skewed or long-tailed.

## 8. Manuscript and interpretation changes required (applied in `MANUSCRIPT_METHODS_AND_RESULTS.md`)

1. **§2.11, Methods:** state the interval method, the scales and the per-sample df.
2. **All tables and text:** every bootstrap CI is replaced by its corrected value. Point estimates do not change.
3. **Full MetS calibration:** the claim that both MetS definitions were significantly under-predicted is softened.
   Non-waist MetS is clearly under-predicted. For full MetS, O/E 1.054 (1.001–1.111) is borderline, and its
   calibration intercept CI includes 0.
4. **Normal-BMI dyslipidemia, WHtR vs OMRI-Anthro:** the result is reported as not nominally significant. The direction
   is unchanged: WHtR ≥ OMRI-Anthro.
5. **No change to any superiority conclusion:**
   - The Holm-adjusted temporal comparisons still show OMRI > BMI for full MetS and diabetes only, and OMRI ≯ WHtR anywhere.
   - These p-values were already computed with t(df) in D12, and the corrected CIs now agree with them.

## 9. Remaining limitations

- **Monte Carlo error.** With B = 500 (1,000 for the manuscript reconciliation tables; 250 for five Stage 1–2 tables,
  audit D16), each interval limit has a Monte Carlo SD of about 0.001–0.002 (§14.6). Limits are reproducible exactly with
  the fixed seeds.
- **Nested CV intervals** are conditional on the fitted fold models (see §2).
- **Few PSUs.** With 15 df, the bootstrap SD itself is estimated from only 30 PSUs. The t multiplier accounts for this in
  the usual design-based way; no further small-sample correction is available without stronger assumptions.
- **Boundary cases.** Proportions with replicates at 0 or 1 use a truncated identity interval, which is conservative but not exact.
- **Phase 2 regressions** are Taylor-based and were already correct. The Phase 2 bootstrap-stability table now also
  reports a t(15) half-width, but the manuscript's Phase 2 CIs come from the Taylor fits.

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
