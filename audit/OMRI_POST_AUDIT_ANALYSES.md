# OMRI — Post-audit analyses S-03, S-04 and S-05

**Status:** exploratory sensitivity and descriptive analyses. Frozen model unchanged; nothing in the pipeline, frozen specification or calculators was modified. Every number below is read from the CSV files named in each section.

**Design and inference (all three analyses).**
- NHANES weights (MEC, fasting or phlebotomy weight as each endpoint requires), strata `SDMVSTRA` and PSUs `SDMVPSU`.
- Design degrees of freedom: 15 (2021–2023: 15 strata × 2 PSUs) and 25 (2017–2020: 49 PSUs − 24 strata).
- Proportions and means: Taylor-linearised SEs, *t*(design df) intervals; proportions on the logit scale.
- AUCs, AUC differences and calibration metrics: Rao–Wu rescaled PSU bootstrap (B = 500, seed 2031), design-based *t* intervals and *t*-based p values, exactly as in the audited pipeline.
- Subgroup (domain) estimates: replicates drawn over the full design, statistic computed within the domain.

| Analysis | Script | Outputs |
|---|---|---|
| S-03 BP-medication routing | `audit/post_audit/s03_bp_medication_routing.py` | `audit/post_audit_outputs/s03_bp_routing/` (10 files) |
| S-04 missing measurements | `audit/post_audit/s04_missingness.py`, `audit/post_audit/s04b_prevalence_bounds.py` | `audit/post_audit_outputs/s04_missingness/` (9 files) |
| S-05 race and ethnicity | `audit/post_audit/s05_race_ethnicity.py` | `audit/post_audit_outputs/s05_race_ethnicity/` (4 files) |

Each script asserts, before analysing, that its reconstruction of the cohort and endpoints reproduces the pipeline's own analysis file exactly.

---

## S-03 Blood-pressure medication routing

### Variable mapping and routing (verified in the public files)

| | 2021–2023 (`BPQ_L`) | 2017–March 2020 (`P_BPQ`) |
|---|---|---|
| Diagnosis item | `BPQ020` Ever told you had high blood pressure | `BPQ020` (same wording) |
| Gate item | none | `BPQ040A` Ever told to take prescription for hypertension (asked if `BPQ020 = 1`) |
| Medication item | `BPQ150` Now taking prescribed medicine for high blood pressure (asked if `BPQ020 = 1`) | `BPQ050A` Now taking prescribed medicine (asked if `BPQ040A = 1`) |
| Answered outside routing | `BPQ150` answered while `BPQ020 ≠ 1`: 0 | `BPQ040A` while `BPQ020 ≠ 1`: 0; `BPQ050A` while `BPQ040A ≠ 1`: 0 |
| Asked | 2,969 | `BPQ040A`: 3,597 |
| Yes | 2,442 | 2,786 |
| Extra routed-out group | — | `BPQ040A = 2` (told high BP, never told to take medicine): 314 in file, 269 in cohort, 107 in MetS sample |

Source: `routing_verified_counts.csv`.

**Consequence.** In 2017–2020, people told they had hypertension but never told to take medicine are never asked about current medication and are coded "not on medication". In 2021–2023 the equivalent people are asked directly. A person in this situation who nevertheless takes medication would be classified differently between cycles. The direction of the effect is towards fewer medication-defined cases in 2017–2020. The public files do not allow an exact count of such people in 2021–2023 because the gate item does not exist there.

**Medication status in the analysis samples** (weighted, `bp_medication_prevalence.csv`):

| | 2021–2023 | 2017–2020 |
|---|---|---|
| On BP medication, hypertension sample | 24.19 % (22.56–25.91) | 24.90 % (22.90–27.02) |
| Status unknown, hypertension sample (n) | 6 | 12 |
| Hypertensive by medication alone (measured BP < 130/80) | 10.09 % (9.09–11.17) | 11.93 % (10.94–12.99) |

### Sensitivity definitions

| Code | Hypertension definition | Purpose |
|---|---|---|
| B1 | Primary: measured SBP ≥ 130 or DBP ≥ 80, or on BP medication (unknown status treated as not on medication) | Reproduces the pipeline exactly (asserted) |
| B1s | As B1, but unknown medication status set to missing | Never converts unknown into "no" |
| B3 | Measured BP only; medication ignored | Removes the routed item entirely; a different construct (measured, not treated-or-untreated, hypertension) |
| B4 | Measured BP, restricted to people not on BP medication | Removes treated participants |

The MetS blood-pressure component (SBP ≥ 130 or DBP ≥ 85, or medication) was redefined the same way. For every definition the age × sex + index models were re-fitted on 2021–2023 under that definition and applied unchanged to 2017–2020; OMRI-Clinical v1.1 itself was never refitted.

### Results

**Prevalence** (weighted %, 2021–2023 / 2017–2020; `sensitivity_prevalence.csv`):

| Endpoint | B1 | B3 | B4 |
|---|---|---|---|
| Hypertension | 47.3 / 48.4 | 37.4 / 37.0 | 30.5 / 31.3 |
| Non-waist MetS | 47.7 / 51.2 | 43.7 / 48.0 | 35.1 / 38.4 |
| Full MetS | 40.4 / 43.0 | 36.3 / 39.4 | 27.9 / 29.8 |

B1s was identical to B1 for both MetS endpoints and differed by ≤ 0.03 points for hypertension. The cross-cycle excess of non-waist MetS was 3.5 points under B1 and 4.3 points under B3, so it is not produced by the medication routing.

**Discrimination, 2017–2020, frozen models** (AUC; `sensitivity_auc.csv`):

| Endpoint | Definition | Age × sex + OMRI | + BMI | + WHtR | Age × sex |
|---|---|---|---|---|---|
| Non-waist MetS | B1 | 0.807 | 0.794 | 0.800 | 0.737 |
| | B3 | 0.790 | 0.772 | 0.783 | 0.716 |
| Hypertension | B1 | 0.793 | 0.788 | 0.791 | 0.759 |
| | B3 | 0.693 | 0.685 | 0.691 | 0.662 |
| | B4 | 0.707 | 0.703 | 0.707 | 0.672 |

Removing medication lowers every model's AUC for hypertension by 0.08–0.10, because medication use is strongly age-related and partly carries the age signal. The ranking OMRI ≥ WHtR > BMI > age × sex is unchanged.

**Paired AUC differences, 2017–2020** (Holm within the 6 comparisons of this analysis; `sensitivity_paired_auc_differences.csv`):

| Endpoint | Comparison | B1 | B3 | B4 |
|---|---|---|---|---|
| Non-waist MetS | OMRI − BMI | +0.012 (p_Holm 0.030) | +0.018 (0.001) | +0.017 (0.020) |
| | OMRI − WHtR | +0.006 (0.065) | +0.007 (0.052) | +0.009 (0.056) |
| Full MetS | OMRI − BMI | +0.018 (0.002) | +0.027 (< 0.001) | +0.025 (0.001) |
| | OMRI − WHtR | +0.008 (0.030) | +0.012 (0.008) | +0.013 (0.003) |
| Hypertension | OMRI − BMI | +0.005 (0.030) | +0.009 (0.008) | +0.004 (0.771) |
| | OMRI − WHtR | +0.002 (0.279) | +0.003 (0.185) | +0.000 (0.873) |

**How to read the WHtR rows.** These p values are adjusted within this 6-comparison sensitivity family only. In the manuscript's prespecified 14-comparison family, full MetS OMRI − WHtR under B1 has p_Holm 0.096 and is not significant. The sensitivity analysis is not a new test of superiority, and its smaller family must not be used to claim one. What it shows is that removing the routed medication item does not weaken OMRI's position relative to either comparator.

**Calibration** (`sensitivity_calibration_refitted_omri_model.csv`, `sensitivity_omri_clinical_v1_1.csv`):
- The age × sex + OMRI model re-fitted under each definition: 2017–2020 non-waist MetS O/E 1.067 (B1), 1.092 (B3; 1.051–1.135) and 1.078 (B4). The under-prediction persists, and is slightly larger, without the medication item.
- OMRI-Clinical v1.1 applied to B3 or B4 outcomes is not a like-for-like evaluation, because v1.1 was fitted to the B1 outcome; those values (B3 O/E 0.999 in 2017–2020 and 0.915 in 2021–2023) are reported in the file only for completeness.

**Association** (2021–2023, OR per SD of Z_OMRI; `sensitivity_or_per_sd_z_omri_2021.csv`): non-waist MetS 2.660 (2.331–3.036) under B1, 2.459 under B3 and 2.473 under B4; hypertension 1.923 (B1) and 1.543 (B3).

### Interpretation

- **Confirmed:** the routing differs between cycles; 269 cohort members in 2017–2020 were structurally never asked the medication question.
- **Finding:** ignoring BP medication, or excluding treated participants, does not change any conclusion about OMRI relative to BMI or WHtR, and does not remove the 2017–2020 under-prediction.
- **Inference, not verified:** the routing could understate medication-defined hypertension in 2017–2020, but the measurement-only definition shows a similar cross-cycle prevalence gap, so the routing does not explain it.
- **Exploratory:** this analysis was not prespecified. Its 6-comparison Holm family is separate from the manuscript's primary family.

### Proposed manuscript text

*Methods (sensitivity analyses).* "Because the blood-pressure medication item was routed differently in the two cycles (in 2017–March 2020 it was asked only of participants told to take a prescription; in 2021–2023, of all participants told they had hypertension), we repeated the hypertension and metabolic-syndrome analyses using measured blood pressure only and, separately, restricting to participants not taking antihypertensive medication. Models were re-fitted in 2021–2023 under each definition and applied unchanged to 2017–2020."

*Results.* "Using measured blood pressure only lowered hypertension prevalence to 37.4 % and 37.0 % and lowered all models' AUCs for hypertension to 0.66–0.71, but the ranking of the indices was unchanged. In 2017–2020, the age × sex + OMRI model's non-waist MetS observed-to-expected ratio was 1.092 (95 % CI 1.051–1.135) under the measurement-only definition, compared with 1.067 under the primary definition."

*Limitations.* Replace "its effect on hypertension and the MetS blood-pressure component was not quantified" with: "A measurement-only sensitivity analysis did not change any conclusion, but individual-level equivalence of the two items cannot be verified."

---

## S-04 Missing anthropometric measurements

### Participant flow

| Step | 2021–2023 | 2017–2020 |
|---|---|---|
| Participants in demographic file | 11,933 | 15,560 |
| Interviewed only, not examined | 3,073 | 1,260 |
| Examined | 8,860 | 14,300 |
| Examined adults ≥ 18 years | 6,337 | 8,965 |
| Excluded: pregnant at examination | 41 | 87 |
| Excluded: MEC weight missing or zero | 0 | 0 |
| **Eligible adults** | **6,296** | **8,878** |
| Excluded: ≥ 1 of weight, height, waist, hip missing | 398 (6.3 %) | 540 (6.1 %) |
| **Anthropometric analysis cohort** | **5,898** | **8,338** |
| Fasting subsample (positive fasting weight) | 2,887 | 3,745 |
| Non-waist / full MetS evaluable | 2,731 | 3,413 |
| HOMA-IR evaluable | 2,746 | 3,672 |
| Dyslipidemia evaluable | 2,772 | 3,687 |
| Dysglycemia / diabetes evaluable | 5,621 | 7,999 |
| Hypertension evaluable | 5,835 | 7,856 |

Source: `participant_flow.csv`; diagram: `participant_flow.png`.

**Reconciliation with the audit figures (405/6,337 and 553/8,965).** Those figures counted missing anthropometry among all examined adults, before pregnancy was excluded. The table above excludes pregnancy first. Both orderings lead to the same cohort (5,898 and 8,338).

### Item missingness among eligible adults (`item_missingness.csv`)

| Measure | 2021–2023 missing | 2017–2020 missing |
|---|---|---|
| Weight | 89 (1.4 %) | 153 (1.7 %) |
| Height | 75 (1.2 %) | 160 (1.8 %) |
| Waist | 313 (5.0 %; 255 coded "could not obtain") | 503 (5.7 %) |
| Hip | 373 (5.9 %; 315 coded "could not obtain") | 492 (5.5 %) |

The most common pattern among excluded adults was waist and hip both missing (218 in 2021–2023 and 317 in 2017–2020), followed by all four measures missing (61 and 138).

### Who was excluded (`included_vs_excluded_profile.csv`, `exclusion_model.csv`)

| Characteristic (weighted) | 2021–2023 included / excluded | 2017–2020 included / excluded |
|---|---|---|
| Mean age, years | 47.7 / 51.6 | 47.4 / 52.7 |
| Age recorded as 80 (top-code) | 4.0 % / 11.6 % | 3.9 % / 17.7 % |
| Female | 50.5 % / 59.6 % | 51.0 % / 57.2 % |
| Non-Hispanic White | 60.3 % / 52.5 % | 63.0 % / 49.7 % |
| Income below poverty line | 13.7 % / 21.9 % | 12.7 % / 17.9 % |
| Education ≤ high school (age ≥ 20) | 35.8 % / 48.1 % | 37.8 % / 45.1 % |
| BMI where measured, kg/m² | 29.5 / 31.2 | 29.6 / 32.3 |
| Self-reported diagnosed diabetes | 10.6 % / 24.2 % | 11.0 % / 19.7 % |

Weighted % excluded by age group: 5.3 %, 5.1 %, 6.7 % and 15.7 % (18–39, 40–59, 60–79, 80) in 2021–2023; 4.0 %, 3.7 %, 4.4 % and 18.0 % in 2017–2020. In the survey-logistic exclusion model (age spline × sex + race and Hispanic origin), the female main-effect term had OR 1.33 (1.03–1.72) in 2021–2023; because of the interaction it describes women at the reference age, and the full coefficients are in the file.

**Endpoint prevalence, included vs excluded adults with the endpoint measured** (weighted %):

| Endpoint | 2021–2023 | 2017–2020 |
|---|---|---|
| Non-waist MetS | 47.7 vs 59.6 | 51.2 vs 64.2 |
| Diabetes | 13.6 vs 27.3 | 14.3 vs 26.8 |
| Hypertension | 47.3 vs 64.0 | 48.4 vs 72.7 |
| Dyslipidemia | 47.4 vs 54.0 | 48.0 vs 45.7 |

**Conclusion on the mechanism.** Missingness is not completely at random: excluded adults are older, more often women, poorer, less educated and have more cardiometabolic disease. Waist and hip "could not obtain" codes dominate, which is compatible with measurement being impractical in frail or immobile adults. Whether missingness also depends on the unmeasured waist or hip values themselves (missing not at random) cannot be tested with these data.

### Sensitivity analyses

**1. Inverse-probability weighting (IPW).** Assessed as defensible:
- the inclusion model uses fully observed covariates (age spline × sex, race and Hispanic origin), with no missing values among eligible adults;
- inclusion probabilities are high (minimum 0.765 and 0.714), so there is no positivity problem;
- normalised weight factors are modest (maximum 1.31 and 1.40); Kish effective sample size rose slightly (3,872 → 3,909 and 3,537 → 3,618).

The inclusion model was re-estimated in every bootstrap replicate. Frozen models were applied unchanged; nothing was refitted or imputed (`ipw_sensitivity.csv`, `ipw_weight_diagnostics.csv`).

Results: across all seven endpoints and both cycles, IPW changed prevalence by ≤ 0.31 points, every AUC by ≤ 0.0014, every paired AUC difference by ≤ 0.0003, and the age × sex + OMRI O/E by ≤ 0.007. OMRI-Clinical v1.1 in 2017–2020: O/E 1.0669 → 1.0666; AUC changed by ≤ 0.0008.

**2. Prevalence bounding** for the five endpoints that do not use anthropometry (`prevalence_bounds.csv`):

| Endpoint | 2021–2023 cohort → all eligible with data | 2017–2020 cohort → all eligible with data |
|---|---|---|
| Non-waist MetS | 47.7 → 48.1 % | 51.2 → 51.5 % |
| Dysglycemia | 34.5 → 35.1 % | 35.3 → 35.8 % |
| Diabetes | 13.6 → 14.4 % | 14.3 → 14.8 % |
| Dyslipidemia | 47.4 → 47.7 % | 48.0 → 47.9 % |
| Hypertension | 47.3 → 48.1 % | 48.4 → 49.2 % |

Assigning 0 % or 100 % to excluded adults whose endpoint was also missing widens this to at most 48.9 % (hypertension, 2021–2023) and 50.1 % (hypertension, 2017–2020).

**Not done, and why.** Multiple imputation of the anthropometric inputs was not used: it would create OMRI scores for people never measured, which the brief forbids presenting as observed, and a frozen-model validation needs observed inputs.

### Interpretation

- Excluding 6 % of adults for missing measurements leads to slight under-estimation of endpoint prevalence (by up to 0.8 points) and slight over-representation of younger, healthier adults.
- On observed covariates, the exclusions do not affect discrimination, the comparisons with BMI and WHtR, or OMRI-Clinical calibration.
- They cannot address missing-not-at-random mechanisms, and the oldest adults (80+) are the most affected.

### Proposed manuscript text

*Methods.* "Adults missing any of weight, height, waist or hip circumference were excluded. To assess the effect of these exclusions, we compared included and excluded adults using survey-weighted estimates and repeated the validation with inverse-probability-of-inclusion weights, from a survey-weighted logistic model of inclusion on age (restricted cubic spline) by sex and race and Hispanic origin, re-estimated in each bootstrap replicate."

*Results.* "Of 6,296 and 8,878 eligible adults, 398 (6.3 %) and 540 (6.1 %) were excluded, most often because waist and hip circumference could not be obtained. Excluded adults were older (mean 51.6 vs 47.7 years in 2021–2023), more often women and more often had diabetes (24.2 % vs 10.6 %). Inverse-probability weighting changed AUCs by ≤ 0.002 and the OMRI-Clinical observed-to-expected ratio from 1.067 to 1.067."

*Limitations.* "Exclusions for missing anthropometry were associated with older age and cardiometabolic disease and were most frequent at age 80. Weighting on observed characteristics did not change the results, but bias from missingness related to the unmeasured values cannot be excluded."

---

## S-05 Race and Hispanic origin

### Coding

`RIDRETH3` uses the same six categories in both cycles (1 Mexican American, 2 Other Hispanic, 3 Non-Hispanic White, 4 Non-Hispanic Black, 6 Non-Hispanic Asian, 7 Other race including multiracial), verified against the CDC codebooks for `DEMO_L` and `P_DEMO`. No value is missing in either analysis cohort. Categories are self-reported and reflect the NHANES classification, not biological groupings.

### Weighted distribution of the analysis cohorts (`race_ethnicity_distribution.csv`)

| Group | 2021–2023 n | weighted % (95 % CI) | 2017–2020 n | weighted % (95 % CI) |
|---|---|---|---|---|
| Mexican American | 419 | 7.2 (4.1–12.5) | 987 | 8.5 (6.3–11.3) |
| Other Hispanic | 607 | 9.7 (7.1–12.9) | 849 | 7.5 (6.1–9.1) |
| Non-Hispanic White | 3,460 | 60.3 (55.9–64.5) | 2,901 | 63.0 (58.0–67.8) |
| Non-Hispanic Black | 695 | 10.5 (8.0–13.8) | 2,190 | 11.2 (8.6–14.4) |
| Non-Hispanic Asian | 330 | 6.2 (4.1–9.1) | 1,006 | 5.8 (4.2–8.0) |
| Other, incl. multiracial | 387 | 6.2 (5.1–7.5) | 405 | 4.0 (3.4–4.8) |

The file also gives the distribution in each endpoint sample.

### Is a subgroup performance analysis defensible?

A subgroup was flagged "limited" if it had fewer than 100 events or 100 non-events, or if fewer than half of the strata had both PSUs represented (`subgroup_reliability_flags.csv`). For the fasting endpoints in 2021–2023 the Mexican American, Non-Hispanic Asian and Other groups are limited. In 2017–2020 only the Other group is limited for the fasting endpoints. Subgroup estimates are reported with that flag; none was used to test a hypothesis. No multiplicity adjustment was applied, so the intervals are descriptive.

### Results (non-waist MetS; frozen models, not refitted within groups; `subgroup_performance.csv`)

**OMRI-Clinical v1.1, 2017–2020 temporal validation:**

| Group | n (events) | AUC | O/E (95 % CI) | Calibration intercept | Reliability |
|---|---|---|---|---|---|
| All adults | 3,413 (1,907) | 0.807 | 1.067 (1.021–1.114) | 0.187 | adequate |
| Mexican American | 438 (237) | 0.801 | 1.090 (1.000–1.188) | 0.210 | adequate |
| Other Hispanic | 344 (205) | 0.852 | 1.067 (0.965–1.179) | 0.176 | adequate |
| Non-Hispanic White | 1,183 (678) | 0.804 | 1.046 (0.979–1.117) | 0.135 | adequate |
| Non-Hispanic Black | 847 (468) | 0.811 | 1.023 (0.953–1.097) | 0.062 | adequate |
| Non-Hispanic Asian | 413 (221) | 0.836 | **1.334 (1.184–1.503)** | 0.704 (0.385–1.024) | adequate |
| Other, incl. multiracial | 188 (98) | 0.761 | 1.196 (0.929–1.542) | 0.504 | limited |

**OMRI-Clinical v1.1, 2021–2023 (apparent, derivation cohort):** Non-Hispanic Asian O/E 1.315 (1.112–1.555; limited); Mexican American 1.266 (1.070–1.497; limited; AUC 0.709); Non-Hispanic White 0.938 (0.875–1.006); Non-Hispanic Black 1.070 (0.959–1.194); Other Hispanic 0.999.

**Comparison with WHtR, 2017–2020** (age × sex + OMRI − age × sex + WHtR, unadjusted 95 % CI): the differences were small in every group (−0.005 to +0.012). Intervals excluded zero for Non-Hispanic Black adults on all four endpoints (for example non-waist MetS +0.011, +0.002 to +0.019) and for Non-Hispanic White adults on full MetS (+0.009, lower limit +0.0000) and diabetes (+0.012, +0.002 to +0.023). In every other group they included zero.

### Interpretation

- **Finding:** OMRI-Clinical v1.1 under-estimates the probability of non-waist MetS clustering in Non-Hispanic Asian adults by about a third. This appears in both cycles (O/E 1.33 and 1.32), so it is not a feature of one cycle. Discrimination in this group was similar to the overall value.
- **What it suggests, but does not show:** a common age, sex and Z_OMRI relationship does not fit every group equally. These data cannot say why. Body-composition differences at a given anthropometry are one documented possibility in the literature, but this analysis does not test it and makes no biological claim.
- **What these results do not support:** any statement that OMRI is "fair", "equitable" or "generalisable" across groups. Several subgroups are small, the intervals are unadjusted, and race and Hispanic origin are social classifications.
- Discrimination was broadly similar across groups (AUC 0.76–0.85 in 2017–2020).

### Proposed manuscript text

*Methods.* "We report the survey-weighted distribution of self-reported race and Hispanic origin (`RIDRETH3`) and, as a descriptive analysis, the discrimination and calibration of the frozen models within each group, flagging groups with fewer than 100 events or non-events."

*Results.* "Discrimination of OMRI-Clinical in 2017–2020 ranged from 0.76 to 0.85 across groups. Calibration was similar to the overall result except in Non-Hispanic Asian adults, in whom observed prevalence exceeded predicted probability by about one third (O/E 1.33, 95 % CI 1.18–1.50; 1.32 in the derivation cohort)."

*Limitations.* "Subgroup analyses by race and Hispanic origin were descriptive and several groups were small. OMRI-Clinical systematically under-estimated the probability of current trait clustering in Non-Hispanic Asian adults, so its probabilities should not be applied to this group without recalibration."
