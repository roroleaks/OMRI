# OMRI-Clinical — Calibration Decision Dossier (finding S-01)

**Status: ADVISORY. AUTHOR DECISION REQUIRED.**
- No candidate in this dossier replaces OMRI-Clinical v1.1.
- `omri_frozen_spec.json`, `omri_calculator.py` and `assets/omri.js` are unchanged and read nothing from this analysis.
- Silence is not approval: until the author records a decision in `OMRI_AUTHOR_DECISION_REGISTER.md`, v1.1 remains the primary model in the manuscript and the calculator.

**Script:** `audit/post_audit/s01_calibration_dossier.py`
**Outputs:** `audit/post_audit_outputs/s01_calibration/`
- `scenario_A_v1_1_calibration.csv`
- `scenario_BC_update_parameters.csv`
- `scenario_BC_evaluation.csv`
- `events_by_age_group.csv`
- `calibration_dossier.png`
- `run_info.json`

---

## 1. What is being decided

OMRI-Clinical v1.1 gives the probability of concurrent non-waist metabolic-syndrome clustering (≥ 2 of raised blood pressure, raised glucose, raised triglycerides, low HDL) from age, sex and Z_OMRI. It was fitted on NHANES 2021–2023 fasting adults. Applied unchanged to NHANES 2017–March 2020 it keeps its discrimination but under-predicts.

The decision is whether to:
- **A.** keep v1.1 and disclose its calibration limits;
- **B.** issue a separately versioned recalibrated model (v1.2-candidate) alongside v1.1; or
- **C.** add an age-specific calibration term.

## 2. Data and methods

**Model reproduction.** v1.1 was reproduced from the frozen specification. On 200 participants its probabilities matched `omri_calculator.compute_omri` to within 7.3 × 10⁻¹³ (`run_info.json`).

**Evaluation samples.**
- 2021–2023 fasting MetS sample: n = 2,731, 1,460 events. This is the derivation sample, so these are apparent values.
- 2017–2020 fasting MetS sample, outcome as measured: n = 3,413, 1,907 events.
- 2017–2020 with triglycerides put on the 2021–2023 assay scale: the official NCHS forward equation `LBXTLG = 12.45 + 1.022 × LBXTR` was applied and the lipid and MetS criteria recomputed. n = 3,413, 1,956 events. This is the like-for-like outcome for a 2021–2023-fitted model.

**Metrics** (each overall, by age group 18–39 / 40–59 / 60–80, and by sex):
- observed-to-expected ratio (O/E);
- calibration-in-the-large (intercept with logit p as offset);
- calibration slope;
- AUC;
- Brier score;
- mean absolute error across weighted deciles.

**Inference.** Rao–Wu PSU bootstrap (B = 500, seed 2031) with design-based *t* intervals: df 15 for 2021–2023 and 25 for 2017–2020.

**Relation to the manuscript's intervals.** The pipeline's own bootstrap draws a different set of replicates. For v1.1 as measured it reports AUC 0.807 (0.787–0.826) and O/E 1.067 (1.023–1.112); this dossier gives 0.807 (0.786–0.828) and 1.067 (1.021–1.114). Point estimates are identical and the limits differ by ≤ 0.002, which is replicate noise. The manuscript quotes the pipeline intervals for as-measured results and this dossier's intervals for the harmonised and update results. The harmonised O/E interval, 1.055–1.141, is the same in both.

**Update models** for Scenarios B and C, each applied on the logit scale of v1.1, so that p_new = expit(a + b·logit p_v1.1 + c·x):

| Model | Form | Free parameters |
|---|---|---|
| M1 | intercept update (b = 1) | 1 |
| M2 | intercept + slope (logistic recalibration) | 2 |
| M3 | M1 + c × 1[age < 40] | 2 |
| M4 | M1 + c × (age − 50)/10 | 2 |

**Where each update was estimated.**
- M1 and M2: in the 2017–2020 harmonised sample, and pooled across cycles with equal total weight per cycle.
- M3 and M4: in 2017–2020 harmonised, and in 2021–2023 as a check of whether the age pattern exists in the derivation cycle.

**Optimism.** Estimated by PSU-grouped 5-fold cross-validation within 2017–2020 (seed 2026), giving out-of-fold predictions.

**Transport.** Each 2017–2020-estimated update was also applied back to 2021–2023, to see what adopting it would do in the other cycle.

## 3. Scenario A — retain OMRI-Clinical v1.1

`scenario_A_v1_1_calibration.csv`, 95 % CI in parentheses:

| Sample | O/E | Calibration-in-the-large | Slope | AUC | Brier |
|---|---|---|---|---|---|
| 2021–2023 (apparent) | 1.000 (0.952–1.051) | 0.000 (−0.139 to 0.139) | 1.000 (0.893–1.107) | 0.825 (0.805–0.844) | 0.170 |
| 2017–2020, as measured | 1.067 (1.021–1.114) | 0.187 (0.059–0.315) | 0.920 (0.817–1.023) | 0.807 (0.786–0.828) | 0.180 |
| 2017–2020, TG-harmonised | **1.097 (1.055–1.141)** | 0.270 (0.152–0.389) | 0.916 (0.806–1.026) | 0.806 (0.784–0.828) | 0.181 |

**By age, 2017–2020 TG-harmonised (O/E):**
- 18–39: 1.237 (1.123–1.361)
- 40–59: 1.081 (1.001–1.167)
- 60–80: 1.047 (1.001–1.095), with slope 0.756 (0.520–0.992)

**By sex, same sample (O/E):** women 1.118 (1.026–1.217); men 1.078 (1.019–1.141).

**Same age groups as measured:** 1.175, 1.049 and 1.033. **In 2021–2023:** 1.020, 0.985 and 1.004.

**Three figures that must not be conflated.**
- **1.067:** v1.1 against the 2017–2020 outcome as measured.
- **1.097:** v1.1 against the TG-harmonised outcome. This is the like-for-like figure, and it is larger because the newer triglyceride assay reads higher and partly masked the shortfall.
- **1.089:** not v1.1. It is the O/E of the age × sex + OMRI model re-derived on 2021–2023 under the medication-free dyslipidemia definition D3 (remediation R2), applied to 2017–2020.

**Advantages of A**
- No change to a frozen, audited model.
- Discrimination is unaffected in either cycle.
- Calibration is perfect in the population it was built for, which is also the most recent (post-pandemic) population.
- The shortfall is honestly disclosed and quantified.

**Disadvantages and risks of A**
- Displayed percentages are about 3–4 points too low for an adult resembling the 2017–2020 population.
- For adults aged 18–39 the probabilities are too low by about a quarter on the harmonised scale (O/E 1.24).
- Separately (S-05), Non-Hispanic Asian adults are under-predicted by about a third in both cycles.
- The live calculator's caveat currently quotes O/E 1.07. If A is chosen, the caveat should also give the harmonised figure (about 1.10) and the under-40 figure. That change is decision C-01.

**Scientific defensibility.** A is defensible if v1.1 is presented as calibrated to the 2021–2023 US adult population, with explicit transport limits. It is not defensible to present v1.1 probabilities as calibrated for other periods or populations.

## 4. Scenario B — separately versioned recalibration (v1.2-candidate)

**Update parameters** (`scenario_BC_update_parameters.csv`):

| Model | Estimated in | a (intercept) | b (slope) |
|---|---|---|---|
| M1 | 2017–2020 harmonised | 0.2705 (0.1517–0.3893) | 1 (fixed) |
| M1 | pooled (equal weight per cycle) | 0.1356 | 1 (fixed) |
| M2 | 2017–2020 harmonised | 0.2595 (0.1435–0.3754) | 0.9159 (0.8063–1.0256); test b = 1: p = 0.13 |
| M2 | pooled | 0.1326 | 0.9538 |

Pooled estimates have no bootstrap interval, because equal-weight pooling across two designs was not bootstrapped.

**Evaluation** (`scenario_BC_evaluation.csv`):

| Candidate | 2017–2020 O/E (all) | 2017–2020 O/E, age 18–39 | 2021–2023 O/E (all) | 2021–2023 O/E, age 18–39 |
|---|---|---|---|---|
| v1.1 (no update) | 1.097 (1.055–1.141) | 1.237 (1.123–1.361) | 1.000 (0.952–1.051) | 1.020 (0.892–1.167) |
| M1, 2017–2020 (out-of-fold) | 1.000 (0.962–1.040) | 1.059 (0.963–1.166) | 0.912 (0.868–0.958) | 0.874 (0.765–0.998) |
| M2, 2017–2020 (out-of-fold) | 1.000 (0.962–1.040) | 1.020 (0.925–1.125) | 0.912 (0.868–0.958) | 0.839 (0.734–0.958) |
| M1 pooled | 1.046 (1.006–1.087) | 1.143 (1.039–1.258) | 0.954 (0.908–1.002) | 0.943 (0.825–1.077) |
| M2 pooled | 1.046 (1.006–1.087) | 1.118 (1.015–1.230) | 0.954 (0.908–1.002) | 0.921 (0.806–1.052) |

**AUC.** No update changes discrimination: 0.806 in 2017–2020 and 0.825 in 2021–2023 for every candidate. A monotone update cannot change ranking.

**Optimism.** Negligible. Out-of-fold and apparent O/E agree to three decimals (1.000 vs 1.000, under-40 1.059 vs 1.060).

**What B achieves and what it costs**
- Fitted to 2017–2020, an update fixes 2017–2020 calibration but makes 2021–2023 over-predicted by about 9 % (O/E 0.912), and by 13–16 % under age 40.
- Pooling splits the error: about +5 % in 2017–2020 and about −5 % in 2021–2023.
- **No single update fits both cycles.** The shortfall is a between-cycle difference, not a model defect that a recalibration can remove.

**Temporal-validation implications**
- Any update estimated on 2017–2020 uses up the temporal-validation cohort. After that there is no held-out NHANES cycle on which to validate v1.2.
- The manuscript's temporal-validation results would continue to describe v1.1 only.
- A v1.2 would need validation in an independent population (or a later NHANES cycle) before its probabilities could be called validated.

**The earlier proposal is superseded for decision purposes.** The Part 4 file `omri_clinical_recalibration_proposal.json` (pooled intercept +0.094; 2017–2020 intercept +0.187) was estimated on triglycerides as measured. It therefore absorbs part of an assay artefact. Any v1.2 should use the harmonised estimates above.

**Scientific risks of B**
- It chooses a target population implicitly. Pre-pandemic (2017–2020), post-pandemic (2021–2023) and pooled are substantively different choices.
- It consumes the only temporal-validation cohort.
- It runs two published versions in parallel, with a risk of confusion in the calculator and in citations.
- It does not address the Non-Hispanic Asian under-prediction (S-05) or the slope below 1 at age 60–80.

## 5. Scenario C — age-specific calibration term

**Events by age group** (`events_by_age_group.csv`):

| Sample | 18–39 | 40–59 | 60–80 |
|---|---|---|---|
| 2017–2020 harmonised, events / n | 340 / 1,109 | 666 / 1,123 | 950 / 1,181 |
| 2021–2023, events / n | 169 / 713 | 392 / 774 | 899 / 1,244 |

**Age terms** (`scenario_BC_update_parameters.csv`):

| Model | Estimated in | c | 95 % CI | p |
|---|---|---|---|---|
| M3 (1[age < 40]) | 2017–2020 harmonised | 0.168 | −0.098 to 0.434 | 0.21 |
| M3 | 2021–2023 | 0.050 | −0.207 to 0.307 | 0.69 |
| M4 ((age − 50)/10) | 2017–2020 harmonised | −0.030 | −0.084 to 0.026 | 0.28 |
| M4 | 2021–2023 | 0.000 | −0.087 to 0.087 | 1.00 |

**Out-of-fold performance.**
- M3 brings 2017–2020 under-40 O/E to 1.001 (0.909–1.103), but applied to 2021–2023 the under-40 O/E falls to 0.824 (0.721–0.941).
- M4 is similar.

**Assessment**
- The under-40 excess is visible in the O/E ratios: 1.24 harmonised, 1.18 as measured.
- But once the overall intercept is updated, the extra age term is small and not statistically supported in either cycle. Its direction and size are also inconsistent between cycles.
- Events under 40 are adequate in number (340 and 169), so the problem is not sparse data. The data simply do not show a stable age-specific miscalibration separate from the overall shift.
- An additional parameter estimated on one cycle would mainly fit that cycle's noise.

**Conclusion:** Scenario C is **not supported** by the available evidence.

## 6. Comparison

| | A: retain v1.1 | B: versioned recalibration | C: age term |
|---|---|---|---|
| Changes frozen model | No | No (new version alongside) | No (new version alongside) |
| 2017–2020 O/E, harmonised | 1.097 | 1.000 (2017-fitted) / 1.046 (pooled) | 1.000 |
| 2021–2023 O/E | 1.000 | 0.912 / 0.954 | 0.912 |
| AUC | unchanged | unchanged | unchanged |
| Evidence that it generalises | calibrated in its own population only | none beyond NHANES; consumes the validation cohort | none; age term not significant and inconsistent |
| Main risk | displayed probabilities too low outside 2021–2023 | implicit choice of target population; two versions | over-fitting one cycle |

## 7. Recommendation

1. **Retain OMRI-Clinical v1.1 as the primary model (Scenario A).**
   - Present it as calibrated to US adults in 2021–2023.
   - Report the like-for-like 2017–2020 O/E of 1.097, the under-40 O/E of 1.24 and the Non-Hispanic Asian O/E of 1.33 as limitations.
   - Approve an updated calculator caveat (C-01).
2. **Defer Scenario B** until the author chooses a target population and an independent validation sample is available. If a v1.2 is wanted now, the most defensible form is the pooled intercept-only update on harmonised triglycerides (a = 0.1356), released under a new version number, with v1.1 kept and labelled.
3. **Do not pursue Scenario C** with the current data.

## 8. Author approval required

| Decision | Options | Recommended |
|---|---|---|
| Primary OMRI-Clinical model | A retain v1.1 / B add v1.2 / C add age term | A |
| If B: target population | 2017–2020 / 2021–2023 (= v1.1) / pooled | pooled, harmonised TG |
| Calculator caveat (C-01) | keep "O/E 1.07" / add harmonised 1.10, under-40 and Non-Hispanic Asian figures | add |

**Status:** PENDING. No option has been implemented.
