# Development and Temporal Validation of an Outcome-Informed Allometric Residual Composite Index (OMRI) for Current Cardiometabolic Trait Clustering: A Cross-Sectional Analysis of Two NHANES Cycles

> **Manuscript status (OMRI v1.2, remediation draft of 2026-12-10).**
> - **Numbers:** every number in this draft was checked against the output files of the audited v1.2 pipeline. `OMRI_FINAL_MANUSCRIPT_RECONCILIATION.md` maps each result to its source file and lists every value that changed.
> - **Frozen model:** the frozen OMRI equation, coefficients, reference distribution and OMRI-Clinical v1.1 model are unchanged.
> - **Earlier versions:** the pre-audit text is at commit `e171b52`; the reconciliation draft is at `feeafbf`.
> - **Remediation of 2026-12-10** (`audit/OMRI_FINAL_REMEDIATION_REPORT.md`):
>   - R1: every bootstrap confidence interval was recomputed as a design-based *t* interval with the design degrees of freedom of its own sample (§2.11). Point estimates and p values are unchanged.
>   - R2: the cholesterol-medication routing was verified against the NHANES codebooks, and medication sensitivity analyses were run (§2.4, §3.13).
>   - R3: laboratory assay comparability was checked against the CDC/NCHS documentation, and the official triglyceride bridging equation was applied as a sensitivity analysis (§2.4, §3.13).
> - **Open author decisions:** two decisions are flagged **[AUTHOR DECISION REQUIRED]** or **[AUTHOR INPUT REQUIRED]** in the text.
>   1. Whether to adopt a recalibrated OMRI-Clinical (§3.9).
>   2. Author list, affiliations, funding, competing interests and ethics statements (Declarations).

---

## Abstract

**Background.**
- Body mass index (BMI) does not distinguish where excess mass is carried.
- Waist-based indices, such as the waist-to-height ratio (WHtR) and A Body Shape Index (ABSI), capture central adiposity.
- Hip circumference, once adjusted for body size, has been associated with lower cardiometabolic risk.
- Whether a composite of these dimensions adds information beyond simple indices is uncertain.

**Objective.**
- To develop an outcome-informed composite of three size-conditional anthropometric residuals (OMRI).
- To compare it with BMI and WHtR in internal validation and in temporal validation in an earlier cycle of the same national survey.
- To evaluate OMRI-Clinical, which estimates the probability that non-waist metabolic syndrome (MetS) traits are present at examination.

**Design, setting and participants.**
- **Derivation cohort:** NHANES August 2021–August 2023, 5,898 non-pregnant adults aged ≥ 18 years with complete weight, height, waist and hip measurements. Of these, 2,731 were in the fasting subsample and had all non-waist MetS components.
- **Temporal-validation cohort:** NHANES 2017–March 2020, 8,338 adults (3,413 in the fasting subsample).
- **Analysis:** both cohorts are cross-sectional. All estimates account for weights, strata and primary sampling units (PSUs).

**Methods.**
- **Residuals:** survey-weighted sequential log–log regressions produced three residuals: weight-for-height, waist-for-weight/height and hip-for-weight/height. Each regression adjusted for an age spline × sex.
- **Composite weights:** (0.850, 0.440, −0.290), the average of the residuals' standardised slopes on five cardiometabolic traits in the derivation cohort.
- **Outputs:**
  - OMRI-Anthro = 100·Φ(Z_OMRI), a percentile-like score.
  - OMRI-Clinical, a survey-weighted logistic model of non-waist MetS clustering (≥ 2 of 4 traits) on an age spline × sex and Z_OMRI.
- **Internal validation:** 5-fold, stratum-aware, PSU-grouped cross-validation, with every derivation step nested inside the training folds.
- **Temporal validation:** all 2021–2023 parameters were applied to 2017–2020 without refitting.
- **Comparisons:**
  - Discrimination was compared using paired survey-bootstrap AUC differences, Holm-adjusted and tested against a *t* distribution with the design degrees of freedom.
  - Calibration was assessed by calibration-in-the-large, calibration slope, the observed/expected (O/E) ratio and the Brier score.

**Results.**
- **Residual associations, 2021–2023:** higher weight and waist residuals were associated with adverse HOMA-IR, HbA1c, triglyceride and HDL levels. The hip residual was associated with favourable levels of these traits and of systolic blood pressure (for example, β −0.066 for ln HOMA-IR, p = 5.8 × 10⁻⁵).
- **Age × sex + OMRI models, discrimination:**
  - Nested internal AUCs ranged from 0.733 to 0.857 across seven endpoints.
  - Frozen temporal-validation AUCs ranged from 0.717 to 0.856.
  - Against age × sex + BMI in temporal validation, the AUC gains were +0.005 to +0.019. They remained significant after Holm adjustment only for full MetS (+0.018, p_Holm = 0.007) and diabetes (+0.019, p_Holm = 0.002).
  - Against age × sex + WHtR, the gains were ≤ 0.008, and none was significant.
- **OMRI-Anthro alone:** WHtR had a higher AUC than OMRI-Anthro on six of seven endpoints in both cycles. In 2017–2020 the differences ranged from −0.022 to −0.067, and all six were significant. The exception was HOMA-IR ≥ 2.5: 0.814 vs 0.809, a difference of +0.005 (95 % CI −0.005 to +0.015).
- **OMRI-Clinical in temporal validation:**
  - It discriminated well (AUC 0.807, 95 % CI 0.787–0.826).
  - It under-predicted absolute probability: observed 51.2 % vs mean predicted 48.0 %; O/E 1.067 (1.023–1.112); calibration-in-the-large +0.19; slope 0.92.
  - The under-prediction was largest at ages 18–39 (O/E 1.17, 1.06–1.30).
  - Every model, including age × sex alone, under-predicted non-waist MetS by a similar amount; for full MetS the shortfall was borderline as measured (O/E 1.05, 1.00–1.11).
  - The triglyceride assay changed between cycles. With the official NCHS bridging equation applied, the under-prediction was larger (OMRI-Clinical O/E 1.097, 1.055–1.141), and discrimination was unchanged (AUC change ≤ 0.004).
  - Ignoring cholesterol-medication information, whose questionnaire routing differed between cycles, did not remove the under-prediction (O/E 1.089).
- **Normal-BMI adults (18.5 ≤ BMI < 25 kg/m²), HOMA-IR ≥ 2.5:**
  - 2021–2023: OMRI-Anthro 0.726, WHtR 0.597, BMI 0.494.
  - 2017–2020: 0.687, 0.669 and 0.641; the differences were not significant.
  - For non-waist MetS, dysglycemia and dyslipidemia, WHtR had a higher AUC than OMRI-Anthro in both cycles.

**Conclusions.**
- **With age and sex modelled:** OMRI gave small, consistent increments in discrimination over BMI and negligible increments over WHtR.
- **Alone:** OMRI-Anthro did not outperform WHtR, except, non-significantly, for insulin resistance.
- **OMRI-Clinical:** its discrimination held in an earlier survey cycle, but its absolute probabilities were too low, particularly in young adults, and the shortfall persisted after cross-cycle triglyceride harmonisation and without medication information. A recalibration decision is pending.
- **Scope:** OMRI estimates current trait clustering. It has not been shown to predict future disease.
- **Next step:** validation in independent, non-NHANES populations is required.

**Keywords:** anthropometry; allometry; waist circumference; hip circumference; waist-to-height ratio; metabolic syndrome; insulin resistance; NHANES; prediction model validation; calibration.

---

## 1. Introduction

**The limitation of BMI.**
- BMI is the standard measure of overweight and obesity, but it does not describe where body mass is distributed.
- Waist circumference is strongly correlated with BMI: the unweighted Spearman correlation was 0.901 in the present derivation sample.
- This makes it difficult to separate the information that body shape carries from the information that body size carries.

**Indices that address shape.**
- **WHtR:** a systematic review and meta-analysis found that WHtR discriminated adult cardiometabolic risk factors better than waist circumference and BMI [2].
- **ABSI:** expresses waist circumference relative to weight and height, so that it has little correlation with BMI [1].
- **Hip Index:** applies the same approach to hip circumference [3].
- Each of these standardises one circumference at a time.

**What OMRI does.**
- It decomposes body size and shape into three survey-weighted, size-conditional residuals:
  - weight for height;
  - waist for weight and height;
  - hip for weight and height.
- It combines them into a single score.
- The composite weights come from the residuals' associations with five cardiometabolic traits. The composite is therefore **outcome-informed**: its inputs are anthropometric, but its weighting uses metabolic outcome information from the derivation cohort.
- It has two outputs:
  - **OMRI-Anthro**, a percentile-like score referenced to the 2021–2023 US adult population.
  - **OMRI-Clinical**, the estimated probability that at least two of the four non-waist MetS traits are present at examination.

**This study reports:**
1. development of both outputs in NHANES 2021–2023;
2. internal validation with fully nested, PSU-grouped cross-validation;
3. temporal validation in NHANES 2017–March 2020 with all parameters frozen;
4. a direct comparison with BMI and WHtR, including the endpoints on which OMRI does not perform better.

**Scope.**
- The study is cross-sectional throughout.
- It asks whether OMRI identifies metabolic abnormalities present at the time of measurement, not whether it predicts future diabetes, cardiovascular events or death.
- Reporting follows the intent of the TRIPOD statement for the development and validation of a diagnostic multivariable model [10].

---

## 2. Methods

### 2.1 Study design

- **Design:** cross-sectional derivation with internal validation, followed by **temporal validation in an earlier cycle of the same survey**.
- **Not independent validation:** the validation cohort shares the derivation cohort's sampling frame, examination protocol and laboratory programme. It is therefore not independent, geographic or international validation.
- **Code and frozen model:** all analyses are implemented in the repository scripts listed in §2.12. The frozen model is stored in `omri_frozen_spec.json`.

### 2.2 Data sources and study population

**Derivation cohort: NHANES August 2021–August 2023.**
- Files: `BMX_L`, `DEMO_L`, `GHB_L`, `GLU_L`, `INS_L`, `HDL_L`, `TRIGLY_L`, `BPXO_L`, `BPQ_L`, `DIQ_L`.
- Participant flow:
  - 11,933 `DEMO_L` records;
  - 8,860 with a Mobile Examination Center (MEC) examination;
  - 6,337 adults aged ≥ 18 years;
  - 5,932 with complete weight (`BMXWT`), height (`BMXHT`), waist (`BMXWAIST`) and hip (`BMXHIP`) measurements;
  - **5,898 adults** (3,205 women, 2,693 men) after excluding 34 positively identified pregnancies (`RIDEXPRG = 1`). Among all adults, 41 pregnancies had been identified.

**Temporal-validation cohort: NHANES 2017–March 2020 pre-pandemic files [12].**
- Files: `P_BMX`, `P_DEMO`, `P_GHB`, `P_GLU`, `P_INS`, `P_HDL`, `P_TRIGLY`, `P_BPXO`, `P_BPQ`, `P_DIQ`.
- The same eligibility criteria, plus a positive MEC weight, gave **8,338 adults** (4,212 women, 4,126 men).

**Age top-code.** `RIDAGEYR` is top-coded at 80, so every participant aged ≥ 80 years is recorded as 80.
- 2021–2023: 288 adults (4.0 % of the weighted cohort).
- 2017–2020: 476 adults (3.9 %).

**Unconfirmed pregnancy status.**
- `RIDEXPRG` is released only for women aged 20–44. Pregnancy could therefore not be checked in the 123 women aged 18–19 in 2021–2023 (1.7 % of the weighted cohort).
- A further 19 women aged 20–44 had status "cannot be ascertained" (`RIDEXPRG = 3`). One of them reported a current pregnancy in the reproductive-health questionnaire.
- All of these women were retained, as in the original protocol. A sensitivity analysis is reported in §3.13.

### 2.3 Survey design, weights and data quality

**Reading the files.**
- SAS transport (`.xpt`) files were read with `pyreadstat` (latin-1 encoding), which decodes SAS zero weights as exactly 0.0.
- `pandas.read_sas` decodes them as ≈ 5.4 × 10⁻⁷⁹, which would let zero-weight records pass a "weight > 0" filter.
- The reader rejects any file with duplicated `SEQN` or with weights below 10⁻¹⁰.

**Design variables.** All analyses used the masked variance strata (`SDMVSTRA`) and PSUs (`SDMVPSU`).
- 2021–2023: 15 strata × 2 PSUs; design degrees of freedom (df) 15.
- 2017–2020: 24 strata and 49 PSUs (one stratum has 3 PSUs); design df 25.
- Every analysis sample retained all strata and PSUs, including the fasting subsample and the normal-BMI subgroup.

**Weights** (see also Table 1).
- **Anthropometry and blood pressure:** the MEC weight.
- **HbA1c and HDL:** the phlebotomy weight `WTPH2YR` in 2021–2023 (HbA1c n = 5,619; HDL n = 5,358). 2017–2020 has no phlebotomy weight, so the MEC weight was used.
- **Fasting analytes (glucose, insulin, triglycerides):** the fasting-subsample weight, restricted to records with a positive weight.

**Fasting subsample.**
- 2021–2023: of 2,962 participants with glucose and insulin, 216 had a zero fasting weight and were excluded, leaving 2,746. The triglyceride sample was 2,772.
- 2017–2020: 3,672 participants for HOMA-IR and 3,687 for triglycerides.
- Every participant with a positive fasting weight had fasted 8.00–23.63 h (2021–2023) or 8.35–23.77 h (2017–2020), according to `FASTQX`.

### 2.4 Cross-cycle harmonisation

Table 1 lists every variable used, with its coding in each cycle. The two cycles differ in:
- the wording and routing of the blood-pressure medication question;
- the routing of the cholesterol-medication question;
- the triglyceride assay;
- the availability of a phlebotomy weight.

**Cholesterol medication.** The routing was verified against the official NHANES codebooks (`P_BPQ`, `BPQ_L`) and the public files (`audit/OMRI_CHOLESTEROL_ROUTING_REMEDIATION.md`).
- In 2017–2020, `BPQ100D` ("now following this advice to take prescribed medicine?") was asked only of adults who reported being told to take medicine (`BPQ090D = 1`; in the whole file, ages 16 and over, 2,748 asked and 7,447 structurally skipped; 2,747 of those asked were adults). `BPQ090D` was reached through a reported diagnosis (`BPQ080`) or a reported cholesterol check (`BPQ060`).
- In 2021–2023, `BPQ090D` and `BPQ100D` were dropped, and `BPQ101D` ("now taking any medication prescribed … to lower … blood cholesterol?") was asked of everyone aged 16 and over.
- Both cycles contain treated adults (all aged 18 or over) who did not report a diagnosis: 272 in 2021–2023 (257 answered "no" and 15 "don't know" to `BPQ080`) and 281 in 2017–2020 (268 "no", 12 "don't know", 1 refused), all of whom in 2017–2020 reached the medication item through a reported cholesterol check. The weighted share on medication among adults without a reported diagnosis was similar (3.24 %, 2.69–3.90, vs 3.79 %, 2.56–5.57).
- Individual-level equivalence of the two items cannot be established, because 2021–2023 has no `BPQ060` or `BPQ090D`. The primary definition (any reported current use) is unchanged; sensitivity definitions and results are in §3.13.

**Laboratory assays.** The CDC/NCHS laboratory codebooks for both cycles were reviewed (`audit/OMRI_LAB_ASSAY_COMPARABILITY.md`).
- **Triglycerides:** the method changed (glycerol-blanked to non-blanked enzymatic) and the analyser changed (Cobas 6000 to 8000). NCHS publishes bridging equations (weighted Deming, n = 89); the forward equation is LBXTLG = 12.45 + 1.022 × LBXTR. At the 150 mg/dL cut-off, new-method values read about 15 mg/dL higher.
- **HbA1c:** same method and laboratory. Within 2021–2023, part of the specimens were run on a Bio-Rad D-100 instead of the Tosoh G8 (G8 values 2.3 % higher); NCHS judged no adjustment necessary. Which specimens were run on which instrument is not in the public files.
- **Fasting glucose:** same method, analyser and laboratory; NCHS: no adjustment.
- **HDL cholesterol:** NCHS states no method change and no adjustment for a within-2021–2023 analyser change (0.91 %), but the two codebooks describe different reagent chemistries and no cross-cycle bridging study is reported. Cross-cycle comparability is **not verifiable from the available documentation**.
- **Insulin:** the same assay is named in both cycles, but no comparability statement exists. **Not verifiable from the available documentation.**
- Following NCHS, no correction was applied to HbA1c, HDL cholesterol, glucose or insulin. The primary analysis uses triglycerides as measured, because the frozen models were derived on as-measured 2021–2023 values; the official forward equation was applied in a sensitivity analysis (§3.13).

**Table 1. Harmonisation of NHANES variables between the derivation (2021–2023) and temporal-validation (2017–March 2020) cycles.**

| Construct | 2021–2023 variable (file) | 2017–2020 variable (file) | Source / method | Coding used | Missing-value handling | Survey weight (2021–2023 / 2017–2020) | Difference between cycles | Analytical consequence |
|---|---|---|---|---|---|---|---|---|
| Weight, height, waist, hip | `BMXWT`, `BMXHT`, `BMXWAIST`, `BMXHIP` (`BMX_L`) | Same names (`P_BMX`) | MEC body-measures examination | kg, cm; log-transformed | Complete case (all four required) | `WTMEC2YR` / `WTMECPRP` | None identified in variable labels | None expected |
| Age | `RIDAGEYR` (`DEMO_L`) | `RIDAGEYR` (`P_DEMO`) | Interview | Years; top-coded at 80 | Adults ≥ 18 only | — | None | Ages ≥ 80 pooled at 80 in both cycles |
| Sex | `RIAGENDR` | `RIAGENDR` | Interview | 1 = male, 2 = female | None missing in the cohorts | — | None | None |
| Pregnancy | `RIDEXPRG` | `RIDEXPRG` | Examination, women 20–44 | 1 = pregnant (excluded) | Missing / "cannot ascertain" retained | — | None | Small; sensitivity analysis §3.13 |
| Blood pressure | `BPXOSY1–3`, `BPXODI1–3` (`BPXO_L`) | Same names (`P_BPXO`) | Oscillometric | Mean of available readings | Missing → endpoint missing unless on BP medication | `WTMEC2YR` / `WTMECPRP` | None identified | None expected |
| BP medication | `BPQ150`, taking medication for high BP (`BPQ_L`) | `BPQ050A`, now taking prescribed medicine for high BP, asked only if `BPQ040A = 1` (`P_BPQ`) | Questionnaire | 1 = yes; otherwise no | Not asked → "no" | — | **Different question and routing** (audit C8) | May shift hypertension and the BP component of MetS between cycles; not quantified |
| Cholesterol medication | `BPQ101D`, taking medication to lower blood cholesterol, asked of **all** adults with a BPQ interview (8,150) | `BPQ100D`, asked only of adults told by a doctor to take a prescription (`BPQ090D = 1`; 2,747) | Questionnaire | 1 = yes; otherwise no | Not asked → "no" in the primary definition; unknown status handled explicitly in sensitivity definition D1s | — | **Different question wording and routing** (verified against the codebooks; audit C13). Treated adults without a reported diagnosis: 272 (2021–2023) and 281 (2017–2020) | Harmonised (D2), laboratory-only (D3) and untreated-only (D4) sensitivity analyses run (§3.13): prevalence changes ≤ 1.7 points under D2; calibration conclusions unchanged; individual-level equivalence not verifiable |
| Diabetes diagnosis / medication | `DIQ010`, `DIQ050`, `DIQ070` (`DIQ_L`) | Same (`P_DIQ`) | Questionnaire | 1 = yes | Not asked → "no" | — | None identified | None expected |
| HbA1c | `LBXGH` (`GHB_L`) | `LBXGH` (`P_GHB`) | Laboratory | % | Missing → excluded from HbA1c analyses | `WTPH2YR` / `WTMECPRP` | Weight differs (no phlebotomy weight in 2017–2020). Same HPLC method and laboratory; within-2021–2023 instrument change (G8 values 2.3 % higher than D-100), NCHS: no adjustment | 14.8 % of each cycle lies within one reporting unit of 5.7 %, so dysglycemia is threshold-sensitive; instrument assignment not public; diabetes (6.5 %) robust |
| HDL cholesterol | `LBDHDD` (`HDL_L`) | `LBDHDD` (`P_HDL`) | Laboratory | mg/dL | As HbA1c | `WTPH2YR` / `WTMECPRP`; fasting weight for dyslipidemia and MetS | Codebooks describe different reagent chemistries; NCHS states no method change; within-2021–2023 analyser change 0.91 %, no adjustment | Cross-cycle comparability not verifiable; about 3 % of participants lie within 0.91 % of a cut-off |
| Fasting glucose | `LBXGLU` (`GLU_L`) | `LBXGLU` (`P_GLU`) | Laboratory, fasting subsample | mg/dL | Positive fasting weight required | `WTSAF2YR` / `WTSAFPRP` | None: same method, Cobas C311 analyser and laboratory 2017–2023 (NCHS) | None expected |
| Fasting insulin | `LBXIN` (`INS_L`) | `LBXIN` (`P_INS`) | Laboratory, fasting subsample | µU/mL; HOMA-IR = glucose × insulin / 405 [4] | As glucose | `WTSAF2YR` / `WTSAFPRP` | Same assay named; no comparability statement | Not verifiable; affects the HOMA-IR endpoint only |
| Triglycerides | `LBXTLG` (`TRIGLY_L`) | `LBXTR` (`P_TRIGLY`) | Laboratory, fasting subsample | mg/dL | As glucose | `WTSAF2YR` / `WTSAFPRP` | **Variable name differs**; units identical. **Assay method and analyser changed**; official NCHS bridging equations | New-method values about 15 mg/dL higher at 150 mg/dL; forward-equation sensitivity analysis (§3.13) |
| Design | `SDMVSTRA`, `SDMVPSU` | Same | — | — | — | — | 15 × 2 PSUs vs 24 strata / 49 PSUs | Design df 15 vs 25 |

### 2.5 Clinical endpoints

**Continuous traits:** ln HOMA-IR, ln HbA1c, ln triglycerides, HDL cholesterol, and mean oscillometric systolic and diastolic blood pressure.

**Primary binary endpoint: non-waist MetS clustering.** At least 2 of the 4 non-anthropometric traits of the joint-interim-statement ("harmonized") MetS definition [5]:
- BP ≥ 130/85 mmHg, or antihypertensive medication;
- fasting glucose ≥ 100 mg/dL, or diagnosed or treated diabetes;
- triglycerides ≥ 150 mg/dL, or lipid medication;
- HDL < 40 mg/dL (men) or < 50 mg/dL (women).

The waist criterion was omitted so that the outcome does not contain one of the inputs.

**Secondary endpoints:**
- HOMA-IR ≥ 2.5 [4];
- full MetS: ≥ 3 of 5 criteria, with waist ≥ 102 cm (men) or ≥ 88 cm (women);
- dysglycemia: HbA1c ≥ 5.7 %, or diagnosed or treated diabetes;
- diabetes: HbA1c ≥ 6.5 %, or diagnosed or treated diabetes;
- atherogenic dyslipidemia: triglycerides ≥ 150 mg/dL, low HDL, or lipid medication;
- hypertension: BP ≥ 130/80 mmHg, or antihypertensive medication [9].

All endpoints describe status at the time of examination.

### 2.6 Allometric residual architecture

Survey-weighted least-squares models were fitted in 2021–2023. Each included sex and a centred 4-df natural cubic regression spline of age, with a full age-spline × sex interaction, written f(A, S). The spline is patsy `cr(age, df=4, constraints='center')` with knots at 18, 33.5, 49, 64.5 and 80.

1. ln W = α₀ + α_H ln H + f_W(A, S) + ε_W
2. ln WC = β₀ + β_H ln H + β_W ln W + f_WC(A, S) + ε_WC|W
3. ln HC = γ₀ + γ_H ln H + γ_W ln W + f_HC(A, S) + ε_HC|W

**Standardisation.** Each residual was standardised by its survey-weighted mean and SD in 2021–2023, giving z_εW, z_εWC|W and z_εHC|W.

**Near-orthogonality is partly by construction.**
- ε_W is a linear function of regressors that appear in equations 2 and 3.
- Its survey-weighted linear correlation with the other two residuals is therefore **zero by construction** in the derivation sample.
- Only the ε_WC|W–ε_HC|W correlation is an empirical result.
- Low linear correlation does not imply statistical or biological independence.

**Wald F tests.** Design-based tests (denominator df = design df − q + 1) evaluated:
- non-linearity in age;
- age × sex interaction;
- whether adding ln WC improved the hip equation;
- non-linearity of the hip residual's metabolic associations (quadratic and 4-df spline);
- sex modification of those associations.

**Stability.** Assessed with B = 500 stratified PSU-bootstrap replicates: one PSU drawn with replacement per stratum (m_h = n_h − 1), with weights doubled.

### 2.7 Composite weights and OMRI-Anthro

**Deriving the weights.**
1. For each of five traits (ln HOMA-IR, ln HbA1c, ln triglycerides, −HDL, SBP), the three standardised residuals were entered jointly in a survey-weighted regression.
2. Each trait's slope vector was standardised.
3. The five vectors were averaged, and the average was scaled to unit length.

The result is frozen: **w = (0.850, 0.440, −0.290)**; at full precision, 0.84986, 0.43975 and −0.29044.

**Building the score.**
- The linear combination w·z was standardised to Z_OMRI using its 2021–2023 mean (≈ 0) and SD (1.0024).
- **OMRI-Anthro = 100·Φ(Z_OMRI)**, a percentile-like score referenced to the 2021–2023 US adult distribution (50 = reference mean).

**Interpretation.**
- The bands < 25, 25–50, 50–75 and ≥ 75 are **descriptive reference quarters**, not clinical thresholds.
- The composite is outcome-informed: it was chosen to align with metabolic traits in the same cohort in which it is first evaluated.
- OMRI-Anthro is not a disease-severity scale.

### 2.8 OMRI-Clinical model and its age-spline basis

OMRI-Clinical is a survey-weighted logistic regression for non-waist MetS clustering, fitted in the 2021–2023 fasting subsample (n = 2,731; weight `WTSAF2YR`):

> logit p = b₀ + Σⱼ bⱼ·Bⱼ(a) + b_F·F + Σⱼ b_{jF}·Bⱼ(a)·F + b_Z·Z_OMRI, j = 1 … 4.

**Age, a = min(age, 80).**
- Recorded ages are already top-coded at 80.
- The calculators evaluate any entered age above 80 at 80, so the spline is never extrapolated.
- Ages below 18 are rejected.

**Spline basis, Bⱼ(a).**
- The four columns of a natural cubic regression spline (patsy `cr`, df = 4, knots 18, 33.5, 49, 64.5, 80) with a centring constraint computed in the fasting subsample.
- This is therefore **a different basis from the one in the residual equations of §2.6**, which was centred in the full anthropometric cohort.
- Its piecewise-cubic coefficients are frozen separately in `omri_frozen_spec.json → clinical_spline`.
- The calculators evaluate the two bases separately. Before the audit, the deployed calculator evaluated OMRI-Clinical on the residual basis, which shifted probabilities by up to 3.8 percentage points. This was corrected in v1.1 (audit D1).

**Sex, F = 1 for women and 0 for men.** Sex enters as a main effect and through its interaction with all four spline columns.

**Frozen coefficients.**
- b₀ = 0.4320;
- b₁…b₄ = −0.3138, 0.8929, 2.1672, 1.7339;
- b_F = −0.5000;
- b_{1F}…b_{4F} = −0.0393, −0.1149, 0.4423, 0.6547;
- **b_Z = 0.9784**, an odds ratio of ≈ 2.66 per SD of Z_OMRI. The pipeline outputs report no CI for b_Z.

**Probability.** OMRI-Clinical = 100·logit⁻¹(η). No separate calibration step was applied. In the derivation sample, calibration-in-the-large is zero by construction of the maximum-likelihood fit, so it is not evidence of calibration.

**Two different age adjustments.**
- The age adjustment inside Z_OMRI (§2.6) removes age- and sex-related variation from the anthropometric residuals.
- The age terms in OMRI-Clinical model how the prevalence of trait clustering depends on age and sex.

### 2.9 Internal validation

**Folds.**
- Five folds of whole PSUs were assigned stratum by stratum (fold seed 2026).
- No PSU appears in both a training and a test fold.

**Fully nested procedure.** Within each training fold, the following were re-estimated and then applied unchanged to the held-out PSUs:
- the residual equations;
- the residual means and SDs;
- the composite weights;
- the 0–100 transform;
- every age × sex + index logistic model.

**Performance.** Computed on the pooled out-of-fold predictions and reported three ways:
- **A:** apparent, as originally reported;
- **B:** frozen Z_OMRI with an out-of-fold logit;
- **C:** fully nested.

Twenty further fold seeds were used to assess sensitivity to the fold assignment.

### 2.10 Temporal validation

**Frozen parameters.** All 2021–2023 parameters were applied to 2017–2020 without refitting:
- residual equations and standardisation;
- composite weights;
- age-spline bases;
- every logistic model.

**Models compared.**
- Age × sex + OMRI, age × sex + BMI, age × sex + WHtR, and age × sex alone.
- The pure (unmodelled) scores: OMRI-Anthro, BMI, WHtR, WHR, ABSI [1] and Hip Index [3].

**Refitted values.** The pre-audit code refitted the models in 2017–2020 (audit D2). Those in-sample values are shown only for contrast.

### 2.11 Statistical analysis

**Discrimination:** survey-weighted ROC AUC and paired AUC differences.

**Calibration** [7]:
- calibration-in-the-large, the intercept with logit p as an offset; a positive value means under-prediction;
- calibration slope;
- O/E ratio;
- Brier and scaled Brier scores;
- weighted-decile calibration plots.

**Classification:** sensitivity, specificity, PPV and NPV at thresholds fixed in advance.
- **Models:** predicted risk at or above the 2021–2023 weighted prevalence of the endpoint.
- **Scores:** OMRI-Anthro 50 and 75; BMI 25 and 30; WHtR 0.5 and 0.6.

**Reclassification:** continuous (category-free) NRI and IDI [6] were computed as **secondary, descriptive** measures, because both are known to overstate incremental value [13, 14].

**Uncertainty:** a Rao–Wu rescaling bootstrap of PSUs within strata [R1].
- m_h = n_h − 1, and weights multiplied by n_h/m_h.
- 95 % CIs are design-based *t* intervals: g⁻¹(g(θ̂) ± t_df,0.975 × SD_rep[g(θ̂*)]), where SD_rep is the standard deviation of the bootstrap replicates and df is the design degrees of freedom of the sample in which the estimate was computed (15 for 2021–2023, 25 for 2017–2020).
- g is the identity for AUCs, AUC differences, calibration intercepts and slopes, Brier scores, NRI and IDI; the log for O/E ratios; and the logit for proportions. Where an interval on the identity scale would cross a natural boundary, it was truncated.
- These intervals use the same bootstrap standard error and reference distribution as the reported p values, so an interval excludes the null value exactly when the unadjusted p value is below 0.05. Earlier drafts reported percentile intervals, which ignore the small design df and were a median 8–12 % too narrow (`audit/OMRI_CONFIDENCE_INTERVAL_REMEDIATION.md`).
- Survey-logistic regression coefficients and odds ratios use Taylor-linearised standard errors with *t*(df) critical values.
- Model predictions were held fixed within each replicate.
- B = 500 for the temporal-validation, calibration, paired-difference and nested cross-validation analyses.
- B = 250 for the Stage 1 out-of-fold AUC and NRI/IDI tables, the normal-BMI Stage 2 tables and the Stage 3 summary AUC table.

**Tests:** bootstrap Wald statistics (estimate ÷ bootstrap SE) were referred to *t* with the design df (15 or 25); every bootstrap-based p value reported for inference (AUC differences, NRI and IDI) is this design-df *t* value, Holm-adjusted within its family. Normal-reference (*z*) p values appear only where explicitly labelled as a supplementary diagnostic of the effect of the small design df. For linear statistics, the bootstrap SE agreed with the Taylor-linearised SE to within 1 % (2021–2023; all 32,768 possible replicates enumerated).

**Multiplicity:** Holm adjustment [R2] within each family:
- 7 endpoints × {BMI, WHtR} = 14 comparisons;
- 4 endpoints × 2 comparators = 8 comparisons for the normal-BMI subgroup.

**Normal-BMI subgroup (18.5 ≤ BMI < 25 kg/m²).**
- Pure-score AUCs are frozen-score evaluations.
- Odds ratios per SD of Z_OMRI, from age × sex-adjusted models, are **associations re-estimated within each cohort**, not frozen-model validation.

### 2.12 Software and reproducibility

**Software:** Python 3 with numpy, pandas, scipy, statsmodels, patsy and pyreadstat. Exact versions are in `requirements-analysis.lock.txt`.

**Scripts:**
- `nhanes_2021_2023_feasibility_audit.py`;
- `phase2_survey_allometric_analysis.py`;
- `phase3_clinical_and_composite.py`;
- `audit/manuscript_reconciliation_analyses.py`, which produces the pure-score paired comparisons, the OMRI-Clinical cross-endpoint AUCs and the cohort characteristics (B = 500, seed 2027).

**Reproduction:** `download_nhanes.py` fetches the public files and verifies their checksums. The pipeline reproduces every preserved output byte-for-byte (`OMRI_REPRODUCIBILITY_GUIDE.md`).

---

## 3. Results

### 3.1 Cohorts

**Table 2. Cohort characteristics** (survey-weighted with the MEC weight unless stated; event counts unweighted).

| Characteristic | 2021–2023 (derivation) | 2017–2020 (temporal validation) |
|---|---|---|
| Anthropometric cohort, n (women / men) | 5,898 (3,205 / 2,693) | 8,338 (4,212 / 4,126) |
| Mean age, years | 47.67 | 47.44 |
| Women, % | 50.53 | 50.99 |
| Mean BMI, kg/m² | 29.47 | 29.59 |
| Aged ≥ 80 (top-coded), n (weighted %) | 288 (4.0 %) | 476 (3.9 %) |
| HOMA-IR sample (fasting weight > 0), n (events) | 2,746 (1,314) | 3,672 (1,920) |
| Non-waist / full MetS sample, n (events) | 2,731 (1,460 / 1,248) | 3,413 (1,907 / 1,613) |
| Non-waist MetS weighted prevalence, % (95 % CI) | 47.7 (44.0–51.4) | 51.2 (48.5–54.0) |
| Dysglycemia / diabetes sample, n (events) | 5,621 (2,230 / 938) | 7,999 (3,548 / 1,520) |
| Dyslipidemia sample, n (events) | 2,772 (1,423) | 3,687 (1,828) |
| Hypertension sample, n (events) | 5,835 (3,088) | 7,856 (4,301) |

### 3.2 Allometric exponents and residual structure (2021–2023)

**Raw measures were strongly collinear** (unweighted Spearman correlations, n = 5,898):
- weight–waist 0.881, weight–hip 0.833, waist–hip 0.818;
- waist–BMI 0.901, waist–WHtR 0.932.

**Age and sex effects.**
- Non-linearity in age was significant for weight (F₃,₁₃ = 97.97, p = 3.55 × 10⁻⁹) and hip (F₃,₁₃ = 60.27, p = 6.96 × 10⁻⁸).
- The age-spline × sex interaction was significant for hip (F₄,₁₂ = 56.85, p = 1.06 × 10⁻⁷).
- Adding ln WC to the hip equation did not improve fit (F₁,₁₅ = 1.02, p = 0.328; R² 0.91420 → 0.91423).

**Exponents** (Taylor 95 % CI, *t*₁₅; for weight, also the 500-replicate PSU-bootstrap design-based *t*₁₅ interval):

| Equation | ln H | ln W | R² |
|---|---|---|---|
| Weight | 1.912 (1.726–2.098; bootstrap 1.732–2.093) | — | 0.2279 |
| Waist | −0.790 (−0.837 to −0.743) | 0.665 (0.656–0.674) | 0.9073 |
| Hip | −0.359 (−0.395 to −0.323) | 0.503 (0.496–0.511) | 0.9142 |

**Residual correlations.**
- **Derivation sample:**
  - The survey-weighted linear correlations of ε_W with the other two residuals were zero by construction (|r| < 10⁻¹¹).
  - The empirical correlation r(ε_WC|W, ε_HC|W) was −0.019.
  - The absolute residuals were weakly correlated (r = 0.06–0.12), so the components are **near-orthogonal but not independent**.
- **Frozen equations in 2017–2020:** the linear correlations were 0.012, 0.019 and −0.002.
- **Without weight conditioning:** height-adjusted residuals were highly collinear (r = 0.898–0.952).

### 3.3 Metabolic associations of the three residuals (2021–2023)

**Table 3. Mutually adjusted, survey-weighted associations of the standardised residuals with cardiometabolic traits** (β per SD; p values shown for the hip residual).

| Outcome (weight; n) | z_εW β | z_εWC\|W β | z_εHC\|W β (p) | Model R² | BMI model R² | WHtR model R² |
|---|---:|---:|---:|---:|---:|---:|
| ln HOMA-IR (`WTSAF2YR`; 2,746) | +0.473 | +0.190 | −0.066 (5.8 × 10⁻⁵) | 0.3884 | 0.3145 | 0.3665 |
| ln HbA1c (`WTPH2YR`; 5,619) | +0.031 | +0.016 | −0.013 (7.9 × 10⁻⁶) | 0.1836 | 0.1600 | 0.1753 |
| HDL, mg/dL (`WTPH2YR`; 5,358) | −4.506 | −2.133 | +1.709 (4.6 × 10⁻⁷) | 0.2596 | 0.2104 | 0.2359 |
| ln TG (`WTSAF2YR`; 2,772) | +0.134 | +0.128 | −0.081 (9.3 × 10⁻⁵) | 0.2238 | 0.1312 | 0.1689 |
| SBP, mmHg (`WTMEC2YR`; 5,804) | +0.674 | −0.034 | −0.706 (1.1 × 10⁻³) | 0.2454 | 0.2303ᵃ | 0.2305ᵃ |

ᵃ The SBP comparator models excluded the `on_bp_meds` covariate that the Stage 1 residual model includes. Under identical covariates, the Z_OMRI model R² is 0.2314.

**Direction of the associations.**
- Higher weight and waist residuals were associated with adverse HOMA-IR, HbA1c, triglyceride and HDL levels.
- The hip residual was associated with favourable levels of all five traits. Its sign was the same in 100 % of 500 PSU-bootstrap replicates.
- The waist residual was essentially unrelated to SBP (β −0.034).
- These are cross-sectional associations. They do not establish that larger hips are protective.

**Effect modification and non-linearity of the hip residual.**
- Hip × sex interactions were not significant for any of the four traits tested (p = 0.058–0.247).
- For HDL, HOMA-IR and triglycerides, neither quadratic hip terms (p = 0.228, 0.219 and 0.323) nor 4-df spline terms (p = 0.447, 0.129 and 0.380) were significant.
- For ln HbA1c, the hip association was non-linear, with attenuation at high hip residuals (quadratic p = 0.024; spline p = 0.0068).

### 3.4 Composite weights and reference-quarter bands

**Weights.** Averaging the five standardised slope vectors gave **w = (0.850, 0.440, −0.290)**.
- **Comparison with MetS log-odds:** the cosine similarity with the unit vector of non-waist MetS log-odds estimated in the same cohort, (0.814, 0.445, −0.373), was 0.9959. This is not an independent check, because both use the same data and outcome information.
- **Stability:** across 105 nested training folds, the re-estimated weights ranged from 0.825 to 0.873, 0.373 to 0.486, and −0.349 to −0.238.

**Score distribution.**
- Z_OMRI was close to normal (weighted skewness 0.11, kurtosis 2.74).
- The four bands contained 26.3 %, 24.3 %, 23.5 % and 25.9 % of the weighted 2021–2023 population.
- In 2017–2020 they contained 24.7 %, 24.3 %, 24.0 % and 27.0 %.

**Prevalence across the descriptive bands in 2021–2023** (< 25 → ≥ 75):
- HOMA-IR ≥ 2.5: 11.65 % → 39.49 % → 61.50 % → 81.78 %;
- non-waist MetS: 22.20 % → 43.28 % → 64.26 % → 65.13 %;
- dyslipidemia: 22.85 % → 44.40 % → 58.66 % → 66.60 %;
- dysglycemia: 17.60 % → 30.26 % → 41.32 % → 49.45 %;
- hypertension: 30.12 % → 41.43 % → 57.06 % → 61.48 %.

The bands are reference quarters and were not designed as clinical thresholds.

### 3.5 Internal validation (2021–2023)

**Table 4. Discrimination of age × sex + index models in 2021–2023: apparent and fully nested PSU-grouped cross-validation** (AUC, 95 % CI).

| Endpoint | OMRI apparent | OMRI nested | BMI nested | WHtR nested | Age × sex only | Nested OMRI − WHtR (p_Holm) | Nested OMRI − BMI (p_Holm) |
|---|---|---|---|---|---|---|---|
| HOMA-IR ≥ 2.5 | 0.825 | 0.820 (0.795–0.846) | 0.804 | 0.823 | 0.541 | −0.003 (1.00) | +0.017 (0.34) |
| Non-waist MetS | 0.825 | 0.820 (0.802–0.839) | 0.795 | 0.809 | 0.744 | +0.011 (< 0.001) | +0.026 (< 0.001) |
| Full MetS | 0.862 | 0.857 (0.840–0.874) | 0.823 | 0.841 | 0.727 | +0.016 (< 0.001) | +0.034 (< 0.001) |
| Dysglycemia | 0.789 | 0.785 (0.763–0.806) | 0.773 | 0.781 | 0.730 | +0.004 (0.34) | +0.012 (0.010) |
| Diabetes | 0.811 | 0.805 (0.785–0.825) | 0.779 | 0.794 | 0.717 | +0.010 (0.072) | +0.025 (0.003) |
| Dyslipidemia | 0.743 | 0.733 (0.707–0.759) | 0.698 | 0.715 | 0.625 | +0.018 (< 0.001) | +0.035 (0.002) |
| Hypertension | 0.791 | 0.788 (0.775–0.801) | 0.787 | 0.788 | 0.746 | −0.000 (1.00) | +0.001 (1.00) |

**Optimism.**
- The fully nested estimates were 0.003–0.010 below the apparent ones.
- Deriving the composite on the full sample rather than within folds contributed ≤ 0.001 (column B vs C in `nested_cv_auc.csv`).

**Fold sensitivity.**
- Across 20 alternative fold seeds, the range of nested AUCs was ≤ 0.010 for each endpoint.
- Age × sex + OMRI exceeded age × sex + WHtR in 20 of 20 seeds for five endpoints, 2 of 20 for hypertension and 0 of 20 for HOMA-IR.

**Calibration.** Nested internal calibration of the OMRI-Clinical analogue was close to ideal: O/E 1.000, calibration-in-the-large +0.001, slope 0.971.

### 3.6 Temporal validation: discrimination of the frozen models

**Table 5. Frozen 2021–2023 models applied without refitting to 2017–2020** (AUC, 95 % CI).

| Endpoint | n (events) | Age × sex + OMRI | Age × sex + BMI | Age × sex + WHtR | Age × sex only |
|---|---|---|---|---|---|
| HOMA-IR ≥ 2.5 | 3,672 (1,920) | 0.821 (0.798–0.843) | 0.809 (0.784–0.834) | 0.817 (0.796–0.838) | 0.544 |
| Non-waist MetS | 3,413 (1,907) | 0.807 (0.786–0.828) | 0.794 (0.771–0.817) | 0.800 (0.777–0.823) | 0.737 |
| Full MetS | 3,413 (1,613) | 0.856 (0.835–0.876) | 0.838 (0.816–0.860) | 0.847 (0.826–0.869) | 0.728 |
| Dysglycemia | 7,999 (3,548) | 0.792 (0.777–0.807) | 0.784 (0.766–0.802) | 0.790 (0.773–0.806) | 0.746 |
| Diabetes | 7,999 (1,520) | 0.810 (0.792–0.828) | 0.791 (0.778–0.805) | 0.802 (0.787–0.817) | 0.738 |
| Dyslipidemia | 3,687 (1,828) | 0.717 (0.686–0.748) | 0.702 (0.674–0.730) | 0.714 (0.683–0.745) | 0.631 |
| Hypertension | 7,856 (4,301) | 0.793 (0.779–0.807) | 0.788 (0.773–0.802) | 0.791 (0.777–0.805) | 0.759 |

**Table 6. Paired AUC differences, frozen models, 2017–2020** (95 % CI, design-based *t*₂₅, not adjusted for multiplicity; Holm adjustment over 14 comparisons for p values).

| Endpoint | OMRI − BMI | p_Holm | OMRI − WHtR | p_Holm |
|---|---|---|---|---|
| HOMA-IR ≥ 2.5 | +0.012 (−0.002, +0.026) | 0.51 | +0.003 (−0.005, +0.012) | 1.00 |
| Non-waist MetS | +0.012 (+0.003, +0.021) | 0.096 | +0.006 (+0.000, +0.012) | 0.26 |
| Full MetS | +0.018 (+0.009, +0.027) | **0.007** | +0.008 (+0.002, +0.015) | 0.096 |
| Dysglycemia | +0.008 (+0.000, +0.016) | 0.26 | +0.002 (−0.002, +0.007) | 1.00 |
| Diabetes | +0.019 (+0.010, +0.027) | **0.002** | +0.008 (+0.002, +0.015) | 0.13 |
| Dyslipidemia | +0.015 (+0.004, +0.026) | 0.091 | +0.003 (−0.003, +0.010) | 1.00 |
| Hypertension | +0.005 (+0.002, +0.009) | 0.089 | +0.002 (−0.002, +0.005) | 1.00 |

**Interpretation.**
- **Point estimates:** age × sex + OMRI had the highest AUC on all seven endpoints, but the margins were small.
- **Against BMI:** the advantage survived multiplicity adjustment for **full MetS and diabetes only**. With a normal reference instead of *t*₂₅, dyslipidemia and hypertension would also have appeared significant (p_Holm ≈ 0.04).
- **Against WHtR:** all differences were ≤ 0.008 and none was significant. Differences of this size are not clinically meaningful.
- **Internal vs temporal:** in the internal nested analysis, OMRI's advantage over WHtR was significant for three endpoints (Table 4). That advantage did **not** reproduce in temporal validation, which is the more relevant evidence.
- **Refitted values:** the superseded AUCs from models refitted in 2017–2020 (0.720–0.861) were 0.003–0.005 higher than the frozen-model values.

### 3.7 OMRI-Anthro used alone versus WHtR and BMI

**Table 7. Pure scores (no age/sex model): AUC and paired differences** (95 % CI; Holm adjustment over 14 comparisons per cohort).

| Endpoint | Cohort | OMRI-Anthro | WHtR | BMI | OMRI-Anthro − WHtR (p_Holm) | OMRI-Anthro − BMI (p_Holm) |
|---|---|---|---|---|---|---|
| HOMA-IR ≥ 2.5 | 2021–2023 | 0.818 | 0.809 | 0.802 | +0.009 (−0.005, +0.023) (0.52) | +0.016 (−0.004, +0.036) (0.43) |
| | 2017–2020 | 0.814 | 0.809 | 0.805 | +0.005 (−0.005, +0.015) (1.00) | +0.009 (−0.007, +0.025) (1.00) |
| Non-waist MetS | 2021–2023 | 0.707 | 0.749 | 0.690 | −0.041 (−0.051, −0.032) (< 0.001) | +0.018 (+0.000, +0.035) (0.24) |
| | 2017–2020 | 0.695 | 0.740 | 0.697 | −0.045 (−0.056, −0.033) (< 0.001) | −0.002 (−0.018, +0.014) (1.00) |
| Full MetS | 2021–2023 | 0.776 | 0.812 | 0.754 | −0.036 (−0.045, −0.027) (< 0.001) | +0.021 (+0.007, +0.035) (0.040) |
| | 2017–2020 | 0.774 | 0.821 | 0.774 | −0.047 (−0.057, −0.036) (< 0.001) | +0.000 (−0.012, +0.012) (1.00) |
| Dysglycemia | 2021–2023 | 0.656 | 0.709 | 0.650 | −0.052 (−0.064, −0.040) (< 0.001) | +0.007 (−0.007, +0.021) (0.53) |
| | 2017–2020 | 0.647 | 0.708 | 0.657 | −0.061 (−0.071, −0.050) (< 0.001) | −0.010 (−0.024, +0.004) (0.98) |
| Diabetes | 2021–2023 | 0.707 | 0.743 | 0.687 | −0.036 (−0.050, −0.023) (< 0.001) | +0.020 (+0.004, +0.036) (0.12) |
| | 2017–2020 | 0.680 | 0.728 | 0.674 | −0.048 (−0.057, −0.039) (< 0.001) | +0.006 (−0.004, +0.016) (1.00) |
| Dyslipidemia | 2021–2023 | 0.698 | 0.704 | 0.661 | −0.006 (−0.018, +0.005) (0.53) | +0.037 (+0.019, +0.055) (0.005) |
| | 2017–2020 | 0.676 | 0.698 | 0.666 | −0.022 (−0.033, −0.011) (0.002) | +0.010 (−0.003, +0.023) (0.98) |
| Hypertension | 2021–2023 | 0.649 | 0.705 | 0.660 | −0.056 (−0.064, −0.047) (< 0.001) | −0.011 (−0.019, −0.004) (0.038) |
| | 2017–2020 | 0.630 | 0.697 | 0.649 | −0.067 (−0.075, −0.059) (< 0.001) | −0.019 (−0.026, −0.011) (< 0.001) |

2021–2023 values are apparent; nested OMRI-Anthro AUCs differ from them by ≤ 0.002. 2017–2020 values use the frozen scoring parameters.

**Against WHtR.** Used alone, OMRI-Anthro had a **lower AUC than WHtR on six of seven endpoints in both cycles**.
- In 2017–2020, all six differences were significant (−0.022 to −0.067).
- In 2021–2023, five were significant; dyslipidemia was not (−0.006).
- The exception was **HOMA-IR ≥ 2.5**, where OMRI-Anthro was numerically higher in both cycles but not significantly (2017–2020: +0.005, 95 % CI −0.005 to +0.015).

**Against BMI.**
- In 2021–2023, OMRI-Anthro was significantly better for full MetS and dyslipidemia, and significantly worse for hypertension.
- In 2017–2020, it was not significantly better on any endpoint, and it was worse for hypertension (−0.019, p_Holm < 0.001).

**Effect of modelling age and sex.** The deficit disappears once age and sex are modelled (Tables 5–6).
- OMRI-Anthro is age- and sex-standardised by construction; WHtR is not.
- **This study did not test** whether the information WHtR carries that OMRI-Anthro lacks is age-related or comes from another source.
- The earlier explanation that WHtR acts as a proxy for age is therefore withdrawn as untested.

### 3.8 Calibration of the frozen models in 2017–2020

**Table 8. Calibration of the frozen age × sex + OMRI models in 2017–2020.**

| Endpoint | Calibration-in-the-large (95 % CI) | Slope (95 % CI) | O/E (95 % CI) | Brier | Scaled Brier |
|---|---|---|---|---|---|
| HOMA-IR ≥ 2.5 | −0.02 (−0.15 to 0.10) | 1.00 (0.87–1.13) | 0.99 (0.95–1.04) | 0.173 | 0.308 |
| Non-waist MetS | 0.19 (0.06–0.31) | 0.92 (0.82–1.02) | 1.07 (1.02–1.11) | 0.180 | 0.279 |
| Full MetS | 0.15 (−0.00 to 0.30) | 0.97 (0.87–1.08) | 1.05 (1.00–1.11) | 0.155 | 0.368 |
| Dysglycemia | 0.02 (−0.09 to 0.12) | 1.03 (0.95–1.11) | 1.01 (0.96–1.06) | 0.175 | 0.236 |
| Diabetes | 0.04 (−0.05 to 0.14) | 1.00 (0.91–1.08) | 1.03 (0.96–1.10) | 0.103 | 0.157 |
| Dyslipidemia | 0.01 (−0.09 to 0.11) | 0.88 (0.74–1.01) | 1.00 (0.96–1.05) | 0.215 | 0.140 |
| Hypertension | 0.03 (−0.07 to 0.12) | 1.03 (0.96–1.11) | 1.01 (0.97–1.05) | 0.185 | 0.259 |

**Five endpoints were well calibrated as measured.** For HOMA-IR, dysglycemia, diabetes, dyslipidemia and hypertension, the calibration-in-the-large CIs included 0, and the slopes were 0.88–1.03.

**Non-waist MetS was under-predicted by every model; full MetS borderline.**
- Non-waist MetS intercepts: OMRI 0.19, BMI 0.20, WHtR 0.19, age × sex alone 0.20.
- Full MetS intercepts: 0.15–0.16 for all models. For the OMRI model the intercept CI just includes 0 (−0.00 to 0.30) and the O/E CI has a lower limit of 1.00.
- Age × sex alone is under-predicted by the same amount, so the shortfall reflects a difference in MetS prevalence at a given age and sex between cycles. It is not specific to OMRI.
- **Triglyceride assay.** As measured, the newer triglyceride method's higher values partly offset the shortfall. With 2017–2020 values put on the 2021–2023 scale by the NCHS forward equation, the OMRI model's full MetS intercept was 0.21 (0.06–0.35, O/E 1.08) and dyslipidemia became under-predicted (O/E 1.05, 1.01–1.09) (§3.13).
- **Cholesterol medication.** The shortfall persisted when medication information was ignored (non-waist MetS O/E 1.09, 1.04–1.15), so the routing difference does not explain it (§3.13).

**Scaled Brier score.** It was higher for age × sex + OMRI than for the BMI and WHtR models on every endpoint (`stage3_frozen_validation_metrics.csv`).

**OMRI-Clinical, the deployed model (Figure 2).**

| Measure | 2021–2023 (apparent) | 2017–2020 (temporal) |
|---|---|---|
| AUC (95 % CI) | 0.825 (0.806–0.843) | 0.807 (0.787–0.826) |
| Observed / mean predicted | 0.477 / 0.477 | 0.512 / 0.480 |
| O/E (95 % CI) | 1.000ᵃ | 1.067 (1.023–1.112) |
| Calibration-in-the-large (95 % CI) | 0.000ᵃ | 0.187 (0.064–0.309) |
| Calibration slope (95 % CI) | 1.000ᵃ | 0.920 (0.823–1.017) |
| Brier / scaled Brier | 0.170 / 0.319 | 0.180 / 0.279 |

ᵃ By construction of the fit.

**Where OMRI-Clinical under-predicted in 2017–2020.**
- **By decile:** probabilities were too low in deciles 2–4 (predicted 13.0–32.9 % vs observed 17.5–37.5 %).
- **By age:** O/E was 1.17 (1.06–1.30) at ages 18–39, 1.05 (0.96–1.14) at 40–59 and 1.03 (0.99–1.08) at 60–80.
- **By sex:** O/E was 1.08 (0.99–1.19) in women and 1.05 (0.99–1.11) in men.

**OMRI-Clinical scored against other endpoints** (temporal AUCs):
- full MetS 0.847 (0.826–0.868);
- diabetes 0.806 (0.788–0.824);
- hypertension 0.787;
- dysglycemia 0.786;
- HOMA-IR 0.739;
- dyslipidemia 0.705.

Its probabilities refer only to non-waist MetS clustering and are not calibrated for these endpoints.

### 3.9 OMRI-Clinical recalibration: two reporting scenarios

**[AUTHOR DECISION REQUIRED].**
- The frozen OMRI-Clinical v1.1 remains the **primary model** of this manuscript and of the deployed calculator.
- Recalibration was evaluated as a separate, versioned proposal (`omri_clinical_recalibration_proposal.json`). It has **not** been applied.

**Scenario A — frozen model retained (primary).**
- OMRI-Clinical v1.1 discriminates comparably in both cycles: AUC 0.825 apparent and 0.807 in temporal validation.
- In 2017–2020, it under-estimates the probability of current non-waist MetS clustering by about 3 percentage points on average (O/E 1.067), and by more at ages 18–39 (O/E 1.17).
- Its percentages should be read as approximate estimates of current trait clustering, calibrated to the 2021–2023 population.

**Scenario B — recalibrated model considered (proposal only).** Logistic updating of logit p [8]:

| Candidate | Parameters (95 % CI) | Evaluated in | O/E | Calibration-in-the-large | Slope | Mean absolute decile error |
|---|---|---|---|---|---|---|
| None (v1.1) | — | 2017–2020 | 1.067 | +0.187 | 0.920 | 0.033 |
| M1, intercept-only, estimated in 2017–2020 | a = +0.187 (0.067–0.306) | 2017–2020, PSU-grouped out-of-fold | 1.000 | +0.001 | 0.919 | 0.018 |
| | | 2021–2023 (applied back) | 0.937 | −0.187 | 1.000 | 0.033 |
| M1, estimated in pooled 2017–2023 | a = +0.094 | 2017–2020 / 2021–2023 (apparent) | 1.032 / 0.968 | +0.093 / −0.094 | 0.920 / 1.000 | 0.022 / 0.022 |
| M2, intercept + slope, estimated in 2017–2020 | a = +0.180 (0.064–0.295), b = 0.920 (0.817–1.023) | 2017–2020, out-of-fold | 1.001 | +0.002 | 0.994 | 0.016 |
| | | 2021–2023 (applied back) | 0.937 | −0.180 | 1.087 | 0.036 |
| M2, estimated in pooled 2017–2023 | a = +0.092, b = 0.958 | 2017–2020 / 2021–2023 (apparent) | 1.032 / 0.968 | +0.091 / −0.092 | 0.961 / 1.044 | 0.019 / 0.024 |

**Results of the updates.**
- No update changes discrimination: AUC 0.806–0.807 in 2017–2020 and 0.825 in 2021–2023.
- An update estimated in 2017–2020 removes the shortfall there, but creates an equal over-prediction when applied back to 2021–2023 (O/E 0.937).
- The pooled update halves the error in both cycles.

**Limitations of recalibration.**
- The pooled candidate is evaluated only in the data used to estimate it.
- Neither candidate addresses the age-specific pattern; an age-specific update would be a new model.
- Both cycles come from the same survey programme.

**What adoption would require.**
- The authors must choose the target population: pre-pandemic, post-pandemic or pooled.
- Triglycerides should first be put on a common scale with the NCHS bridging equation (§2.4, §3.13). The candidates above were estimated on as-measured values; on a common scale the 2017–2020 shortfall is larger (O/E 1.097), so they would partly absorb an assay artefact and would need to be re-estimated.
- Any adopted update should be released as a separately versioned model and validated in an independent cohort.

### 3.10 Classification at pre-specified thresholds (2017–2020)

**Rules based on predicted risk.** At a predicted risk at or above the 2021–2023 prevalence, age × sex + OMRI had sensitivity and specificity similar to the BMI and WHtR models. For example, for non-waist MetS:
- OMRI: 0.75 / 0.71;
- BMI: 0.73 / 0.72;
- WHtR: 0.72 / 0.72.

**Fixed score cut-points.**
- OMRI-Anthro ≥ 75: specificity 0.76–0.93, sensitivity 0.33–0.46 across endpoints.
- WHtR ≥ 0.5: sensitivity 0.93–0.99, specificity 0.20–0.33.

The full table, including PPV and NPV, is in `OMRI_VALIDATION_RESULTS.md` §5. PPV and NPV depend on prevalence and do not transfer to other settings.

### 3.11 Continuous NRI and IDI (secondary)

**Table 9. Continuous NRI and IDI of age × sex + OMRI over the frozen comparator models, 2017–2020** (95 % CI; p_Holm = design-df *t*₂₅ p value, Holm-adjusted over the 14 comparisons; p_Holm < 0.005 unless shown).

| Endpoint | NRI vs BMI | IDI vs BMI | NRI vs WHtR | IDI vs WHtR |
|---|---|---|---|---|
| HOMA-IR ≥ 2.5 | 0.22 (0.10, 0.33) | 0.028 (0.015, 0.041) | 0.07 (−0.07, 0.21); p 0.33 | 0.001 (−0.009, 0.010); p 1.00 |
| Non-waist MetS | 0.46 (0.35, 0.56) | 0.035 (0.026, 0.043) | 0.37 (0.29, 0.45) | 0.016 (0.010, 0.021) |
| Full MetS | 0.58 (0.50, 0.67) | 0.057 (0.048, 0.067) | 0.47 (0.39, 0.54) | 0.026 (0.019, 0.032) |
| Dysglycemia | 0.27 (0.18, 0.36) | 0.016 (0.010, 0.021) | 0.11 (0.04, 0.18); p 0.021 | 0.002 (−0.001, 0.006); p 0.65 |
| Diabetes | 0.49 (0.40, 0.59) | 0.029 (0.021, 0.038) | 0.32 (0.22, 0.42) | 0.011 (0.003, 0.019); p 0.048 |
| Dyslipidemia | 0.43 (0.31, 0.55) | 0.037 (0.027, 0.046) | 0.32 (0.24, 0.39) | 0.018 (0.013, 0.024) |
| Hypertension | 0.08 (0.01, 0.14); p 0.066 | 0.004 (0.000, 0.008); p 0.11 | 0.06 (−0.01, 0.12); p 0.20 | −0.000 (−0.003, 0.003); p 1.00 |

**How to read Table 9.**
- Continuous NRI values of 0.32–0.47 over WHtR accompany AUC gains of ≤ 0.008 that are not statistically significant.
- Category-free NRI is known to overstate incremental value, even in independent validation data [13], and both NRI and IDI can reward mis-calibration [14].
- These measures are reported for completeness and **are not used as evidence of superiority**.
- The primary comparative evidence is the paired AUC difference with its CI (Table 6), together with calibration (Table 8).
- Statistically detectable reclassification is not the same as clinically meaningful improvement. No decision-analytic assessment, such as decision-curve analysis [11], was performed.

### 3.12 Normal-BMI subgroup (18.5 ≤ BMI < 25 kg/m²)

**Table 10. Pure-score discrimination among normal-BMI adults** (AUC, 95 % CI; paired differences Holm-adjusted over 8 comparisons per cohort).

| Endpoint | Cohort | n (events) | OMRI-Anthro | WHtR | BMI | OMRI-Anthro − WHtR (p_Holm) | OMRI-Anthro − BMI (p_Holm) |
|---|---|---|---|---|---|---|---|
| HOMA-IR ≥ 2.5 | 2021–2023 | 760 (114) | 0.726 (0.669–0.783) | 0.597 (0.537–0.658) | 0.494 (0.406–0.582) | +0.129 (+0.052, +0.205) (0.012) | +0.232 (+0.119, +0.345) (0.004) |
| | 2017–2020 | 941 (170) | 0.687 (0.606–0.768) | 0.669 (0.594–0.744) | 0.641 (0.566–0.717) | +0.018 (−0.027, +0.063) (1.00) | +0.045 (−0.039, +0.130) (1.00) |
| Non-waist MetS | 2021–2023 | 762 (245) | 0.657 (0.604–0.711) | 0.777 (0.726–0.827) | 0.574 (0.503–0.646) | −0.119 (−0.188, −0.051) (0.012) | +0.083 (+0.006, +0.160) (0.074) |
| | 2017–2020 | 878 (291) | 0.646 (0.563–0.728) | 0.761 (0.704–0.818) | 0.612 (0.542–0.682) | −0.115 (−0.166, −0.065) (< 0.001) | +0.034 (−0.037, +0.105) (1.00) |
| Dysglycemia | 2021–2023 | 1,497 (366) | 0.596 (0.556–0.636) | 0.706 (0.659–0.752) | 0.546 (0.511–0.581) | −0.110 (−0.139, −0.080) (< 0.001) | +0.050 (+0.016, +0.083) (0.019) |
| | 2017–2020 | 1,999 (567) | 0.561 (0.516–0.606) | 0.711 (0.672–0.750) | 0.572 (0.527–0.617) | −0.150 (−0.177, −0.122) (< 0.001) | −0.011 (−0.054, +0.032) (1.00) |
| Dyslipidemia | 2021–2023 | 770 (254) | 0.656 (0.599–0.714) | 0.711 (0.668–0.753) | 0.551 (0.507–0.595) | −0.054 (−0.112, 0.004) (0.074) | +0.105 (+0.045, +0.166) (0.012) |
| | 2017–2020 | 946 (280) | 0.650 (0.573–0.727) | 0.717 (0.649–0.784) | 0.562 (0.505–0.620) | −0.067 (−0.115, −0.019) (0.049) | +0.087 (+0.018, +0.157) (0.078) |

Source: `audit/manuscript_outputs/pure_score_paired_auc.csv` (B = 500). The AUC point estimates match the Stage 2 tables. The CIs differ slightly from the B = 250 Stage 2 tables in `OMRI_VALIDATION_RESULTS.md` §6.

**Insulin resistance.**
- In the derivation cycle, OMRI-Anthro discriminated HOMA-IR ≥ 2.5 better than both WHtR and BMI. BMI had no discrimination within this BMI-restricted group (AUC 0.494).
- The advantage persisted under fully nested cross-validation (0.726).
- In the temporal-validation cycle, the AUCs were 0.687 (OMRI-Anthro), 0.669 (WHtR) and 0.641 (BMI), and **the differences were not significant**.

**Other endpoints.**
- For non-waist MetS, dysglycemia and dyslipidemia, **WHtR discriminated better than OMRI-Anthro in both cycles**. The difference was significant in 5 of the 6 cycle–endpoint pairs; the exception was dyslipidemia in 2021–2023 (p_Holm 0.074).
- WHR and ABSI also had higher AUCs than OMRI-Anthro for these endpoints (`OMRI_VALIDATION_RESULTS.md` §6).

**Associations within each cohort** (age × sex-adjusted; re-estimated in each cohort, so not frozen-model validation). Odds ratios per SD of Z_OMRI in 2021–2023, with prevalence in the lowest vs highest quartile:
- HOMA-IR ≥ 2.5: OR 4.03 (2.47–6.58); 2.9 % vs 29.6 %;
- non-waist MetS: OR 4.08 (2.51–6.63); 16.6 % vs 45.7 %;
- dyslipidemia: OR 3.16 (2.04–4.92); 18.0 % vs 49.7 %;
- dysglycemia: OR 1.73 (1.37–2.18).

In 2017–2020, the corresponding odds ratios were 3.44, 3.39, 2.51 and 1.45 (all p ≤ 0.007).

**What these results show.**
- Z_OMRI is associated with current metabolic abnormalities among adults with normal BMI, so normal BMI does not imply low metabolic risk.
- These data do not show that OMRI is a better screening tool than WHtR in this group.
- Nor do they show that OMRI predicts future disease.

### 3.13 Sensitivity analyses

- **Pregnancy status:** excluding women whose pregnancy status was unreleased or could not be ascertained changed temporal AUCs by ≤ 0.004 and O/E by ≤ 0.002.
- **Bootstrap weight rescaling** (audit D11): the corrected rescaling moved CI limits by ≤ 0.002 and did not change point estimates.
- **Bootstrap reproducibility:** CIs reproduced exactly with fixed seeds. Across 20 seeds, the SD of CI limits was ≤ 0.002.
- **Interval method (R1):** replacing percentile intervals with design-based *t* intervals widened the 2,503 bootstrap intervals by a median of 11 % (df 15) and 8 % (df 25). Point estimates, p values and every Holm-adjusted conclusion were unchanged. Four intervals that had excluded the null value no longer do: the full MetS calibration intercept of the OMRI model in 2017–2020 (above), the age × sex-only diabetes slope, the nested internal dysglycemia OMRI − WHtR difference (+0.004, −0.000 to 0.008) and the 2021–2023 normal-BMI dyslipidemia OMRI-Anthro − WHtR difference (−0.054, −0.112 to +0.004).

**Cholesterol-medication definitions (R2).** Models were fitted on 2021–2023 under each definition and applied unchanged to 2017–2020 (B = 500; Holm within the 6 lipid-endpoint comparisons):
- **D1** primary; **D1s** unknown medication status never treated as "no"; **D2** medication counted only with a reported diagnosis (`BPQ080 = 1`), a criterion asked of everyone in both cycles; **D3** laboratory criteria only, ignoring medication (a different construct: measured rather than treated-or-untreated dyslipidemia); **D4** untreated participants only. A routing-comparable subgroup could not be defined, because 2021–2023 lacks `BPQ060` and `BPQ090D`.
- **Prevalence:** D2 changed prevalence by ≤ 1.7 points in either cycle. The 2017–2020 excess of non-waist MetS was 3.5 points under D1 and 4.4 points under D3.
- **Discrimination:** Age × sex + OMRI AUCs changed by ≤ 0.014 and comparator AUCs by ≤ 0.020; the ranking OMRI ≥ WHtR > BMI > age × sex was the same under every definition.
- **Paired differences:** OMRI's advantage over BMI for full MetS held under D3 (+0.016, +0.005 to +0.027) and D4. For non-waist MetS it did not (D3: +0.008, −0.002 to +0.019; p_Holm-6 0.40). No definition gave OMRI a significant advantage over WHtR for non-waist MetS.
- **Calibration:** the OMRI model's non-waist MetS O/E in 2017–2020 was 1.067 (D1), 1.063 (D2), 1.089 (D3) and 1.106 (D4).
- **Association:** the odds ratio per SD of Z_OMRI in 2021–2023 for non-waist MetS was 2.66 (D1) and 2.50–2.63 under the alternatives.

**Triglyceride assay harmonisation (R3).** Official NCHS bridging equations; frozen models unchanged:
- **Forward (T2, primary sensitivity analysis):** 2017–2020 values put on the 2021–2023 scale. Prevalence in 2017–2020 rose to 50.1 % (dyslipidemia), 52.7 % (non-waist MetS) and 43.9 % (full MetS); the non-waist MetS excess over 2021–2023 widened from 3.5 to 5.0 points.
- **OMRI-Clinical v1.1:** AUC 0.806 (0.784–0.828); O/E 1.097 (1.055–1.141); calibration-in-the-large 0.270 (0.152–0.389).
- **Discrimination:** AUCs changed by ≤ 0.004 and paired differences by ≤ 0.002; no Holm-6 conclusion changed.
- **Backward (T1):** 2021–2023 values put on the 2017–2020 scale, with the comparison models re-derived. Results were similar (full MetS O/E 1.077, dyslipidemia 1.048). The non-waist MetS OMRI − WHtR difference crossed the Holm-6 threshold (p 0.045 vs 0.065 as measured); in the primary 14-comparison family OMRI does not exceed WHtR.
- **HbA1c bound:** rescaling every 2021–2023 HbA1c by +2.3 % onto the Tosoh G8 scale used in 2017–2020, as if all had been run on the D-100, raised dysglycemia from 34.5 % to 42.5 % and diabetes from 13.6 % to 14.3 %. This is a worst-case bound, not a correction: the as-measured cycle means are close (5.68 % vs 5.67 %) and NCHS found no adjustment necessary.

---

## 4. Discussion

### 4.1 Principal findings

**Residual associations.** In a nationally representative US sample, three size-conditional anthropometric residuals had distinct cross-sectional associations with cardiometabolic traits:
- relative weight and relative waist with adverse traits;
- relative hip with favourable traits.

**Discrimination with age and sex.** Combined with age and sex, the composite discriminated seven current cardiometabolic endpoints with AUCs of 0.717–0.856 when frozen and applied to an earlier survey cycle. Optimism estimated by fully nested PSU-grouped cross-validation was small (≤ 0.010).

**Comparison with conventional indices modelled the same way.** The gains were modest:
- over BMI, statistically supported for full MetS and diabetes;
- over WHtR, negligible (≤ 0.008; none significant).

**Used alone,** OMRI-Anthro was outperformed by WHtR on six of seven endpoints.

**OMRI-Clinical** kept its discrimination in the earlier cycle but not its absolute calibration.

### 4.2 OMRI and WHtR

**WHtR alone outperformed OMRI-Anthro alone** for MetS, dysglycemia, diabetes, dyslipidemia and hypertension, in both cycles. This is a central result. It is consistent with the evidence for WHtR as a screening measure [2].

**The two indices measure different things.**
- WHtR is a single unadjusted ratio. It retains whatever information body size, shape, age and sex jointly carry.
- OMRI-Anthro is a multidimensional score, deliberately standardised for age and sex and conditioned on body size. It describes where a person's body proportions sit relative to others of the same age, sex and size.
- OMRI-Anthro is not designed to replace WHtR as a stand-alone screen.
- These data do not identify why WHtR performs better, and no mechanism is proposed here.

**Where OMRI may add value:**
1. **Insulin resistance:** OMRI-Anthro was numerically, though not significantly, the best single index in both cycles.
2. **Interpretable dimensions:** it decomposes size and shape into near-orthogonal dimensions, including an inverse hip dimension that WHtR does not represent.
3. **With age and sex modelled:** it matched or slightly exceeded WHtR.

None of these establishes clinical superiority.

### 4.3 Normal-BMI adults

**The derivation finding was not reproduced.**
- In 2021–2023, OMRI-Anthro identified insulin resistance among normal-BMI adults much better than BMI or WHtR.
- In 2017–2020 the advantage was attenuated: BMI itself discriminated better there (0.641 vs 0.494), and no difference was significant.
- For the other three endpoints, WHtR was better in both cycles.

**What the subgroup results support.**
- Metabolic abnormalities are common at normal BMI.
- Within each cohort, Z_OMRI is strongly associated with those abnormalities.

**What they do not establish.** They do not establish OMRI as a screening tool for this group. They concern detection of current abnormalities, not prediction of future disease.

### 4.4 Calibration of OMRI-Clinical

**Discrimination held; calibration did not.**
- OMRI-Clinical's AUC fell only from 0.825 (apparent) to 0.807 in the earlier cycle.
- Its absolute probabilities, however, were systematically too low there, particularly in young adults.
- This illustrates why discrimination alone is insufficient for a model that displays percentages [7].

**The shortfall reflects the cycle, not overfitting.**
- Internal nested calibration was essentially perfect (O/E 1.000), so overfitting does not explain it.
- The age × sex-only model showed an identical shortfall, which points to a difference in MetS prevalence between cycles.
- Two measurement differences were examined. Ignoring cholesterol-medication information did not remove the shortfall (O/E 1.09). Putting triglycerides on a common scale with the official NCHS equation made it larger (OMRI-Clinical O/E 1.097), because the newer assay's higher values had partly masked it.
- Genuine population change between the pre-pandemic and post-pandemic cycles remains a plausible contributor, but these data cannot separate it from other unmeasured differences.
- Any recalibration to 2017–2020 or to pooled data should first harmonise triglycerides; the existing recalibration proposal was estimated on as-measured values and would absorb part of an assay artefact.

**Why recalibration is an author decision.**
- Updating methods can correct calibration-in-the-large without changing discrimination [8].
- Here, an update fitted to one cycle mis-calibrates the other.
- The choice of target population is therefore substantive and is left to the authors (§3.9).

### 4.5 Reclassification statistics

- Continuous NRI suggested large improvements over WHtR (up to 0.47). These are inconsistent with AUC differences of ≤ 0.008.
- This is the documented inflation of category-free NRI [13, 14].
- Earlier drafts that presented NRI as evidence of broad superiority have been corrected.

### 4.6 Strengths

- Complex-survey analysis throughout: weights, strata, PSUs and design-df-based inference.
- Correct handling of SAS zero weights and of fasting-subsample eligibility.
- Fully nested, PSU-grouped internal validation.
- Strict frozen-parameter temporal validation, with refitted values shown only as a contrast.
- Paired comparisons with multiplicity adjustment.
- Full calibration assessment.
- An open, byte-reproducible pipeline with an independent audit trail.

### 4.7 Limitations

1. **Cross-sectional design.** Both cohorts are cross-sectional. OMRI-Clinical estimates the probability of *current* trait clustering, not of future diabetes, cardiovascular events or mortality. Those outcomes require prospective follow-up.
2. **Temporal, not independent, validation.** The validation cohort is an earlier cycle of the same survey, with the same sampling frame, protocol and laboratory network. Validation in independent populations, from other countries, health systems and ethnic compositions, is required before OMRI can be considered externally validated or generalisable.
3. **Population reference.** Reference curves were derived in US non-institutionalised adults. They would need regional recalibration before use in, for example, East Asian, South Asian or Middle Eastern populations.
4. **Outcome-informed weights.**
   - The composite weights were chosen using metabolic outcomes in the derivation cohort, so OMRI-Anthro is not a purely anthropometric index.
   - Derivation-cohort comparisons with BMI or WHtR are therefore optimistic.
   - Nested internal validation shows that the optimism from deriving the weights on the full sample is small (≤ 0.001 AUC).
5. **Near-orthogonal, not independent, residuals.** Low linear correlation is partly a consequence of the sequential regression design. It does not establish biological independence of the dimensions.
6. **Score bands.** The 25/50/75 boundaries are reference-population quarters of a percentile-like score, not clinically validated decision thresholds.
7. **Age range.** Derivation used ages 18–80, with all ages ≥ 80 recorded as 80 (the NHANES top-code). Scores for people over 80 are evaluated at 80, and their accuracy in the oldest adults is uncertain.
8. **Calibration transport.** OMRI-Clinical probabilities were about 3 percentage points too low in 2017–2020 (O/E 1.07). The shortfall was largest under age 40 (1.17). A recalibration decision is pending.
9. **Pregnancy ascertainment.**
   - Only positively identified pregnancies were excluded.
   - Women aged 18–19, whose status is not released, and women whose status could not be ascertained were retained.
   - Excluding them changed temporal AUCs by ≤ 0.004.
10. **Insulin-resistance surrogate.** HOMA-IR is a fasting surrogate, not a clamp measurement [4].
11. **Cross-cycle measurement differences.**
    - The blood-pressure medication question differed in wording and routing; its effect on hypertension and the MetS blood-pressure component was not quantified.
    - The cholesterol-medication question differed in routing. Sensitivity analyses changed no conclusion except that OMRI's advantage over BMI for non-waist MetS is not robust to ignoring medication, but individual-level equivalence of the two items is not verifiable.
    - The triglyceride assay changed between cycles. The as-measured primary analysis understates the cross-cycle calibration gap; harmonised results are reported in §3.13.
    - Cross-cycle comparability of HDL cholesterol and insulin is not verifiable from the CDC/NCHS documentation, and the laboratory procedure manuals were not reviewed.
    - The HbA1c 5.7 % threshold is sensitive to small analytical differences (14.8 % of participants within one reporting unit), and the within-2021–2023 instrument assignment is not public.
12. **Comparative performance.**
    - Used alone, OMRI-Anthro is outperformed by WHtR on most endpoints.
    - With age and sex modelled, OMRI's gains over WHtR are not statistically significant.
13. **Analyses not performed:**
    - subgroup performance by race and ethnicity;
    - decision-curve analysis;
    - bootstrap intervals that also re-estimate the derivation models;
    - an analysis of the blood-pressure medication routing difference.
14. **Interval estimation.** Confidence intervals are design-based *t* intervals from a PSU bootstrap with model predictions held fixed. They reflect sampling uncertainty in the validation sample, not uncertainty in the frozen derivation models, and with 15 and 25 design degrees of freedom they are necessarily wide relative to the AUC differences of interest.

---

## 5. Conclusion

**What OMRI demonstrates.** OMRI decomposes body size and shape into three near-orthogonal, size-conditional anthropometric dimensions. Their cross-sectional associations with cardiometabolic traits differ in direction, and the hip dimension carries an inverse association.

**Where it adds information.**
- Combined with age and sex, OMRI discriminates current cardiometabolic trait clustering well in an earlier NHANES cycle.
- It is modestly better than BMI, significantly so for full MetS and diabetes.
- Used alone, it is numerically the best single index for insulin resistance.

**Where it does not add information.**
- It is not meaningfully better than WHtR once age and sex are modelled.
- Used alone, it is outperformed by WHtR on six of seven endpoints, and on most endpoints among normal-BMI adults.

**Status of OMRI-Clinical.** It discriminates well. In the earlier cycle, however, it under-estimated the probability of current trait clustering, especially in young adults. The shortfall is not explained by the cholesterol-medication routing and is larger after official triglyceride harmonisation. Whether to adopt a recalibrated version is an open decision.

**What is still required.**
- Validation in independent, non-NHANES populations.
- Prospective studies, before OMRI can be used to anticipate future disease.
- A decision analysis, before any clinical threshold is proposed.

OMRI should currently be regarded as a research tool for describing body shape and current metabolic trait clustering. It is not a diagnostic or prognostic device.

---

## Figure legends

**Figure 1.** Calibration of the frozen 2021–2023 age × sex + index models in NHANES 2017–2020, for seven endpoints.
- Points are observed vs mean predicted probability by weighted decile, with 95 % design-based *t* intervals (logit scale, df 25) from the PSU bootstrap (B = 500).
- The diagonal indicates perfect calibration.
- File: `audit/remediation_outputs/after_remediation/NHANES_2021_2023_phase3/figures/calibration_frozen_models_2017_2020.png`.

**Figure 2.** Calibration of OMRI-Clinical v1.1 (non-waist MetS clustering) in the derivation cohort (apparent) and in the 2017–2020 temporal-validation cohort (frozen).
- Weighted deciles of predicted probability, with 95 % design-based *t* intervals from the PSU bootstrap (df 15 and 25).
- File: `audit/remediation_outputs/after_remediation/NHANES_2021_2023_phase3/figures/omri_clinical_calibration.png`.

---

## Declarations [AUTHOR INPUT REQUIRED]

**Authors and affiliations; funding; competing interests; ethics.** To be supplied.
- NHANES data are public and de-identified, and the NHANES protocols were approved by the NCHS Research Ethics Review Board.
- The protocol numbers should be taken from NCHS documentation.

**Data and code availability.**
- Public NHANES files: https://wwwn.cdc.gov/nchs/nhanes/.
- Code, frozen specification and preserved outputs: https://github.com/roroleaks/OMRI.
- Research calculator: https://omri-five.vercel.app.

---

## References

References 1–14 were verified in PubMed (PMID and DOI confirmed).

1. Krakauer NY, Krakauer JC. A new body shape index predicts mortality hazard independently of body mass index. *PLoS One*. 2012;7(7):e39504. doi:10.1371/journal.pone.0039504. PMID 22815707.
2. Ashwell M, Gunn P, Gibson S. Waist-to-height ratio is a better screening tool than waist circumference and BMI for adult cardiometabolic risk factors: systematic review and meta-analysis. *Obes Rev*. 2012;13(3):275–286. doi:10.1111/j.1467-789X.2011.00952.x. PMID 22106927.
3. Krakauer NY, Krakauer JC. Untangling waist circumference and hip circumference from body mass index with a body shape index, hip index, and anthropometric risk indicator. *Metab Syndr Relat Disord*. 2018;16(4):160–165. doi:10.1089/met.2017.0166. PMID 29649376.
4. Matthews DR, Hosker JP, Rudenski AS, Naylor BA, Treacher DF, Turner RC. Homeostasis model assessment: insulin resistance and beta-cell function from fasting plasma glucose and insulin concentrations in man. *Diabetologia*. 1985;28(7):412–419. doi:10.1007/BF00280883. PMID 3899825.
5. Alberti KGMM, Eckel RH, Grundy SM, et al. Harmonizing the metabolic syndrome: a joint interim statement. *Circulation*. 2009;120(16):1640–1645. doi:10.1161/CIRCULATIONAHA.109.192644. PMID 19805654.
6. Pencina MJ, D'Agostino RB Sr, D'Agostino RB Jr, Vasan RS. Evaluating the added predictive ability of a new marker: from area under the ROC curve to reclassification and beyond. *Stat Med*. 2008;27(2):157–172. doi:10.1002/sim.2929. PMID 17569110.
7. Van Calster B, McLernon DJ, van Smeden M, Wynants L, Steyerberg EW. Calibration: the Achilles heel of predictive analytics. *BMC Med*. 2019;17(1):230. doi:10.1186/s12916-019-1466-7. PMID 31842878.
8. Janssen KJM, Moons KGM, Kalkman CJ, Grobbee DE, Vergouwe Y. Updating methods improved the performance of a clinical prediction model in new patients. *J Clin Epidemiol*. 2008;61(1):76–86. doi:10.1016/j.jclinepi.2007.04.018. PMID 18083464.
9. Whelton PK, Carey RM, Aronow WS, et al. 2017 ACC/AHA/AAPA/ABC/ACPM/AGS/APhA/ASH/ASPC/NMA/PCNA guideline for the prevention, detection, evaluation, and management of high blood pressure in adults. *Hypertension*. 2018;71(6):e13–e115. doi:10.1161/HYP.0000000000000065. PMID 29133356.
10. Collins GS, Reitsma JB, Altman DG, Moons KGM. Transparent reporting of a multivariable prediction model for individual prognosis or diagnosis (TRIPOD): the TRIPOD statement. *BMJ*. 2015;350:g7594. doi:10.1136/bmj.g7594. PMID 25569120.
11. Vickers AJ, Elkin EB. Decision curve analysis: a novel method for evaluating prediction models. *Med Decis Making*. 2006;26(6):565–574. doi:10.1177/0272989X06295361. PMID 17099194.
12. Stierman B, Afful J, Carroll MD, et al. National Health and Nutrition Examination Survey 2017–March 2020 prepandemic data files—development of files and prevalence estimates for selected health outcomes. *Natl Health Stat Report*. 2021;(158). doi:10.15620/cdc:106273. PMID 39380201.
13. Kerr KF, Wang Z, Janes H, McClelland RL, Psaty BM, Pepe MS. Net reclassification indices for evaluating risk prediction instruments: a critical review. *Epidemiology*. 2014;25(1):114–121. doi:10.1097/EDE.0000000000000018. PMID 24240655.
14. Hilden J, Gerds TA. A note on the evaluation of novel biomarkers: do not rely on integrated discrimination improvement and net reclassification index. *Stat Med*. 2014;33(19):3405–3414. doi:10.1002/sim.5804. PMID 23553436.

**References not verifiable from the available material.** These statistical-methods and agency sources are outside PubMed. They are cited by author and topic only. The authors must supply and check full bibliographic details before submission.

- [R1] Rao JNK, Wu CFJ — rescaling bootstrap for complex survey data (1988).
- [R2] Holm S — sequentially rejective multiple test procedure (1979).
- [R3] McCarthy PJ, Snowden CB — bootstrap for survey data with one PSU sampled per stratum (1985); relevant to the Phase 2 bootstrap.
- [R4] National Center for Health Statistics — NHANES analytic and estimation guidelines (current web edition).
- [R5] Krakauer NY, Krakauer JC — original derivation of the Hip Index (2016). Not located in PubMed; reference 3 is the verified review that describes the index.
