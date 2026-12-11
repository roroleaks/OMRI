# Development and Temporal Validation of an Outcome-Informed Allometric Composite of Body Size and Shape (OMRI) for Current Cardiometabolic Trait Clustering: A Cross-Sectional Analysis of Two NHANES Cycles

**[AUTHOR DECISION REQUIRED — acronym expansion]** The title currently avoids expanding "OMRI". Two expansions exist: "Outcome-Informed Allometric Residual Composite Index" (earlier manuscript title) and "Obesity–Metabolic Risk Composite Index" (calculator and repository). Choose one and use it in the title, abstract, text and calculator. The second implies a risk-prediction scale, which the evidence does not support (see Discussion).

**Authors:** [AUTHOR INPUT REQUIRED]
**Affiliations:** [AUTHOR INPUT REQUIRED]
**Corresponding author:** [AUTHOR INPUT REQUIRED]
**Word count:** [to be completed at submission] · **Tables:** 10 · **Figures:** 3

---

## Abstract

**Background.** Body mass index (BMI) does not describe how body mass is distributed. Waist-based indices capture central adiposity, and hip circumference adjusted for body size has been inversely associated with cardiometabolic risk. Whether a composite of size-conditional dimensions adds information beyond simple indices is uncertain.

**Objective.** To develop an outcome-informed composite of three allometric anthropometric residuals (OMRI) and a model of the probability of current non-waist metabolic-syndrome (MetS) trait clustering (OMRI-Clinical), and to evaluate both against BMI and waist-to-height ratio (WHtR) in internal and temporal validation.

**Methods.**
- **Design and cohorts:** cross-sectional derivation in NHANES August 2021–August 2023 (5,898 non-pregnant adults with complete anthropometry; 2,731 fasting adults for MetS), and temporal validation in NHANES 2017–March 2020 (8,338; 3,413 fasting).
- **Residuals:** survey-weighted log–log regressions gave residuals of weight for height, and of waist and hip for weight and height, each adjusted for an age spline by sex.
- **Composite weights:** (0.850, 0.440, −0.290), from the residuals' associations with five cardiometabolic traits.
- **Outputs:** OMRI-Anthro is a percentile-like score. OMRI-Clinical is a survey-weighted logistic model of ≥ 2 of 4 non-waist MetS traits on age, sex and the composite.
- **Validation:** internal validation used fully nested PSU-grouped cross-validation. Temporal validation applied all parameters unchanged.
- **Inference:** design-based *t* intervals from a PSU bootstrap (design df 15 and 25), with Holm-adjusted paired AUC comparisons.

**Results.**
- **Discrimination with age and sex modelled:** in temporal validation, age × sex + OMRI models had AUCs of 0.717–0.856 across seven endpoints, with optimism ≤ 0.010.
- **Against BMI** (same model form): gains were significant only for full MetS (+0.018, p_Holm = 0.007) and diabetes (+0.019, p_Holm = 0.002).
- **Against WHtR:** gains were ≤ 0.008 and none was significant.
- **OMRI-Anthro alone:** WHtR had a higher AUC than OMRI-Anthro on six of seven endpoints in both cycles. The exception, insulin resistance, was non-significant.
- **OMRI-Clinical:** discrimination was preserved in temporal validation (AUC 0.807), but probabilities were too low. O/E was 1.067 (95 % CI 1.023–1.112) as measured and 1.097 (1.055–1.141) after official harmonisation of the triglyceride assay. The shortfall was largest at ages 18–39 and in Non-Hispanic Asian adults (O/E 1.33, 1.18–1.50).
- **Sensitivity analyses:** removing medication information did not remove the shortfall, nor did weighting for the 6 % of adults excluded for missing measurements.

**Conclusions.**
- OMRI describes body size and shape in near-orthogonal dimensions and discriminates current cardiometabolic trait clustering well when combined with age and sex.
- It is not meaningfully better than WHtR.
- OMRI-Clinical's probabilities are calibrated to 2021–2023 US adults but not to the earlier cycle. Recalibration has not been adopted.
- OMRI estimates current trait clustering, not future disease, and requires validation in independent populations.

**Keywords:** anthropometry; allometry; waist circumference; hip circumference; waist-to-height ratio; metabolic syndrome; NHANES; calibration; temporal validation.

---

## 1. Introduction

**Why BMI is not enough.** BMI does not distinguish where excess mass is carried, and waist circumference is so strongly correlated with BMI (Spearman ρ = 0.90 in the present derivation sample) that the information carried by body shape is hard to separate from that carried by size. Among simple indices, the waist-to-height ratio (WHtR) has the strongest evidence as a screening measure: a meta-analysis found it discriminated adult cardiometabolic risk factors better than waist circumference or BMI [1].

**Size-conditional indices.** Allometric indices express a circumference relative to the value expected for a person's size:
- A Body Shape Index (ABSI) does this for waist circumference and predicted mortality independently of BMI [2].
- The Hip Index (HI) does the same for hip circumference [3]. Combined with BMI and ABSI it formed an anthropometric risk index that predicted mortality in two cohorts [3, 4].
- The rationale for data-derived exponents is that body mass and regional composition scale with height in ways BMI's fixed exponent does not capture [5].
- Other shape indices include the Body Roundness Index [12] and the weight-adjusted waist index [13].

**The hip dimension.** Hip circumference, conditional on size and waist, has been inversely associated with cardiovascular risk factors [6], cardiovascular disease and mortality in women [7], incident type 2 diabetes [8] and metabolic biomarkers [10]. The evidence is not uniform: the association with cardiovascular disease was absent in men in one cohort [9], and HI was not associated with cardiovascular risk scores in another population [11]. Combining anthropometric and metabolic information has been proposed to improve risk assessment [14].

**The gap this study addresses.** Each existing index standardises one circumference at a time. It is unclear whether a single composite of several size-conditional dimensions adds to WHtR or BMI when evaluated with frozen parameters in a separate sample and with inference that respects a complex survey design.

**What OMRI is.** OMRI decomposes body size and shape into three survey-weighted, size-conditional residuals (weight for height; waist and hip for weight and height) and combines them with weights chosen from their associations with five cardiometabolic traits. The composite is therefore **outcome-informed**: its inputs are anthropometric, but its weighting uses metabolic information from the derivation cohort. It has two outputs:
- **OMRI-Anthro:** a percentile-like score referenced to US adults in 2021–2023.
- **OMRI-Clinical:** the estimated probability that at least two of the four non-waist MetS traits are present at examination.

**Aims.**
1. Develop both outputs in NHANES 2021–2023.
2. Estimate their optimism by fully nested PSU-grouped cross-validation.
3. Evaluate them with all parameters frozen in NHANES 2017–March 2020.
4. Compare them with BMI and WHtR modelled in the same way, reporting where OMRI does not perform better.

The study is cross-sectional throughout. It asks whether OMRI identifies abnormalities present at examination, not whether it predicts future disease.

---

## 2. Methods

### 2.1 Design and reporting

This is a cross-sectional derivation study with internal validation, followed by temporal validation in an earlier cycle of the same survey. The validation cohort shares the derivation cohort's sampling frame, examination protocol and laboratory programme, so it is not an independent, geographic or international validation. Reporting follows STROBE for cross-sectional studies [15] and TRIPOD+AI for the development and evaluation of a regression-based diagnostic model [16] (Supplementary checklists).

### 2.2 Data sources and participants

**Data.** Public NHANES files were used [17, 18, 22]:
- **2021–2023:** demographics, body measures, oscillometric blood pressure, blood-pressure and cholesterol questionnaire, diabetes questionnaire, HbA1c, fasting glucose, insulin, HDL cholesterol, triglycerides, fasting questionnaire and reproductive-health files.
- **2017–March 2020:** the corresponding pre-pandemic files [19].

**Eligibility.** Adults aged ≥ 18 years who were examined at the Mobile Examination Center (MEC), were not pregnant at examination (`RIDEXPRG = 1` excluded) and had a positive MEC weight.

**Analysis cohort.** Eligible adults with all four measurements: weight, height, waist circumference and hip circumference.

**Age.** NHANES records every age ≥ 80 years as 80. Pregnancy status is released only for women aged 20–44; women aged 18–19, and women whose status could not be ascertained, were retained.

### 2.3 Survey design and weights

**Design variables.** Analyses used the masked variance strata and PSUs:
- 2021–2023: 15 strata × 2 PSUs, design degrees of freedom (df) 15 [21].
- 2017–2020: 24 strata and 49 PSUs, df 25 [20].

Every analysis sample retained all strata and PSUs.

**Weights by measure.**
- Anthropometry and blood pressure: MEC weight.
- HbA1c and HDL: phlebotomy weight in 2021–2023; MEC weight in 2017–2020, which has no phlebotomy weight.
- Fasting glucose, insulin and triglycerides: the fasting-subsample weight, restricted to positive weights. All participants with a positive fasting weight had fasted ≥ 8 h.

**Reading the files.** SAS transport files were read with a reader that decodes SAS zero weights as exactly zero. Another common reader decodes them as about 5 × 10⁻⁷⁹, which would admit zero-weight records to a "weight > 0" filter.

### 2.4 Measurements and cross-cycle harmonisation

Table 1 lists every variable, with its source, coding, missing-value handling and weight in each cycle. Four differences between cycles were identified.

**1. Blood-pressure medication.** In 2017–2020, current use (`BPQ050A`) was asked only of adults told to take a prescription (`BPQ040A = 1`). In 2021–2023, current use (`BPQ150`) was asked of all adults told they had hypertension.

**2. Cholesterol medication.** In 2017–2020, current use (`BPQ100D`) was asked only of adults told to take a prescription (`BPQ090D = 1`). In 2021–2023, `BPQ101D` was asked of everyone. Both cycles contain treated adults without a reported diagnosis: 272 in 2021–2023 and 281 in 2017–2020.

**3. Triglyceride assay.** The method changed from glycerol-blanked to non-blanked enzymatic, and the analyser changed. NCHS publishes bridging equations [23]; the forward equation is LBXTLG = 12.45 + 1.022 × LBXTR. At 150 mg/dL the newer method reads about 15 mg/dL higher.

**4. Other laboratory measures.**
- **HbA1c and fasting glucose:** same methods and laboratory; NCHS recommends no adjustment.
- **HDL cholesterol:** the two codebooks describe different reagent chemistries and no bridging study is reported, so comparability could not be verified.
- **Insulin:** no comparability statement exists, so comparability could not be verified.

**Handling.** The primary analysis uses the published variables as measured, because the frozen models were derived on 2021–2023 values. The medication and triglyceride differences were examined in sensitivity analyses (§2.14).

**Table 1. Harmonisation of NHANES variables between the derivation (2021–2023) and temporal-validation (2017–March 2020) cycles.**

| Construct | 2021–2023 variable | 2017–2020 variable | Source / method | Coding | Missing-value handling | Weight (2021–2023 / 2017–2020) | Difference between cycles | Consequence |
|---|---|---|---|---|---|---|---|---|
| Weight, height, waist, hip | `BMXWT`, `BMXHT`, `BMXWAIST`, `BMXHIP` | same | MEC examination | kg, cm; log-transformed | Complete case (all four required) | `WTMEC2YR` / `WTMECPRP` | None identified | 6 % excluded; see §3.14 |
| Age | `RIDAGEYR` | same | Interview | Years; top-coded at 80 | Adults ≥ 18 only | — | None | Ages ≥ 80 evaluated at 80 |
| Sex | `RIAGENDR` | same | Interview | 1 male, 2 female | None missing | — | None | None |
| Race and Hispanic origin | `RIDRETH3` | same | Self-report | 1, 2, 3, 4, 6, 7 | None missing | — | None | Descriptive subgroup analysis |
| Pregnancy | `RIDEXPRG` | same | Examination, women 20–44 | 1 = pregnant (excluded) | Unreleased / not ascertained retained | — | None | Sensitivity analysis |
| Blood pressure | `BPXOSY1–3`, `BPXODI1–3` | same | Oscillometric | Mean of available readings | Missing → endpoint missing unless on medication | `WTMEC2YR` / `WTMECPRP` | None identified | None expected |
| BP medication | `BPQ150`, asked if `BPQ020 = 1` | `BPQ050A`, asked if `BPQ040A = 1` | Questionnaire | 1 = yes; otherwise no | Not asked → no | — | **Different item and routing** | Measurement-only and untreated-only sensitivity analyses |
| Cholesterol medication | `BPQ101D`, asked of all | `BPQ100D`, asked if `BPQ090D = 1` | Questionnaire | 1 = yes; otherwise no | Not asked → no; unknown handled separately in sensitivity analysis | — | **Different wording and routing** | Four sensitivity definitions |
| Diabetes diagnosis / treatment | `DIQ010`, `DIQ050`, `DIQ070` | same | Questionnaire | 1 = yes | Not asked → no | — | None identified | None expected |
| HbA1c | `LBXGH` | same | HPLC | % | Missing → excluded from HbA1c endpoints | `WTPH2YR` / `WTMECPRP` | Within-2021–2023 instrument change (2.3 %); NCHS: no adjustment | 5.7 % threshold sensitive (14.8 % within one reporting unit) |
| HDL cholesterol | `LBDHDD` | same | Enzymatic | mg/dL | As HbA1c | phlebotomy or fasting weight | Reagent descriptions differ; no bridging study | Not verifiable |
| Fasting glucose | `LBXGLU` | same | Hexokinase | mg/dL | Positive fasting weight required | `WTSAF2YR` / `WTSAFPRP` | None (NCHS) | None expected |
| Fasting insulin | `LBXIN` | same | Immunoassay | µU/mL; HOMA-IR = glucose × insulin / 405 | As glucose | `WTSAF2YR` / `WTSAFPRP` | No comparability statement | Not verifiable; HOMA-IR only |
| Triglycerides | `LBXTLG` | `LBXTR` | Enzymatic | mg/dL | As glucose | `WTSAF2YR` / `WTSAFPRP` | **Method and analyser changed**; official equations | Forward-equation sensitivity analysis |
| Design | `SDMVSTRA`, `SDMVPSU` | same | — | — | — | — | 15 × 2 PSUs vs 24 strata / 49 PSUs | df 15 vs 25 |

### 2.5 Endpoints

All endpoints describe status at examination.

**Primary endpoint: non-waist MetS clustering.** At least 2 of the 4 non-anthropometric traits of the harmonized MetS definition [24]:
- blood pressure ≥ 130/85 mmHg or antihypertensive medication;
- fasting glucose ≥ 100 mg/dL or diagnosed or treated diabetes;
- triglycerides ≥ 150 mg/dL or lipid medication;
- HDL < 40 mg/dL (men) or < 50 mg/dL (women).

The waist criterion was omitted so that the outcome does not contain one of the inputs.

**Secondary endpoints.**
- HOMA-IR ≥ 2.5 [25].
- Full MetS: ≥ 3 of 5 criteria, with waist ≥ 102 cm (men) or ≥ 88 cm (women).
- Dysglycemia: HbA1c ≥ 5.7 % or diagnosed or treated diabetes.
- Diabetes: HbA1c ≥ 6.5 % or diagnosed or treated diabetes.
- Atherogenic dyslipidemia: triglycerides ≥ 150 mg/dL, low HDL or lipid medication.
- Hypertension: ≥ 130/80 mmHg or antihypertensive medication [26].

**Continuous traits.** ln HOMA-IR, ln HbA1c, ln triglycerides, HDL cholesterol and systolic blood pressure.

### 2.6 Allometric residual architecture

Survey-weighted least-squares models were fitted in 2021–2023. Each contained sex and a centred natural cubic regression spline of age (4 df; knots 18, 33.5, 49, 64.5 and 80), with a full age-spline × sex interaction, written f(A, S):

1. ln W = α₀ + α_H ln H + f_W(A, S) + ε_W
2. ln WC = β₀ + β_H ln H + β_W ln W + f_WC(A, S) + ε_WC|W
3. ln HC = γ₀ + γ_H ln H + γ_W ln W + f_HC(A, S) + ε_HC|W

Each residual was standardised by its survey-weighted mean and SD in 2021–2023, giving z_εW, z_εWC|W and z_εHC|W.

**Near-orthogonality is partly by construction.** ε_W is a linear function of regressors present in equations 2 and 3, so its weighted linear correlation with the other two residuals is zero in the derivation sample. Only the correlation between the waist and hip residuals is an empirical result. Low linear correlation does not imply statistical or biological independence.

**Further checks.**
- Design-based Wald F tests (denominator df = design df − q + 1) evaluated non-linearity in age, age × sex interaction, and the non-linearity and sex modification of the hip residual's associations.
- Stability of coefficient signs was assessed with 500 PSU-bootstrap replicates.

### 2.7 Composite weights and OMRI-Anthro

**Deriving the weights.**
1. For each of five traits (ln HOMA-IR, ln HbA1c, ln triglycerides, −HDL, systolic blood pressure), the three standardised residuals were entered jointly in a survey-weighted regression.
2. Each slope vector was standardised.
3. The five vectors were averaged and scaled to unit length.

The result was frozen: **w = (0.850, 0.440, −0.290)**.

**Building the score.** The combination w·z was standardised (2021–2023 mean ≈ 0, SD 1.0024) to Z_OMRI, and **OMRI-Anthro = 100·Φ(Z_OMRI)**. Bands < 25, 25–50, 50–75 and ≥ 75 are reference-population quarters, not clinical thresholds. The full specification, including all coefficients, is in Supplementary Material S1.

**Circularity.** The weights were chosen to align the composite with metabolic traits in the derivation cohort, and the validation endpoints are built from the same traits. Three consequences follow:
1. The composite is not independent of the outcomes, and derivation-cohort comparisons with indices that use no outcome information favour OMRI. Nested cross-validation (§2.10), which re-derives the weights within training folds, estimates the size of this advantage.
2. Agreement between the composite and the endpoints in a later sample tests whether the weights *reproduce*. It does not show that OMRI measures a distinct biological construct.
3. Because both the weights and the primary endpoint draw on blood pressure, glucose, triglycerides and HDL, OMRI-Clinical is partly predicting the traits that shaped its input. It should be read as a summary of how anthropometry relates to these traits in US adults, not as an independent marker of them.

### 2.8 OMRI-Clinical

OMRI-Clinical is a survey-weighted logistic regression for non-waist MetS clustering in the 2021–2023 fasting subsample (n = 2,731):

logit p = b₀ + Σⱼ bⱼ·Bⱼ(a) + b_F·F + Σⱼ b_{jF}·Bⱼ(a)·F + b_Z·Z_OMRI, j = 1…4.

**Terms.**
- **Age:** a = min(age, 80). Ages < 18 are not scored.
- **Spline basis:** Bⱼ is a natural cubic regression spline (4 df, same knots as §2.6) centred in the fasting subsample. It is therefore a different basis from that of §2.6, and its piecewise-cubic coefficients are specified separately (Supplementary Table S2).
- **Sex:** F = 1 for women, 0 for men; sex enters as a main effect and through interaction with all four spline columns.

**Coefficients.**
- b₀ = 0.4320;
- b₁…b₄ = −0.3138, 0.8929, 2.1672, 1.7339;
- b_F = −0.5000;
- b_{1F}…b_{4F} = −0.0393, −0.1149, 0.4423, 0.6547;
- b_Z = 0.9784, an odds ratio of 2.66 (95 % CI 2.33–3.04) per SD of Z_OMRI.

**Probability.** OMRI-Clinical = 100·logit⁻¹(η). No further calibration step was applied, and derivation-sample calibration-in-the-large is zero by construction.

**Two different age adjustments.** The age terms inside Z_OMRI remove age- and sex-related anthropometric variation. Those in OMRI-Clinical model how the prevalence of trait clustering varies with age and sex.

### 2.9 Comparators

**Modelled comparators.** Age × sex + BMI, age × sex + WHtR and age × sex alone were fitted with the same spline and weights as the age × sex + OMRI model.

**Pure scores.** Without an age and sex model: OMRI-Anthro, BMI, WHtR, waist-to-hip ratio, ABSI [2] and HI [3].

### 2.10 Internal validation

**Folds.** Five folds of whole PSUs were assigned within strata, so no PSU contributed to both training and testing.

**Nesting.** Within each training fold, all derivation steps were re-estimated and applied unchanged to the held-out PSUs:
- residual equations;
- standardisation;
- composite weights;
- score transform;
- every logistic model.

**Reporting.** Performance is reported as apparent and fully nested. Sensitivity to fold assignment was assessed with 20 further fold seeds.

### 2.11 Temporal validation

All 2021–2023 parameters were applied unchanged to 2017–2020: residual equations, standardisation, weights, spline bases and logistic models. No model was refitted.

### 2.12 Statistical analysis

**Discrimination.** Survey-weighted ROC AUC and paired AUC differences.

**Calibration** [30, 31]:
- calibration-in-the-large: intercept with logit p as offset; a positive value indicates under-prediction;
- calibration slope;
- observed-to-expected ratio (O/E);
- Brier and scaled Brier scores;
- weighted-decile plots.

**Classification.** Sensitivity, specificity, PPV and NPV at thresholds fixed in advance:
- predicted risk at or above the 2021–2023 prevalence;
- OMRI-Anthro 50 and 75;
- BMI 25 and 30;
- WHtR 0.5 and 0.6.

**Reclassification.** Continuous NRI and IDI [32] are secondary, descriptive measures, because both overstate incremental value [33, 34].

**Uncertainty and testing.**
- **Bootstrap:** a Rao–Wu rescaling bootstrap of PSUs within strata [27, 28]: n_h − 1 PSUs drawn with replacement, weights multiplied by n_h/(n_h − 1), B = 500, model predictions held fixed.
- **Intervals:** 95 % CIs are design-based *t* intervals, g⁻¹(g(θ̂) ± t_df,0.975 × SD of g(θ̂*)), with df the design df of the sample (15 or 25). g is the identity for AUCs, differences, intercepts, slopes, Brier, NRI and IDI; the log for O/E; and the logit for proportions.
- **Tests:** bootstrap Wald statistics were referred to *t* with the same df, so an interval excludes the null exactly when the unadjusted p is < 0.05.
- **Regression coefficients:** Taylor-linearised SEs with *t*(df) critical values.
- **Multiplicity:** Holm adjustment [29] within prespecified families (7 endpoints × 2 comparators = 14 comparisons; 8 in the normal-BMI subgroup).

**Normal-BMI subgroup** (18.5 ≤ BMI < 25 kg/m²). Pure-score AUCs are frozen-score evaluations. Odds ratios per SD of Z_OMRI are associations re-estimated within each cohort.

### 2.13 Missing data

**Approach.** Complete-case analysis for the four anthropometric inputs, because OMRI cannot be computed without them and imputed scores would not be observed values.

**Assessment.**
- Item-level missingness and the reason codes recorded by the examiners were tabulated.
- Included and excluded adults were compared using survey-weighted estimates over the full design.
- A survey-weighted logistic model of exclusion was fitted.

**Inverse-probability weighting (IPW).** Validation was repeated with inclusion weights from a survey-weighted logistic model of inclusion on an age spline × sex and race and Hispanic origin, all fully observed. The model was re-estimated in every bootstrap replicate and the weights normalised to the eligible total. IPW was judged defensible because inclusion probabilities were high (minimum 0.71) and weight factors modest (maximum 1.40).

**Bounding.** For endpoints that do not use anthropometry, prevalence among all eligible adults with endpoint data was compared with the cohort value.

Missing laboratory or blood-pressure values made the corresponding endpoint missing.

### 2.14 Subgroup and sensitivity analyses

**Race and Hispanic origin.** Survey-weighted distribution and, descriptively, frozen-model discrimination and calibration within each group. Groups with < 100 events or non-events were flagged as limited, and no multiplicity adjustment was applied.

**Blood-pressure medication.** Hypertension and the MetS blood-pressure criterion were redefined:
- with unknown medication status set to missing;
- by measured blood pressure only;
- among untreated participants only.

Models were re-fitted in 2021–2023 under each definition and applied unchanged to 2017–2020, with Holm adjustment within these 6 comparisons.

**Cholesterol medication.** Four alternative definitions:
- unknown status never treated as "no";
- medication counted only with a reported diagnosis;
- laboratory criteria only;
- untreated participants only.

These were analysed in the same way.

**Triglycerides.** The NCHS forward equation put 2017–2020 values on the 2021–2023 scale; the backward equation was used as a check.

**HbA1c.** A worst-case bound rescaled 2021–2023 values by the documented 2.3 % instrument difference.

**Pregnancy.** Women with unreleased or unascertained pregnancy status were excluded.

All sensitivity analyses were added after the primary analysis and are exploratory.

### 2.15 Software and reproducibility

**Software.** Python 3.13 with numpy, pandas, scipy, patsy, pyreadstat and matplotlib (exact versions in the code repository).

**Code and frozen specification.** A script downloads the public files and verifies their checksums. The full pipeline, frozen specification, preserved outputs and test suite are publicly available (Data and code availability).

**Reproducibility.** The pipeline reproduces every reported value from the public files.

### 2.16 Ethics

[AUTHOR INPUT REQUIRED] NHANES protocols were approved by the NCHS Research Ethics Review Board, and participants gave written informed consent. Insert the protocol numbers for both cycles from NCHS documentation, and state the determination of the authors' institution (or the journal's policy) on secondary analysis of public, de-identified data. Do not assume that public availability alone satisfies the journal's requirement.

---

## 3. Results

### 3.1 Participants

**Flow** (Figure 1):
- **2021–2023:** of 8,860 examined participants, 6,337 were adults. Excluding 41 pregnant women left 6,296 eligible adults. A further 398 (6.3 %) lacked at least one anthropometric measurement, leaving 5,898.
- **2017–2020:** 8,965 adults; 87 pregnant women excluded; 8,878 eligible; 540 (6.1 %) lacked a measurement; 8,338 analysed.

**Table 2. Cohort characteristics** (survey-weighted with the MEC weight unless stated; event counts unweighted).

| Characteristic | 2021–2023 (derivation) | 2017–2020 (temporal validation) |
|---|---|---|
| Anthropometric cohort, n (women / men) | 5,898 (3,205 / 2,693) | 8,338 (4,212 / 4,126) |
| Mean age, years | 47.67 | 47.44 |
| Women, % | 50.53 | 50.99 |
| Mean BMI, kg/m² | 29.47 | 29.59 |
| Aged ≥ 80 (top-coded), n (weighted %) | 288 (4.0) | 476 (3.9) |
| Race and Hispanic origin, weighted % | | |
| — Mexican American | 7.2 | 8.5 |
| — Other Hispanic | 9.7 | 7.5 |
| — Non-Hispanic White | 60.3 | 63.0 |
| — Non-Hispanic Black | 10.5 | 11.2 |
| — Non-Hispanic Asian | 6.2 | 5.8 |
| — Other, including multiracial | 6.2 | 4.0 |
| HOMA-IR sample, n (events) | 2,746 (1,314) | 3,672 (1,920) |
| Non-waist / full MetS sample, n (events) | 2,731 (1,460 / 1,248) | 3,413 (1,907 / 1,613) |
| Non-waist MetS, weighted % (95 % CI) | 47.7 (44.0–51.4) | 51.2 (48.5–54.0) |
| Dysglycemia / diabetes sample, n (events) | 5,621 (2,230 / 938) | 7,999 (3,548 / 1,520) |
| Dyslipidemia sample, n (events) | 2,772 (1,423) | 3,687 (1,828) |
| Hypertension sample, n (events) | 5,835 (3,088) | 7,856 (4,301) |

### 3.2 Allometric exponents and residual structure (2021–2023)

**Raw measures were strongly collinear** (Spearman):
- weight–waist 0.881; weight–hip 0.833; waist–hip 0.818;
- waist–BMI 0.901; waist–WHtR 0.932.

**Age and sex.**
- Non-linearity in age was significant for weight (F₃,₁₃ = 97.97, p = 3.6 × 10⁻⁹) and hip (F₃,₁₃ = 60.27, p = 7.0 × 10⁻⁸).
- The age × sex interaction was significant for hip (F₄,₁₂ = 56.85, p = 1.1 × 10⁻⁷).
- Adding ln WC to the hip equation did not improve fit (F₁,₁₅ = 1.02, p = 0.33).

**Exponents (95 % CI).**
- Height in the weight equation: 1.912 (1.726–2.098), R² 0.228.
- Waist: −0.790 for height and 0.665 for weight, R² 0.907.
- Hip: −0.359 for height and 0.503 for weight, R² 0.914.

**Residual correlations.**
- In the derivation sample, ε_W correlated zero with the other residuals by construction, and r(ε_WC|W, ε_HC|W) was −0.019.
- Absolute residuals correlated weakly (r = 0.06–0.12), so the components are near-orthogonal but not independent.
- Applying the frozen equations to 2017–2020 gave correlations of 0.012, 0.019 and −0.002.
- Without weight conditioning, height-adjusted residuals were highly collinear (r = 0.898–0.952).

### 3.3 Metabolic associations of the residuals (2021–2023)

**Table 3. Mutually adjusted, survey-weighted associations of the standardised residuals with cardiometabolic traits** (β per SD).

| Outcome (n) | z_εW | z_εWC\|W | z_εHC\|W (p) | Model R² | BMI model R² | WHtR model R² |
|---|---:|---:|---:|---:|---:|---:|
| ln HOMA-IR (2,746) | +0.473 | +0.190 | −0.066 (5.8 × 10⁻⁵) | 0.388 | 0.315 | 0.367 |
| ln HbA1c (5,619) | +0.031 | +0.016 | −0.013 (7.9 × 10⁻⁶) | 0.184 | 0.160 | 0.175 |
| HDL, mg/dL (5,358) | −4.506 | −2.133 | +1.709 (4.6 × 10⁻⁷) | 0.260 | 0.210 | 0.236 |
| ln triglycerides (2,772) | +0.134 | +0.128 | −0.081 (9.3 × 10⁻⁵) | 0.224 | 0.131 | 0.169 |
| SBP, mmHg (5,804) | +0.674 | −0.034 | −0.706 (1.1 × 10⁻³) | 0.245 | 0.230ᵃ | 0.231ᵃ |

ᵃ Comparator models for SBP omitted the antihypertensive-medication covariate. With identical covariates, the Z_OMRI model R² is 0.231.

**Direction of the associations.**
- Higher weight and waist residuals were associated with adverse levels of HOMA-IR, HbA1c, triglycerides and HDL.
- The hip residual was associated with favourable levels of all five traits, with the same sign in all 500 bootstrap replicates.
- Hip × sex interactions were not significant (p = 0.058–0.247).
- The hip association was non-linear only for HbA1c (spline p = 0.007).

These are cross-sectional associations and do not show that larger hips are protective.

### 3.4 Composite weights and reference bands

**Weights.**
- Averaging the five standardised slope vectors gave w = (0.850, 0.440, −0.290).
- Its cosine similarity with the vector of non-waist MetS log-odds in the same cohort was 0.996. This is not an independent check.
- Across 105 nested training folds, the weights ranged from 0.825 to 0.873, 0.373 to 0.486 and −0.349 to −0.238.

**Score distribution.**
- Z_OMRI was close to normal (skewness 0.11, kurtosis 2.74).
- The four bands held 26.3 %, 24.3 %, 23.5 % and 25.9 % of the weighted 2021–2023 population, and 24.7 %, 24.3 %, 24.0 % and 27.0 % in 2017–2020.

**Prevalence across the bands in 2021–2023** (lowest to highest):
- HOMA-IR ≥ 2.5: 11.7 %, 39.5 %, 61.5 %, 81.8 %;
- non-waist MetS: 22.2 %, 43.3 %, 64.3 %, 65.1 %.

### 3.5 Internal validation (2021–2023)

**Table 4. Discrimination of age × sex + index models in 2021–2023: apparent and fully nested PSU-grouped cross-validation** (AUC).

| Endpoint | OMRI apparent | OMRI nested (95 % CI) | BMI nested | WHtR nested | Age × sex only | Nested OMRI − WHtR (p_Holm) | Nested OMRI − BMI (p_Holm) |
|---|---|---|---|---|---|---|---|
| HOMA-IR ≥ 2.5 | 0.825 | 0.820 (0.795–0.846) | 0.804 | 0.823 | 0.541 | −0.003 (1.00) | +0.017 (0.34) |
| Non-waist MetS | 0.825 | 0.820 (0.802–0.839) | 0.795 | 0.809 | 0.744 | +0.011 (< 0.001) | +0.026 (< 0.001) |
| Full MetS | 0.862 | 0.857 (0.840–0.874) | 0.823 | 0.841 | 0.727 | +0.016 (< 0.001) | +0.034 (< 0.001) |
| Dysglycemia | 0.789 | 0.785 (0.763–0.806) | 0.773 | 0.781 | 0.730 | +0.004 (0.34) | +0.012 (0.010) |
| Diabetes | 0.811 | 0.805 (0.785–0.825) | 0.779 | 0.794 | 0.717 | +0.010 (0.072) | +0.025 (0.003) |
| Dyslipidemia | 0.743 | 0.733 (0.707–0.759) | 0.698 | 0.715 | 0.625 | +0.018 (< 0.001) | +0.035 (0.002) |
| Hypertension | 0.791 | 0.788 (0.775–0.801) | 0.787 | 0.788 | 0.746 | −0.000 (1.00) | +0.001 (1.00) |

**Optimism.**
- Nested estimates were 0.003–0.010 below the apparent ones.
- Deriving the composite on the full sample rather than within folds contributed ≤ 0.001.
- Across 20 fold seeds, nested AUCs varied by ≤ 0.010.

**Calibration.** Nested calibration of the OMRI-Clinical analogue was close to ideal: O/E 1.000, slope 0.971.

### 3.6 Temporal validation: discrimination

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

**Table 6. Paired AUC differences, frozen models, 2017–2020** (95 % CI, design-based *t*₂₅, unadjusted; p values Holm-adjusted over 14 comparisons).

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
- Age × sex + OMRI had the highest AUC on every endpoint, but the margins were small.
- **Against BMI:** the advantage survived multiplicity adjustment only for full MetS and diabetes.
- **Against WHtR:** no difference was significant (all ≤ 0.008).
- **Internal vs temporal:** the internal advantage over WHtR on three endpoints (Table 4) did not reproduce in the earlier cycle.

### 3.7 OMRI-Anthro used alone

**Table 7. Pure scores (no age/sex model): AUC and paired differences** (95 % CI; Holm over 14 comparisons per cohort).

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

**Against WHtR.**
- Used alone, OMRI-Anthro had a lower AUC than WHtR on six of seven endpoints in both cycles.
- All six differences were significant in 2017–2020 (−0.022 to −0.067), and five of six in 2021–2023.
- The exception was HOMA-IR ≥ 2.5, where OMRI-Anthro was numerically but not significantly higher.

**Effect of modelling age and sex.** The deficit disappears once age and sex are modelled (Tables 5–6). OMRI-Anthro is age- and sex-standardised by construction and WHtR is not; this study did not test which information explains the difference.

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

**Well calibrated.** Five endpoints: HOMA-IR, dysglycemia, diabetes, dyslipidemia and hypertension.

**Under-predicted.** Non-waist MetS was under-predicted by every model, including age × sex alone (intercepts 0.19–0.20). Full MetS was borderline. Because the age × sex model shows the same shortfall, it reflects a difference in MetS prevalence at a given age and sex between cycles, not a property of OMRI.

**Scaled Brier.** The scaled Brier score was higher for age × sex + OMRI than for the BMI and WHtR models on every endpoint.

### 3.9 OMRI-Clinical calibration and recalibration scenarios

**Table 9. OMRI-Clinical v1.1 (the deployed model).**

| Measure | 2021–2023 (apparent) | 2017–2020 as measured | 2017–2020, triglycerides harmonised |
|---|---|---|---|
| AUC (95 % CI) | 0.825 (0.806–0.843) | 0.807 (0.787–0.826) | 0.806 (0.784–0.828) |
| Observed / mean predicted | 0.477 / 0.477 | 0.512 / 0.480 | — |
| O/E (95 % CI) | 1.000ᵃ | 1.067 (1.023–1.112) | 1.097 (1.055–1.141) |
| Calibration-in-the-large (95 % CI) | 0.000ᵃ | 0.187 (0.064–0.309) | 0.270 (0.152–0.389) |
| Calibration slope (95 % CI) | 1.000ᵃ | 0.920 (0.823–1.017) | 0.916 (0.806–1.026) |
| Brier / scaled Brier | 0.170 / 0.319 | 0.180 / 0.279 | 0.181 / — |

ᵃ By construction of the fit.

**Where OMRI-Clinical under-predicted.**
- **By age, as measured:** O/E 1.17 (1.06–1.30) at 18–39, 1.05 (0.96–1.14) at 40–59 and 1.03 (0.99–1.08) at 60–80.
- **By age, harmonised:** 1.24 (1.12–1.36), 1.08 (1.00–1.17) and 1.05 (1.00–1.10). The calibration slope at 60–80 was 0.76 (0.52–0.99).
- **By decile:** probabilities were too low in deciles 2–4.
- **Interpreting 1.067 vs 1.097:** the harmonised value is the like-for-like comparison for a model fitted on the newer assay, and it is the larger, because higher readings from the newer triglyceride method partly masked the shortfall.

**Scenario A — v1.1 retained (primary).**
- v1.1 discriminates comparably in both cycles.
- In 2017–2020 it under-estimates the probability of current clustering by about 3 percentage points as measured, and by about 4 points on a common triglyceride scale.
- Its probabilities should be read as calibrated to US adults in 2021–2023.

**Scenario B — versioned recalibration considered (not adopted).** Updates of logit p were estimated on harmonised data [35]:
- An intercept update estimated in 2017–2020 (a = 0.271, 95 % CI 0.152–0.389) gave out-of-fold O/E 1.000 there, but O/E 0.912 (0.868–0.958) when applied back to 2021–2023.
- An intercept update estimated on both cycles pooled (a = 0.136) gave O/E 1.046 and 0.954.
- No update changed discrimination.
- Optimism was negligible (out-of-fold and apparent O/E agreed to three decimals).
- An additional age < 40 term was small and not statistically supported in either cycle (c = 0.168, p = 0.21; and 0.050, p = 0.69).

**Status.** No single update calibrates both cycles, and any update estimated on 2017–2020 uses up the only temporal-validation sample. **[AUTHOR DECISION REQUIRED: whether to release a separately versioned recalibrated model, and for which target population.]** OMRI-Clinical v1.1 remains the primary model.

**OMRI-Clinical scored against other endpoints** (2017–2020 AUC):
- full MetS 0.847;
- diabetes 0.806;
- hypertension 0.787;
- dysglycemia 0.786;
- HOMA-IR 0.739;
- dyslipidemia 0.705.

Its probabilities refer only to non-waist MetS clustering.

### 3.10 Classification at prespecified thresholds (2017–2020)

**Rules based on predicted risk.** At a predicted risk at or above the 2021–2023 prevalence, sensitivity and specificity were similar across models. For non-waist MetS: OMRI 0.75 / 0.71, BMI 0.73 / 0.72 and WHtR 0.72 / 0.72.

**Fixed score cut-points.**
- OMRI-Anthro ≥ 75: specificity 0.76–0.93 and sensitivity 0.33–0.46 across endpoints.
- WHtR ≥ 0.5: sensitivity 0.93–0.99 and specificity 0.20–0.33.

PPV and NPV (Supplementary Table S4) depend on prevalence.

### 3.11 Continuous NRI and IDI (secondary)

**Table 10. Continuous NRI and IDI of age × sex + OMRI over the frozen comparator models, 2017–2020** (95 % CI; p_Holm design-df *t*₂₅, 14 comparisons; p_Holm < 0.005 unless shown).

| Endpoint | NRI vs BMI | IDI vs BMI | NRI vs WHtR | IDI vs WHtR |
|---|---|---|---|---|
| HOMA-IR ≥ 2.5 | 0.22 (0.10, 0.33) | 0.028 (0.015, 0.041) | 0.07 (−0.07, 0.21); p 0.33 | 0.001 (−0.009, 0.010); p 1.00 |
| Non-waist MetS | 0.46 (0.35, 0.56) | 0.035 (0.026, 0.043) | 0.37 (0.29, 0.45) | 0.016 (0.010, 0.021) |
| Full MetS | 0.58 (0.50, 0.67) | 0.057 (0.048, 0.067) | 0.47 (0.39, 0.54) | 0.026 (0.019, 0.032) |
| Dysglycemia | 0.27 (0.18, 0.36) | 0.016 (0.010, 0.021) | 0.11 (0.04, 0.18); p 0.021 | 0.002 (−0.001, 0.006); p 0.65 |
| Diabetes | 0.49 (0.40, 0.59) | 0.029 (0.021, 0.038) | 0.32 (0.22, 0.42) | 0.011 (0.003, 0.019); p 0.048 |
| Dyslipidemia | 0.43 (0.31, 0.55) | 0.037 (0.027, 0.046) | 0.32 (0.24, 0.39) | 0.018 (0.013, 0.024) |
| Hypertension | 0.08 (0.01, 0.14); p 0.066 | 0.004 (0.000, 0.008); p 0.11 | 0.06 (−0.01, 0.12); p 0.20 | −0.000 (−0.003, 0.003); p 1.00 |

**Interpretation.** Continuous NRI values of 0.32–0.47 over WHtR accompany AUC gains of ≤ 0.008 that are not significant. This reflects the known inflation of category-free NRI [33, 34], and these measures are not used as evidence of superiority.

### 3.12 Normal-BMI adults (18.5 ≤ BMI < 25 kg/m²)

**Supplementary Table S5. Pure-score discrimination among normal-BMI adults** (AUC, 95 % CI; Holm over 8 comparisons per cohort).

| Endpoint | Cohort | n (events) | OMRI-Anthro | WHtR | BMI | OMRI-Anthro − WHtR (p_Holm) | OMRI-Anthro − BMI (p_Holm) |
|---|---|---|---|---|---|---|---|
| HOMA-IR ≥ 2.5 | 2021–2023 | 760 (114) | 0.726 (0.669–0.783) | 0.597 (0.537–0.658) | 0.494 (0.406–0.582) | +0.129 (+0.052, +0.205) (0.012) | +0.232 (+0.119, +0.345) (0.004) |
| | 2017–2020 | 941 (170) | 0.687 (0.606–0.768) | 0.669 (0.594–0.744) | 0.641 (0.566–0.717) | +0.018 (−0.027, +0.063) (1.00) | +0.045 (−0.039, +0.130) (1.00) |
| Non-waist MetS | 2021–2023 | 762 (245) | 0.657 (0.604–0.711) | 0.777 (0.726–0.827) | 0.574 (0.503–0.646) | −0.119 (−0.188, −0.051) (0.012) | +0.083 (+0.006, +0.160) (0.074) |
| | 2017–2020 | 878 (291) | 0.646 (0.563–0.728) | 0.761 (0.704–0.818) | 0.612 (0.542–0.682) | −0.115 (−0.166, −0.065) (< 0.001) | +0.034 (−0.037, +0.105) (1.00) |
| Dysglycemia | 2021–2023 | 1,497 (366) | 0.596 (0.556–0.636) | 0.706 (0.659–0.752) | 0.546 (0.511–0.581) | −0.110 (−0.139, −0.080) (< 0.001) | +0.050 (+0.016, +0.083) (0.019) |
| | 2017–2020 | 1,999 (567) | 0.561 (0.516–0.606) | 0.711 (0.672–0.750) | 0.572 (0.527–0.617) | −0.150 (−0.177, −0.122) (< 0.001) | −0.011 (−0.054, +0.032) (1.00) |
| Dyslipidemia | 2021–2023 | 770 (254) | 0.656 (0.599–0.714) | 0.711 (0.668–0.753) | 0.551 (0.507–0.595) | −0.054 (−0.112, +0.004) (0.074) | +0.105 (+0.045, +0.166) (0.012) |
| | 2017–2020 | 946 (280) | 0.650 (0.573–0.727) | 0.717 (0.649–0.784) | 0.562 (0.505–0.620) | −0.067 (−0.115, −0.019) (0.049) | +0.087 (+0.018, +0.157) (0.078) |

**Insulin resistance.** In 2021–2023, OMRI-Anthro discriminated HOMA-IR ≥ 2.5 better than WHtR and BMI. In 2017–2020 the differences were not significant (0.687, 0.669 and 0.641).

**Other endpoints.** For non-waist MetS, dysglycemia and dyslipidemia, WHtR discriminated better than OMRI-Anthro in both cycles, significantly in 5 of 6 comparisons.

**Associations.** Within each cohort, Z_OMRI was associated with current abnormalities. Per SD in 2021–2023, with age × sex adjustment:
- HOMA-IR ≥ 2.5: OR 4.03 (2.47–6.58);
- non-waist MetS: OR 4.08 (2.51–6.63).

Normal BMI therefore does not imply low metabolic risk. These data do not show that OMRI is a better screening tool than WHtR in this group.

### 3.13 Race and Hispanic origin (descriptive)

**OMRI-Clinical v1.1 in 2017–2020.**
- Discrimination ranged from 0.76 to 0.85 across groups.
- Calibration was similar to the overall result in Mexican American (O/E 1.09, 1.00–1.19), Other Hispanic (1.07), Non-Hispanic White (1.05) and Non-Hispanic Black (1.02) adults.
- In **Non-Hispanic Asian adults**, observed prevalence exceeded predicted probability by about one third: O/E 1.33 (1.18–1.50; n = 413, 221 events). The derivation cohort showed the same pattern (O/E 1.32, 1.11–1.56; 79 events, flagged as limited).
- The Other / multiracial group was small (98 events).

**Comparison with WHtR.** Age × sex + OMRI − age × sex + WHtR differences were −0.005 to +0.012 across groups. Intervals excluded zero only for Non-Hispanic Black adults on all four endpoints examined, and for Non-Hispanic White adults on full MetS (lower limit just above zero) and diabetes. These intervals were not adjusted for multiplicity and are descriptive.

### 3.14 Sensitivity analyses

**Missing anthropometry.**
- **Who was excluded:** excluded adults were older (mean 51.6 vs 47.7 years in 2021–2023; 52.7 vs 47.4 in 2017–2020) and more often women (59.6 % vs 50.5 % in 2021–2023). They more often had diabetes (24.2 % vs 10.6 %) and hypertension (64.0 % vs 47.3 %). Exclusion reached 15.7 % and 18.0 % at age 80.
- **Why:** waist and hip "could not be obtained" was the commonest reason.
- **Prevalence:** including excluded adults with endpoint data raised prevalence by at most 0.8 percentage points.
- **IPW:** changed every AUC by ≤ 0.002, every paired difference by ≤ 0.001 and the OMRI-Clinical O/E from 1.067 to 1.067.

**Blood-pressure medication.**
- **Measured blood pressure only:** hypertension prevalence fell to 37.4 % and 37.0 %, and all models' AUCs for hypertension fell to 0.66–0.71. The ranking of the indices was unchanged.
- **Calibration:** the age × sex + OMRI model re-derived under that definition under-predicted non-waist MetS in 2017–2020 (O/E 1.092, 1.051–1.135).
- **Paired comparisons:** no paired comparison with BMI or WHtR changed direction.

**Cholesterol medication.**
- Prevalence changed by ≤ 1.7 percentage points under the diagnosis-gated definition.
- OMRI's advantage over BMI for full MetS held under all definitions. For non-waist MetS it did not hold under the laboratory-only definition (+0.008, −0.002 to +0.019).
- The age × sex + OMRI model re-derived in 2021–2023 under the laboratory-only definition had an O/E of 1.089 (1.04–1.15) in 2017–2020. **This is a model re-derived under that definition, not the deployed OMRI-Clinical v1.1**, whose comparable figures are in Table 9.

**Triglyceride harmonisation.**
- With the forward equation, 2017–2020 prevalence of non-waist MetS rose to 52.7 %, and the excess over 2021–2023 widened from 3.5 to 5.0 points.
- AUCs changed by ≤ 0.004 and paired differences by ≤ 0.002.
- The backward equation gave similar results.

**HbA1c bound.** Rescaling all 2021–2023 HbA1c by +2.3 % raised dysglycemia from 34.5 % to 42.5 %. This is a worst-case bound, not a correction.

**Pregnancy.** Excluding women with unreleased or unascertained status changed temporal AUCs by ≤ 0.004.

---

## 4. Discussion

### 4.1 Principal findings

**Residual associations.** In a nationally representative US sample, three size-conditional anthropometric residuals had distinct cross-sectional associations with cardiometabolic traits: relative weight and waist with adverse traits, and relative hip with favourable traits.

**Discrimination.** Combined with age and sex, the composite discriminated seven current cardiometabolic endpoints with AUCs of 0.717–0.856 when frozen and applied to an earlier survey cycle, with small optimism.

**Comparison with conventional indices.** Against conventional indices modelled the same way, the gains were modest over BMI and negligible over WHtR. Used alone, OMRI-Anthro was outperformed by WHtR.

**OMRI-Clinical** kept its discrimination in the earlier cycle but not its absolute calibration. The shortfall was larger in young adults and in Non-Hispanic Asian adults, and was not explained by medication routing, the triglyceride assay or missing measurements.

### 4.2 OMRI and WHtR

**WHtR alone outperformed OMRI-Anthro alone** on most endpoints in both cycles. This is consistent with the evidence for WHtR as a screening measure [1] and is a central result of this study.

**The two measures differ in design.** WHtR is an unadjusted ratio that retains whatever information size, shape, age and sex jointly carry. OMRI-Anthro is deliberately standardised for age and sex and conditioned on size. It describes where a person's proportions sit relative to others of the same age, sex and size, and is not designed to replace WHtR as a screen. This study did not identify why WHtR performs better, and no mechanism is proposed.

**Where OMRI may add value.** Its potential value lies elsewhere:
- in decomposing body shape into interpretable dimensions, including an inverse hip dimension that WHtR does not represent;
- in a numerical (non-significant) advantage for insulin resistance.

Neither establishes clinical superiority.

### 4.3 Outcome-informed construction and circularity

The composite weights were chosen using the same metabolic traits that define the validation endpoints. This has three implications:
1. **Comparisons in the derivation cohort favour OMRI.** Nested cross-validation shows the advantage from deriving the weights on the full sample is small (≤ 0.001 AUC), but this addresses statistical optimism, not conceptual dependence.
2. **What the validation tests.** Temporal validation tests whether the weights and models reproduce in another sample from the same population. It cannot show that OMRI measures something distinct from the traits that informed it.
3. **Near-orthogonality.** The near-orthogonality of the dimensions is largely a property of the sequential regression design and does not show biological independence.

OMRI is therefore best described as an outcome-informed anthropometric composite, and OMRI-Clinical as a calibrated summary of how anthropometry relates to current trait clustering in US adults. Neither is an independent biological construct or a prognostic model.

### 4.4 The hip dimension

The inverse association of the hip residual agrees with several cohorts [6–8, 10]. Contrary or sex-limited findings also exist [9, 11]. In this study the hip × sex interaction was not significant, but the data are cross-sectional and cannot show that hip size is protective.

### 4.5 Calibration of OMRI-Clinical

**Discrimination held; calibration did not.** Discrimination alone is insufficient for a model that displays percentages [30], and calibration-in-the-large is the first level of the calibration hierarchy [31].

**What the shortfall reflects.**
- **Not overfitting:** internal nested calibration was essentially perfect.
- **A between-cycle prevalence difference:** the age × sex model showed the same shortfall.
- **Not measurement artefacts:** ignoring medication information did not remove it, and putting triglycerides on a common scale made it larger (O/E 1.097).
- **Unresolved contribution:** population change between the pre-pandemic and post-pandemic cycles is plausible but cannot be separated from other unmeasured differences.

These findings fit the distinction between reproducibility and transportability [36]: case mix differs between the cycles.

**Recalibration.** Updating can restore calibration-in-the-large without changing discrimination [35]. Here, however, an update fitted to one cycle mis-calibrates the other, and using the earlier cycle for updating would remove the only temporal-validation sample. The choice of target population is substantive and is left to the authors.

**Subgroups.** The consistent under-prediction in Non-Hispanic Asian adults indicates that a single age, sex and Z_OMRI relationship does not fit every group equally. These data cannot explain why, and no biological claim is made.

### 4.6 Reclassification statistics

Continuous NRI suggested large improvements over WHtR (up to 0.47), inconsistent with AUC differences of ≤ 0.008. This is the documented inflation of category-free NRI [33, 34]. Statistically detectable reclassification is not the same as clinically meaningful improvement, and no decision analysis [38] was performed.

### 4.7 Strengths

- Complex-survey analysis throughout, with design-df-based inference.
- Correct handling of zero survey weights and fasting-subsample eligibility.
- Fully nested PSU-grouped internal validation.
- Strict frozen-parameter temporal validation.
- Paired, multiplicity-adjusted comparisons with indices modelled the same way.
- Full calibration assessment.
- Explicit examination of cross-cycle measurement differences and missing data.
- A public, reproducible pipeline.

### 4.8 Limitations

1. **Cross-sectional design.** OMRI-Clinical estimates the probability of current trait clustering, not of future diabetes, cardiovascular events or death.
2. **Temporal, not independent, validation.** Validation in independent populations, from other countries, health systems and ethnic compositions, is required before OMRI can be considered externally validated or generalisable [37].
3. **Population reference.** Reference distributions were derived in US non-institutionalised adults and would need regional recalibration elsewhere.
4. **Outcome-informed weights and circularity** (§4.3).
5. **Near-orthogonal, not independent, residuals.**
6. **Score bands.** The 25/50/75 boundaries are reference quarters, not clinically validated decision thresholds.
7. **Age.** Derivation used ages 18–80, with all ages ≥ 80 recorded as 80. Exclusions for missing anthropometry were most frequent at age 80, so performance in the oldest adults is uncertain.
8. **Calibration transport.** OMRI-Clinical under-predicted in 2017–2020:
   - O/E 1.067 as measured and 1.097 on a common triglyceride scale;
   - more at ages 18–39 and in Non-Hispanic Asian adults.

   A recalibration decision is pending.
9. **Missing data.** About 6 % of adults were excluded for missing measurements. They were older and less healthy. Weighting on observed characteristics did not change the results, but missingness related to the unmeasured values cannot be excluded.
10. **Cross-cycle measurement differences.**
    - The blood-pressure and cholesterol-medication items differed in routing. Sensitivity analyses changed no conclusion except that OMRI's advantage over BMI for non-waist MetS is not robust to ignoring cholesterol medication; individual-level equivalence of the items cannot be verified.
    - The triglyceride assay changed.
    - Comparability of HDL cholesterol and insulin could not be verified.
    - The HbA1c 5.7 % threshold is sensitive to small analytical differences.
11. **Subgroups.** Race and ethnicity analyses were descriptive, several groups were small, and race and Hispanic origin are social classifications.
12. **Insulin resistance.** HOMA-IR is a surrogate [25].
13. **Interval estimation.** Intervals reflect sampling uncertainty in each evaluation sample with the frozen models held fixed, not uncertainty in the derivation models. With 15 and 25 design df they are wide relative to the differences of interest.
14. **Analyses not performed.** Decision-curve analysis [38], and bootstrap intervals that re-estimate the derivation models.

---

## 5. Conclusion

**What OMRI demonstrates.** OMRI decomposes body size and shape into three near-orthogonal, size-conditional dimensions. Their cross-sectional associations with cardiometabolic traits differ in direction, and the hip dimension carries an inverse association.

**Where it adds information.** Combined with age and sex, it discriminates current trait clustering well in an earlier NHANES cycle. It is modestly better than BMI for full MetS and diabetes.

**Where it does not.** It is not meaningfully better than WHtR once age and sex are modelled. Used alone, it is outperformed by WHtR on most endpoints.

**Status of OMRI-Clinical.** It discriminates well and is calibrated to US adults in 2021–2023. In the earlier cycle it under-estimated the probability of current clustering, especially in young adults and Non-Hispanic Asian adults. Whether to release a recalibrated version is undecided.

**What is still required.**
- Validation in independent, non-NHANES populations.
- Prospective studies before any use to anticipate disease.
- A decision analysis before any clinical threshold is proposed.

OMRI should currently be regarded as a research tool for describing body shape and current metabolic trait clustering. It is not a diagnostic, screening or prognostic device.

---

## Declarations

**Author contributions:** [AUTHOR INPUT REQUIRED — e.g., CRediT roles for each author]
**Funding:** [AUTHOR INPUT REQUIRED — funder names and grant numbers, or "This research received no specific funding"]
**Competing interests:** [AUTHOR INPUT REQUIRED]
**Ethics approval and consent:** [AUTHOR INPUT REQUIRED — see §2.16]
**Data availability:** NHANES data are publicly available from the National Center for Health Statistics [17, 18].
**Code availability:** [AUTHOR INPUT REQUIRED — confirm the public repository URL and a versioned archive (e.g., a DOI-issuing archive) for the submitted version]
**Acknowledgements:** [AUTHOR INPUT REQUIRED]
**Use of AI tools:** [AUTHOR INPUT REQUIRED — many journals require disclosure of AI assistance in analysis or writing]

---

## Figure legends

**Figure 1. Participant flow.** Selection of the derivation (NHANES 2021–2023) and temporal-validation (NHANES 2017–March 2020) cohorts, showing exclusions for pregnancy and missing anthropometry and the endpoint-specific analysis samples.

**Figure 2. Calibration of the frozen 2021–2023 age × sex + index models in NHANES 2017–2020, for seven endpoints.** Observed vs mean predicted probability by weighted decile, with 95 % design-based *t* intervals (df 25) from the PSU bootstrap (B = 500). The diagonal indicates perfect calibration.

**Figure 3. Calibration of OMRI-Clinical v1.1** in the derivation cohort (apparent) and in the 2017–2020 temporal-validation cohort (frozen). Weighted deciles of predicted probability, with 95 % design-based *t* intervals (df 15 and 25).

## Supplementary material

- S1: Full model specification (residual equations, standardisation constants, weights, both spline bases, OMRI-Clinical coefficients, worked example).
- S2: OMRI-Clinical spline basis coefficients.
- S3: STROBE and TRIPOD+AI checklists.
- S4: Classification metrics, including PPV and NPV.
- S5: Normal-BMI subgroup table (shown in §3.12).
- S6: Sensitivity-analysis tables (missing data, medication routing, triglyceride harmonisation, race and Hispanic origin).

---

## References

1. Ashwell M, Gunn P, Gibson S. Waist-to-height ratio is a better screening tool than waist circumference and BMI for adult cardiometabolic risk factors: systematic review and meta-analysis. *Obes Rev*. 2012;13(3):275–286. doi:10.1111/j.1467-789X.2011.00952.x
2. Krakauer NY, Krakauer JC. A new body shape index predicts mortality hazard independently of body mass index. *PLoS One*. 2012;7(7):e39504. doi:10.1371/journal.pone.0039504
3. Krakauer NY, Krakauer JC. An anthropometric risk index based on combining height, weight, waist, and hip measurements. *J Obes*. 2016;2016:8094275. doi:10.1155/2016/8094275
4. Krakauer NY, Krakauer JC. Untangling waist circumference and hip circumference from body mass index with a body shape index, hip index, and anthropometric risk indicator. *Metab Syndr Relat Disord*. 2018;16(4):160–165. doi:10.1089/met.2017.0166
5. Schuna JM Jr, Peterson CM, Thomas DM, et al. Scaling of adult regional body mass and body composition as a whole to height: relevance to body shape and body mass index. *Am J Hum Biol*. 2015;27(3):372–379. doi:10.1002/ajhb.22653
6. Seidell JC, Pérusse L, Després JP, Bouchard C. Waist and hip circumferences have independent and opposite effects on cardiovascular disease risk factors: the Quebec Family Study. *Am J Clin Nutr*. 2001;74(3):315–321. doi:10.1093/ajcn/74.3.315
7. Lissner L, Björkelund C, Heitmann BL, Seidell JC, Bengtsson C. Larger hip circumference independently predicts health and longevity in a Swedish female cohort. *Obes Res*. 2001;9(10):644–646. doi:10.1038/oby.2001.85
8. Snijder MB, Dekker JM, Visser M, et al. Associations of hip and thigh circumferences independent of waist circumference with the incidence of type 2 diabetes: the Hoorn Study. *Am J Clin Nutr*. 2003;77(5):1192–1197. doi:10.1093/ajcn/77.5.1192
9. Heitmann BL, Frederiksen P, Lissner L. Hip circumference and cardiovascular morbidity and mortality in men and women. *Obes Res*. 2004;12(3):482–487. doi:10.1038/oby.2004.54
10. Christakoudi S, Riboli E, Evangelou E, Tsilidis KK. Associations of body shape index (ABSI) and hip index with liver, metabolic, and inflammatory biomarkers in the UK Biobank cohort. *Sci Rep*. 2022;12(1):8812. doi:10.1038/s41598-022-12284-4
11. Corbatón-Anchuelo A, Krakauer JC, Serrano-García I, Krakauer NY, Martínez-Larrad MT, Serrano-Ríos M. A body shape index (ABSI) and hip index (HI) adjust waist and hip circumferences for body mass index, but only ABSI predicts high cardiovascular risk in the Spanish Caucasian population. *Metab Syndr Relat Disord*. 2021;19(6):352–357. doi:10.1089/met.2020.0129
12. Thomas DM, Bredlau C, Bosy-Westphal A, et al. Relationships between body roundness with body fat and visceral adipose tissue emerging from a new geometrical model. *Obesity (Silver Spring)*. 2013;21(11):2264–2271. doi:10.1002/oby.20408
13. Park Y, Kim NH, Kwon TY, Kim SG. A novel adiposity index as an integrated predictor of cardiometabolic disease morbidity and mortality. *Sci Rep*. 2018;8(1):16753. doi:10.1038/s41598-018-35073-4
14. Krakauer NY, Krakauer JC. Anthropometrics, metabolic syndrome, and mortality hazard. *J Obes*. 2018;2018:9241904. doi:10.1155/2018/9241904
15. von Elm E, Altman DG, Egger M, Pocock SJ, Gøtzsche PC, Vandenbroucke JP; STROBE Initiative. The Strengthening the Reporting of Observational Studies in Epidemiology (STROBE) statement: guidelines for reporting observational studies. *Lancet*. 2007;370(9596):1453–1457. doi:10.1016/S0140-6736(07)61602-X
16. Collins GS, Moons KGM, Dhiman P, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ*. 2024;385:e078378. doi:10.1136/bmj-2023-078378
17. Centers for Disease Control and Prevention (CDC), National Center for Health Statistics (NCHS). National Health and Nutrition Examination Survey Data, August 2021–August 2023. Hyattsville, MD: U.S. Department of Health and Human Services, Centers for Disease Control and Prevention; [year]. https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?Cycle=2021-2023 [AUTHOR: confirm release year and add access date]
18. Centers for Disease Control and Prevention (CDC), National Center for Health Statistics (NCHS). National Health and Nutrition Examination Survey Data, 2017–March 2020 Pre-pandemic. Hyattsville, MD: U.S. Department of Health and Human Services, Centers for Disease Control and Prevention; [year]. https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/default.aspx?Cycle=2017-2020 [AUTHOR: confirm release year and add access date]
19. Stierman B, Afful J, Carroll MD, et al. National Health and Nutrition Examination Survey 2017–March 2020 prepandemic data files—development of files and prevalence estimates for selected health outcomes. *Natl Health Stat Report*. 2021;(158). doi:10.15620/cdc:106273
20. Akinbami LJ, Chen TC, Davy O, et al. National Health and Nutrition Examination Survey, 2017–March 2020 prepandemic file: sample design, estimation, and analytic guidelines. *Vital Health Stat 2*. 2022;(190). doi:10.15620/cdc:115434
21. National Center for Health Statistics. Analytic guidance and brief overview for the August 2021–August 2023 data files. Hyattsville, MD: NCHS; 2024. https://wwwn.cdc.gov/nchs/nhanes/continuousnhanes/overviewbrief.aspx?Cycle=2021-2023 [AUTHOR: add access date]
22. Terry A, Chiappa M, McAllister J, Woodwell D, Graber J. Plan and operations of the National Health and Nutrition Examination Survey, August 2021–August 2023. *Vital Health Stat 1*. 2024;(66). doi:10.15620/cdc/151927
23. National Center for Health Statistics. NHANES August 2021–August 2023 laboratory data documentation: Cholesterol – Triglycerides (TRIGLY_L). https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/TRIGLY_L.htm [AUTHOR: add access date]
24. Alberti KGMM, Eckel RH, Grundy SM, et al. Harmonizing the metabolic syndrome: a joint interim statement. *Circulation*. 2009;120(16):1640–1645. doi:10.1161/CIRCULATIONAHA.109.192644
25. Matthews DR, Hosker JP, Rudenski AS, Naylor BA, Treacher DF, Turner RC. Homeostasis model assessment: insulin resistance and beta-cell function from fasting plasma glucose and insulin concentrations in man. *Diabetologia*. 1985;28(7):412–419. doi:10.1007/BF00280883
26. Whelton PK, Carey RM, Aronow WS, et al. 2017 ACC/AHA/AAPA/ABC/ACPM/AGS/APhA/ASH/ASPC/NMA/PCNA guideline for the prevention, detection, evaluation, and management of high blood pressure in adults. *Hypertension*. 2018;71(6):e13–e115. doi:10.1161/HYP.0000000000000065
27. Rao JNK, Wu CFJ. Resampling inference with complex survey data. *J Am Stat Assoc*. 1988;83(401):231–241. doi:10.1080/01621459.1988.10478591
28. McCarthy PJ, Snowden CB. The bootstrap and finite population sampling. *Vital Health Stat 2*. 1985;(95). [AUTHOR: confirm page citation]
29. Holm S. A simple sequentially rejective multiple test procedure. *Scand J Stat*. 1979;6:65–70.
30. Van Calster B, McLernon DJ, van Smeden M, Wynants L, Steyerberg EW. Calibration: the Achilles heel of predictive analytics. *BMC Med*. 2019;17(1):230. doi:10.1186/s12916-019-1466-7
31. Van Calster B, Nieboer D, Vergouwe Y, De Cock B, Pencina MJ, Steyerberg EW. A calibration hierarchy for risk models was defined: from utopia to empirical data. *J Clin Epidemiol*. 2016;74:167–176. doi:10.1016/j.jclinepi.2015.12.005
32. Pencina MJ, D'Agostino RB Sr, D'Agostino RB Jr, Vasan RS. Evaluating the added predictive ability of a new marker: from area under the ROC curve to reclassification and beyond. *Stat Med*. 2008;27(2):157–172. doi:10.1002/sim.2929
33. Kerr KF, Wang Z, Janes H, McClelland RL, Psaty BM, Pepe MS. Net reclassification indices for evaluating risk prediction instruments: a critical review. *Epidemiology*. 2014;25(1):114–121. doi:10.1097/EDE.0000000000000018
34. Hilden J, Gerds TA. A note on the evaluation of novel biomarkers: do not rely on integrated discrimination improvement and net reclassification index. *Stat Med*. 2014;33(19):3405–3414. doi:10.1002/sim.5804
35. Janssen KJM, Moons KGM, Kalkman CJ, Grobbee DE, Vergouwe Y. Updating methods improved the performance of a clinical prediction model in new patients. *J Clin Epidemiol*. 2008;61(1):76–86. doi:10.1016/j.jclinepi.2007.04.018
36. Debray TPA, Vergouwe Y, Koffijberg H, Nieboer D, Steyerberg EW, Moons KGM. A new framework to enhance the interpretation of external validation studies of clinical prediction models. *J Clin Epidemiol*. 2015;68(3):279–289. doi:10.1016/j.jclinepi.2014.06.018
37. Riley RD, Archer L, Snell KIE, et al. Evaluation of clinical prediction models (part 2): how to undertake an external validation study. *BMJ*. 2024;384:e074820. doi:10.1136/bmj-2023-074820
38. Vickers AJ, Elkin EB. Decision curve analysis: a novel method for evaluating prediction models. *Med Decis Making*. 2006;26(6):565–574. doi:10.1177/0272989X06295361
