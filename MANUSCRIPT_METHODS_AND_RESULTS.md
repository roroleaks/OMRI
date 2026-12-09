# Development and Temporal Validation of an Outcome-Informed Allometric Residual Composite Index (OMRI) for Obesity and Current Cardiometabolic Trait Clustering

> **Revision note (2026-12-09, audit Part 5).** Terminology was revised to match the methods: outcome-informed composite, near-orthogonal residuals, temporal validation, descriptive score bands, age top-code and cross-sectional probability. §2.4 now reports frozen-model temporal-validation results, because the original values came from models refitted in the validation cohort (audit defect D2). Every change and its reason is listed in `audit/AUDIT_REPORT.md` §13. The pre-revision text is at commit `e171b52`. Further numeric corrections suggested by the audit are in §7 of that report and are **not** yet applied here.

## 1. Methods

### 1.1 Study Population and NHANES Data Sources
We conducted a cross-sectional derivation study with temporal validation in an earlier NHANES cycle, using publicly available data from the U.S. National Health and Nutrition Examination Survey (NHANES):
- **Derivation cohort:** NHANES August 2021–August 2023 (`BMX_L`, `DEMO_L`, `GHB_L`, `GLU_L`, `INS_L`, `HDL_L`, `TRIGLY_L`, `BPXO_L`, `BPQ_L`, `DIQ_L`). Of `8,860` Mobile Examination Center (MEC) records (`11,933` total `DEMO_L` records), `6,337` were adults aged $\ge 18$ years (`RIDAGEYR` is top-coded at 80: every participant aged $\ge 80$ is recorded as 80, i.e. `288` participants, `4.0%` of the weighted cohort; `476` in 2017–2020), `5,932` had complete weight (`BMXWT`), height (`BMXHT`), waist circumference (`BMXWAIST`), and hip circumference (`BMXHIP`), and after excluding `34` positively identified pregnancies (`RIDEXPRG = 1`; `41` among all adults), the final anthropometric derivation cohort comprised **`5,898` adults** (`3,205` females, `2,693` males). Missing `RIDEXPRG` outside ages 20–44 was not treated as confirmed non-pregnancy. `RIDEXPRG` is released only for women aged 20–44, so pregnancy could not be checked in the `123` women aged 18–19 (`1.7%` of the weighted cohort); a further `19` women aged 20–44 had status "cannot be ascertained" (`RIDEXPRG = 3`), one of whom reported a current pregnancy in the reproductive-health questionnaire. All were retained, as in the original analysis.
- **Temporal validation cohort (earlier cycle of the same survey):** NHANES 2017–March 2020 Pre-Pandemic combined files (`P_BMX`, `P_DEMO`, `P_GHB`, `P_GLU`, `P_INS`, `P_HDL`, `P_TRIGLY`, `P_BPXO`, `P_BPQ`, `P_DIQ`). Applying identical eligibility criteria yielded **`8,338` adults** with complete four-measure anthropometry, excluding identified pregnancies, and positive MEC weights (`WTMECPRP > 0`).

### 1.2 Complex Survey Weights and Data-Quality Handling
All SAS Version 5 XPORT (`.xpt`) files were parsed using `pyreadstat` (`latin1` encoding) to preserve exact SAS zeros (`0.0`), eliminating a known `pandas.read_sas` IBM floating-point decoding artifact (`5.397605346934028e-79` in zero-weight records). Outcome-specific NHANES survey weights, masked variance strata (`SDMVSTRA`), and primary sampling units (`SDMVPSU`; 15 strata $\times$ 2 PSUs/stratum in 2021–2023, design $\text{df} = 15$; 24 strata and 49 PSUs, one stratum with 3 PSUs, in 2017–2020, design $\text{df} = 25$) were strictly applied. Every analysis sample, including the fasting subsample and the normal-BMI subgroup, retained all strata and PSUs, so the design df did not shrink:
- **Anthropometry & Blood Pressure:** `WTMEC2YR` (`WTMECPRP` in 2017–2020).
- **Phlebotomy assays (`HbA1c`, `HDL`):** `WTPH2YR` in 2021–2023 (CDC's cycle-specific phlebotomy weight accounting for blood-draw nonresponse; `n = 5,619` for `HbA1c`, `n = 5,358` for `HDL`) and `WTMECPRP` in 2017–2020.
- **Fasting subsample (`HOMA-IR`, `Triglycerides`, `MetS`):** `WTSAF2YR > 0` (`n = 2,746` for glucose+insulin out of `2,962` raw pairs after excluding `216` non-fasting/zero-weight records; `n = 2,772` for triglycerides) and `WTSAFPRP > 0` in 2017–2020 (`n = 3,672` for `HOMA-IR`, `n = 3,687` for triglycerides). The fasting weight is identical across the glucose, insulin and triglyceride files. Every participant with a positive fasting weight had fasted 8.0–23.6 h (2021–2023) or 8.4–23.8 h (2017–2020) according to `FASTQX`; blood drawn from participants with a zero fasting weight was not used in any fasting analysis.

### 1.3 Allometric Residual Architecture
Because raw anthropometric measures exhibited severe pairwise collinearity (unweighted Spearman $r_s = 0.818\text{–}0.932$), we decomposed log-transformed anthropometrics sequentially using survey-weighted least squares adjusted for sex (`female`) and a centered 4-df natural cubic spline of age (`knots = [18.0, 33.5, 49.0, 64.5, 80.0]`) with full Age-spline $\times$ Sex interaction ($f(A, S)$):
1. **Weight-for-Height residual ($\epsilon_W$):** $\ln(W) = \hat{\alpha}_0 + \hat{\alpha}_H \ln(H) + f_W(A, S) + \epsilon_W$
2. **Waist-for-Weight/Height residual ($\epsilon_{WC|W}$):** $\ln(WC) = \hat{\beta}_0 + \hat{\beta}_H \ln(H) + \hat{\beta}_W \ln(W) + f_{WC}(A, S) + \epsilon_{WC|W}$
3. **Hip-for-Weight/Height residual ($\epsilon_{HC|W}$):** $\ln(HC) = \hat{\gamma}_0 + \hat{\gamma}_H \ln(H) + \hat{\gamma}_W \ln(W) + f_{HC}(A, S) + \epsilon_{HC|W}$

Each residual was standardized by its survey-weighted mean and SD in 2021–2023 ($z_{\epsilon_W}, z_{\epsilon_{WC|W}}, z_{\epsilon_{HC|W}}$). The three residuals are **conditional anthropometric dimensions**:
- Because $\epsilon_W$ is a linear function of regressors included in equations 2 and 3, its survey-weighted correlation with $\epsilon_{WC|W}$ and $\epsilon_{HC|W}$ is **zero by construction** in the derivation sample.
- Only the $\epsilon_{WC|W}$–$\epsilon_{HC|W}$ correlation is an empirical finding.
- Low linear correlation does not imply statistical or biological independence.

The age spline spans 18–80 years. Its upper boundary knot (80) coincides with the NHANES top-code, so the fitted value at 80 describes the pooled group aged $\ge 80$. The calculators evaluate ages above 80 at 80, and the spline is not extrapolated. Design-based Wald $F$-tests evaluated age nonlinearity, Age $\times$ Sex interactions, whether adding $\ln(WC)$ improved the hip equation, and whether hip associations with metabolic traits were nonlinear (quadratic and 4-df spline tests) or sex-modified. Stability was quantified using $B = 500$ McCarthy–Snowden stratified PSU bootstrap replicates ($m_h = n_h - 1 = 1$ PSU sampled with replacement per stratum with $2\times$ weight rescaling).

### 1.4 Clinical Endpoints and Composite Score Derivation
Continuous outcomes included $\ln(\text{HOMA-IR})$, $\ln(\text{HbA1c})$, $\ln(\text{Triglycerides})$, `HDL`, and mean oscillometric systolic/diastolic blood pressure (`SBP`, `DBP`). To avoid anthropometric target leakage, the primary composite binary endpoint was **Non-Waist Metabolic Syndrome Clustering** ($\ge 2$ of 4 non-anthropometric MetS traits: BP $\ge 130/85$ mmHg or antihypertensive meds; fasting glucose $\ge 100$ mg/dL or diabetes diagnosis/meds; triglycerides $\ge 150$ mg/dL or lipid meds; low HDL $<40$ mg/dL men / $<50$ mg/dL women). Secondary endpoints were `HOMA-IR ≥ 2.5`, full MetS ($\ge 3$ of 5 criteria), dysglycemia ($\text{HbA1c} \ge 5.7\%$ or diabetes), diabetes ($\text{HbA1c} \ge 6.5\%$ or diagnosis/meds), atherogenic dyslipidemia, and hypertension ($\ge 130/80$ mmHg or meds).

Composite residual weights were derived exclusively in 2021–2023 by averaging standardized survey-weighted slopes across five cardiometabolic traits (`ln_HOMA`, `ln_HbA1c`, `ln_TG`, `-HDL`, `SBP`). They were cross-checked against logistic regression log-odds for Non-Waist MetS estimated in the same cohort. The composite is therefore **outcome-informed**: its inputs are purely anthropometric, but its weights were selected using metabolic outcome information from the derivation cohort. Two outputs were defined:
- **`OMRI-Anthro (0–100)`:** $100 \cdot \Phi(Z_{\text{OMRI}})$, an outcome-informed, age- and sex-standardized anthropometric composite expressed on a **percentile-like scale** relative to the 2021–2023 U.S. adult reference distribution (`50` = reference mean).
  - Because $Z_{\text{OMRI}}$ is close to normal (weighted skewness 0.11, kurtosis 2.74), the bands `<25`, `25–50`, `50–75` and `≥75` contain 26.3 %, 24.3 %, 23.5 % and 25.9 % of the weighted reference population.
  - They are **descriptive reference quarters, not clinically established thresholds**.
- **`OMRI-Clinical (%)`:** the survey-weighted logistic probability that $\ge 2$ non-waist MetS traits are **present at examination**, combining $f(A, S)$ and $Z_{\text{OMRI}}$ (fasting subsample, `WTSAF2YR`). It is cross-sectional and does not estimate the risk of future diabetes, cardiovascular disease or mortality. No separate calibration step was applied: calibration-in-the-large is zero in the derivation sample by construction of the fit.

**Internal validation (2021–2023)** used 5-fold, PSU-grouped, stratum-aware cross-validation. In each training fold, the residual equations, standardization, composite weights, 0–100 calibration and endpoint models were re-estimated, then applied unchanged to the held-out PSUs.

**Temporal validation (2017–2020)** applied all 2021–2023 parameters, including every Age $\times$ Sex + index logistic model, without refitting. Comparators were `BMI`, `WHtR`, `WHR`, `ABSI` and `BMI + ABSI + HI`. The performance measures were:
- survey-weighted ROC AUC and paired AUC differences, with Holm adjustment;
- calibration-in-the-large, calibration slope and Brier score;
- sensitivity, specificity, PPV and NPV at pre-specified thresholds;
- continuous NRI and IDI;
- targeted evaluation in normal-BMI adults (`18.5 ≤ BMI < 25 kg/m²`).

Uncertainty was estimated with a Rao–Wu rescaling bootstrap of PSUs within strata (percentile 95 % CIs; $B = 500$ for the temporal-validation, calibration, paired-difference and nested cross-validation analyses, and $B = 250$ for the Stage 1 out-of-fold AUC and NRI/IDI tables, the normal-BMI AUC tables and the Stage 3 summary AUC table). Bootstrap-based tests (paired AUC differences, NRI, IDI) divide the estimate by its bootstrap SE and refer it to a $t$ distribution with the design df (15 in 2021–2023, 25 in 2017–2020). For linear statistics, the bootstrap SE agreed with the Taylor-linearized SE within 1 % (2021–2023, all 32,768 possible replicates enumerated).

Both cohorts come from the same survey programme, so this is temporal, not independent, validation.

---

## 2. Key Results

### 2.1 Survey-Weighted Allometric Exponents & Near-Orthogonality of Residuals (NHANES 2021–2023)
- **Age nonlinearity & Age×Sex interactions:** Nonlinear age was highly significant for weight ($F_{3,13} = 97.97, p = 3.55 \times 10^{-9}$) and hip ($F_{3,13} = 60.27, p = 6.96 \times 10^{-8}$); Age-spline $\times$ Sex interaction was pronounced for hip ($F_{4,12} = 56.85, p = 1.06 \times 10^{-7}$). Adding $\ln(WC)$ to the hip equation did not improve fit ($F_{1,15} = 1.02, p = 0.328$; $R^2: 0.91420 \to 0.91423$).
- **Survey-weighted exponents (`Spline(Age) * Sex`, Taylor 95% CI | 500-PSU bootstrap 95% CI):**
  - **Weight ($\ln H$):** `1.912` (`1.726–2.098` | boot `1.764–2.083`, $R^2 = 0.2279$)
  - **Waist:** $\ln H$ `-0.790` (`-0.837 to -0.743`), $\ln W$ `0.665` (`0.656–0.674`, $R^2 = 0.9073$)
  - **Hip:** $\ln H$ `-0.359` (`-0.395 to -0.323`), $\ln W$ `0.503` (`0.496–0.511`, $R^2 = 0.9142$)
- **Low residual linear correlation across cohorts:**
  - **Derivation sample:** survey-weighted correlations among $(z_{\epsilon_W}, z_{\epsilon_{WC|W}}, z_{\epsilon_{HC|W}})$ were $\le 0.019$ in absolute value. The two correlations involving $\epsilon_W$ are 0 by construction; $r_{\epsilon_{WC|W}, \epsilon_{HC|W}} = -0.019$.
  - **Not independence:** the absolute values of the residuals remained weakly correlated ($r = 0.06\text{–}0.12$), so the components are near-orthogonal but not independent.
  - **Frozen equations in 2017–2020:** linear correlations remained $\le 0.019$ when the equations were applied frozen ($r_{\epsilon_W, \epsilon_{WC|W}} = 0.012$, $r_{\epsilon_W, \epsilon_{HC|W}} = 0.019$, $r_{\epsilon_{WC|W}, \epsilon_{HC|W}} = -0.002$). Without weight conditioning, height-adjusted residuals remained heavily collinear ($r = 0.898\text{–}0.952$).

### 2.2 Mutually Adjusted, Opposite-Direction Metabolic Associations of the Three Residuals
Across all continuous endpoints in 2021–2023, weight and central waist residuals were associated with adverse metabolic profiles, while the weight-adjusted **hip residual was consistently inversely associated with adverse traits** (100 % sign consistency across 500 PSU bootstraps). These are cross-sectional associations and do not establish a protective causal effect:

| Outcome (Weight, $n$) | $z_{\epsilon_W}$ $\beta$ | $z_{\epsilon_{WC\|W}}$ $\beta$ | $z_{\epsilon_{HC\|W}}$ $\beta$ ($p$-value) | Model A $R^2$ | BMI $R^2$ | WHtR $R^2$ |
|---|---:|---:|---:|---:|---:|---:|
| $\ln(\text{HOMA-IR})$ (`WTSAF2YR`, 2,746) | `+0.473` | `+0.190` | **`-0.066`** ($5.8 \times 10^{-5}$) | **`0.3884`** | `0.3145` | `0.3665` |
| $\ln(\text{HbA1c})$ (`WTPH2YR`, 5,619) | `+0.031` | `+0.016` | **`-0.013`** ($7.9 \times 10^{-6}$) | **`0.1836`** | `0.1600` | `0.1753` |
| `HDL` mg/dL (`WTPH2YR`, 5,358) | `-4.506` | `-2.133` | **`+1.709`** ($4.6 \times 10^{-7}$) | **`0.2596`** | `0.2104` | `0.2359` |
| $\ln(\text{TG})$ (`WTSAF2YR`, 2,772) | `+0.134` | `+0.128` | **`-0.081`** ($9.3 \times 10^{-5}$) | **`0.2238`** | `0.1312` | `0.1689` |
| `SBP` mmHg (`WTMEC2YR`, 5,804) | `+0.674` | `-0.034` | **`-0.706`** ($1.1 \times 10^{-3}$) | **`0.2454`** | `0.2303`* | `0.2305`* |

*\*SBP comparator models excluded the `on_bp_meds` covariate included in the Stage 1 residual model (`0.2314` for `Z_OMRI` under identical covariates).*

Hip $\times$ Sex interactions were nonsignificant across all metabolic traits ($p = 0.058\text{–}0.247$), and hip nonlinearity was nonsignificant for HDL, HOMA-IR, and TG ($p \ge 0.219$), with mild attenuation at high hip residuals for $\ln(\text{HbA1c})$ ($p_{\text{quad}} = 0.024$).

### 2.3 Composite Score (`OMRI`) Weights & Prevalence Across Reference-Quarter Bands
Averaging standardized effects across the 5 traits yielded the unit composite vector **`(0.850, +0.440, -0.290)`** on $(z_{\epsilon_W}, z_{\epsilon_{WC|W}}, z_{\epsilon_{HC|W}})$, showing **`0.9959` cosine similarity** with Non-Waist MetS logistic regression weights estimated in the same cohort (`0.814, +0.445, -0.373`). The latter are not an independent check, because they share data and outcome information with the derivation. In 2021–2023, prevalence rose across descriptive `OMRI-Anthro` reference-quarter bands (`<25` $\to$ `≥75`; not clinical thresholds):
- **`HOMA-IR ≥ 2.5`:** `11.65% → 39.49% → 61.50% → 81.78%`
- **`Non-Waist MetS (≥2/4)`:** `22.20% → 43.28% → 64.26% → 65.13%`
- **`Dyslipidemia`:** `22.85% → 44.40% → 58.66% → 66.60%`
- **`Dysglycemia`:** `17.60% → 30.26% → 41.32% → 49.45%`
- **`Hypertension`:** `30.12% → 41.43% → 57.06% → 61.48%`

### 2.4 Temporal Validation in an Earlier NHANES Cycle (2017–2020, $n = 8,338$) & Normal-BMI Subgroup
When frozen 2021–2023 parameters were applied without refitting to NHANES 2017–2020:
- **Temporal discrimination (`AgeSex + OMRI` vs `BMI` / `WHtR`), frozen 2021–2023 models, no refitting:**
  - **Point estimates:** `AgeSex + OMRI` had the numerically highest AUC on all 7 clinical endpoints: `HOMA-IR ≥ 2.5` `0.821 vs 0.809 / 0.817`; `Non-Waist MetS` `0.807 vs 0.794 / 0.800`; `Full MetS` `0.856 vs 0.838 / 0.847`; `Diabetes` `0.810 vs 0.791 / 0.802`; `Dysglycemia` `0.792 vs 0.784 / 0.790`; `Dyslipidemia` `0.717 vs 0.702 / 0.714`; `Hypertension` `0.793 vs 0.788 / 0.791`.
  - **Against BMI (paired, Holm-adjusted over 14 comparisons):** the AUC gain was significant for Full MetS ($p_{\text{Holm}} = 0.007$) and Diabetes ($0.002$) only. Dyslipidemia and Hypertension were not significant ($p_{\text{Holm}} \approx 0.09$); with a normal reference distribution instead of $t_{25}$ they would have appeared significant ($\approx 0.04$).
  - **Against WHtR:** gains were $\le 0.008$, and none was significant.
  - **Calibration:** good on 5 endpoints. All models, including Age × Sex alone, under-predicted both MetS definitions in 2017–2020 (`OMRI-Clinical` observed/expected `1.067`, calibration intercept `+0.19`, slope `0.92`).
  - **Superseded values:** earlier drafts reported AUCs of `0.720–0.861` and continuous NRI from models refitted in 2017–2020. Those are in-sample values and are superseded (audit D2).
- **Pure `OMRI-Anthro` vs. Unadjusted Indices:** Because `OMRI-Anthro` removes Age and Sex confounding, pure `OMRI-Anthro` (without Age/Sex) outperformed all raw indices on `HOMA-IR ≥ 2.5` (`0.818` in 2021–2023; `0.814` in 2017–2020), whereas unadjusted `WHtR`/`WHR` retained higher unadjusted AUC on strongly age-driven conditions (`Hypertension`, `Dysglycemia`) by implicitly proxying chronological age. Using `OMRI-Clinical` (which restores Age and Sex alongside $Z_{\text{OMRI}}$) resolved this and yielded frozen temporal-validation AUCs of `0.807` (`Non-Waist MetS`), `0.847` (`Full MetS`), and `0.806` (`Diabetes`).
- **Normal-BMI Subgroup (`18.5 ≤ BMI < 25 kg/m²`):** Within normal-BMI adults, BMI discriminated poorly (`HOMA-IR ≥ 2.5` AUC `0.494` in 2021–2023 and `0.641` in 2017–2020; BMI is range-restricted in this subgroup). Pure `OMRI-Anthro` achieved `AUC = 0.726` (unchanged, `0.726`, under PSU-grouped nested cross-validation; `0.687` in 2017–2020), and 1 SD higher `Z_OMRI` (Age×Sex-adjusted) conferred **OR = 4.03** (`Q1 2.9% → Q4 29.6%`) for `HOMA-IR ≥ 2.5`, **OR = 4.08** (`16.6% → 45.7%`) for `Non-Waist MetS`, and **OR = 3.16** (`18.0% → 49.7%`) for `Dyslipidemia` in 2021–2023. The associations were consistent in the earlier cycle, 2017–2020 (`OR = 3.44`, `3.39`, and `2.51`, respectively; all $p \le 0.0006$; associations re-estimated in that cohort).

---

## 3. Key Limitations to State in the Manuscript
1. **Cross-sectional design:** Both NHANES 2021–2023 and 2017–2020 are cross-sectional. `OMRI-Clinical` estimates the probability of *current* trait clustering, not of future diabetes, cardiovascular events or mortality. Those outcomes require prospective follow-up.
2. **Population reference:** Allometric reference curves were calibrated to U.S. non-institutionalized adults (`RIDAGEYR` top-coded at 80) and should undergo regional recalibration before clinical deployment in East Asian, South Asian, or Middle Eastern cohorts.
3. **Pregnancy ascertainment:** Excluded positively identified pregnancies (`RIDEXPRG = 1`); missing pregnancy status outside ages 20–44 could not confirm non-pregnancy. Women aged 18–19 (no released status) and those whose status could not be ascertained were retained; excluding them changed the temporal-validation AUCs by at most 0.004.
4. **Insulin resistance surrogate:** `HOMA-IR` is a fasting surrogate rather than a hyperinsulinemic-euglycemic clamp measurement.
5. **Temporal, not independent, validation:** the validation cohort is an earlier cycle of the same survey, with the same sampling frame, protocol and laboratory network. Validation in an independent population (other countries, health systems and ethnic compositions) is required before OMRI can be considered externally validated or generalisable.
6. **Outcome-informed weights:** the composite weights were chosen using metabolic outcomes in the derivation cohort. OMRI-Anthro is therefore not a purely anthropometric index, and derivation-cohort comparisons with BMI or WHtR are optimistic. Nested internal validation shows that this optimism is small (≤ 0.001 AUC).
7. **Near-orthogonal, not independent, residuals:** low linear correlation is partly a consequence of the sequential regression design, and it does not establish biological independence of the dimensions.
8. **Score bands:** `25/50/75` are reference-population quarter boundaries of a percentile-like score, not clinically validated decision thresholds.
9. **Age range:** derivation used ages 18–80, with all ages $\ge 80$ recorded as 80 (NHANES top-code). Scores for people over 80 are evaluated at 80, and their accuracy in the oldest adults is uncertain.
10. **Calibration transport:** absolute `OMRI-Clinical` probabilities were about 3 percentage points too low in 2017–2020 (observed/expected 1.07). The shortfall was largest under age 40 (1.17). Discrimination transported (AUC 0.807).
