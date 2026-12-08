# Development and External Validation of an Allometric Residual Composite Index (OMRI) for Obesity and Cardiometabolic Risk

## 1. Methods

### 1.1 Study Population and NHANES Data Sources
We conducted a cross-sectional derivation and temporal external validation study using publicly available data from the U.S. National Health and Nutrition Examination Survey (NHANES):
- **Derivation cohort:** NHANES August 2021–August 2023 (`BMX_L`, `DEMO_L`, `GHB_L`, `GLU_L`, `INS_L`, `HDL_L`, `TRIGLY_L`, `BPXO_L`, `BPQ_L`, `DIQ_L`). Of `8,860` Mobile Examination Center (MEC) records (`11,933` total `DEMO_L` records), `6,337` were adults aged $\ge 18$ years (`RIDAGEYR` top-coded at 80), `5,932` had complete weight (`BMXWT`), height (`BMXHT`), waist circumference (`BMXWAIST`), and hip circumference (`BMXHIP`), and after excluding `34` positively identified pregnancies (`RIDEXPRG = 1`; `41` among all adults), the final anthropometric derivation cohort comprised **`5,898` adults** (`3,205` females, `2,693` males). Missing `RIDEXPRG` outside ages 20–44 was not treated as confirmed non-pregnancy.
- **External validation cohort:** NHANES 2017–March 2020 Pre-Pandemic combined files (`P_BMX`, `P_DEMO`, `P_GHB`, `P_GLU`, `P_INS`, `P_HDL`, `P_TRIGLY`, `P_BPXO`, `P_BPQ`, `P_DIQ`). Applying identical eligibility criteria yielded **`8,338` adults** with complete four-measure anthropometry, excluding identified pregnancies, and positive MEC weights (`WTMECPRP > 0`).

### 1.2 Complex Survey Weights and Data-Quality Handling
All SAS Version 5 XPORT (`.xpt`) files were parsed using `pyreadstat` (`latin1` encoding) to preserve exact SAS zeros (`0.0`), eliminating a known `pandas.read_sas` IBM floating-point decoding artifact (`5.397605346934028e-79` in zero-weight records). Outcome-specific NHANES survey weights, masked variance strata (`SDMVSTRA`), and primary sampling units (`SDMVPSU`; 15 strata $\times$ 2 PSUs/stratum in 2021–2023, design $\text{df} = 15$) were strictly applied:
- **Anthropometry & Blood Pressure:** `WTMEC2YR` (`WTMECPRP` in 2017–2020).
- **Phlebotomy assays (`HbA1c`, `HDL`):** `WTPH2YR` in 2021–2023 (CDC's cycle-specific phlebotomy weight accounting for blood-draw nonresponse; `n = 5,619` for `HbA1c`, `n = 5,358` for `HDL`) and `WTMECPRP` in 2017–2020.
- **Fasting subsample (`HOMA-IR`, `Triglycerides`, `MetS`):** `WTSAF2YR > 0` (`n = 2,746` for glucose+insulin out of `2,962` raw pairs after excluding `216` non-fasting/zero-weight records; `n = 2,772` for triglycerides) and `WTSAFPRP > 0` in 2017–2020 (`n = 3,672` for `HOMA-IR`, `n = 3,687` for triglycerides).

### 1.3 Allometric Residual Architecture
Because raw anthropometric measures exhibited severe pairwise collinearity ($r_s = 0.818\text{–}0.932$), we decomposed log-transformed anthropometrics sequentially using survey-weighted least squares adjusted for sex (`female`) and a centered 4-df natural cubic spline of age (`knots = [18.0, 33.5, 49.0, 64.5, 80.0]`) with full Age-spline $\times$ Sex interaction ($f(A, S)$):
1. **Weight-for-Height residual ($\epsilon_W$):** $\ln(W) = \hat{\alpha}_0 + \hat{\alpha}_H \ln(H) + f_W(A, S) + \epsilon_W$
2. **Waist-for-Weight/Height residual ($\epsilon_{WC|W}$):** $\ln(WC) = \hat{\beta}_0 + \hat{\beta}_H \ln(H) + \hat{\beta}_W \ln(W) + f_{WC}(A, S) + \epsilon_{WC|W}$
3. **Hip-for-Weight/Height residual ($\epsilon_{HC|W}$):** $\ln(HC) = \hat{\gamma}_0 + \hat{\gamma}_H \ln(H) + \hat{\gamma}_W \ln(W) + f_{HC}(A, S) + \epsilon_{HC|W}$

Each residual was standardized by its survey-weighted mean and SD in 2021–2023 ($z_{\epsilon_W}, z_{\epsilon_{WC|W}}, z_{\epsilon_{HC|W}}$). Design-based Wald $F$-tests evaluated age nonlinearity, Age $\times$ Sex interactions, whether adding $\ln(WC)$ improved the hip equation, and whether hip associations with metabolic traits were nonlinear (quadratic and 4-df spline tests) or sex-modified. Stability was quantified using $B = 500$ McCarthy–Snowden stratified PSU bootstrap replicates ($m_h = n_h - 1 = 1$ PSU sampled with replacement per stratum with $2\times$ weight rescaling).

### 1.4 Clinical Endpoints and Composite Score Derivation
Continuous outcomes included $\ln(\text{HOMA-IR})$, $\ln(\text{HbA1c})$, $\ln(\text{Triglycerides})$, `HDL`, and mean oscillometric systolic/diastolic blood pressure (`SBP`, `DBP`). To avoid anthropometric target leakage, the primary composite binary endpoint was **Non-Waist Metabolic Syndrome Clustering** ($\ge 2$ of 4 non-anthropometric MetS traits: BP $\ge 130/85$ mmHg or antihypertensive meds; fasting glucose $\ge 100$ mg/dL or diabetes diagnosis/meds; triglycerides $\ge 150$ mg/dL or lipid meds; low HDL $<40$ mg/dL men / $<50$ mg/dL women). Secondary endpoints were `HOMA-IR ≥ 2.5`, full MetS ($\ge 3$ of 5 criteria), dysglycemia ($\text{HbA1c} \ge 5.7\%$ or diabetes), diabetes ($\text{HbA1c} \ge 6.5\%$ or diagnosis/meds), atherogenic dyslipidemia, and hypertension ($\ge 130/80$ mmHg or meds).

Composite residual weights were derived exclusively in 2021–2023 by averaging standardized survey-weighted slopes across five cardiometabolic traits (`ln_HOMA`, `ln_HbA1c`, `ln_TG`, `-HDL`, `SBP`) and cross-checked against logistic regression log-odds for Non-Waist MetS. Two paired outputs were calibrated (`0–100`):
- **`OMRI-Anthro (0–100)`:** $100 \cdot \Phi(Z_{\text{OMRI}})$, capturing pure age- and sex-independent excess anthropometric risk relative to U.S. adult peers (`50` = reference mean).
- **`OMRI-Clinical (0–100)`:** Calibrated logistic probability (%) of Non-Waist MetS combining $f(A, S)$ and $Z_{\text{OMRI}}$.

All 2021–2023 parameters were frozen and applied without refitting to NHANES 2017–2020. Discrimination and reclassification against `BMI`, `WHtR`, `WHR`, `ABSI`, and `BMI + ABSI + HI` were evaluated via 5-fold out-of-fold (OOF) survey-weighted ROC AUC, continuous Net Reclassification Improvement (NRI), and Integrated Discrimination Improvement (IDI), plus targeted evaluation in normal-BMI adults (`18.5 ≤ BMI < 25 kg/m²`).

---

## 2. Key Results

### 2.1 Survey-Weighted Allometric Exponents & Residual Independence (NHANES 2021–2023)
- **Age nonlinearity & Age×Sex interactions:** Nonlinear age was highly significant for weight ($F_{3,13} = 97.97, p = 3.55 \times 10^{-9}$) and hip ($F_{3,13} = 60.27, p = 6.96 \times 10^{-8}$); Age-spline $\times$ Sex interaction was pronounced for hip ($F_{4,12} = 56.85, p = 1.06 \times 10^{-7}$). Adding $\ln(WC)$ to the hip equation did not improve fit ($F_{1,15} = 1.02, p = 0.328$; $R^2: 0.91420 \to 0.91423$).
- **Survey-weighted exponents (`Spline(Age) * Sex`, Taylor 95% CI | 500-PSU bootstrap 95% CI):**
  - **Weight ($\ln H$):** `1.912` (`1.726–2.098` | boot `1.764–2.083`, $R^2 = 0.2279$)
  - **Waist:** $\ln H$ `-0.790` (`-0.837 to -0.743`), $\ln W$ `0.665` (`0.656–0.674`, $R^2 = 0.9073$)
  - **Hip:** $\ln H$ `-0.359` (`-0.395 to -0.323`), $\ln W$ `0.503` (`0.496–0.511`, $R^2 = 0.9142$)
- **Orthogonality across cohorts:** Survey-weighted correlations among $(z_{\epsilon_W}, z_{\epsilon_{WC|W}}, z_{\epsilon_{HC|W}})$ were $\le 0.019$ in 2021–2023 and remained $\le 0.019$ when applied frozen to 2017–2020 ($r_{\epsilon_W, \epsilon_{WC|W}} = 0.012$, $r_{\epsilon_W, \epsilon_{HC|W}} = 0.019$, $r_{\epsilon_{WC|W}, \epsilon_{HC|W}} = -0.002$). Without weight conditioning, height-adjusted residuals remained heavily collinear ($r = 0.898\text{–}0.952$).

### 2.2 Independent & Opposite-Direction Metabolic Effects of the Three Residuals
Across all continuous endpoints in 2021–2023, weight and central waist residuals predicted adverse metabolic profiles while the weight-adjusted **hip residual was consistently protective** (100% sign consistency across 500 PSU bootstraps):

| Outcome (Weight, $n$) | $z_{\epsilon_W}$ $\beta$ | $z_{\epsilon_{WC\|W}}$ $\beta$ | $z_{\epsilon_{HC\|W}}$ $\beta$ ($p$-value) | Model A $R^2$ | BMI $R^2$ | WHtR $R^2$ |
|---|---:|---:|---:|---:|---:|---:|
| $\ln(\text{HOMA-IR})$ (`WTSAF2YR`, 2,746) | `+0.473` | `+0.190` | **`-0.066`** ($5.8 \times 10^{-5}$) | **`0.3884`** | `0.3145` | `0.3665` |
| $\ln(\text{HbA1c})$ (`WTPH2YR`, 5,619) | `+0.031` | `+0.016` | **`-0.013`** ($7.9 \times 10^{-6}$) | **`0.1836`** | `0.1600` | `0.1753` |
| `HDL` mg/dL (`WTPH2YR`, 5,358) | `-4.506` | `-2.133` | **`+1.709`** ($4.6 \times 10^{-7}$) | **`0.2596`** | `0.2104` | `0.2359` |
| $\ln(\text{TG})$ (`WTSAF2YR`, 2,772) | `+0.134` | `+0.128` | **`-0.081`** ($9.3 \times 10^{-5}$) | **`0.2238`** | `0.1312` | `0.1689` |
| `SBP` mmHg (`WTMEC2YR`, 5,804) | `+0.674` | `-0.034` | **`-0.706`** ($1.1 \times 10^{-3}$) | **`0.2454`** | `0.2303`* | `0.2305`* |

*\*SBP comparator models excluded the `on_bp_meds` covariate included in the Stage 1 residual model (`0.2314` for `Z_OMRI` under identical covariates).*

Hip $\times$ Sex interactions were nonsignificant across all metabolic traits ($p = 0.058\text{–}0.247$), and hip nonlinearity was nonsignificant for HDL, HOMA-IR, and TG ($p \ge 0.219$), with mild attenuation at high hip residuals for $\ln(\text{HbA1c})$ ($p_{\text{quad}} = 0.024$).

### 2.3 Composite Score (`OMRI`) Weight Stability & Clinical Risk Stratification
Averaging standardized effects across the 5 traits yielded the unit composite vector **`(0.850, +0.440, -0.290)`** on $(z_{\epsilon_W}, z_{\epsilon_{WC|W}}, z_{\epsilon_{HC|W}})$, showing **`0.9959` cosine similarity** with independent Non-Waist MetS logistic regression weights (`0.814, +0.445, -0.373`). In 2021–2023, prevalence rose sharply across `OMRI-Anthro` tiers (`Low <25` $\to$ `High ≥75`):
- **`HOMA-IR ≥ 2.5`:** `11.65% → 39.49% → 61.50% → 81.78%`
- **`Non-Waist MetS (≥2/4)`:** `22.20% → 43.28% → 64.26% → 65.13%`
- **`Dyslipidemia`:** `22.85% → 44.40% → 58.66% → 66.60%`
- **`Dysglycemia`:** `17.60% → 30.26% → 41.32% → 49.45%`
- **`Hypertension`:** `30.12% → 41.43% → 57.06% → 61.48%`

### 2.4 External Validation (NHANES 2017–2020, $n = 8,338$) & Normal-BMI Subgroup
When frozen 2021–2023 parameters were applied without refitting to NHANES 2017–2020:
- **External Discrimination (`AgeSex + OMRI` vs `BMI` / `WHtR`):** `AgeSex + OMRI` achieved the highest AUC across all 7 clinical endpoints (`HOMA-IR ≥ 2.5`: `0.826 vs 0.814 / 0.822`; `Non-Waist MetS`: `0.811 vs 0.797 / 0.803`; `Full MetS`: `0.861 vs 0.843 / 0.852`; `Diabetes`: `0.815 vs 0.794 / 0.806`; `Dysglycemia`: `0.797 vs 0.788 / 0.794`; `Dyslipidemia`: `0.720 vs 0.706 / 0.717`; `Hypertension`: `0.797 vs 0.792 / 0.795`), with statistically significant positive continuous NRI over both `BMI` (`+0.174 to +0.519`, all $p \le 0.0012$) and `WHtR` (`+0.170 to +0.434`, all $p \le 0.0094$).
- **Pure `OMRI-Anthro` vs. Unadjusted Indices:** Because `OMRI-Anthro` removes Age and Sex confounding, pure `OMRI-Anthro` (without Age/Sex) outperformed all raw indices on `HOMA-IR ≥ 2.5` (`0.818` in 2021–2023; `0.814` in 2017–2020), whereas unadjusted `WHtR`/`WHR` retained higher unadjusted AUC on strongly age-driven conditions (`Hypertension`, `Dysglycemia`) by implicitly proxying chronological age. Using `OMRI-Clinical` (which restores Age and Sex alongside $Z_{\text{OMRI}}$) resolved this and yielded frozen external AUCs of `0.807` (`Non-Waist MetS`), `0.846` (`Full MetS`), and `0.806` (`Diabetes`).
- **Normal-BMI Subgroup (`18.5 ≤ BMI < 25 kg/m²`):** Within normal-BMI adults—where BMI failed (`HOMA-IR ≥ 2.5` AUC `0.494` in 2021–2023)—pure `OMRI-Anthro` achieved `AUC = 0.726` (`0.687` externally in 2017–2020), and 1 SD higher `Z_OMRI` (Age×Sex-adjusted) conferred **OR = 4.03** (`Q1 2.9% → Q4 29.6%`) for `HOMA-IR ≥ 2.5`, **OR = 4.08** (`16.6% → 45.7%`) for `Non-Waist MetS`, and **OR = 3.16** (`18.0% → 49.7%`) for `Dyslipidemia` in 2021–2023, replicating externally in 2017–2020 (`OR = 3.44`, `3.39`, and `2.51`, respectively; all $p \le 0.0006$).

---

## 3. Key Limitations to State in the Manuscript
1. **Cross-sectional design:** Both NHANES 2021–2023 and 2017–2020 are cross-sectional; longitudinal incident cardiovascular events and mortality require prospective follow-up.
2. **Population reference:** Allometric reference curves were calibrated to U.S. non-institutionalized adults (`RIDAGEYR` top-coded at 80) and should undergo regional recalibration before clinical deployment in East Asian, South Asian, or Middle Eastern cohorts.
3. **Pregnancy ascertainment:** Excluded positively identified pregnancies (`RIDEXPRG = 1`); missing pregnancy status outside ages 20–44 could not confirm non-pregnancy.
4. **Insulin resistance surrogate:** `HOMA-IR` is a fasting surrogate rather than a hyperinsulinemic-euglycemic clamp measurement.
