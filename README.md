# OMRI — Obesity–Metabolic Risk Composite Index

Standalone clinical calculator and reproducible NHANES analysis pipeline for the **Obesity–Metabolic Risk Composite Index (OMRI)**, derived from **NHANES August 2021–August 2023** ($n = 5,898$ adults) and externally validated on **NHANES 2017–March 2020** ($n = 8,338$ adults).

## Overview

Traditional anthropometric indices (`BMI`, `WHtR`, `WC`) exhibit high collinearity ($r_s = 0.88\text{–}0.93$). OMRI decomposes body size and fat distribution into three orthogonal, age- and sex-standardized allometric residuals:

1. **Weight-for-Height (`z_eps_W`):** General body mass relative to age- and sex-matched peers.
2. **Waist-for-Weight & Height (`z_eps_WC_W`):** Disproportionate central/abdominal adiposity independent of total weight.
3. **Hip-for-Weight & Height (`z_eps_HC_W`):** Gluteofemoral circumference relative to weight and height (consistently protective across insulin resistance, HbA1c, HDL, triglycerides, and blood pressure).

From these residuals, OMRI produces two paired `0–100` outputs:
- **`OMRI-Anthro (0–100)`**: Peer-relative anthropometric excess risk (`50` = US adult reference mean).
- **`OMRI-Clinical (0–100%)`**: Absolute predicted probability (%) of metabolic syndrome clustering ($\ge 2$ non-waist traits) combining age, sex, and `Z_OMRI`.

## Repository Contents

- `index.html` — Zero-dependency standalone clinical web calculator.
- `omri_calculator.py` — Zero-dependency Python (`math` stdlib only) calculator & CLI.
- `omri_frozen_spec.json` — Frozen NHANES 2021–2023 allometric, spline, standardization, and logistic parameters.
- `nhanes_2021_2023_feasibility_audit.py` — Phase 1 CDC NHANES 2021–2023 feasibility audit script.
- `phase2_survey_allometric_analysis.py` — Phase 2 survey-weighted allometric, spline, and 500-PSU bootstrap pipeline.
- `phase3_clinical_and_composite.py` — Phase 3 clinical endpoint, normal-BMI (MUNW), composite derivation, and 2017–2020 external validation pipeline.
- `MANUSCRIPT_METHODS_AND_RESULTS.md` — Draft Methods, Results tables, and Limitations.

## CLI Usage

```bash
python omri_calculator.py --age 45 --sex M --weight 72 --height 174 --waist 97 --hip 94
```
