<p align="center"><img src="assets/icon-192.png" alt="OMRI icon" width="128" height="128" /></p>

# OMRI — Obesity–Metabolic Risk Composite Index

[![Live calculator](https://img.shields.io/badge/live-omri--five.vercel.app-1a5c8a)](https://omri-five.vercel.app)
![Python](https://img.shields.io/badge/python-3.9%2B-1a5c8a)
![Dependencies](https://img.shields.io/badge/calculator%20deps-none-157347)

A clinical calculator and reproducible NHANES analysis pipeline for the **Obesity–Metabolic Risk Composite Index (OMRI)**.
OMRI was derived in **NHANES August 2021–August 2023** (*n* = 5,898 adults) and externally validated in
**NHANES 2017–March 2020** (*n* = 8,338 adults).

**Live calculator:** <https://omri-five.vercel.app>. It runs entirely in the browser, and no data is sent anywhere.

> Research tool only. OMRI is not a diagnostic device and should be read alongside clinical judgement.

---

## Why OMRI

BMI, waist-to-height ratio and waist circumference are highly collinear (Spearman *r* = 0.82–0.93), so they mostly measure the same thing: overall size.
OMRI splits body shape into three **near-orthogonal, age- and sex-standardized allometric residuals** (pairwise *r* ≤ 0.02):

| Component | What it captures | Direction |
|---|---|---|
| `z_eps_W`: weight-for-height | Body mass relative to age- and sex-matched peers of the same height | ↑ risk |
| `z_eps_WC_W`: waist-for-weight & height | Central (abdominal) adiposity beyond what weight and height predict | ↑ risk |
| `z_eps_HC_W`: hip-for-weight & height | Gluteofemoral size beyond what weight and height predict | **Protective** |

A higher hip residual was protective across HOMA-IR, HbA1c, HDL, triglycerides and systolic BP, with the same sign in 100% of 500 PSU bootstrap replicates.

### Outputs

- **OMRI-Anthro (0–100)**: `100 · Φ(Z_OMRI)`. A peer-relative score where 50 is the US adult mean for the same age and sex. Tiers: Low < 25 ≤ Moderate < 50 ≤ Elevated < 75 ≤ High.
- **OMRI-Clinical (%)**: the predicted probability of **non-waist metabolic-syndrome clustering** (≥ 2 of: raised BP, raised glucose, raised triglycerides, low HDL), from age, sex and `Z_OMRI`.

`Z_OMRI = (0.850·z_eps_W + 0.440·z_eps_WC_W − 0.290·z_eps_HC_W − μ) / σ`. The weights average the standardized associations with five cardiometabolic traits, and they agree closely with the non-waist MetS log-odds weights (cosine similarity 0.996).

### Headline results (external validation, NHANES 2017–2020)

- `Age + Sex + OMRI` had the highest AUC on all 7 endpoints compared with BMI and WHtR. Examples: HOMA-IR ≥ 2.5 was 0.826 vs 0.814 / 0.822, and full MetS was 0.861 vs 0.843 / 0.852.
- In **normal-BMI adults** (18.5–24.9 kg/m²), BMI could not discriminate insulin resistance (AUC 0.494). OMRI-Anthro reached AUC 0.726 in the derivation data and 0.687 externally.

See [`MANUSCRIPT_METHODS_AND_RESULTS.md`](MANUSCRIPT_METHODS_AND_RESULTS.md) for the full methods, tables and limitations.

---

## Repository contents

| Path | Purpose |
|---|---|
| `index.html`, `assets/` | Static web calculator (no build step). `assets/omri.js` is the calculation engine, and it also loads in Node. |
| `omri_calculator.py` | Python calculator and CLI that uses only the standard library. |
| `omri_frozen_spec.json` | Frozen parameters: spline polynomials, allometric equations, standardization, composite weights and the clinical logit. |
| `tests/test_omri.py` | Checks that the Python constants match the JSON spec and the JS engine matches Python, plus input-validation tests. |
| `nhanes_2021_2023_feasibility_audit.py` | Phase 1: downloads the core 2021–2023 CDC XPT files and runs the cohort-flow and missingness audit. |
| `phase2_survey_allometric_analysis.py` | Phase 2: survey-weighted allometric models, age-spline and interaction tests, and the 500-PSU bootstrap. |
| `phase3_clinical_and_composite.py` | Phase 3: clinical endpoints, OMRI derivation, the normal-BMI analysis and external validation on 2017–2020. |
| `MANUSCRIPT_METHODS_AND_RESULTS.md` | Draft Methods, Results and Limitations. |

---

## Usage

### Web

Open `index.html` directly, or serve the folder:

```bash
python3 -m http.server 8000
```

Results update as you type. You can share a case by its URL (`?age=45&sex=M&wt=72&ht=174&wc=97&hc=94`), copy a text summary, or print the page or save it as a PDF. The page also has a dark mode.

### Python CLI

```bash
python3 omri_calculator.py --age 45 --sex M --weight 72 --height 174 --waist 97 --hip 94
```

```bash
python3 omri_calculator.py --age 45 --sex M --weight 72 --height 174 --waist 97 --hip 94 --json
```

The first command prints `OMRI_Anthro_0_100: 47.0664`, `OMRI_Clinical_0_100: 54.7682` and `OMRI_Tier: Moderate (25-50)`. It also prints the component z-scores, the expected weight, waist and hip, and the BMI, WHtR, WHR, ABSI and Hip Index values. Add `--json` for machine-readable output.

### Python library

```python
from omri_calculator import compute_omri

r = compute_omri(age=45, sex="M", weight_kg=72, height_cm=174, waist_cm=97, hip_cm=94)
print(r["OMRI_Anthro_0_100"], r["OMRI_Clinical_0_100"], r["OMRI_Tier"])
```

`sex` accepts `"M"`/`"F"`, `"male"`/`"female"`, or the NHANES `RIAGENDR` codes `1`/`2`.

### Input conventions

- Weight is in kg, and height, waist and hip are in cm. Measure as in the NHANES anthropometry protocol: waist just above the iliac crest, hip at the maximum extension of the buttocks.
- Adults aged ≥ 18 only. Ages above 80 are scored as 80, because NHANES top-codes `RIDAGEYR` at 80.

---

## Tests

```bash
python3 -m unittest discover -s tests -v
```

The browser-parity test runs when `node` is on `PATH`, and is skipped otherwise.

---

## Reproducing the analysis

The calculator needs nothing beyond the Python standard library. The analysis scripts need:

```bash
pip install numpy pandas scipy patsy pyreadstat
```

Run the scripts from the repository root, in order:

```bash
python3 nhanes_2021_2023_feasibility_audit.py
```

```bash
python3 phase2_survey_allometric_analysis.py
```

```bash
python3 phase3_clinical_and_composite.py
```

The Phase 1 script downloads only the core 2021–2023 files (`BMX_L`, `DEMO_L`, `GHB_L`, `GLU_L`, `INS_L`, `HDL_L`, `TRIGLY_L`). Phase 3 needs two sets of files you place yourself, all from the [CDC NHANES site](https://wwwn.cdc.gov/nchs/nhanes/):

- `BPXO_L.xpt`, `BPQ_L.xpt` and `DIQ_L.xpt` in `NHANES_2021_2023_feasibility/xpt/`
- the 2017–March 2020 pre-pandemic files (`P_BMX`, `P_DEMO`, `P_GHB`, `P_GLU`, `P_INS`, `P_HDL`, `P_TRIGLY`, `P_BPXO`, `P_BPQ`, `P_DIQ`) in `NHANES_2017_2020_ext/xpt/`

Phase 3 writes its frozen coefficients to `NHANES_2021_2023_phase3/stage3_frozen_omri_parameters.csv`. `omri_frozen_spec.json` holds the same values, plus the piecewise-polynomial form of the patsy `cr()` age spline and the clinical logit used by the calculators. Data folders and `.xpt` files are git-ignored.

---

## Limitations

These come from [`MANUSCRIPT_METHODS_AND_RESULTS.md`](MANUSCRIPT_METHODS_AND_RESULTS.md):

- The design is cross-sectional, so OMRI estimates current trait clustering, not incident events.
- It is calibrated to US non-institutionalized adults and needs recalibration before use in other populations.
- Pregnancy exclusion relied on positively identified pregnancies.
- HOMA-IR is a fasting surrogate for insulin resistance, not a clamp measurement.

---

## Author

Created by **Dr. Raouf Roshdy**.
