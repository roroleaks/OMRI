<p align="center"><img src="assets/icon-192.png" alt="OMRI icon" width="128" height="128" /></p>

# OMRI — Obesity–Metabolic Risk Composite Index

[![Live calculator](https://img.shields.io/badge/live-omri--five.vercel.app-1a5c8a)](https://omri-five.vercel.app)
![Python](https://img.shields.io/badge/python-3.9%2B-1a5c8a)
![Dependencies](https://img.shields.io/badge/calculator%20deps-none-157347)

A clinical calculator and reproducible NHANES analysis pipeline for the **Obesity–Metabolic Risk Composite Index (OMRI)**.
OMRI was derived in **NHANES August 2021–August 2023** (*n* = 5,898 adults) and temporally validated in an earlier
NHANES cycle, **2017–March 2020** (*n* = 8,338 adults). Both cohorts come from the same US survey programme.
Validation in an independent population (other countries, health systems or ethnic compositions) has not been done yet.

**Live calculator:** <https://omri-five.vercel.app>. It runs entirely in the browser, and no data is sent anywhere.

> Research tool only. OMRI is not a diagnostic device and should be read alongside clinical judgement.

---

## Why OMRI

BMI, waist-to-height ratio and waist circumference are highly collinear (Spearman *r* = 0.82–0.93), so they mostly measure the same thing: overall size.
OMRI splits body shape into three **near-orthogonal, age- and sex-standardized conditional anthropometric dimensions**. These are sequential allometric residuals with low pairwise linear correlation (|*r*| ≤ 0.02). Two of the three correlations are zero in the derivation sample by construction of the sequential regressions. Low linear correlation is not statistical or biological independence: the absolute residuals still correlate at about 0.06–0.12.

| Component | What it captures | Direction |
|---|---|---|
| `z_eps_W`: weight-for-height | Body mass relative to age- and sex-matched peers of the same height | ↑ risk |
| `z_eps_WC_W`: waist-for-weight & height | Central (abdominal) adiposity beyond what weight and height predict | ↑ risk |
| `z_eps_HC_W`: hip-for-weight & height | Gluteofemoral size beyond what weight and height predict | ↓ (inverse association) |

A higher hip residual was inversely associated with HOMA-IR, HbA1c, triglycerides and systolic BP, and positively associated with HDL. The sign was the same in 100% of 500 PSU bootstrap replicates. These are cross-sectional associations, not evidence that larger hips protect.

### Outputs

- **OMRI-Anthro (0–100)**: `100 · Φ(Z_OMRI)`. An **outcome-informed anthropometric composite**: its inputs are anthropometric only, but its weights were chosen using metabolic outcomes in the derivation cohort.
  - It is a percentile-like score relative to the 2021–2023 US adult reference distribution, with 50 at the reference mean. Because `Z_OMRI` is close to normal, the bands < 25, 25–50, 50–75 and ≥ 75 hold 26 %, 24 %, 24 % and 26 % of the weighted reference population.
  - These bands are **descriptive reference quarters, not clinically established thresholds**.
- **OMRI-Clinical (%)**: the predicted probability of **non-waist metabolic-syndrome clustering** (≥ 2 of: raised BP, raised glucose, raised triglycerides, low HDL), from age, sex and `Z_OMRI`. It is a cross-sectional probability that the traits are present **now**. It is **not** a prediction of future diabetes, cardiovascular disease or mortality. In temporal validation its percentages ran about 3 points low on average (audit §12).

`Z_OMRI = (0.850·z_eps_W + 0.440·z_eps_WC_W − 0.290·z_eps_HC_W − μ) / σ`.
- **Where the weights come from:** they average the standardized associations with five cardiometabolic traits (HOMA-IR, HbA1c, triglycerides, HDL, SBP) in 2021–2023. They agree closely with the non-waist MetS log-odds weights estimated in the same cohort (cosine similarity 0.996).
- **Age range:** the age terms cover **18–80 years**. NHANES records everyone aged 80 or over as 80, so the calculators evaluate ages above 80 at 80. These are about 4 % of the weighted cohort, and estimates for the oldest adults are the least certain.

### Headline results (temporal validation in an earlier NHANES cycle, 2017–2020)

These are the audited results. Every model was fitted in 2021–2023 and applied to 2017–2020 without refitting. See [`audit/AUDIT_REPORT.md`](audit/AUDIT_REPORT.md), §6 and §11. CIs come from a Rao-Wu PSU bootstrap with B = 500.

- **OMRI-Clinical:** AUC 0.807 (95 % CI 0.787–0.826). It under-predicts: observed 51.2 % vs predicted 48.0 %, observed/expected 1.067 (1.023–1.112), calibration slope 0.92 (0.82–1.02), and O/E 1.17 (1.06–1.30) at ages 18–39. The BMI, WHtR and age/sex-only models under-predict non-waist metabolic syndrome by a similar amount, which points to a difference between the two survey cycles. Calibration is close to ideal for the other five endpoints. A recalibrated version has been evaluated but **not adopted**; that is an open author decision.
- **Against BMI:** `Age + Sex + OMRI` scored a higher AUC than `Age + Sex + BMI` on all 7 endpoints, by 0.005 to 0.019. After multiplicity adjustment, with p-values referred to t on the survey's 25 design degrees of freedom, the difference is significant only for full metabolic syndrome and diabetes (audit D12).
- **Against WHtR:** gains over `Age + Sex + WHtR` are small (≤ 0.008) and none is significant after adjustment.
- **OMRI-Anthro alone vs WHtR alone:** WHtR had the higher AUC on 6 of 7 endpoints in both cycles (all six significant in 2017–2020, by 0.022–0.067). The exception is insulin resistance (HOMA-IR ≥ 2.5: 0.814 vs 0.809, not significant). OMRI-Anthro is not a better stand-alone screen than WHtR.
- **Normal-BMI adults (18.5–24.9 kg/m²):** OMRI-Anthro discriminated insulin resistance with AUC 0.726 in 2021–2023 (WHtR 0.597, BMI 0.494), but in 2017–2020 the AUCs were 0.687, 0.669 and 0.641 and the differences were not significant. For non-waist metabolic syndrome, dysglycemia and dyslipidemia, WHtR beat OMRI-Anthro in both cycles.
- **Continuous NRI/IDI** are reported in the manuscript as secondary measures only: they show large "gains" over WHtR alongside AUC differences ≤ 0.008, which is the known inflation of category-free NRI.

**Internal validation (2021–2023, PSU-grouped, fully nested).** Every OMRI parameter was re-estimated in each training fold and applied to held-out PSUs (audit §10):

- Age + Sex + OMRI AUCs were 0.733–0.857, within 0.003–0.010 of the apparent values. BMI and WHtR models lost a similar amount.
- Deriving the composite weights on the full sample inflated AUCs by ≤ 0.0007.
- The normal-BMI insulin-resistance AUC stayed at 0.726.

[`MANUSCRIPT_METHODS_AND_RESULTS.md`](MANUSCRIPT_METHODS_AND_RESULTS.md) is the full manuscript draft (abstract to references), reconciled with the audited v1.2 outputs. [`OMRI_FINAL_MANUSCRIPT_RECONCILIATION.md`](OMRI_FINAL_MANUSCRIPT_RECONCILIATION.md) traces every number to its source file, lists what changed and why, and lists the author decisions still open.

---

## Repository contents

| Path | Purpose |
|---|---|
| `index.html`, `assets/` | Static web calculator (no build step). `assets/omri.js` is the calculation engine, and it also loads in Node. |
| `omri_calculator.py` | Python calculator and CLI that uses only the standard library. |
| `omri_frozen_spec.json` | Frozen parameters: spline polynomials, allometric equations, standardization, composite weights and the clinical logit. |
| `omri_cv.py` | PSU-grouped, stratum-aware cross-validation folds, with no PSU shared between training and test (standard library only). |
| `tests/` | Checks that the Python constants match the JSON spec, that the JS engine matches Python, and that both reproduce the analysis pipeline on 245 reference cases, and that both refuse 63 invalid inputs with the same error codes (fixture in `tests/fixtures/`). Also has frozen-parameter regression tests, PSU-grouping tests for the folds, leakage tests for the nested cross-validation, tests that the temporal validation never refits a model on 2017–2020 data, and survey-design tests (SAS-zero guard, design df, bootstrap vs Taylor variance). |
| `requirements-analysis.txt`, `requirements-analysis.lock.txt` | Pinned analysis packages, and the exact environment (all transitive packages) of the audit's clean-room reproduction. |
| `download_nhanes.py` | Downloads the 20 NHANES files the pipeline needs, plus 4 used only by the data-quality audit (fasting time, reproductive health), and verifies their checksums. |
| `nhanes_2021_2023_feasibility_audit.py` | Phase 1: runs the cohort-flow and missingness audit. |
| `phase2_survey_allometric_analysis.py` | Phase 2: survey-weighted allometric models, age-spline and interaction tests, and the PSU bootstrap (500 replicates). |
| `phase3_clinical_and_composite.py` | Phase 3: clinical endpoints, OMRI derivation, the normal-BMI analysis, temporal validation on 2017–2020, and the fully nested PSU-grouped internal validation. |
| `MANUSCRIPT_METHODS_AND_RESULTS.md` | Draft Methods, Results and Limitations, with the wording and corrected results from audit Parts 5 and 6 (each change is logged in `audit/AUDIT_REPORT.md` §13–14). |
| `OMRI_INDEPENDENT_AUDIT_REPORT.md`, `OMRI_REPAIR_CHANGELOG.md`, `OMRI_VALIDATION_RESULTS.md`, `OMRI_REPRODUCIBILITY_GUIDE.md` | Audit deliverables: findings with severity and code location, every modification, all validation results (generated from the outputs), and exact reproduction steps. |
| `audit/` | The December 2026 statistical audit: report, validation script, and the preserved original, repaired (Part 1), internal-validation (Part 2), temporal-validation (Part 3), calibration (Part 4), interpretation (Part 5) and data-quality (Part 6) outputs. `audit/part6_data_quality.py` reruns the data-quality and survey-design checks, and `audit/make_calculator_reference_cases.py` regenerates the calculator reference cases (Part 7). `audit/compare_outputs.py` and `audit/part8_verify_spec.py` check a fresh run against the preserved outputs and the specification (Part 8). `audit/check_against_preserved.py` compares each output with its most recent preserved copy, and `audit/make_validation_results.py` writes `OMRI_VALIDATION_RESULTS.md` (Part 9). |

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

The first command prints `OMRI_Anthro_0_100: 47.0664`, `OMRI_Clinical_0_100: 54.1615` and `OMRI_Tier: Second quarter (25-50)`. It also prints the component z-scores, the expected weight, waist and hip, the BMI, WHtR, WHR, ABSI and Hip Index values, the age actually evaluated (`age_evaluated`) and any `warnings`. Add `--json` for machine-readable output. Invalid input prints an error and exits with status 2, without a score.

### Python library

```python
from omri_calculator import compute_omri

r = compute_omri(age=45, sex="M", weight_kg=72, height_cm=174, waist_cm=97, hip_cm=94)
print(r["OMRI_Anthro_0_100"], r["OMRI_Clinical_0_100"], r["OMRI_Tier"])
```

`sex` accepts `"M"`/`"F"`, `"male"`/`"female"`, or the NHANES `RIAGENDR` codes `1`/`2`.

### Input conventions

- Weight is in kg, and height, waist and hip are in cm. Measure as in the NHANES anthropometry protocol: waist just above the iliac crest, hip at the maximum extension of the buttocks.
- Adults aged ≥ 18 only. Ages above 80 are scored as 80, because NHANES top-codes `RIDAGEYR` at 80, and the result carries the warning `age_above_80`.
- **No score is returned for invalid input.** Missing, empty, non-numeric, non-finite, zero or negative values, an unrecognised sex, and values outside these hard limits raise `OMRIInputError` (a `ValueError`) with a machine-readable `code`: age 18–120 y, weight 20–350 kg, height 100–250 cm, waist 40–250 cm, hip 50–250 cm, BMI 10–100, WHtR 0.25–1.5, WHR 0.5–2.0. The JavaScript engine uses the same limits and codes.
- Values inside the hard limits but outside the range observed in the 2021–2023 derivation cohort are scored with the warning `outside_derivation_range:<field>` (extrapolation). A component beyond ±4 SD adds `component_beyond_4sd`.

---

## Tests

```bash
python3 -m unittest discover -s tests -v
```

`tests/test_calculator_reference.py` checks both calculators against 308 reference cases in `tests/fixtures/calculator_reference_cases.json`. The 245 valid cases cover normal BMI, under-weight, over-weight and obesity classes 1–3, both sexes, ages across the spline knots and above 80, and extreme but possible bodies, with expected values from the pipeline's fitted models. The 63 invalid cases each have an expected error code. The tests also pin the frozen parameters by hash and by snapshot values with tolerances. The fixture is regenerated with `audit/make_calculator_reference_cases.py`, which needs the NHANES data. The browser-parity tests run when `node` is on `PATH`, and are skipped otherwise. The nested-CV and frozen-validation tests need the analysis dependencies (`requirements-analysis.txt`) and are skipped otherwise. None of the tests needs NHANES data.

> **Calculator v1.2 (December 2026):** both calculators now refuse invalid or impossible input instead of scoring it, and they return warnings for ages above 80 and for values outside the derivation range. The JavaScript `erf` now matches Python's, so the two agree to about 1e-12 points. No score for valid input changed. See audit defects D13–D15.
>
> **Calculator v1.1 (December 2026):** OMRI-Clinical is now evaluated on the age basis its logistic model was fitted on. Version 1.0 used the allometry basis instead, so its OMRI-Clinical values could differ from the fitted model by up to 3.8 points. OMRI-Anthro and Z-OMRI did not change. See audit defect D1.

---

## Reproducing the analysis

The calculator needs nothing beyond the Python standard library. The analysis scripts need the pinned packages:

```bash
pip install -r requirements-analysis.txt
```

Download the NHANES files. All 24 are checked against the audit checksums:

```bash
python3 download_nhanes.py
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

Phase 3 also regenerates the calculator specification from the data and compares it with the committed `omri_frozen_spec.json`. It writes the result to `NHANES_2021_2023_phase3/omri_frozen_spec_generated.json` and `spec_regeneration_check.csv`. It also writes the transported-validation and calibration tables, the strict frozen-model temporal-validation tables (`stage3_frozen_validation_*.csv`, plus `figures/calibration_frozen_models_2017_2020.png`), and the nested internal-validation tables (`nested_cv_*.csv`). A full run takes about 2¾ minutes. Data folders and `.xpt` files are git-ignored.

To rerun the data-quality and survey-design checks (SAS decoding, weights, fasting eligibility, pregnancy status, design df, bootstrap):

```bash
python3 audit/part6_data_quality.py
```

To re-check the calculators against the pipeline on every participant:

```bash
python3 audit/omri_audit_validation.py --code-dir . --out audit_rerun --boot 1000
```

`--boot 1000` matches the preserved results in `audit/validation_results/after_fix/`; the default (500) gives slightly different CIs.

To check a fresh run against the preserved outputs and the committed specification (standard library only):

```bash
python3 audit/check_against_preserved.py
```

```bash
python3 audit/part8_verify_spec.py --generated NHANES_2021_2023_phase3/omri_frozen_spec_generated.json
```

Each preserved folder holds the files as they stood after that audit part, and later parts changed some of them, so the check compares each file with its most recent preserved copy (expected: 56 of 56 identical). `audit/compare_outputs.py REFERENCE CANDIDATE` compares any two folders. The full procedure is in `OMRI_REPRODUCIBILITY_GUIDE.md`. For a bit-for-bit re-run use the exact package set of the audit's clean-room reproduction: `pip install -r requirements-analysis.lock.txt` (Python 3.13). The scripts read and write folders relative to the current directory, so run every command from the repository root.

---

## Limitations

These come from [`MANUSCRIPT_METHODS_AND_RESULTS.md`](MANUSCRIPT_METHODS_AND_RESULTS.md):

- The design is cross-sectional, so OMRI estimates current trait clustering, not incident events.
- It is calibrated to US non-institutionalized adults and needs recalibration before use in other populations.
- Pregnancy exclusion relied on positively identified pregnancies.
- HOMA-IR is a fasting surrogate for insulin resistance, not a clamp measurement.
- The validation is temporal, within the same US survey programme; validation in independent populations is still needed. OMRI-Clinical under-predicts in 2017–2020, most in adults under 40.
- Used alone, OMRI-Anthro is outperformed by WHtR on most endpoints.
- The blood-pressure and cholesterol-medication questions were routed differently in the two cycles. Medication sensitivity analyses changed no main conclusion, but individual-level equivalence of the two cholesterol-medication items cannot be verified.
- The triglyceride assay changed between cycles. With the official NCHS bridging equation, OMRI-Clinical's under-prediction in 2017–2020 is larger (O/E 1.097 vs 1.067). Cross-cycle comparability of HDL cholesterol and insulin is not verifiable from CDC/NCHS documentation.
- Confidence intervals are design-based *t* intervals with 15 (2021–2023) or 25 (2017–2020) design degrees of freedom.
- Methodological concerns raised by the audit are listed in [`audit/AUDIT_REPORT.md`](audit/AUDIT_REPORT.md), §5.

---

## Author

Created by **Dr. Raouf Roshdy**.
