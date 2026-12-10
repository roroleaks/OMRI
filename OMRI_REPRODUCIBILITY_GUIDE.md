# OMRI — Reproducibility Guide

This guide reproduces every analysis, the frozen specification and every validation result from public inputs. Each command below was run during the audit's clean-room reproduction: the repository files were copied into an empty folder, a fresh virtual environment was created, and the 24 NHANES files were downloaded again from CDC. The outputs reproduced byte for byte (`audit/AUDIT_REPORT.md` §16.3).

**Run every command from the repository root.** The scripts read and write folders relative to the current directory.

---

## 0. What needs what

| Task | Needs NHANES data | Needs analysis packages | Needs Node.js |
|---|---|---|---|
| Use the calculators (`omri_calculator.py`, `index.html`) | No | No (standard library) | No |
| Run the automated tests | No | 12 of 53 tests | 8 browser-engine tests |
| Check the frozen spec's internal consistency | No | No | No |
| Run the analysis pipeline, regenerate the spec, reproduce validation results | **Yes** (24 CDC files) | Yes | No |

---

## 1. Install dependencies

**Requirements:**
- Python **3.13** (the audit used 3.13.18; 3.9+ is enough for the calculator).
- About 300 MB of disk for the data and outputs.
- Node.js 18+ (optional), for the browser-engine tests.

Create an environment:

```bash
python3 -m venv .venv
```

```bash
source .venv/bin/activate
```

For a **bit-for-bit** reproduction, install the exact package set of the audit's clean room:

```bash
pip install -r requirements-analysis.lock.txt
```

Or install only the direct dependencies (numpy, pandas, scipy, patsy, pyreadstat, matplotlib). Results should then agree to numerical precision, but byte identity is not guaranteed:

```bash
pip install -r requirements-analysis.txt
```

**Locked versions:** numpy 2.5.5, pandas 3.1.2, scipy 1.18.1, patsy 1.0.3, pyreadstat 1.3.8, matplotlib 3.11.2, plus the 10 transitive packages listed in the lock file.

---

## 2. Obtain the NHANES files

```bash
python3 download_nhanes.py
```

This downloads 24 public SAS XPORT files from `https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{2021,2017}/DataFiles/` and checks each one against `audit/nhanes_xpt_sha256.txt`.

| Folder | Cycle | Files |
|---|---|---|
| `NHANES_2021_2023_feasibility/xpt/` | August 2021–August 2023 (derivation) | BMX_L, DEMO_L, GHB_L, GLU_L, INS_L, HDL_L, TRIGLY_L, BPXO_L, BPQ_L, DIQ_L, FASTQX_L*, RHQ_L* |
| `NHANES_2017_2020_ext/xpt/` | 2017–March 2020 pre-pandemic (temporal validation) | P_BMX, P_DEMO, P_GHB, P_GLU, P_INS, P_HDL, P_TRIGLY, P_BPXO, P_BPQ, P_DIQ, P_FASTQX*, P_RHQ* |

\* Used only by the data-quality audit (step 5), not by the pipeline.

**Expected:** all 24 checksums match. A mismatch is reported but is not fatal: CDC occasionally re-releases a file, and results may then differ slightly from the preserved outputs. The data folders are git-ignored; no data is committed.

---

## 3. Prepare the datasets

There is no separate preparation step, and no manual editing of any file. Each phase script builds its cohort directly from the XPT files:

- **Reading:** `pyreadstat` with latin1 encoding, which preserves genuine SAS zero weights.
- **Merging:** files are merged on `SEQN` with one-to-one validation.
- **Exclusions:** adults (≥ 18 years) are kept, and those identified as pregnant (`RIDEXPRG = 1`) are excluded.
- **Weights:** a positive weight is required for each analysis (`WTMEC2YR`/`WTMECPRP`; `WTPH2YR`, or `WTMECPRP` in 2017–2020; `WTSAF2YR`/`WTSAFPRP`).
- **Endpoints:** derived in `phase3_clinical_and_composite.py::load_nhanes_cycle`, with the same code for both cycles.

---

## 4. Run each analysis phase

Run in order. A full run takes about **2 min 45 s**; most of that is Phase 3.

**Phase 1:** 2021–2023 cohort flow and eligibility counts. Writes to `NHANES_2021_2023_feasibility/`.

```bash
python3 nhanes_2021_2023_feasibility_audit.py
```

**Phase 2:** survey-weighted allometric residual models, metabolic associations and the PSU bootstrap (B = 500). Writes to `NHANES_2021_2023_phase2/`.

```bash
python3 phase2_survey_allometric_analysis.py
```

**Phase 3:** both cycles. Writes to `NHANES_2021_2023_phase3/`. It runs:
- composite derivation;
- Stage 1 PSU-grouped CV;
- the Stage 2 normal-BMI subgroup;
- Stage 3 frozen temporal validation;
- OMRI-Clinical calibration and the recalibration *proposal*;
- interpretation checks;
- fully nested PSU-grouped internal validation (5 folds plus 20 repeat seeds);
- frozen-spec regeneration.

```bash
python3 phase3_clinical_and_composite.py
```

**Key Phase 3 outputs:**

| File | Content |
|---|---|
| `nested_cv_*.csv` | Internal validation (apparent, frozen-Z out-of-fold logit, fully nested), differences, calibration, fold parameters, repeat seeds |
| `stage3_frozen_validation_*.csv`, `figures/calibration_frozen_models_2017_2020.png` | Strict frozen-model temporal validation: AUC, calibration, Brier, thresholds, NRI/IDI, coefficients |
| `stage3_external_transported_auc_differences.csv` | Paired AUC differences, *t*₂₅ and Holm |
| `omri_clinical_calibration_*.csv`, `omri_clinical_recalibration_*.{csv,json}` | OMRI-Clinical calibration audit and the separately versioned proposal (not applied) |
| `omri_frozen_spec_generated.json`, `spec_regeneration_check.csv` | Spec regenerated from data and compared with the committed spec |
| `stage1_cv_fold_assignment.csv` | PSU-to-fold assignment (proof of grouping) |

Participant-level files (`*_with_omri.csv`, `anthropometric_cohort.csv`, `phase2_clean_cohort.csv`) are written but never committed.

---

## 5. Data-quality and survey-design audit

Checks SAS decoding, weights, fasting eligibility, pregnancy status, design df and the bootstrap properties. Writes to `audit/part6_outputs/`; pass a folder as the first argument to write elsewhere.

```bash
python3 audit/part6_data_quality.py
```

### 5a. Manuscript reconciliation analyses

These produce the manuscript's pure-score paired AUC comparisons (Table 7, Table 10), the OMRI-Clinical cross-endpoint AUCs and the cohort characteristics (Table 2). They need the Phase 3 outputs, run from the repository root in about 15 s, and write to `audit/manuscript_outputs/` (B = 500, seed 2027).

```bash
python3 audit/manuscript_reconciliation_analyses.py
```

### 5b. Remediation analyses (2026-12-10)

These need the Phase 3 outputs and the downloaded NHANES files, and are run from the repository root. Each writes to its own folder under `audit/remediation_outputs/`.

```bash
python3 audit/remediation_ci_comparison.py
```

R1: compares every bootstrap interval in the preserved pre-remediation outputs (`audit/remediation_outputs/baseline/`) with the current ones, and checks that only the intervals changed (about 1 s; writes `ci/`).

```bash
python3 audit/remediation_cholesterol_routing.py
```

R2: verified routing counts and the D1, D1s, D2, D3 and D4 cholesterol-medication definitions (about 30 s; B = 500, seed 2031; writes `cholesterol_routing/`).

```bash
python3 audit/remediation_lab_assay.py
```

R3: the NCHS triglyceride bridging-equation scenarios, threshold fragility and the within-2021–2023 instrument bounds (about 20 s; writes `lab_assay/`).

The CDC/NCHS codebooks on which R2 and R3 rely are cited by URL in `audit/OMRI_CHOLESTEROL_ROUTING_REMEDIATION.md` and `audit/OMRI_LAB_ASSAY_COMPARABILITY.md`; the scripts do not download them.

---

## 6. Run the automated tests

```bash
python3 -m unittest discover -s tests -v
```

**Expected:** `Ran 53 tests … OK` with the analysis packages and Node.js installed. With the standard library only: 41 passed and 12 skipped.

No test needs NHANES data. The pipeline-dependent expectations are stored in `tests/fixtures/`.

**Static checks** (optional):
- Python syntax and lint:

  ```bash
  python3 -m pyflakes *.py tests/*.py audit/*.py
  ```

- JavaScript syntax:

  ```bash
  node --check assets/omri.js
  ```

---

## 7. Reproduce the frozen specification

Phase 3 regenerates the spec from the raw data in step 4. To verify the committed spec's content, and compare it with the regenerated one:

```bash
python3 audit/part8_verify_spec.py --generated NHANES_2021_2023_phase3/omri_frozen_spec_generated.json
```

**Expected:** 31 of 31 checks pass, and the regenerated spec matches all 224 values to ≤ 1e-9 (the audit observed 8.7e-11).

The checks cover finiteness, spline knots, C0/C1/C2 continuity, natural boundary conditions, equation terms, standardisation, unit-norm weights, and that the Python calculator constants equal the JSON. Without `--generated`, the command needs no data.

---

## 8. Reproduce the validation results

**8a. Compare the fresh run with the preserved audit outputs.** Each file is compared with its most recent preserved copy. Participant-level files are compared with their recorded SHA-256 hashes.

```bash
python3 audit/check_against_preserved.py
```

**Expected:**
- `files with a preserved copy: 56; identical: 56; different: 0`
- `participant-level files checked against recorded hashes: 4; mismatched: 0`

To compare one folder with one specific preserved folder, use:

```bash
python3 audit/compare_outputs.py audit/part4_outputs/NHANES_2021_2023_phase3 NHANES_2021_2023_phase3
```

**8b. Check the calculators against the pipeline for every participant** (14,236 participants):

```bash
python3 audit/omri_audit_validation.py --code-dir . --out audit_rerun --boot 1000
```

**Expected:** max |ΔOMRI-Anthro| ≈ 2.6e-10 points, and max |ΔOMRI-Clinical| ≈ 1e-12. Use `--boot 1000`: the preserved results in `audit/validation_results/after_fix/` were produced with it, and the default of 500 gives slightly different CIs.

To check the result against the preserved copy:

```bash
python3 audit/compare_outputs.py audit/validation_results/after_fix audit_rerun
```

**8c. Regenerate the test fixtures from the pipeline.** These scripts overwrite the committed fixtures; `git diff` should then show no change.

```bash
python3 audit/make_reference_fixture.py --code-dir .
```

```bash
python3 audit/make_calculator_reference_cases.py --code-dir .
```

```bash
git diff --exit-code tests/fixtures
```

**8d. Regenerate `OMRI_VALIDATION_RESULTS.md` from the outputs.** It reads 26 output files and records their SHA-256 hashes in its §10.

```bash
python3 audit/make_validation_results.py
```

**Expected:** "Wrote OMRI_VALIDATION_RESULTS.md from 26 source files". The file should be unchanged. If CDC has re-released a data file, the table hashes in §10 identify which inputs changed.

---

## 9. Determinism and seeds

Every random step has a fixed seed:
- fold assignment: 2026;
- Phase 3 bootstraps: a fixed seed per analysis (7, 17, 23, 29, 31, 37, 41, plus the defaults 42 for AUC and 99 for NRI/IDI);
- Phase 2 bootstrap: 20261208;
- nested CV repeat fold seeds: 3026–3045 (2026 + 1000 + r).

Two consecutive runs are byte-identical. Seed sensitivity was measured: CI limits move by about ±0.002 across bootstrap seeds, and nested AUCs by ≤ 0.010 across 20 fold seeds. The number of bootstrap replicates is B = 500, except for five tables that use B = 250 (D16; listed in the manuscript methods).

---

## 10. Troubleshooting

| Symptom | Cause and fix |
|---|---|
| `FileNotFoundError` for an `.xpt` file | Step 2 was not run, or the command was not run from the repository root. |
| `ModuleNotFoundError: omri_cv` | Run from the repository root. The audit scripts add `--code-dir` to the import path themselves. |
| `UnicodeDecodeError` when reading XPT metadata | Use `pyreadstat` with `encoding="latin1"`, as the scripts do. `DEMO_L` labels are not valid UTF-8. |
| `RuntimeError: Sub-1e-10 weights` | An XPT file was decoded with a reader that turns SAS zeros into 5.4e-79. Use the scripts' `pyreadstat` reader. |
| Checksum mismatch in step 2 | CDC re-released a file. Results may differ slightly from the preserved outputs; step 8a shows where. |
| Small numeric differences in step 8a | A different package set. Install `requirements-analysis.lock.txt` with Python 3.13. |
| Browser tests skipped | Node.js is not on `PATH`. |
