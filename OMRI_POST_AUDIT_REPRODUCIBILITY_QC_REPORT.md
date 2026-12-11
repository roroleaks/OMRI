# OMRI — Post-audit reproducibility and quality-control report

**Date:** 2026-12-11.
**Branch:** `claude/omri-post-audit-scientific-resolution`, created from `main` at `fbbacfc` (production commit).
**Production:** not modified, not deployed.

Every check below was actually run on 2026-12-11. Commands are given so that each can be repeated.

## 1. Environment

| Item | Value |
|---|---|
| Python | 3.13.18 |
| numpy / pandas / scipy | 2.5.5 / 3.1.2 / 1.18.1 |
| pyreadstat / patsy / matplotlib | 1.3.8 / 1.0.3 / 3.11.2 |
| statsmodels | not used by the new scripts (and not in `requirements-analysis.lock.txt`) |
| Source data | Public NHANES XPT files fetched and checksum-verified by `download_nhanes.py` (unchanged); not committed |

Each new script also writes its package versions into its own `run_info.json`.

## 2. Frozen-model integrity

`sha256sum -c audit/post_audit_outputs/baseline/frozen_and_key_file_hashes_fbbacfc.sha256` checks 9 files, and **all 9 match**:
- `omri_frozen_spec.json`
- `omri_calculator.py`
- `assets/omri.js`
- `omri_cv.py`
- `phase2_survey_allometric_analysis.py`
- `phase3_clinical_and_composite.py`
- `index.html`
- `MANUSCRIPT_METHODS_AND_RESULTS.md`
- `OMRI_VALIDATION_RESULTS.md`

`git diff --stat` against `fbbacfc` shows **no tracked file modified**. All work is in new files.

## 3. Existing outputs unchanged

| Check | Result |
|---|---|
| `sha256sum -c audit/post_audit_outputs/baseline/tracked_output_hashes_fbbacfc.sha256` (268 tracked output files) | all OK |
| `python audit/check_against_preserved.py` | 56 / 56 preserved files identical; 4 / 4 participant-level hashes match |

## 4. Test suite

| Environment | Command | Result |
|---|---|---|
| Analysis environment (all dependencies) | `python -m unittest discover -s tests` | **78 tests, OK, 0 skipped** |
| System Python (no analysis packages) | same | 78 tests, OK, 36 skipped (data- and package-dependent tests skip by design) |

No test file was added or changed. The new analyses protect themselves with run-time assertions instead (§5).

## 5. Built-in correctness assertions in the new scripts

Each script stops with an error if any of these fails:

| Script | Assertion |
|---|---|
| `s03_bp_medication_routing.py` | Definition B1 reproduces the pipeline's hypertension and MetS endpoints exactly, for every participant in both cycles |
| `s04_missingness.py`, `s04b_prevalence_bounds.py` | The modified loader (one filter removed) reproduces the pipeline's included cohort and all 7 endpoints exactly; the removed filter text occurs exactly once in the pipeline source |
| `s05_race_ethnicity.py` | Uses the pipeline's analysis files and frozen models unchanged |
| `s01_calibration_dossier.py` | v1.1 reproduced from the frozen specification matches `omri_calculator.compute_omri` on 200 participants (maximum deviation 7.3 × 10⁻¹³) |
| `make_model_specification_supplement.py` | The worked example computed from the JSON matches `omri_calculator.compute_omri` |

## 6. Reproducibility of the new analyses

**Byte-identity check.** All new outputs (29 files under `audit/post_audit_outputs/`, excluding the baseline folder) were hashed, every script was re-run, and the outputs were hashed again.
- **Result:** all 29 files byte-identical.
- The two generated documents (`OMRI_MODEL_SPECIFICATION_SUPPLEMENT.md`, `OMRI_REFERENCE_VERIFICATION_REGISTER.csv`) were also identical on regeneration.
- After the QC re-run, one display-only fix was made to the specification supplement: escaping `|` in two table cells.

| Script | Run time | Exit |
|---|---|---|
| `audit/post_audit/s03_bp_medication_routing.py` | 23 s | 0 |
| `audit/post_audit/s04_missingness.py` | 49 s | 0 |
| `audit/post_audit/s04b_prevalence_bounds.py` | 1 s | 0 |
| `audit/post_audit/s05_race_ethnicity.py` | 12 s | 0 |
| `audit/post_audit/s01_calibration_dossier.py` | 44 s | 0 |
| `audit/post_audit/make_model_specification_supplement.py` | < 1 s | 0 |
| `audit/post_audit/make_reference_register.py` | < 1 s | 0 |

**To reproduce** (after `python download_nhanes.py` and the main pipeline, as in `OMRI_REPRODUCIBILITY_GUIDE.md`), run each script in this order:

```bash
python audit/post_audit/s03_bp_medication_routing.py
```

```bash
python audit/post_audit/s04_missingness.py
```

```bash
python audit/post_audit/s04b_prevalence_bounds.py
```

```bash
python audit/post_audit/s05_race_ethnicity.py
```

```bash
python audit/post_audit/s01_calibration_dossier.py
```

```bash
python audit/post_audit/make_model_specification_supplement.py
```

## 7. Survey design in the new analyses

| Element | Implementation |
|---|---|
| Weights | MEC (`WTMEC2YR` / `WTMECPRP`), phlebotomy (`WTPH2YR`; MEC in 2017–2020) and fasting (`WTSAF2YR` / `WTSAFPRP`, positive only), matched to each endpoint as in the pipeline |
| Strata / PSU | `SDMVSTRA`, `SDMVPSU`; design df 15 and 25 |
| Variance | Rao–Wu PSU bootstrap, B = 500, seed 2031, with design-based *t* intervals (pipeline functions reused); Taylor SEs for means, proportions and logistic coefficients |
| Domains | Replicates drawn over the full design; statistics computed within the subgroup or the excluded group |
| Multiplicity | Holm within the 6-comparison families of S-03; S-05 subgroup intervals descriptive and unadjusted (stated) |
| Pooled cycles (S-01 Scenario B only) | Each cycle's weights rescaled to equal totals; no bootstrap interval for pooled estimates (stated) |

## 8. Code quality

| Check | Result |
|---|---|
| `ruff check --select F,E9 audit/post_audit/` | All checks passed (one unused variable in the S-03 script was removed; outputs re-checked byte-identical) |
| `pyflakes audit/post_audit/*.py` | Only the intentional re-exports in `common.py` (marked `noqa: F401`; pyflakes ignores `noqa`) |
| `python -m py_compile audit/post_audit/*.py` | OK |

## 9. Privacy and data

**Participant-level data.** No new CSV contains a `SEQN` column or more than 2,000 rows (all are aggregate tables). The participant-level analysis files and NHANES XPT files remain git-ignored and are not committed.

**Size.** New outputs total 964 KB.

## 10. Document consistency checks

**Table formatting.** Every Markdown table in the new documents has a consistent column count (checked by script).

**Numerical claims.** Every number quoted in the new documents was copied from the output files named next to it. During drafting, values were re-read from the CSVs and the following were corrected before finalising:
- the hypertension AUC drop is 0.08–0.10, not 0.09–0.10;
- the S-05 WHtR comparison also excludes zero for Non-Hispanic White adults on full MetS;
- the events-per-parameter wording in the checklist.

**Submission draft.** It contains no repository paths, commit IDs or audit codes.

## 11. Not done

| Item | Reason |
|---|---|
| Automated tests for the new analysis scripts | The brief did not ask for test changes. The scripts carry run-time assertions (§5); adding unit tests is a possible follow-up |
| README update | Not required for this phase; the new documents are listed in the final report |
| Cross-browser and live-app checks | Production was out of scope and was not touched |
