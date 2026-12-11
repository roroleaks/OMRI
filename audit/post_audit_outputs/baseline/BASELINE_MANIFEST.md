# Post-audit baseline manifest

Recorded on 2026-12-11, before any post-audit file was added. The post-audit work is additive: it writes only under `audit/post_audit/`, `audit/post_audit_outputs/` and new top-level `OMRI_*` documents.

## Git state

| Item | Value |
|---|---|
| Starting commit | `fbbacfc` (Polish calculator layout on mobile and desktop, CSS only), the head of `main` and the live deployment |
| Statistical-remediation merge contained in it | `dd550c0` (roroleaks/OMRI#2) |
| Working branch | `claude/omri-post-audit-scientific-resolution`, created from `origin/main` at `fbbacfc` |
| Working tree at start | clean (no modified or untracked tracked-path files) |

## Frozen and key files (SHA-256 at `fbbacfc`)

Full list: `frozen_and_key_file_hashes_fbbacfc.sha256` (check with `sha256sum -c`).

| File | SHA-256 | Status |
|---|---|---|
| `omri_frozen_spec.json` | `9b071c61…3feb1d` | frozen |
| `omri_calculator.py` | `8120023e…1cff22` | frozen (deployed Python calculator) |
| `assets/omri.js` | `c0075311…18a045e` | frozen (deployed browser calculator) |
| `omri_cv.py` | `3ddca9cc…ae997a3f` | frozen |
| `phase2_survey_allometric_analysis.py` | `ecf40e04…da74f6` | analysis pipeline |
| `phase3_clinical_and_composite.py` | `a2b965e4…fbd63d` | analysis pipeline |
| `MANUSCRIPT_METHODS_AND_RESULTS.md` | `a48dbbfd…0d16e6` | current working manuscript (not overwritten; the submission draft is a new file) |

The older check list `audit/remediation_outputs/baseline/file_hashes_before_remediation.sha256` (recorded before the R1–R3 remediation) still matches every frozen file. It reports 4 expected mismatches: the two phase scripts, `audit/manuscript_reconciliation_analyses.py` and the manuscript, all intentionally changed by roroleaks/OMRI#2.

All 268 tracked output files (CSV, JSON, PNG under `audit/` and `NHANES_2021_2023_phase3/`) are hashed in `tracked_output_hashes_fbbacfc.sha256`.

## Data

| Source | Location | Tracked in git |
|---|---|---|
| NHANES Aug 2021–Aug 2023 XPT (DEMO_L, BMX_L, BPQ_L, BPXO_L, DIQ_L, FASTQX_L, GHB_L, GLU_L, HDL_L, INS_L, RHQ_L, TRIGLY_L) | `NHANES_2021_2023_feasibility/xpt/` | no (git-ignored; fetched and checksum-verified by `download_nhanes.py`) |
| NHANES 2017–Mar 2020 pre-pandemic XPT (P_ equivalents) | `NHANES_2017_2020_ext/xpt/` | no |
| Participant-level analysis files `nhanes_{2021_2023,2017_2020}_with_omri.csv` | `NHANES_2021_2023_phase3/` | no (participant-level; never committed) |

## Tests and checks at baseline (executed)

| Check | Result |
|---|---|
| `python -m unittest discover -s tests` (analysis environment: Python 3.13.18, numpy 2.5.5, pandas 3.1.2, scipy 1.18.1, pyreadstat 1.3.8) | 78 tests, OK |
| `audit/check_against_preserved.py` | 56 / 56 preserved outputs identical; 4 / 4 participant-level hashes match |
| Frozen-file hashes | match |

## Missing source material

- No missing data file.
- Not available from public sources (already recorded in `audit/OMRI_LAB_ASSAY_COMPARABILITY.md`): cross-cycle comparability evidence for HDL cholesterol and insulin, and the HbA1c instrument used for each 2021–2023 sample.
