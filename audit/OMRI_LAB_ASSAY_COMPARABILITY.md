# OMRI — Remediation R3: laboratory assay comparability, NHANES 2017–March 2020 vs August 2021–August 2023

Status: **official CDC/NCHS laboratory documentation reviewed for every analyte; the only officially published
cross-cycle conversion (triglycerides) implemented as a sensitivity analysis; threshold sensitivity executed.** Measured
values and the primary analysis are **unchanged**.

| Item | Where |
|---|---|
| Analysis script | `audit/remediation_lab_assay.py` (≈ 13 s) |
| Outputs | `audit/remediation_outputs/lab_assay/` (10 CSV files) |
| Primary laboratory variables (unchanged) | `phase3_clinical_and_composite.py`, `load_nhanes_cycle`: `LBXGH`, `LBDHDD`, `LBXGLU`, `LBXIN`, `LBXTLG` (2021–2023) / `LBXTR` (2017–2020) → `TRIG` |
| Tests | `tests/test_remediation.py` (variable selection per cycle, NCHS equations, threshold arithmetic) |

## 1. Laboratory variables used

| Analyte | Variable 2017–2020 / 2021–2023 | Weight | Used in |
|---|---|---|---|
| HbA1c (%) | `LBXGH` / `LBXGH` | WT_PHLEB | dysglycemia (≥ 5.7 %), diabetes (≥ 6.5 %) |
| Fasting plasma glucose (mg/dL) | `LBXGLU` / `LBXGLU` | WT_FAST | non-waist and full MetS glucose trait (≥ 100), HOMA-IR |
| Fasting insulin (µU/mL) | `LBXIN` / `LBXIN` | WT_FAST | HOMA-IR ≥ 2.5 (insulin-resistance endpoint) |
| Triglycerides (mg/dL) | **`LBXTR`** / **`LBXTLG`** (different variable names) | WT_FAST | dyslipidemia, MetS lipid trait (≥ 150) |
| HDL-C (mg/dL) | `LBDHDD` / `LBDHDD` | WT_FAST (lipid endpoints) | dyslipidemia, MetS (< 40 men / < 50 women) |

OMRI-Anthro uses no laboratory value. OMRI-Clinical's **outcome** (non-waist MetS) uses glucose, TG and HDL.

## 2. Official sources (all retrieved 10 Dec 2026, HTTP 200)

| Cycle | Codebook / documentation pages |
|---|---|
| 2021–2023 | https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/GHB_L.htm · …/GLU_L.htm · …/INS_L.htm · …/TRIGLY_L.htm · …/HDL_L.htm |
| 2017–2020 | https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/P_GHB.htm · …/P_GLU.htm · …/P_INS.htm · …/P_TRIGLY.htm · …/P_HDL.htm |

The laboratory procedure manuals linked from these pages were not downloaded. Statements below rely on the codebook
"Description of Laboratory Methodology", "Laboratory Method Files" and "Analytic Notes" sections, quoted verbatim where
they are decisive.

## 3. Assay comparison matrix

| Analyte | 2017–March 2020 | August 2021–August 2023 | Change between cycles? | Official correction or recommendation |
|---|---|---|---|---|
| **HbA1c** | Tosoh G8 HPLC, University of Missouri-Columbia. A secondary-method instrument change during the cycle "did not significantly affect the resulted glycohemoglobin values; the mean relative error … was 0.5% (ranged from -4.0% to 5.2%)" | "There were no changes to the lab method, or lab site". **Within-cycle instrument change Tosoh G8 → Bio-Rad D-100**. Bridging study n = 201: "GHB values measured from the Tosoh G8 were only 2.3% higher than values from the Bio-Rad D-100, which is below the total allowable error of 3% … r = 0.999. Therefore, the NHANES August 2021–August 2023 GHB data did not have to be adjusted." | Same method (ion-exchange HPLC), same lab. Part of 2021–2023 measured on a different instrument | **No correction** ("No Correction Needed for Glycohemoglobin Results") |
| **Fasting glucose** | Hexokinase, Roche Cobas C311, University of Missouri | "There were no changes to the lab method, lab equipment, or lab site"; "the Cobas C311 … is the same instrument used in 2017-2023" | **No** | **None needed** (adjustments exist only for 2015–2016 and earlier) |
| **Insulin** | Tosoh AIA-PACK IRI two-site immunoenzymometric assay, University of Missouri | Same assay named, same laboratory | No change is documented, but **neither codebook contains a cross-cycle comparability statement** | **Not verifiable from the available data or documentation** |
| **Triglycerides** | Enzymatic (Wahlefeld), Roche, University of Minnesota; glycerol-blanked | "There was a change in the lab method … The glycerol blanked assay used in previous cycles were phased out by the manufacturer. In addition, the lab equipment … was updated from the Cobas 6000 Analyzer to Cobas 8000." University of Minnesota ARDL | **Yes: method and instrument** | **Official regression equations** (bridging study n = 89, weighted Deming): Forward LBXTLG = 12.45 + 1.022 × LBXTR (intercept 95 % CI 11.27–13.64; slope 1.010–1.034); Backward LBXTR = −12.19 + 0.9785 × LBXTLG (−13.46 to −10.91; 0.9669–0.9900). "These regression equations are provided for analytic use and should be applied according to the analytic aims and interest." |
| **HDL-C** | Described as a **3rd-generation direct method**: "magnesium/dextran sulfate … PEG-cholesterol esterase … PEG-cholesterol oxidase", University of Minnesota | Described as the **"HDLC4 assay** [using] detergents, cholesterol esterase (CHER), cholesterol oxidase (CHOD), and peroxidase". Also: "There were no changes to the lab method or lab site". **Within-cycle Cobas 6000 → Cobas 8000**; bridging n = 178: Cobas 6000 values 0.91 % higher (p = 0.0001), r = 0.997, Deming slope 0.9894 (0.978–1.001), intercept CI includes 0 → "did not have to be adjusted" | **Unclear.** NCHS states no method change, but the two codebooks describe different reagent chemistries, and no cross-cycle bridging study is reported | **No correction** (for the within-cycle change). Cross-cycle equivalence: **not verifiable from the available documentation** |

Total cholesterol is affected by a documented 2019 calibration bias (P_TCHOL: "maximum quarterly bias was −4.7%"). It is
**not used** in any OMRI endpoint, so it is out of scope.

## 4. Confirmed assay changes

1. **Triglycerides: method change (glycerol-blanked → non-blanked) and instrument change, between cycles.**
   - Confirmed by NCHS, with official conversion equations.
   - At the 150 mg/dL threshold the equations imply that a new-method value of 150 corresponds to **134.6 mg/dL** on the
     old method, and an old-method 150 to **165.8 mg/dL** on the new method (`triglyceride_equations_at_threshold.csv`).
   - New-method values therefore run about 15 mg/dL higher at the cut-off.
2. **HbA1c: instrument change within 2021–2023** (G8 → D-100, mean −2.3 % on D-100). NCHS: no adjustment.
3. **HDL-C: instrument change within 2021–2023** (Cobas 6000 → 8000, mean −0.91 % on Cobas 8000). NCHS: no adjustment.
4. **HDL-C between cycles:** documentation inconsistency (3rd-generation Mg/dextran-sulfate/PEG vs HDLC4 detergent
   description) alongside an NCHS statement of "no changes to the lab method". **Not verifiable** which is correct.
5. **Glucose:** no change confirmed.
6. **Insulin:** no change documented, but no comparability statement exists.

The public files do not identify which 2021–2023 specimens were measured on which instrument. **Within-cycle instrument
assignment is not verifiable from the available data**, so no individual-level adjustment is possible for HbA1c or HDL-C.

## 5. Analyses

### 5.1 Triglycerides: official NCHS equations (implemented as sensitivity analyses)

Weighted TG distribution as measured (fasting dyslipidemia sample, `triglyceride_distribution_by_cycle.csv`):
- 2021–2023 (new method): mean 118.5 mg/dL, median 97, TG ≥ 150: **21.1 %**.
- 2017–2020 (old method): mean 109.3 mg/dL, median 88, TG ≥ 150: **19.5 %**.

| Scenario | What changes | Models |
|---|---|---|
| **T0 as measured** | nothing (reproduces the pipeline exactly; asserted) | original frozen |
| **T1 backward** | 2021–2023 TG put on the 2017–2020 (old) scale | all comparison models re-derived on 2021–2023, then applied frozen to 2017–2020 |
| **T2 forward** | 2017–2020 TG put on the 2021–2023 (new) scale | **original frozen models unchanged.** This is the harmonisation that matches the frozen-model protocol, because OMRI-Clinical v1.1 was fitted on new-method TG |
| T2 lower / upper | forward equation at the corners of its 95 % CIs | prevalence and reclassification only (equation uncertainty) |

**Prevalence (weighted %, 95 % CI) and reclassification** (`sensitivity_prevalence.csv`, `sensitivity_reclassification.csv`):

| Endpoint | 2021–2023 T0 | 2021–2023 T1 | 2017–2020 T0 | 2017–2020 T2 (lower–upper equation) | Reclassified |
|---|---|---|---|---|---|
| Dyslipidemia | 47.4 (44.3–50.4) | 45.3 (42.2–48.5) | 48.0 (45.3–50.6) | **50.1** (49.9–50.7) | T1: 49 (1→0); T2: 77 (0→1) |
| Non-waist MetS | 47.7 (44.1–51.4) | 46.6 (42.8–50.4) | 51.2 (48.5–54.0) | **52.7** (52.5–53.0) | T1: 27; T2: 49 |
| Full MetS | 40.4 (36.7–44.1) | 39.5 (35.8–43.4) | 43.0 (40.0–46.2) | **43.9** (43.8–44.3) | T1: 20; T2: 33 |

On a common TG scale, the excess of non-waist MetS in 2017–2020 **widens** from 3.5 to 5.0 percentage points (T2), and
from 3.5 to 4.7 points on the old scale (T1).

**Discrimination, Age×Sex+OMRI AUC, 2017–2020** (`sensitivity_auc.csv`):

| Endpoint | T0 | T1 | T2 |
|---|---|---|---|
| Dyslipidemia | 0.717 (0.686–0.748) | 0.718 | 0.721 (0.691–0.750) |
| Non-waist MetS | 0.807 (0.786–0.828) | 0.807 | 0.806 (0.784–0.828) |
| Full MetS | 0.856 (0.835–0.876) | 0.856 | 0.858 (0.838–0.879) |

Paired differences OMRI − BMI and OMRI − WHtR (`sensitivity_paired_auc_differences.csv`) change by ≤ 0.002 and keep
their direction. At the Holm-6 level, every significant-or-not classification is the same in T0 and T2. In T1, the
non-waist MetS OMRI − WHtR difference (+0.007, 95 % CI +0.001 to +0.012) crosses the threshold: Holm p 0.045 vs 0.065
in T0. In the manuscript's primary 14-comparison family, OMRI does not exceed WHtR.

**Calibration of the frozen models in 2017–2020** (`sensitivity_calibration_omri_model.csv`, `sensitivity_omri_clinical_v1_1.csv`):

| Model / endpoint | T0 O/E | T0 intercept | **T2 O/E** | **T2 intercept** | T1 O/E (re-derived model) |
|---|---|---|---|---|---|
| **OMRI-Clinical v1.1**, non-waist MetS | 1.067 (1.021–1.114) | 0.187 (0.059–0.315) | **1.097 (1.055–1.141)** | **0.270 (0.152–0.389)** | 1.067 (v1.1 itself not re-derived) |
| Age×Sex+OMRI, full MetS | 1.054 (1.001–1.111) | 0.148 (−0.001–0.297) | 1.076 (1.024–1.131) | 0.208 (0.063–0.353) | 1.077 (1.022–1.135) |
| Age×Sex+OMRI, dyslipidemia | 1.003 (0.961–1.047) | 0.007 (−0.091–0.106) | 1.049 (1.012–1.087) | 0.113 (0.026–0.200) | 1.048 (1.005–1.094) |

**Interpretation.**
- When both cycles are put on the same TG scale, OMRI-Clinical v1.1's under-prediction in 2017–2020 is **larger**, not
  smaller: O/E 1.097 vs 1.067.
- With the official harmonisation, the full-MetS calibration intercept again excludes 0. The R1 change that made its CI
  include 0 does not survive harmonisation.
- Dyslipidemia, well calibrated as measured, becomes under-predicted.
- The as-measured analysis therefore **understates** the cross-cycle calibration gap, because the new method's higher TG
  values partly offset it.
- Discrimination is essentially unaffected.

### 5.2 HbA1c, HDL-C and glucose: threshold fragility (no correction applied)

`threshold_fragility.csv`. Weighted % of each valid sample:

| Analyte / boundary set | 2021–2023 | 2017–2020 |
|---|---|---|
| HbA1c reported 5.6 or 5.7 (one 0.1 % reporting unit from the 5.7 cut-off) | 876 (14.8 %) | 1,227 (14.8 %) |
| HbA1c reported 6.4 or 6.5 | 118 (1.8 %) | 188 (1.8 %) |
| HDL-C classification flips if values are 0.91 % lower | 157 (3.2 %) | 246 (2.7 %) |
| HDL-C classification flips if values are 0.91 % higher | 0 | 0 (HDL-C is reported in whole mg/dL) |
| Fasting glucose 99 to < 101 mg/dL | 196 (8.0 %) | 243 (8.6 %) |
| TG between the two scales' cut-off equivalents (150–165.75 new / 134.6–150 old) | 131 (4.7 %) | 187 (4.9 %) |

### 5.3 Worst-case bounds for the within-2021–2023 instrument changes

`within_cycle_instrument_bounds_2021_2023.csv`. These are **bounds, not corrections**: every 2021–2023 value is rescaled
by the documented mean difference, as though all specimens had been run on the newer instrument.

| Bound | Endpoint | As measured | Bound | Reclassified |
|---|---|---|---|---|
| HbA1c × 1.023, rounded to 0.1 (all values onto the Tosoh G8 scale used in 2017–2020) | Dysglycemia | 34.5 % (31.5–37.8) | 42.5 % (39.1–45.9) | 473 (0→1) |
| | Diabetes | 13.6 % (12.3–15.1) | 14.3 % (12.9–15.7) | 41 (0→1) |
| HDL-C × 1.0091 (all onto Cobas 6000 scale) | Dyslipidemia, non-waist and full MetS | unchanged | unchanged | 0 (integer reporting; see 5.2) |

**Reading the HbA1c bound.**
- The as-measured cross-cycle HbA1c distributions are very close: weighted mean 5.68 % vs 5.67 %, and dysglycemia
  prevalence 34.5 % vs 35.3 %. This is consistent with NCHS's conclusion that no adjustment was needed.
- A true 8-point shift would be implausible, so the bound overstates any real effect. The fraction of 2021–2023
  specimens run on the D-100 is unknown.
- The 5.7 % threshold is nevertheless fragile: 14.8 % of participants sit within one reporting unit of it in both cycles.
  Small instrument differences could move dysglycemia prevalence by several points. Diabetes (6.5 %) is far more robust.

## 6. Variable-by-variable comparability assessment

| Analyte | Analytical comparability | Clinical-threshold comparability | Verdict |
|---|---|---|---|
| Glucose | same method, instrument and lab | 8 % within 1 % of the 100 mg/dL cut-off; no documented bias | **Comparable** (documented) |
| HbA1c | same method and lab; within-cycle instrument change < 3 % TAE; NCHS: no correction | 5.7 % threshold fragile, worst-case bound +8 points; 6.5 % robust | **Comparable per NCHS, with a stated threshold-sensitivity limitation** |
| Triglycerides | **method changed**; official equations available | new method reads about 15 mg/dL higher at 150 | **Not directly comparable; harmonisable with official equations** (T2 reported) |
| HDL-C | within-cycle change judged negligible; cross-cycle reagent descriptions differ, no cross-cycle bridging reported | about 3 % of participants within 0.91 % of a cut-off | **Comparability asserted by NCHS but not demonstrated: not verifiable** |
| Insulin | same assay named; no comparability statement | HOMA-IR ≥ 2.5 depends on it | **Not verifiable from the available documentation** |

## 7. Harmonisation recommendations

1. **Keep the as-measured analysis primary.**
   - The frozen models were derived on as-measured 2021–2023 data, and NCHS leaves the choice of equation to the analyst.
   - However, the manuscript **must** report the T2 forward-equation sensitivity analysis for the three TG-containing
     endpoints, and state that, on a common TG scale, OMRI-Clinical's under-prediction in 2017–2020 is O/E 1.097
     (1.055–1.141) rather than 1.067.
2. **Make no adjustment to HbA1c, HDL-C, glucose or insulin**, following NCHS. State the HbA1c 5.7 % threshold fragility,
   the unknown within-cycle instrument assignment, and the unverified cross-cycle comparability of HDL-C and insulin.
3. **Any future recalibration of OMRI-Clinical** to 2017–2020 data, or pooling of the cycles, should first put TG on a
   common scale with the NCHS equation; otherwise the recalibration absorbs an assay artefact. The existing v1.2-candidate
   proposal was estimated on as-measured values. Recalibration remains an **author decision**, and the frozen v1.1 is not
   changed.

## 8. Remaining uncertainty

- The TG equations come from n = 89 previously stored specimens. Their own uncertainty is shown by the lower and upper
  scenarios (prevalence moves by ≤ 0.6 points).
- Within-cycle instrument assignment for HbA1c and HDL-C is not in the public data.
- Cross-cycle HDL-C and insulin comparability is not established by any document reviewed.
- The laboratory procedure manuals (PDF) were not reviewed. Reagent lot, calibrator traceability (NGSP for HbA1c, CDC
  Lipid Standardization Program for lipids) and inter-cycle drift statements in those manuals: **not verifiable from the
  documentation reviewed here.**
