# OMRI — Remediation R2: cholesterol-medication question routing (2017–March 2020 vs August 2021–August 2023)

Status: **verified against the official NHANES codebooks and the public data; sensitivity analyses executed.**
The primary (frozen) outcome definition is **unchanged**.

| Item | Where |
|---|---|
| Analysis script | `audit/remediation_cholesterol_routing.py` (≈ 26 s) |
| Outputs | `audit/remediation_outputs/cholesterol_routing/` (9 CSV files) |
| Primary outcome code (unchanged) | `phase3_clinical_and_composite.py`, `load_nhanes_cycle` (`on_lipid_meds`) and `build_cohort` (`ep_Dyslipidemia`, `ep_MetS_NonWaist`, `ep_MetS_Full`) |
| Tests | `tests/test_remediation.py` (routing classification, missing-value handling, definitions D1–D4 on synthetic rows) |
| Official sources | CDC/NCHS codebooks: https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2017/DataFiles/P_BPQ.htm and https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles/BPQ_L.htm (retrieved 10 Dec 2026, HTTP 200) |

---

## 1. Questionnaire routing (verified)

| | 2017–March 2020 (`P_BPQ`) | August 2021–August 2023 (`BPQ_L`) |
|---|---|---|
| Diagnosis item | **BPQ080** "{Have you/Has SP} ever been told by a doctor or other health professional that {your/his/her} blood cholesterol level was high?" Yes → BPQ070; No/Refused/Don't know → BPQ060 | **BPQ080**, same wording, asked of all aged 16+ |
| Screening item | **BPQ060** "ever had {your/his/her} blood cholesterol checked?" Yes → BPQ070; No/Refused/Don't know → **End of Section** | not collected |
| Advice item | **BPQ090D** "To lower (your/his/her) blood cholesterol, (have/has) (you/SP) ever been told by a doctor or other health professional … to take prescribed medicine?" Yes → BPQ100D; No/Refused/Don't know → **End of Section** | **dropped** ("Several questions were dropped in NHANES 2021-2023 … including BPQ040A, BPQ050A, BPQ090D, and BPQ100D") |
| Medication item | **BPQ100D** "(Are you/Is SP) now following this advice to take prescribed medicine?" (universe: BPQ090D = Yes) | **BPQ101D** "{Are you/Is SP} now taking any medication prescribed by a doctor [to] lower {your/his/her/SP's} blood cholesterol?" Universe: everyone aged 16+ ("The skip pattern for cholesterol medication use changed, so the BPQ100D variable … was replaced with BPQ101D.") |
| File-level counts | BPQ090D Yes 2,748; No 4,778; Refused 1; Don't know 22. BPQ100D asked 2,748: Yes 2,007; No 731; Don't know 10. **Structurally skipped: 7,447.** Total 10,195 (ages 16+); 2,747 of those asked were adults aged ≥ 18 | BPQ101D Yes 2,126; No 6,339; Don't know 33; missing 3 (Refused 0). Total 8,501 (ages 16+); 8,150 adults aged ≥ 18 answered |

**Do the two variables measure the same construct?** Only partly, and the names alone do not settle it.

- Both target **current use of prescribed cholesterol-lowering medication**.
- **BPQ100D** is phrased as adherence to advice. It is asked only of people who report being told to take medicine, and
  were first reached through a diagnosis (BPQ080) or a cholesterol check (BPQ060).
- **BPQ101D** asks directly about current use, of everyone.
- In 2017–2020, people never told to take medicine, and people who never had their cholesterol checked, are never asked.
  They are structurally "not asked", not "answered No".

## 2. Verified counts

From `routing_verified_counts.csv`:

| Count | Value | Status of the prior documentation |
|---|---|---|
| 2021–2023, BPQ_L file: BPQ080 ≠ 1 **and** BPQ101D = 1 | **272** (257 with BPQ080 = No, 15 Don't know) | **Confirmed** |
| 2017–2020, P_BPQ file: BPQ080 ≠ 1 **and** BPQ100D = 1 (reached via BPQ060 = 1 → BPQ090D = 1) | **281** | **New. The earlier documentation implied this pattern was specific to 2021–2023; it is not.** |
| 2017–2020, BPQ100D asked / structurally skipped | 2,748 / 7,447 | Confirmed |
| 2021–2023 analysis samples (MetS / dyslipidemia), medication = yes with BPQ080 ≠ 1 | 79 / 81 | — |
| 2017–2020 analysis samples (MetS / dyslipidemia), medication = yes with BPQ080 ≠ 1 | 88 / 102 | — |

**What the 272 represent.**
- They are not a data-processing error: the counts reproduce from the public file, and their medication answer is a direct
  "Yes".
- They are mostly people taking cholesterol-lowering medicine without recalling a "high cholesterol" diagnosis (for
  example, statins prescribed for cardiovascular or diabetes risk).
- The 2017–2020 instrument also captured such people (281), through the BPQ060 → BPQ090D path.
- The weighted share on medication among people **without** a reported diagnosis is similar in the two cycles:
  **3.24 % (95 % CI 2.69–3.90)** in 2021–2023 and **3.79 % (2.56–5.57)** in 2017–2020 (fasting MetS sample,
  `lipid_medication_prevalence.csv`; survey-weighted, Taylor SE, logit-scale t interval).
- The overall medication prevalence is 21.82 % (19.59–24.23) and 19.72 % (17.15–22.56).

The routing difference therefore did **not** create a large artefactual difference in reported treatment. Whether
individual-level classification is identical cannot be established, because BPQ060 and BPQ090D were not collected in
2021–2023: **not verifiable from the available data or documentation.**

## 3. How the pipeline handles the medication variable (traced)

`load_nhanes_cycle` sets `on_lipid_meds = (BPQ100D == 1)` in 2017–2020 and `(BPQ101D == 1)` in 2021–2023. All other
values count as "not on medication": No, Refused (7), Don't know (9), structurally skipped (missing) and item-missing.
`on_lipid_meds` enters three endpoints:
- dyslipidemia: TG ≥ 150 **or** low HDL **or** medication;
- non-waist MetS: the lipid (TG) trait is TG ≥ 150 **or** medication;
- full MetS: same lipid trait.

Eligibility does not depend on the medication answer. It requires fasting TG, HDL, glucose and BP with a positive
fasting weight. No endpoint is ever set to missing because the medication answer is missing.

Medication status in the analysis samples (`routing_verified_counts.csv`):

| Sample | yes | no (asked) | no (routed out) | unknown (Ref/DK/missing) |
|---|---|---|---|---|
| 2021–2023 MetS sample (n = 2,731) | 771 | 1,952 | — | 8 |
| 2017–2020 MetS sample (n = 3,413) | 741 | 285 | 2,262 | 125 |
| 2021–2023 dyslipidemia sample (n = 2,772) | 778 | 1,985 | — | 9 |
| 2017–2020 dyslipidemia sample (n = 3,687) | 801 | 308 | 2,442 | 136 |

"Routed out" means skipped by design because BPQ090D was No (never told to take prescribed medicine) or BPQ060 was No
(never had cholesterol checked). Classing these as "not treated" is supported by the routing logic itself. **Unknown**
covers Refused/Don't know at BPQ080, BPQ060 or BPQ090D, or a missing BPQ100D/BPQ101D. These participants can only be
called "not treated" by assumption, and the pipeline makes that assumption. D1s below tests it.

## 4. Sensitivity definitions

| Code | Definition | What it isolates |
|---|---|---|
| **D1 original** | as in the pipeline (asserted to reproduce every endpoint value exactly) | primary, frozen |
| **D1s strict missing** | unknown medication status is never treated as "No". An endpoint is assigned only if it is the same whether or not the person is treated; otherwise it is excluded | assumption about missing answers |
| **D2 harmonised** | medication counts only if BPQ080 = 1 (diagnosis reported), a criterion asked of everyone in both cycles | the routing asymmetry for undiagnosed users |
| **D3 laboratory only** | lipid component from measured TG ≥ 150 mg/dL and low HDL only; medication ignored | **reclassification**; a different construct (measured, not treated-or-untreated, dyslipidemia) |
| **D4 untreated only** | D1 restricted to participants with a known "not on medication" status | **sample exclusion** (within D4, D1 = D3) |
| *(Analysis 4, restricted routing-comparable subgroup)* | **not created**: identifying people who would have been asked BPQ100D under 2017–2020 routing needs BPQ060 and BPQ090D, which BPQ_L does not contain | — |

For every definition, the Age×Sex + {OMRI, BMI, WHtR} and Age×Sex-only logits were **fitted on 2021–2023 under that
definition** and **applied without refitting** to 2017–2020. The **deployed OMRI-Clinical v1.1** (fitted on D1) was
evaluated against each definition's non-waist MetS. Uncertainty comes from a Rao–Wu PSU bootstrap (B = 500, seed 2031),
with design-based t(df) intervals and Holm adjustment within the 6 comparisons of each definition × cycle.

## 5. Results

### 5.1 Prevalence and reclassification (weighted %, 95 % CI; 2021–2023 vs 2017–2020)

| Endpoint | D1 | D1s | D2 | D3 | D4 |
|---|---|---|---|---|---|
| Dyslipidemia | 47.4 (44.3–50.4) vs 48.0 (45.3–50.6) | 47.4 vs 49.3 | 45.9 vs 46.3 | 34.8 (32.0–37.7) vs 36.3 (33.8–38.8) | 32.7 vs 35.6 |
| Non-waist MetS | 47.7 (44.1–51.4) vs 51.2 (48.5–54.0) | 47.7 vs 52.1 | 47.3 vs 50.7 | 43.0 (39.4–46.7) vs 47.4 (44.7–50.1) | 35.3 vs 40.8 |
| Full MetS | 40.4 (36.7–44.1) vs 43.0 (40.0–46.2) | 40.4 vs 43.5 | 39.7 vs 42.5 | 35.2 vs 38.2 | 28.2 vs 32.2 |

| Participants changed vs D1 (2021–2023 / 2017–2020) | Dyslipidemia | Non-waist MetS | Full MetS |
|---|---|---|---|
| D1s excluded (classification depends on an unknown answer) | 3 / 95 | 0 / 44 | 0 / 28 |
| D2 reclassified 1 → 0 | 56 / 62 | 14 / 9 | 24 / 16 |
| D3 reclassified 1 → 0 | 473 / 476 | 165 / 131 | 193 / 171 |
| D4 excluded (on medication or unknown) | 787 / 937 | 779 / 866 | 779 / 866 |

- The **harmonised definition (D2)** moves prevalence by ≤ 1.7 points in either cycle, and the between-cycle gap is
  about the same.
- The excess of non-waist MetS in 2017–2020 (about 3.5 points under D1) **persists without any medication information
  (D3: 4.4 points)**, so it is not a product of the routing difference.

### 5.2 Discrimination (2017–2020, frozen models; AUC)

| Endpoint / definition | Age×Sex+OMRI | Age×Sex+BMI | Age×Sex+WHtR | Age×Sex only |
|---|---|---|---|---|
| Dyslipidemia D1 | 0.717 | 0.702 | 0.714 | 0.631 |
| Dyslipidemia D2 | 0.710 | 0.695 | 0.707 | 0.616 |
| Dyslipidemia D3 | 0.702 | 0.686 | 0.700 | 0.554 |
| Non-waist MetS D1 | 0.807 | 0.794 | 0.800 | 0.737 |
| Non-waist MetS D2 | 0.807 | 0.795 | 0.801 | 0.737 |
| Non-waist MetS D3 | 0.779 | 0.771 | 0.776 | 0.702 |
| Non-waist MetS D4 | 0.766 | 0.753 | 0.760 | 0.670 |
| Full MetS D1 | 0.856 | 0.838 | 0.847 | 0.728 |
| Full MetS D3 | 0.840 | 0.824 | 0.834 | 0.667 |

All CIs are in `sensitivity_auc.csv`. The model ranking (OMRI ≥ WHtR > BMI > Age×Sex) is the same under every definition.

### 5.3 Paired AUC differences, 2017–2020 (OMRI − comparator; 95 % CI; Holm p within 6)

| Endpoint | Definition | vs BMI | vs WHtR |
|---|---|---|---|
| Non-waist MetS | D1 | +0.012 (+0.004, +0.021); 0.029 | +0.006 (+0.001, +0.012); 0.065 |
| | D2 | +0.012 (+0.003, +0.021); 0.038 | +0.006 (+0.000, +0.012); 0.078 |
| | **D3** | **+0.008 (−0.002, +0.019); 0.40** | +0.004 (−0.003, +0.011); 0.53 |
| | D4 | +0.013 (−0.001, +0.027); 0.18 | +0.007 (−0.002, +0.015); 0.22 |
| Full MetS | D1 | +0.018 (+0.009, +0.027); 0.002 | +0.008 (+0.003, +0.014); 0.029 |
| | D3 | +0.016 (+0.005, +0.027); 0.035 | +0.006 (−0.001, +0.014); 0.40 |
| | D4 | +0.021 (+0.008, +0.034); 0.013 | +0.009 (+0.001, +0.017); 0.093 |
| Dyslipidemia | D1 | +0.015 (+0.005, +0.025); 0.029 | +0.003 (−0.003, +0.010); 0.29 |
| | D3 | +0.017 (+0.004, +0.029); 0.055 | +0.002 (−0.009, +0.013); 0.71 |

These Holm p-values use a 6-comparison family (3 lipid-containing endpoints × 2 comparators). They are **not** comparable
with the manuscript's primary 14-comparison family (7 endpoints × 2). In that primary family, OMRI exceeds BMI only for
full MetS and diabetes and never exceeds WHtR (`stage3_external_transported_auc_differences.csv`, `p_value_t_df_holm_14`).

**Robust across definitions:**
- OMRI's advantage over BMI for **full MetS**.

**Not robust:**
- OMRI's advantage over BMI for **non-waist MetS** disappears when medication is ignored (D3) or treated people are
  excluded (D4).
- No definition produces a clear advantage of OMRI over WHtR.

### 5.4 Calibration of the frozen Age×Sex+OMRI model, 2017–2020

| Endpoint | Definition | O/E (95 % CI) | Calibration intercept | Slope |
|---|---|---|---|---|
| Non-waist MetS | D1 | 1.067 (1.021–1.114) | 0.187 (0.059–0.315) | 0.920 (0.817–1.023) |
| | D2 | 1.063 (1.021–1.108) | 0.173 (0.055–0.292) | 0.955 |
| | D3 | 1.089 (1.035–1.145) | 0.207 (0.082–0.332) | 0.963 |
| | D4 | 1.106 (1.043–1.174) | 0.211 (0.084–0.339) | 0.961 |
| Full MetS | D1 | 1.054 (1.001–1.111) | 0.148 (−0.001–0.297) | 0.972 |
| | D2 | 1.057 (1.006–1.111) | 0.154 (0.015–0.293) | 0.961 |
| | D3 | 1.063 (0.986–1.145) | 0.149 (−0.036–0.334) | 0.935 |
| Dyslipidemia | D1 | 1.003 (0.961–1.047) | 0.007 (−0.091–0.106) | 0.876 |

The under-prediction of non-waist MetS in 2017–2020 is **present, and slightly larger, when the medication item is
ignored**. The routing difference therefore **does not explain** the OMRI-Clinical calibration discrepancy. If anything,
it slightly attenuates it, because D1 counts fewer treated people in 2017–2020.

### 5.5 Deployed OMRI-Clinical v1.1 (frozen, fitted on D1)

| Target definition | 2021–2023 O/E | 2017–2020 AUC | 2017–2020 O/E | 2017–2020 intercept |
|---|---|---|---|---|
| D1 (its own target) | 1.000 | 0.807 (0.786–0.828) | 1.067 (1.021–1.114) | 0.187 (0.059–0.315) |
| D2 | 0.991 | 0.808 | 1.055 (1.012–1.100) | 0.154 |
| D3 | 0.901 | 0.779 | 0.987 (0.938–1.038) | −0.037 |

Applied to a medication-free outcome, v1.1 over-predicts in 2021–2023 (O/E 0.901), as expected for a model trained on a
definition that includes medication. It is not a model for D3, and is not interpreted as one.

### 5.6 OR per SD of Z_OMRI (2021–2023, survey logit, Taylor SE, t(15))

| Endpoint | D1 | D2 | D3 | D4 |
|---|---|---|---|---|
| Dyslipidemia | 2.20 (1.95–2.48) | 2.16 | 2.23 | 2.23 |
| Non-waist MetS | 2.66 (2.33–3.04) | 2.63 | 2.53 | 2.50 |
| Full MetS | 4.34 (3.69–5.11) | 4.46 | 4.74 | 4.32 |

The association of the composite with the lipid-containing endpoints is materially unchanged under every definition.

## 6. Recommendation

1. **Retain D1 as the primary definition.**
   - It is the definition on which the frozen OMRI-Clinical v1.1 was fitted. Replacing it would redefine the frozen model's outcome.
   - The harmonised definition D2 changes prevalence by ≤ 1.7 points, every Age×Sex+OMRI AUC by ≤ 0.014 (largest: dyslipidemia
     2021–2023, 0.743 → 0.729) and every comparator AUC by ≤ 0.020. It changes no conclusion.
2. **Report in the manuscript:**
   - the routing difference;
   - the corrected statement that both cycles contain treated participants without a reported diagnosis (272 and 281);
   - D2 and D3 as prespecified-after-audit sensitivity analyses.
3. **Soften one claim:** OMRI's temporal-validation advantage over BMI for non-waist MetS is not robust to excluding
   medication information.
4. **State explicitly** that individual-level comparability of medication status across cycles cannot be established:
   **not verifiable from the available data or documentation.**

**Conclusion.** The original cross-cycle definition remains **defensible as the primary outcome with a stated limitation**.
The routing difference does not explain the calibration discrepancy, and it does not change OMRI's position relative to WHtR.
