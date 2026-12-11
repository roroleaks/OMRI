# OMRI — Focused Literature Review and Gap Analysis (finding P-03)

**Scope.** This is a focused review to support the Introduction and Discussion, not a systematic review. Every source cited here is in `OMRI_REFERENCE_VERIFICATION_REGISTER.csv`, where its bibliographic details, DOI or PMID and verification source are recorded. Reference IDs below match that register. For each source, the claim attributed to it was checked against its abstract or full text; no claim beyond what the source reports is made.

**Search approach.**
- Databases: PubMed searches on anthropometric indices (ABSI, Hip Index, BRI, WWI, WHtR), hip circumference and cardiometabolic outcomes, allometric scaling of body shape, and calibration and transportability of prediction models.
- Non-PubMed methods and agency sources: Crossref, OpenAlex and CDC/NCHS pages.
- Limitations: the search was not exhaustive, no screening protocol was registered, and grey literature was not covered. A systematic review would be needed to claim completeness.

---

## 1. Conventional and allometric anthropometric indices

**BMI.** BMI does not distinguish fat distribution. Waist-based measures add information about central adiposity.

**WHtR.** A meta-analysis found waist-to-height ratio a better screening tool than waist circumference or BMI for adult cardiometabolic risk factors [2]. This is the most relevant benchmark for OMRI, and in the present data WHtR alone outperformed OMRI-Anthro alone on six of seven endpoints. That result is consistent with [2], not at odds with it.

**Allometric scaling.** Body mass and regional body composition scale with height with exponents that differ from the value of 2 implied by BMI, and body shape varies systematically with stature [N14]. Mass-specific energy expenditure also scales with height [N15]. This is the rationale for log-log (allometric) residuals: a measure conditioned on body size should use exponents estimated from data, not fixed ones.

**ABSI and Hip Index.**
- **ABSI** expresses waist circumference relative to the value expected for a person's weight and height. It predicted mortality independently of BMI [1].
- **Hip Index (HI).** The same group applied the approach to hip circumference: HI = HC·(H/166)^0.310·(W/73)^−0.482, derived in NHANES. HI was combined with BMI and ABSI in an anthropometric risk index (ARI) that predicted mortality in NHANES III and in the independent ARIC cohort [R5]. A later review describes ABSI, HI and ARI as "untangling" waist and hip from BMI [3]. Combining ARI with metabolic-syndrome components improved mortality prediction over either alone [N16].

**Other shape indices.**
- **Body Roundness Index (BRI):** derived geometrically from height and waist; predicted percent body fat and visceral fat slightly better than BMI or waist [N1].
- **Weight-adjusted waist index (WWI):** showed linear positive associations with cardiometabolic morbidity and mortality in a Korean cohort [N2].

These indices share OMRI's aim of separating shape from size. They differ in that their exponents are either theoretical (BRI) or fixed after derivation (ABSI, HI, WWI).

## 2. Hip circumference: an inverse dimension

**Supporting evidence.** Several cohorts report that, conditional on overall size and waist, a larger hip circumference is associated with a *more favourable* cardiometabolic profile:
- **Quebec Family Study:** waist and hip circumferences had independent and often opposite associations with cardiovascular risk factors, which the waist-to-hip ratio captures poorly [N3].
- **Swedish women:** larger hips predicted lower cardiovascular disease, diabetes and mortality, independent of waist [N4].
- **Hoorn Study:** larger hip (and thigh) circumference was associated with a lower incidence of type 2 diabetes, independent of BMI, age and waist [N5].
- **UK Biobank:** waist and hip size independent of BMI were associated with metabolic biomarkers in opposite directions. That study used sex-specific HI exponents [N7].

**Evidence that limits it.**
- In a Danish cohort, the inverse association with cardiovascular disease was found in women but not in men [N6].
- In a Spanish population, HI was not associated with high cardiovascular-risk scores, whereas ABSI was [N8].

**Implication for OMRI.** The negative weight on the hip residual (−0.290) is consistent with this literature, but the literature does not establish that the hip dimension is protective, or that its effect is the same in men and women. The manuscript should cite both the supporting and the limiting studies and should not use causal language. The current draft did not cite any source for the hip claim (audit P-03).

## 3. Outcome-informed composites

OMRI-Anthro differs from ABSI, HI and BRI in one important respect: its combining weights were chosen using metabolic outcomes in the derivation cohort. That makes it closer to a prediction score built from anthropometric inputs than to a purely anthropometric index. ARI [R5] was likewise built with an outcome (mortality) in mind.

**Consequences.**
- Derivation-cohort comparisons with indices that use no outcome information are optimistic. In OMRI's case nested cross-validation estimated this optimism at ≤ 0.001 AUC, so it is small, but the conceptual point stands.
- The composite cannot be treated as an independent biological construct.
- Validation against the same outcomes that informed the weights tests reproducibility and transportability, not construct validity.

No published method reviewed here combines allometric residuals of weight, waist and hip, chosen to be near-orthogonal, with outcome-derived weights, and then validates frozen weights in another survey cycle. This is a modest methodological contribution, not a new physiological finding.

## 4. Calibration and transportability

**Calibration must be assessed separately from discrimination** for any model that displays absolute probabilities [7].

**Calibration hierarchy** [N11]:
- calibration-in-the-large (mean risk);
- weak calibration (intercept and slope);
- moderate calibration (agreement across the risk range).

Moderate calibration is the realistic target, and flexible assessment is unreliable in small samples [N11].

**When a model moves to a new setting:**
- Poor calibration may reflect differences in case mix rather than model failure. A framework separates reproducibility (similar case mix) from transportability (different case mix) [N12].
- Simple intercept or slope updating can restore calibration without changing discrimination [8].
- An external validation requires data independent of the development data [N13]. A different cycle of the same survey, with the same sampling frame and laboratory network, is better described as temporal validation.

These sources support the manuscript's framing:
- the 2017–2020 analysis is temporal, not external, validation;
- OMRI-Clinical's under-prediction is a calibration-in-the-large problem with preserved discrimination;
- updating is possible, but choosing the target population is a substantive decision.

## 5. Reclassification statistics

- Category-free NRI is inflated and difficult to interpret [13].
- NRI and IDI can reward miscalibrated models [14].

The NRI values for OMRI over WHtR (up to 0.47 alongside AUC differences ≤ 0.008) should be reported only as secondary results with this caveat, as the current manuscript does.

## 6. Reporting standards

- **STROBE** applies to the cross-sectional design [N10].
- **TRIPOD+AI** applies because OMRI-Clinical is a regression-based diagnostic model of current status, developed and then evaluated [N9]. TRIPOD+AI replaces TRIPOD 2015 [10] and covers regression models as well as machine learning.

The checklist drafts are in `OMRI_REPORTING_CHECKLISTS.md`.

---

## 7. Gap analysis: what OMRI can and cannot claim to add

| Gap in existing literature | Does OMRI address it? | Evidence and limits |
|---|---|---|
| Size-conditional measures of waist and hip with data-derived (allometric) exponents | Partly | OMRI uses survey-weighted allometric residuals; ABSI and HI do the same for single dimensions [1, R5]. Incremental, not new. |
| A single score combining weight, waist and hip dimensions that are nearly uncorrelated | Yes, descriptively | Near-orthogonality is largely a property of the sequential regression design and does not show biological independence. |
| Better discrimination than WHtR | **No** | WHtR alone beats OMRI-Anthro alone on 6/7 endpoints. With age and sex modelled, gains are ≤ 0.008 and not significant in temporal validation. |
| Better discrimination than BMI | Partly | Statistically supported for full MetS and diabetes only. |
| Inverse hip dimension in a US national sample | Consistent with prior work | Agrees with [N3–N5, N7]; contrary or sex-limited findings exist [N6, N8]. Cross-sectional association only. |
| Calibrated probability of current trait clustering | Within 2021–2023 only | Under-predicts in 2017–2020 (O/E 1.067 as measured; 1.097 TG-harmonised), in adults under 40 and in Non-Hispanic Asian adults. |
| Frozen-parameter temporal validation with design-based inference | Yes | Strict frozen application, PSU bootstrap, design df. A methodological strength, not evidence of external validity. |
| Prospective prediction of disease | **No** | Cross-sectional data only. |
| External validation outside NHANES | **No** | Required [N13]. |

## 8. Suggested framing for the Introduction (no new claims)

1. BMI ignores fat distribution, and WHtR is an established, simple screening measure [2].
2. Allometric indices adjust waist (ABSI) and hip (HI) for body size [1, R5, 3]. Shape scales with stature [N14].
3. Hip circumference conditional on size and waist has been inversely associated with cardiometabolic risk in several cohorts, though not consistently [N3–N8].
4. It is unclear whether a composite of size-conditional dimensions adds to WHtR or BMI when evaluated with strict frozen-parameter validation and complex-survey inference.
5. Objective: to derive such a composite in NHANES 2021–2023, evaluate it in NHANES 2017–2020 without refitting, and report discrimination and calibration against conventional indices modelled the same way.

The Introduction should not claim that OMRI is the first composite of this kind, and should not describe the hip association as protective.
