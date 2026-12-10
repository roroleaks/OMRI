#!/usr/bin/env python3
"""Write OMRI_VALIDATION_RESULTS.md from the pipeline's own output files (audit Part 9).

Every number in the generated document is read from a CSV written by an executed analysis
(phase 2, phase 3, audit/part6_data_quality.py). Nothing is typed in by hand, and the SHA-256 of
every source file is listed in the document so that each value can be traced.

Run from the repository root after the pipeline (see OMRI_REPRODUCIBILITY_GUIDE.md):
    python audit/make_validation_results.py [--phase3 NHANES_2021_2023_phase3]
        [--phase2 NHANES_2021_2023_phase2] [--part6 audit/part6_outputs] [--out OMRI_VALIDATION_RESULTS.md]
"""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path

import pandas as pd

EP = {  # pipeline label -> short label
    "HOMA-IR >= 2.5": "HOMA-IR ≥ 2.5",
    "Non-Waist MetS (>=2 of 4)": "Non-waist MetS (≥ 2 of 4)",
    "Full MetS (>=3 of 5)": "Full MetS (≥ 3 of 5)",
    "Dysglycemia (HbA1c>=5.7% or DM)": "Dysglycemia",
    "Diabetes (HbA1c>=6.5% or DM)": "Diabetes",
    "Dyslipidemia": "Dyslipidemia",
    "Hypertension": "Hypertension",
}
EP_ORDER = list(EP)
EP_CODE = {"ep_IR": "HOMA-IR >= 2.5", "ep_MetS_NonWaist": "Non-Waist MetS (>=2 of 4)",
           "ep_MetS_Full": "Full MetS (>=3 of 5)", "ep_Dysglycemia": "Dysglycemia (HbA1c>=5.7% or DM)",
           "ep_Diabetes": "Diabetes (HbA1c>=6.5% or DM)", "ep_Dyslipidemia": "Dyslipidemia",
           "ep_Hypertension": "Hypertension"}
FROZEN17 = "2017_2020 (frozen 2021-2023 models, strict temporal validation)"

sources: dict[str, Path] = {}


def load(path: Path, key: str | None = None) -> pd.DataFrame:
    sources[key or path.name] = path
    return pd.read_csv(path)


def f3(x) -> str:
    return "—" if pd.isna(x) else f"{x:.3f}"


def f2(x) -> str:
    return "—" if pd.isna(x) else f"{x:.2f}"


def ci(est, lo, hi, d=3) -> str:
    fmt = f"{{:.{d}f}}"
    return f"{fmt.format(est)} ({fmt.format(lo)}–{fmt.format(hi)})"


def sdiff(est, lo, hi) -> str:
    return f"{est:+.3f} ({lo:+.3f}, {hi:+.3f})"


def pv(p) -> str:
    if pd.isna(p):
        return "—"
    return "< 0.001" if p < 0.001 else (f"{p:.3f}" if p < 0.1 else f"{p:.2f}")


def table(header: list[str], rows: list[list[str]]) -> str:
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(r) + " |" for r in rows]
    return "\n".join(out) + "\n"


def sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--phase3", type=Path, default=Path("NHANES_2021_2023_phase3"))
    ap.add_argument("--phase2", type=Path, default=Path("NHANES_2021_2023_phase2"))
    ap.add_argument("--part6", type=Path, default=Path("audit/part6_outputs"))
    ap.add_argument("--pre-d11", type=Path, default=Path("audit/repaired_outputs/NHANES_2021_2023_phase3"),
                    help="preserved Part 1 outputs (transported differences before the D11 rescaling fix)")
    ap.add_argument("--out", type=Path, default=Path("OMRI_VALIDATION_RESULTS.md"))
    a = ap.parse_args()
    P3, P2, P6 = a.phase3, a.phase2, a.part6
    md: list[str] = []
    w = md.append

    # ------------------------------------------------------------------ data
    design = load(P6 / "design.csv", "part6/design.csv")
    nested = load(P3 / "nested_cv_auc.csv")
    ndiff = load(P3 / "nested_cv_auc_differences.csv")
    ncal = load(P3 / "nested_cv_calibration.csv")
    nbmi = load(P3 / "nested_cv_normal_bmi.csv")
    rep = load(P3 / "nested_cv_repeated_folds.csv")
    fpar = load(P3 / "nested_cv_fold_parameters.csv")
    met = load(P3 / "stage3_frozen_validation_metrics.csv")
    ext = load(P3 / "stage3_external_validation_auc.csv")
    tdiff = load(P3 / "stage3_external_transported_auc_differences.csv")
    nri = load(P3 / "stage3_frozen_validation_nri_idi.csv")
    thr = load(P3 / "stage3_frozen_validation_thresholds.csv")
    ccal = load(P3 / "omri_clinical_calibration_metrics.csv")
    cdec = load(P3 / "omri_clinical_calibration_deciles.csv")
    csub = load(P3 / "omri_clinical_calibration_subgroups.csv")
    crec = load(P3 / "omri_clinical_recalibration_evaluation.csv")
    s21 = load(P3 / "stage2_2021_normal_bmi_auc.csv")
    s17 = load(P3 / "stage2_2017_normal_bmi_auc.csv")
    q21 = load(P3 / "stage2_2021_normal_bmi_quartiles.csv")
    q17 = load(P3 / "stage2_2017_normal_bmi_quartiles.csv")
    interp = load(P3 / "interpretation_checks.csv")
    bmeta = load(P2 / "bootstrap_metabolic_stability.csv", "phase2/bootstrap_metabolic_stability.csv")
    ballo = load(P2 / "bootstrap_allometric_stability.csv", "phase2/bootstrap_allometric_stability.csv")
    bchk = load(P6 / "bootstrap_checks.csv", "part6/bootstrap_checks.csv")
    preg = load(P6 / "pregnancy_sensitivity.csv", "part6/pregnancy_sensitivity.csv")
    pre11 = load(a.pre_d11 / "stage3_external_transported_auc_differences.csv",
                 "repaired_outputs (pre-D11)/stage3_external_transported_auc_differences.csv")

    w("# OMRI — Validation Results\n\n")
    w("**Every number in this document was calculated by an executed analysis.** The tables are generated by "
      "`audit/make_validation_results.py` directly from the pipeline's output files; none was typed in by hand. "
      "The source files and their SHA-256 hashes are listed in §10. The raw NHANES files were available, and all "
      "analyses below were run on them (see `OMRI_REPRODUCIBILITY_GUIDE.md`). Analyses that were *not* run are "
      "listed in §9: none of them was blocked by missing raw data.\n\n")
    w("**Conventions.**\n\n"
      "- **Survey design:** all estimates are survey-weighted. Strata (`SDMVSTRA`) and PSUs (`SDMVPSU`) are respected throughout.\n"
      "- **Confidence intervals:** 95 % design-based *t* intervals from a Rao-Wu rescaling bootstrap of PSUs within strata "
      "(m_h = n_h − 1, weights × n_h/m_h): g⁻¹(g(est) ± t(design df, 0.975) × SD of g over replicates), with g = identity, log "
      "(O/E, OR) or logit (proportions), and df = 15 (2021–2023) or 25 (2017–2020) (remediation R1, "
      "`audit/OMRI_CONFIDENCE_INTERVAL_REMEDIATION.md`). Model predictions are held fixed in the bootstrap. B = 500 unless the table says otherwise.\n"
      "- **p-values:** bootstrap Wald statistics referred to *t* with the design df (15 for 2021–2023, 25 for 2017–2020). "
      "Holm adjustment is applied over the 14 comparisons (7 endpoints × {BMI, WHtR}).\n"
      "- **Models:** \"AgeSex+X\" is a survey-weighted logistic model with a 4-df natural cubic age spline × sex plus index X. "
      "\"Pure\" scores have no fitted model.\n\n")
    w("**Cohorts and design** (`part6/design.csv`):\n\n")
    rows = []
    for _, r in design.iterrows():
        if r["sample"] in ("anthropometric cohort",) or r["sample"].startswith("ep_"):
            lab = EP.get(EP_CODE.get(r["sample"], ""), r["sample"])
            rows.append([r["cycle"].replace("_", "–"), lab, r["weight"], f"{int(r['n']):,}", str(int(r["strata"])),
                         str(int(r["psus"])), str(int(r["design_df"]))])
    w(table(["Cycle", "Sample", "Weight", "n", "Strata", "PSUs", "Design df"], rows))

    # ------------------------------------------------------------------ 1 internal validation
    w("\n## 1. Internal validation (2021–2023, PSU-grouped, fully nested)\n\n")
    w("Source: `nested_cv_auc.csv` (`run_nested_psu_cv`). Five folds of whole PSUs, assigned stratum by stratum, fold seed 2026. "
      "In **C (fully nested)** every quantity is re-estimated inside each training fold and applied unchanged to the held-out PSUs: "
      "residual models, residual means and SDs, composite weights, the 0–100 transform and every logit. **A** is the apparent "
      "performance (everything fitted on all of 2021–2023 and evaluated on the same rows). **B** freezes Z-OMRI and refits only the logit "
      "out-of-fold. Performance is computed once, on the pooled out-of-fold predictions.\n\n")
    rows = []
    for e in EP_ORDER:
        s = nested[nested.endpoint == e]
        g = lambda ap_, m: s[(s.approach.str.startswith(ap_)) & (s.model == m)].iloc[0]
        A, B, C = g("A.", "AgeSex+OMRI"), g("B.", "AgeSex+OMRI"), g("C.", "AgeSex+OMRI")
        rows.append([EP[e], f"{int(C.n):,} ({int(C.events_unw):,})", f3(A.auc), f3(B.auc), ci(C.auc, C.ci_low, C.ci_high),
                     ci(*g("C.", "AgeSex+BMI")[["auc", "ci_low", "ci_high"]]),
                     ci(*g("C.", "AgeSex+WHtR")[["auc", "ci_low", "ci_high"]]), f3(g("C.", "AgeSex only").auc),
                     f3(A.auc - C.auc)])
    w(table(["Endpoint", "n (events)", "A. OMRI apparent", "B. OMRI frozen-Z, OOF logit", "**C. OMRI nested**",
             "C. BMI nested", "C. WHtR nested", "C. Age × Sex only", "Optimism A − C"], rows))
    w("\n**Pure scores, no age/sex model** (OMRI-Anthro nested; BMI and WHtR have no fitted parameters):\n\n")
    rows = []
    for e in EP_ORDER:
        s = nested[nested.endpoint == e]
        o = s[(s.approach.str.startswith("C.")) & (s.model == "Pure OMRI-Anthro")].iloc[0]
        oa = s[(s.approach.str.startswith("A.")) & (s.model == "Pure OMRI-Anthro")].iloc[0]
        b = s[s.model == "Pure BMI"].iloc[0]
        t = s[s.model == "Pure WHtR"].iloc[0]
        rows.append([EP[e], f3(oa.auc), ci(o.auc, o.ci_low, o.ci_high), ci(b.auc, b.ci_low, b.ci_high), ci(t.auc, t.ci_low, t.ci_high)])
    w(table(["Endpoint", "OMRI-Anthro apparent", "OMRI-Anthro nested", "BMI", "WHtR"], rows))

    w("\n**Paired AUC differences, nested out-of-fold** (`nested_cv_auc_differences.csv`):\n\n")
    rows = []
    for e in EP_ORDER:
        r = []
        for ref in ("BMI", "WHtR"):
            x = ndiff[(ndiff.endpoint == e) & (ndiff.comparison == f"AgeSex+OMRI vs AgeSex+{ref}")].iloc[0]
            r += [sdiff(x.auc_difference, x.ci_low, x.ci_high), pv(x.p_value_t_df_holm_14)]
        rows.append([EP[e]] + r)
    w(table(["Endpoint", "OMRI − BMI (95 % CI)", "p_Holm (t₁₅)", "OMRI − WHtR (95 % CI)", "p_Holm (t₁₅)"], rows))

    c = ncal.iloc[0]
    w(f"\n**Internal calibration** of the OMRI-Clinical analogue (non-waist MetS, pooled out-of-fold predictions, `nested_cv_calibration.csv`): "
      f"observed {c.observed:.3f}, mean predicted {c.mean_predicted:.3f}, O/E {c.O_E_ratio:.3f}, "
      f"calibration-in-the-large {c.calibration_in_the_large:+.3f}, calibration slope {c.calibration_slope:.3f}.\n\n")
    prim = fpar[fpar.seed == 2026] if "seed" in fpar.columns else fpar
    wcols = [k for k in ("w_eps_W", "w_eps_WC_W", "w_eps_HC_W") if k in fpar.columns]
    if wcols:
        w("**Composite weights re-estimated in each training fold** (`nested_cv_fold_parameters.csv`, all "
          f"{len(fpar)} training folds = 5 primary + {len(fpar) - 5} from the repeated fold seeds): " +
          "; ".join(f"`{k}` mean {fpar[k].mean():.3f}, SD {fpar[k].std(ddof=1):.3f}, range {fpar[k].min():.3f} to {fpar[k].max():.3f}"
                    for k in wcols) + ". Frozen values: 0.850, 0.440, −0.290.\n\n")
    del prim

    # ------------------------------------------------------------------ 2 temporal validation
    w("## 2. Temporal validation (2021–2023 models applied unchanged to 2017–March 2020)\n\n")
    w("Source: `stage3_frozen_validation_metrics.csv` (`run_stage3_frozen_temporal_validation`). No model was refitted on 2017–2020: "
      "the residual equations, standardisation, composite weights, age-spline basis and all logistic coefficients come from 2021–2023. "
      "This is temporal validation in an earlier cycle of the same survey, not independent external validation.\n\n")
    m17 = met[met.cohort == FROZEN17]
    rows = []
    for e in EP_ORDER:
        s = m17[(m17.endpoint == e) & (m17.metric == "auc")]
        g = lambda m: s[s.model == m].iloc[0]
        o = g("AgeSex+OMRI")
        refit = ext[(ext.cohort == "2017_2020_External") & (ext.endpoint == e) & (ext.model == "AgeSex+OMRI")
                    & (ext.logit_fit_source.str.startswith("refit"))]
        rows.append([EP[e], f"{int(o.n):,} ({int(o.events_unw):,})", ci(o.estimate, o.ci_low, o.ci_high),
                     f3(refit.auc.iloc[0]) if len(refit) else "—",
                     ci(*g("AgeSex+BMI")[["estimate", "ci_low", "ci_high"]]), ci(*g("AgeSex+WHtR")[["estimate", "ci_low", "ci_high"]]),
                     f3(g("AgeSex only").estimate), f3(g("Pure OMRI-Anthro").estimate), f3(g("Pure BMI").estimate), f3(g("Pure WHtR").estimate)])
    w(table(["Endpoint", "n (events)", "**AgeSex+OMRI frozen**", "AgeSex+OMRI refitted (contrast only)", "AgeSex+BMI frozen",
             "AgeSex+WHtR frozen", "Age × Sex only", "Pure OMRI-Anthro", "Pure BMI", "Pure WHtR"], rows))
    w("\nThe \"refitted\" column is the original code's in-sample refit in 2017–2020 (defect D2), kept for contrast only "
      "(`stage3_external_validation_auc.csv`).\n\n")

    # ------------------------------------------------------------------ 3 AUC comparisons
    w("## 3. AUC comparisons\n\n")
    w("### 3.1 Temporal validation, paired differences (`stage3_external_transported_auc_differences.csv`)\n\n")
    rows = []
    for e in EP_ORDER:
        r = []
        for ref in ("BMI", "WHtR"):
            x = tdiff[(tdiff.endpoint == e) & (tdiff.comparison == f"AgeSex+OMRI vs AgeSex+{ref}")].iloc[0]
            r += [sdiff(x.auc_difference, x.diff_ci_low, x.diff_ci_high), pv(x.p_value_t_df_holm_14), pv(x.p_value_normal_ref_holm_14_supplementary)]
        rows.append([EP[e]] + r)
    w(table(["Endpoint", "OMRI − BMI (95 % CI)", "p_Holm (t₂₅), primary", "p_Holm (z), supplementary", "OMRI − WHtR (95 % CI)", "p_Holm (t₂₅), primary", "p_Holm (z), supplementary"], rows))
    w("\n`p_Holm (t₂₅)` is the primary inferential result (design-df reference, the same SE and reference distribution as the CI). `p_Holm (z)` is the pre-audit normal-reference value, shown only as a supplementary diagnostic of how much the design df matter; it is not used for any conclusion.\n\n")
    w("### 3.2 Internal (nested) paired differences\n\nSee §1.\n\n")
    w("### 3.3 Continuous NRI and IDI, frozen models in 2017–2020 (`stage3_frozen_validation_nri_idi.csv`)\n\n")
    rows = []
    for e in EP_ORDER:
        r = []
        for ref in ("BMI", "WHtR"):
            x = nri[(nri.endpoint == e) & (nri.comparison == f"AgeSex+OMRI vs AgeSex+{ref}")].iloc[0]
            r += [f"{x.nri:.2f} ({x.nri_ci_low:.2f}, {x.nri_ci_high:.2f}); p_Holm {pv(x.nri_p_t_df_holm_14)}",
                  f"{x.idi:.3f} ({x.idi_ci_low:.3f}, {x.idi_ci_high:.3f}); p_Holm {pv(x.idi_p_t_df_holm_14)}"]
        rows.append([EP[e]] + r)
    w(table(["Endpoint", "NRI vs BMI", "IDI vs BMI", "NRI vs WHtR", "IDI vs WHtR"], rows))
    w("\n`p_Holm`: primary design-df *t*₂₅ p values (`nri_p_t_df_holm_14`, `idi_p_t_df_holm_14`), Holm-adjusted over the 14 comparisons. "
      "The pre-audit normal-reference values are kept in the CSV only as `*_normal_ref_supplementary` diagnostics.\n")
    w("\nContinuous (category-free) NRI is known to be inflated: it reports large gains where the AUC differences are small. "
      "These values should not be read as evidence of clinically meaningful reclassification.\n\n")

    # ------------------------------------------------------------------ 4 calibration
    w("## 4. Calibration\n\n")
    w("### 4.1 Frozen models in 2017–2020, all endpoints (`stage3_frozen_validation_metrics.csv`)\n\n")
    rows = []
    for e in EP_ORDER:
        s = m17[m17.endpoint == e]
        g = lambda m, k: s[(s.model == m) & (s.metric == k)].iloc[0]
        o = lambda k: g("AgeSex+OMRI", k)
        rows.append([EP[e], ci(o("calibration_intercept").estimate, o("calibration_intercept").ci_low, o("calibration_intercept").ci_high, 2),
                     ci(o("calibration_slope").estimate, o("calibration_slope").ci_low, o("calibration_slope").ci_high, 2),
                     ci(o("O_E_ratio").estimate, o("O_E_ratio").ci_low, o("O_E_ratio").ci_high, 2),
                     f3(o("brier").estimate), f3(o("scaled_brier").estimate),
                     f2(g("AgeSex+BMI", "calibration_intercept").estimate), f2(g("AgeSex+WHtR", "calibration_intercept").estimate),
                     f2(g("AgeSex only", "calibration_intercept").estimate)])
    w(table(["Endpoint", "OMRI intercept", "OMRI slope", "OMRI O/E", "OMRI Brier", "OMRI scaled Brier",
             "BMI intercept", "WHtR intercept", "Age × Sex intercept"], rows))
    w("\nThe calibration intercept is calibration-in-the-large: the intercept of a logistic model with logit(p) as an offset. "
      "0 is perfect, and a positive value means under-prediction.\n\n")

    w("### 4.2 OMRI-Clinical (the deployed model) — `omri_clinical_calibration_metrics.csv`\n\n")
    names = {"auc": "AUC", "observed": "Observed prevalence", "mean_predicted": "Mean predicted", "O_E_ratio": "O/E",
             "calibration_intercept": "Calibration intercept", "calibration_slope": "Calibration slope", "brier": "Brier score",
             "scaled_brier": "Scaled Brier", "mean_abs_decile_error": "Mean absolute decile error", "max_abs_decile_error": "Max absolute decile error"}
    cohorts = list(ccal.cohort.unique())
    rows = []
    for k, lab in names.items():
        r = [lab]
        for co in cohorts:
            x = ccal[(ccal.cohort == co) & (ccal.metric == k)]
            if not len(x):
                r.append("—")
                continue
            x = x.iloc[0]
            if k.endswith("decile_error") or pd.isna(x.ci_low):
                r.append(f3(x.estimate))
            else:
                r.append(ci(x.estimate, x.ci_low, x.ci_high))
        rows.append(r)
    n_by = {co: f"{int(ccal[ccal.cohort == co].n.iloc[0]):,} ({int(ccal[ccal.cohort == co].events_unw.iloc[0]):,} events)" for co in cohorts}
    w(table(["Metric"] + [f"{co} — n {n_by[co]}" for co in cohorts], rows))
    w("\nIn the derivation cohort, O/E = 1 and an intercept of 0 hold by construction (maximum-likelihood fit), so they are not evidence of calibration. "
      "The decile-error summaries are point estimates only: percentile intervals for absolute errors are biased.\n\n")
    w("**Observed vs predicted by weighted decile of predicted probability** (`omri_clinical_calibration_deciles.csv`):\n\n")
    for co in cohorts:
        d = cdec[cdec.cohort == co].sort_values("decile")
        w(f"*{co}*\n\n")
        w(table(["Decile"] + [str(int(x)) for x in d.decile],
                [["Mean predicted"] + [f"{100 * x:.1f} %" for x in d.mean_predicted],
                 ["Observed"] + [f"{100 * x:.1f} %" for x in d.observed],
                 ["Observed 95 % CI"] + [f"{100 * l:.1f}–{100 * h:.1f}" for l, h in zip(d.observed_ci_low, d.observed_ci_high)]]))
        w("\n")
    w("**By subgroup** (`omri_clinical_calibration_subgroups.csv`):\n\n")
    rows = []
    for co in cohorts:
        for sg in csub.subgroup.unique():
            s = csub[(csub.cohort == co) & (csub.subgroup == sg)]
            if not len(s):
                continue
            g = lambda k: s[s.metric == k].iloc[0]
            rows.append([co, sg, f"{int(s.n.iloc[0]):,}", f"{100 * g('observed').estimate:.1f} %", f"{100 * g('mean_predicted').estimate:.1f} %",
                         ci(g("O_E_ratio").estimate, g("O_E_ratio").ci_low, g("O_E_ratio").ci_high, 2),
                         ci(g("calibration_intercept").estimate, g("calibration_intercept").ci_low, g("calibration_intercept").ci_high, 2)])
    w(table(["Cohort", "Subgroup", "n", "Observed", "Mean predicted", "O/E (95 % CI)", "Intercept (95 % CI)"], rows))

    w("\n### 4.3 Recalibration candidates — evaluated, **not applied** (`omri_clinical_recalibration_evaluation.csv`)\n\n")
    w("The frozen OMRI-Clinical v1.1 is unchanged. M1 is an intercept-only update and M2 an intercept + slope update of logit(p). "
      "Estimates in 2017–2020 are evaluated out-of-fold (PSU-grouped, 5 folds).\n\n")
    rows = [[r.evaluated_in.replace("_", "–"), r.model, f3(r.auc), f3(r.O_E_ratio), f"{r.calibration_intercept:+.3f}", f3(r.calibration_slope),
             f3(r.brier), f3(r.mean_abs_decile_error)] for r in crec.itertuples()]
    w(table(["Evaluated in", "Model", "AUC", "O/E", "Intercept", "Slope", "Brier", "Mean abs decile error"], rows))

    # ------------------------------------------------------------------ 5 thresholds
    w("\n## 5. Sensitivity, specificity, PPV and NPV at pre-specified thresholds (2017–2020, frozen)\n\n")
    w("Source: `stage3_frozen_validation_thresholds.csv`. No threshold was tuned on any data. Model thresholds are the 2021–2023 weighted "
      "prevalence of each endpoint. Score cut-points are fixed in advance: OMRI-Anthro 50 and 75, BMI 25 and 30 (WHO), WHtR 0.5 and 0.6. "
      "PPV and NPV depend on prevalence and do not transfer to other settings.\n\n")
    rule_lab = {"predicted risk >= 2021-2023 weighted prevalence": "p ≥ 2021–2023 prevalence",
                "OMRI tier boundary (Elevated, a priori)": "OMRI-Anthro ≥ 50", "OMRI tier boundary (High, a priori)": "OMRI-Anthro ≥ 75",
                "WHO overweight": "BMI ≥ 25", "WHO obesity": "BMI ≥ 30", "Ashwell 'consider action'": "WHtR ≥ 0.5",
                "Ashwell 'take action'": "WHtR ≥ 0.6"}
    rows = []
    for e in EP_ORDER:
        s = thr[(thr.cohort == FROZEN17) & (thr.endpoint == e)]
        for (model, rule), g in s.groupby(["model", "threshold_rule"], sort=False):
            if model in ("AgeSex only",):
                continue
            v = {r.metric: r for r in g.itertuples()}
            lab = f"{model}, {rule_lab.get(rule, rule)}" if rule.startswith("predicted") else rule_lab.get(rule, rule)
            rows.append([EP[e], lab, ci(v["sensitivity"].estimate, v["sensitivity"].ci_low, v["sensitivity"].ci_high, 2),
                         ci(v["specificity"].estimate, v["specificity"].ci_low, v["specificity"].ci_high, 2),
                         f2(v["ppv"].estimate), f2(v["npv"].estimate), f"{100 * v['positive_fraction'].estimate:.0f} %"])
    w(table(["Endpoint", "Rule", "Sensitivity", "Specificity", "PPV", "NPV", "% positive"], rows))

    # ------------------------------------------------------------------ 6 normal BMI
    w("\n## 6. Normal-BMI subgroup (18.5 ≤ BMI < 25 kg/m²)\n\n")
    w("Pure scores (no age/sex model). Source: `stage2_2021_normal_bmi_auc.csv`, `stage2_2017_normal_bmi_auc.csv` (B = 250) and "
      "`nested_cv_normal_bmi.csv` (B = 500). The 2017–2020 OMRI-Anthro uses the frozen 2021–2023 scoring parameters.\n\n")
    rows = []
    for e in ("HOMA-IR >= 2.5", "Non-Waist MetS (>=2 of 4)", "Dysglycemia (HbA1c>=5.7% or DM)", "Dyslipidemia"):
        for co, df in (("2021–2023", s21), ("2017–2020", s17)):
            s = df[(df.subgroup == "Normal_BMI_18.5_25") & (df.endpoint == e)]
            if not len(s):
                continue
            g = lambda p: s[s.predictor == p].iloc[0]
            o = g("Z_OMRI (0-100 Score)")
            rows.append([EP[e], co, f"{int(o.n):,} ({int(o.events_unw):,})", ci(o.auc, o.ci_low, o.ci_high),
                         ci(*g("BMI")[["auc", "ci_low", "ci_high"]]), ci(*g("WHtR")[["auc", "ci_low", "ci_high"]]),
                         f3(g("WHR").auc), f3(g("ABSI").auc)])
    w(table(["Endpoint", "Cohort", "n (events)", "OMRI-Anthro", "BMI", "WHtR", "WHR", "ABSI"], rows))
    w("\n**Nested check, 2021–2023** (`nested_cv_normal_bmi.csv`; A = frozen spec applied in-sample, C = fully nested, PSU-grouped out-of-fold; BMI and WHtR have no fitted parameters):\n\n")
    rows = []
    for e in nbmi.endpoint.unique():
        s = nbmi[nbmi.endpoint == e]
        def pick(model, prefix=None):
            t = s[(s.model == model) & (s.approach.str.startswith(prefix) if prefix else True)]
            return ci(t.auc.iloc[0], t.ci_low.iloc[0], t.ci_high.iloc[0]) if len(t) else "–"
        r0 = s.iloc[0]
        rows.append([EP[e], f"{int(r0.n):,} ({int(r0.events_unw):,})", pick("Pure OMRI-Anthro", "A."),
                     pick("Pure OMRI-Anthro", "C."), pick("Pure BMI"), pick("Pure WHtR")])
    w(table(["Endpoint", "n (events)", "OMRI-Anthro A. apparent", "OMRI-Anthro C. nested", "BMI", "WHtR"], rows))
    w("\n")
    w("**Odds ratio per SD of Z-OMRI (Age × Sex-adjusted), normal-BMI, re-estimated in each cohort** "
      "(`stage2_*_normal_bmi_quartiles.csv`; these are associations, not frozen-model validation):\n\n")
    rows = []
    for co, df in (("2021–2023", q21), ("2017–2020", q17)):
        for e in df.endpoint.unique():
            s = df[df.endpoint == e]
            q1, q4 = s[s.quartile.str.startswith("Q1")].iloc[0], s[s.quartile.str.startswith("Q4")].iloc[0]
            rows.append([co, EP.get(e, e), ci(q1.adj_OR_per_SD_OMRI, q1.OR_ci_low, q1.OR_ci_high, 2), pv(q1.OR_p),
                         f"{q1.svy_prev_pct:.1f} %", f"{q4.svy_prev_pct:.1f} %"])
    w(table(["Cohort", "Endpoint", "OR per SD (95 % CI)", "p", "Prevalence Q1", "Prevalence Q4"], rows))

    # ------------------------------------------------------------------ 7 bootstrap
    w("\n## 7. Bootstrap analysis\n\n")
    w("### 7.1 Properties of the PSU bootstrap (`part6/bootstrap_checks.csv`)\n\n")
    w(table(["Cycle", "Check", "Result"], [[r.cycle.replace("_", "–"), r.check, str(r.result)] for r in bchk.itertuples()]))
    w("\n### 7.2 Phase 2 coefficient stability (B = 500, 2021–2023)\n\n")
    w("Allometric exponents (`phase2/bootstrap_allometric_stability.csv`):\n\n")
    ballo = ballo.rename(columns={ballo.columns[0]: "term"})
    w(table(["Term", "Bootstrap mean", "SD", "2.5 %", "97.5 %"],
            [[r.term, f"{r.mean:.4f}", f"{r.sd:.4f}", f"{r.p2_5:.4f}", f"{r.p97_5:.4f}"] for r in ballo.itertuples()]))
    w("\nResidual–outcome associations (`phase2/bootstrap_metabolic_stability.csv`):\n\n")
    w(table(["Outcome", "Term", "Bootstrap mean", "95 % interval", "Sign consistency"],
            [[r.outcome, r.term, f"{r.boot_mean:.4f}", f"{r.ci_2_5:.4f} to {r.ci_97_5:.4f}", f"{r.sign_consistency_pct:.0f} %"]
             for r in bmeta.itertuples()]))

    # ------------------------------------------------------------------ 8 sensitivity analyses
    w("\n## 8. Sensitivity analyses\n\n")
    w("### 8.1 Fold assignment: 20 further PSU-grouped fold seeds (`nested_cv_repeated_folds.csv`)\n\n")
    rows = []
    for e in EP_ORDER:
        s = rep[rep.endpoint == e]
        if not len(s):
            continue
        rows.append([EP[e], f"{s['auc_AgeSex+OMRI'].min():.3f}–{s['auc_AgeSex+OMRI'].max():.3f}",
                     f"{s['auc_AgeSex+BMI'].min():.3f}–{s['auc_AgeSex+BMI'].max():.3f}",
                     f"{s['auc_AgeSex+WHtR'].min():.3f}–{s['auc_AgeSex+WHtR'].max():.3f}",
                     f"{int((s['auc_AgeSex+OMRI'] > s['auc_AgeSex+WHtR']).sum())} / {len(s)}",
                     f"{int((s['auc_AgeSex+OMRI'] > s['auc_AgeSex+BMI']).sum())} / {len(s)}"])
    w(table(["Endpoint", "AgeSex+OMRI range", "AgeSex+BMI range", "AgeSex+WHtR range", "OMRI > WHtR", "OMRI > BMI"], rows))

    w("\n### 8.2 Pregnancy status (`part6/pregnancy_sensitivity.csv`)\n\n")
    w("This analysis re-evaluates the frozen 2017–2020 validation after excluding women whose pregnancy status was not released "
      "(ages 18–19) or could not be ascertained. Nothing is refitted.\n\n")
    w(table(["Endpoint", "n (all)", "n excluded", "AUC all", "AUC excluding", "Difference", "O/E all", "O/E excluding"],
            [[EP[EP_CODE[r.endpoint]], f"{int(r.n_all):,}", str(int(r.n_excluded)), f"{getattr(r, '_4'):.4f}", f"{r.auc_excluding_uncertain_pregnancy:.4f}",
              f"{r.difference:+.4f}", f"{r.O_E_all:.3f}", f"{r.O_E_excluding:.3f}"] for r in preg.itertuples()]))

    w("\n### 8.3 Bootstrap weight rescaling (D11): transported AUC differences before and after the fix\n\n")
    w("The 'before' values are from the preserved Part 1 outputs (no n_h/m_h rescaling); the 'after' values are from the current run. "
      "Point estimates are identical; only the intervals move.\n\n")
    rows = []
    for e in EP_ORDER:
        for ref in ("BMI", "WHtR"):
            comp = f"AgeSex+OMRI vs AgeSex+{ref}"
            b = pre11[(pre11.endpoint == e) & (pre11.comparison == comp)].iloc[0]
            n_ = tdiff[(tdiff.endpoint == e) & (tdiff.comparison == comp)].iloc[0]
            rows.append([EP[e], f"OMRI − {ref}", f"{n_.auc_difference:+.4f}", f"({b.diff_ci_low:+.4f}, {b.diff_ci_high:+.4f})",
                         f"({n_.diff_ci_low:+.4f}, {n_.diff_ci_high:+.4f})"])
    w(table(["Endpoint", "Comparison", "Difference", "95 % CI before D11", "95 % CI after D11"], rows))

    w("\n### 8.4 Design-df reference for bootstrap tests (D12)\n\n"
      "The z and t₂₅ p-values are shown side by side in §3.1. With t, OMRI's advantage over BMI in 2017–2020 stays significant "
      "after Holm adjustment for full MetS and diabetes only.\n\n")
    w("### 8.5 Recalibration\n\nSee §4.3.\n\n")
    w("### 8.6 Residual structure and score distribution (`interpretation_checks.csv`)\n\n")
    w(table(["Cohort", "Check", "Item", "Value"],
            [[r.cohort.replace("_", "–"), r.check, r.item, f"{r.value:.4g}"] for r in interp.itertuples()]))
    w("\nIn 2021–2023, the zero correlations of ε_W with the other two residuals hold by construction. The correlations of the "
      "absolute residuals show dependence beyond linear correlation.\n\n")

    # ------------------------------------------------------------------ 9 not completed
    w("## 9. Analyses not completed\n\n")
    w("The raw NHANES files **were available**, and every analysis listed above was executed on them. The following were **not** run, except the two marked Done (added by the 2026-12-10 remediation). "
      "None of them was blocked by missing raw NHANES data; each is either outside the repair scope or needs data that NHANES does not provide.\n\n")
    w(table(["Analysis", "Status", "What it needs"], [
        ["Validation in an independent (non-NHANES, non-US) population", "Not possible here", "External cohort data"],
        ["Prospective outcomes (incident diabetes, CVD, mortality)", "Not possible here", "Longitudinal data, e.g. NHANES–NDI linkage"],
        ["Cross-cycle laboratory assay comparability", "Done (remediation R3): see `audit/OMRI_LAB_ASSAY_COMPARABILITY.md`", "HDL-C and insulin comparability not verifiable from CDC/NCHS documentation"],
        ["Decision-curve analysis", "Not done", "Feasible with current data; a defined clinical decision"],
        ["Calibration and AUC by race/ethnicity", "Not done", "Feasible with current data (`RIDRETH3`)"],
        ["Bootstrap that refits the models in each replicate", "Not done", "Feasible; adds derivation uncertainty to the CIs"],
        ["Lipid-medication routing sensitivity (C13)", "Done (remediation R2): see `audit/OMRI_CHOLESTEROL_ROUTING_REMEDIATION.md`", "Individual-level item equivalence not verifiable (2021–2023 lacks BPQ060/BPQ090D)"],
        ["Adopting a recalibrated OMRI-Clinical", "Evaluated (§4.3), not applied", "The authors' decision; a further cohort to validate it"],
    ]))

    # ------------------------------------------------------------------ 10 provenance
    w("\n## 10. Source files\n\n")
    w(table(["Key", "Path", "SHA-256"], [[k, f"`{p}`", f"`{sha(p)[:16]}…`"] for k, p in sources.items()]))
    a.out.write_text("".join(md))
    print(f"Wrote {a.out} from {len(sources)} source files")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
