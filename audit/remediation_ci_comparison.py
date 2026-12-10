#!/usr/bin/env python3
"""Remediation R1: original (percentile) versus corrected (design-based t) confidence intervals.

Reads the pre-remediation outputs preserved in audit/remediation_outputs/baseline/ and the outputs of a
fresh run (Phase 2, Phase 3 and audit/manuscript_reconciliation_analyses.py), and for every bootstrap
confidence interval the pipeline writes it reports:

  original estimate and CI, corrected estimate and CI, absolute and relative change in width,
  variance-estimation method, design degrees of freedom and CI scale.

It also asserts the two facts that make the comparison a pure change of method:
  * every point estimate is unchanged (|diff| <= 1e-12), and
  * the percentile limits recomputed in the fresh run (ci_pct_*) equal the original limits, i.e. the
    corrected CIs use exactly the same Rao-Wu replicates as the original ones.

Outputs (audit/remediation_outputs/ci/):
  ci_comparison_all.csv        one row per interval
  ci_comparison_summary.csv    width ratios by file, cohort design df and CI scale
  ci_identity_checks.csv       the two assertions above, per file

Usage (repository root, after the pipeline):  python3 audit/remediation_ci_comparison.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
BASE = ROOT / "audit" / "remediation_outputs" / "baseline"
OUT = ROOT / "audit" / "remediation_outputs" / "ci"
P3, P2, MO = "NHANES_2021_2023_phase3", "NHANES_2021_2023_phase2", "manuscript_outputs"
NEW_DIR = {P3: ROOT / P3, P2: ROOT / P2, MO: ROOT / "audit" / MO}

# (folder, file, key columns, [(estimate, ci_low, ci_high, pct_low, pct_high)], ci_scale_col or fixed scale)
SPECS = [
    (P3, "stage1_clinical_oof_auc.csv", ["endpoint", "group", "model"], [("oof_auc", "ci_low", "ci_high", "ci_pct_low", "ci_pct_high")]),
    (P3, "stage1_nri_idi_vs_bmi_whtr.csv", ["endpoint", "reference"],
     [("nri", "nri_ci_low", "nri_ci_high", "nri_ci_pct_low", "nri_ci_pct_high"),
      ("idi", "idi_ci_low", "idi_ci_high", "idi_ci_pct_low", "idi_ci_pct_high")]),
    (P3, "stage2_2021_normal_bmi_auc.csv", ["subgroup", "endpoint", "predictor"], [("auc", "ci_low", "ci_high", "ci_pct_low", "ci_pct_high")]),
    (P3, "stage2_2017_normal_bmi_auc.csv", ["subgroup", "endpoint", "predictor"], [("auc", "ci_low", "ci_high", "ci_pct_low", "ci_pct_high")]),
    (P3, "stage3_external_validation_auc.csv", ["cohort", "endpoint", "eval_type", "model"], [("auc", "ci_low", "ci_high", "ci_pct_low", "ci_pct_high")]),
    (P3, "stage3_external_transported_auc_differences.csv", ["endpoint", "comparison"],
     [("auc_difference", "diff_ci_low", "diff_ci_high", "diff_ci_pct_low", "diff_ci_pct_high")]),
    (P3, "stage3_frozen_omri_clinical_calibration.csv", ["cohort", "metric"], [("estimate", "ci_low", "ci_high", "ci_pct_low", "ci_pct_high")]),
    (P3, "stage3_frozen_validation_metrics.csv", ["cohort", "endpoint", "model", "metric"], [("estimate", "ci_low", "ci_high", "ci_pct_low", "ci_pct_high")]),
    (P3, "stage3_frozen_validation_thresholds.csv", ["cohort", "endpoint", "model", "threshold", "metric"],
     [("estimate", "ci_low", "ci_high", "ci_pct_low", "ci_pct_high")]),
    (P3, "stage3_frozen_validation_nri_idi.csv", ["cohort", "endpoint", "comparison"],
     [("nri", "nri_ci_low", "nri_ci_high", "nri_ci_pct_low", "nri_ci_pct_high"),
      ("idi", "idi_ci_low", "idi_ci_high", "idi_ci_pct_low", "idi_ci_pct_high")]),
    (P3, "stage3_frozen_validation_calibration_deciles.csv", ["cohort", "endpoint", "model", "decile"],
     [("observed", "observed_ci_low", "observed_ci_high", "observed_ci_pct_low", "observed_ci_pct_high")]),
    (P3, "omri_clinical_calibration_metrics.csv", ["cohort", "metric"], [("estimate", "ci_low", "ci_high", "ci_pct_low", "ci_pct_high")]),
    (P3, "omri_clinical_calibration_subgroups.csv", ["cohort", "subgroup", "metric"], [("estimate", "ci_low", "ci_high", "ci_pct_low", "ci_pct_high")]),
    (P3, "omri_clinical_calibration_deciles.csv", ["cohort", "decile"],
     [("observed", "observed_ci_low", "observed_ci_high", "observed_ci_pct_low", "observed_ci_pct_high")]),
    (P3, "nested_cv_auc.csv", ["endpoint", "approach", "model"], [("auc", "ci_low", "ci_high", "ci_pct_low", "ci_pct_high")]),
    (P3, "nested_cv_auc_differences.csv", ["endpoint", "comparison"], [("auc_difference", "ci_low", "ci_high", "ci_pct_low", "ci_pct_high")]),
    (P3, "nested_cv_normal_bmi.csv", ["endpoint", "approach", "model"], [("auc", "ci_low", "ci_high", "ci_pct_low", "ci_pct_high")]),
    (MO, "omri_clinical_cross_endpoint.csv", ["cohort", "endpoint"], [("auc", "ci_low", "ci_high", "ci_pct_low", "ci_pct_high")]),
    (MO, "pure_score_paired_auc.csv", ["cohort", "population", "endpoint", "comparator"],
     [("auc_omri_anthro", "auc_omri_anthro_ci_low", "auc_omri_anthro_ci_high", "auc_omri_anthro_ci_pct_low", "auc_omri_anthro_ci_pct_high"),
      ("auc_comparator", "auc_comparator_ci_low", "auc_comparator_ci_high", "auc_comparator_ci_pct_low", "auc_comparator_ci_pct_high"),
      ("difference", "diff_ci_low", "diff_ci_high", "diff_ci_pct_low", "diff_ci_pct_high")]),
]


def cohort_df(row: pd.Series, fname: str) -> int:
    """Design df of the cohort a row belongs to (verified per analysis sample: 15 and 25)."""
    text = " ".join(str(v) for v in row.values) + " " + fname
    return 25 if "2017" in text else 15


def row_df(r: pd.Series, keys: list[str], fname: str) -> int:
    """The design df the pipeline itself recorded for the row; else inferred from the cohort label."""
    for c in ("design_df_new", "design_df"):
        if c in r.index and pd.notna(r[c]):
            return int(r[c])
    return cohort_df(r[keys], fname)


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    rows, checks = [], []
    for folder, fname, keys, ests in SPECS:
        old = pd.read_csv(BASE / folder / fname)
        new = pd.read_csv(NEW_DIR[folder] / fname)
        if "metric" in keys:  # absolute-error summaries carry no CI
            old, new = old[old["metric"].notna()], new[new["metric"].notna()]
        if "model" in keys:  # NRI/IDI rows embed their p value in the label; match on the label without it
            for t in (old, new):
                t["model"] = t["model"].astype(str).str.replace(r"\(p[^)]*\)", "", regex=True)
        m = old.merge(new, on=keys, suffixes=("_orig", "_new"), validate="one_to_one")
        if len(m) != len(old) or len(m) != len(new):
            raise AssertionError(f"{fname}: rows do not match ({len(old)} vs {len(new)} vs {len(m)})")
        for est, lo, hi, plo, phi in ests:
            e0, e1 = m[f"{est}_orig"], m[f"{est}_new"]
            lo0, hi0 = (m[f"{lo}_orig"], m[f"{hi}_orig"])
            lo1, hi1 = (m[f"{lo}_new"], m[f"{hi}_new"])
            has_ci = lo0.notna() & hi0.notna()
            est_dev = float(np.nanmax(np.abs(e0 - e1))) if len(m) else 0.0
            pct_dev = np.nan
            if plo in new.columns:
                pl = m[plo] if plo in m.columns else m[f"{plo}_new"]
                ph = m[phi] if phi in m.columns else m[f"{phi}_new"]
                ok = has_ci & pl.notna()
                pct_dev = float(np.nanmax(np.abs(np.r_[(pl - lo0)[ok], (ph - hi0)[ok]]))) if ok.any() else np.nan
            checks.append({"file": fname, "estimate_column": est, "rows": int(has_ci.sum()),
                           "max_abs_point_estimate_change": est_dev, "max_abs_original_vs_recomputed_percentile": pct_dev})
            if est_dev > 1e-12:
                raise AssertionError(f"{fname}:{est}: point estimates changed by {est_dev}")
            if np.isfinite(pct_dev) and pct_dev > 1e-12:
                raise AssertionError(f"{fname}:{est}: replicates differ from the original run ({pct_dev})")
            scale_col = "ci_scale" if "ci_scale" in m.columns else ("ci_scale_new" if "ci_scale_new" in m.columns else None)
            for i in np.where(has_ci)[0]:
                r = m.iloc[i]
                w0, w1 = hi0.iloc[i] - lo0.iloc[i], hi1.iloc[i] - lo1.iloc[i]
                rows.append({
                    "file": fname, "key": " | ".join(str(r[k]) for k in keys), "statistic": est,
                    "estimate": e1.iloc[i], "original_ci_low": lo0.iloc[i], "original_ci_high": hi0.iloc[i],
                    "corrected_ci_low": lo1.iloc[i], "corrected_ci_high": hi1.iloc[i],
                    "original_width": w0, "corrected_width": w1, "abs_width_change": w1 - w0,
                    "rel_width_change_pct": 100.0 * (w1 / w0 - 1.0) if w0 > 0 else np.nan,
                    "original_method": "Rao-Wu PSU bootstrap, percentile interval (normal-equivalent reference)",
                    "corrected_method": "Rao-Wu PSU bootstrap SE, t(design df) interval",
                    "design_df": row_df(r, keys, fname),
                    "ci_scale": (r[scale_col] if scale_col and isinstance(r[scale_col], str)
                                 else ("logit" if est == "observed" else "identity")),
                    "zero_excluded_original": False, "zero_excluded_corrected": False,
                })

    # recalibration proposal parameters (JSON) and the Phase 2 weight-exponent bootstrap CI
    pj0 = json.loads((BASE / P3 / "omri_clinical_recalibration_proposal.json").read_text())["parameters"]
    pj1 = json.loads((ROOT / P3 / "omri_clinical_recalibration_proposal.json").read_text())["parameters"]
    for meth in ("M1", "M2"):
        for par in ("a", "b") if meth == "M2" else ("a",):
            e = pj1[meth]["estimated_in_2017_2020"][par]
            l0, h0 = pj0[meth]["estimated_in_2017_2020"][f"{par}_ci95"]
            l1, h1 = pj1[meth]["estimated_in_2017_2020"][f"{par}_ci95"]
            rows.append({"file": "omri_clinical_recalibration_proposal.json", "key": f"{meth} estimated in 2017-2020",
                         "statistic": par, "estimate": e, "original_ci_low": l0, "original_ci_high": h0,
                         "corrected_ci_low": l1, "corrected_ci_high": h1, "original_width": h0 - l0,
                         "corrected_width": h1 - l1, "abs_width_change": (h1 - l1) - (h0 - l0),
                         "rel_width_change_pct": 100 * ((h1 - l1) / (h0 - l0) - 1),
                         "original_method": "Rao-Wu PSU bootstrap, percentile interval (normal-equivalent reference)",
                         "corrected_method": "Rao-Wu PSU bootstrap SE, t(design df) interval", "design_df": 25,
                         "ci_scale": "identity", "zero_excluded_original": False, "zero_excluded_corrected": False})
    allo0 = pd.read_csv(BASE / P2 / "bootstrap_allometric_stability.csv", index_col=0)
    allo1 = pd.read_csv(ROOT / P2 / "bootstrap_allometric_stability.csv", index_col=0)
    comp = pd.read_csv(ROOT / P2 / "allometric_models_comparison.csv")
    est = comp.loc[(comp["equation"] == "Weight") & (comp["term"] == "ln_H") & (comp["age_sex_mode"] == "spline_int"), "svy_beta"]
    if len(est):
        e = float(est.iloc[0])
        hw = float(allo1.loc["W_lnH", "t_halfwidth_design_df"])
        l0, h0 = float(allo0.loc["W_lnH", "p2_5"]), float(allo0.loc["W_lnH", "p97_5"])
        rows.append({"file": "bootstrap_allometric_stability.csv", "key": "weight equation", "statistic": "ln H exponent",
                     "estimate": e, "original_ci_low": l0, "original_ci_high": h0, "corrected_ci_low": e - hw,
                     "corrected_ci_high": e + hw, "original_width": h0 - l0, "corrected_width": 2 * hw,
                     "abs_width_change": 2 * hw - (h0 - l0), "rel_width_change_pct": 100 * (2 * hw / (h0 - l0) - 1),
                     "original_method": "Rao-Wu PSU bootstrap, percentile interval", "corrected_method":
                     "Rao-Wu PSU bootstrap SE, t(design df) interval", "design_df": int(allo1.loc["W_lnH", "design_df"]),
                     "ci_scale": "identity", "zero_excluded_original": True, "zero_excluded_corrected": True})

    allr = pd.DataFrame(rows)
    allr.to_csv(OUT / "ci_comparison_all.csv", index=False)
    pd.DataFrame(checks).to_csv(OUT / "ci_identity_checks.csv", index=False)
    g = allr.groupby(["design_df", "ci_scale"])["rel_width_change_pct"]
    summ = g.describe(percentiles=[0.05, 0.5, 0.95]).reset_index()
    by_file = allr.groupby(["file", "design_df"])["rel_width_change_pct"].median().reset_index(name="median_rel_width_change_pct")
    # does the CI exclude the null value of the statistic? (0 for differences, intercepts, NRI, IDI;
    # 1 for O/E ratios, odds ratios and calibration slopes). AUCs, proportions and Brier scores have no
    # tested null here and are skipped.
    def null_of(r):
        k = str(r["key"]).split(" | ")[-1] if r["file"].startswith(("stage3_frozen_validation_metrics", "omri_clinical_calibration",
                                                                     "stage3_frozen_omri")) else ""
        if r["statistic"] in ("auc_difference", "difference", "nri", "idi", "a"):
            return 0.0
        if r["statistic"] == "b" or k in ("calibration_slope", "O_E_ratio"):
            return 1.0
        if k in ("calibration_intercept", "calibration_in_the_large"):
            return 0.0
        return np.nan
    allr["null_value"] = allr.apply(null_of, axis=1)
    t = allr["null_value"].notna()
    allr["null_excluded_original"] = t & ((allr["original_ci_low"] > allr["null_value"]) | (allr["original_ci_high"] < allr["null_value"]))
    allr["null_excluded_corrected"] = t & ((allr["corrected_ci_low"] > allr["null_value"]) | (allr["corrected_ci_high"] < allr["null_value"]))
    allr = allr.drop(columns=["zero_excluded_original", "zero_excluded_corrected"])
    allr.to_csv(OUT / "ci_comparison_all.csv", index=False)
    flips = allr[t & (allr["null_excluded_original"] != allr["null_excluded_corrected"])]
    summ.to_csv(OUT / "ci_comparison_summary.csv", index=False)
    by_file.to_csv(OUT / "ci_comparison_by_file.csv", index=False)
    flips.to_csv(OUT / "ci_zero_exclusion_changes.csv", index=False)
    print(f"intervals compared: {len(allr)}; point estimates unchanged; replicates identical")
    print(summ.to_string(index=False))
    print(f"intervals whose exclusion of the null value changed: {len(flips)}")
    for _, r in flips.iterrows():
        print(f"  {r['file']}: {r['key']} [{r['statistic']}] {r['estimate']:.4f}: "
              f"({r['original_ci_low']:.4f}, {r['original_ci_high']:.4f}) -> ({r['corrected_ci_low']:.4f}, {r['corrected_ci_high']:.4f})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
