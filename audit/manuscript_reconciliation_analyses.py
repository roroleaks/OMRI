#!/usr/bin/env python3
"""Manuscript reconciliation analyses (OMRI v1.2, final manuscript reconciliation).

Computes the few manuscript quantities that no pipeline output file contained, from the
participant-level files written by phase3_clinical_and_composite.py. Nothing is refitted: every
score is either a frozen 2021-2023 score already in the participant files (OMRI-Anthro, BMI, WHtR)
or the deployed OMRI-Clinical v1.1 model evaluated by omri_calculator.py.

Outputs (audit/manuscript_outputs/):
  cohort_characteristics.csv       sex split and analytic n per measure, both cycles
  omri_clinical_cross_endpoint.csv the deployed OMRI-Clinical probability scored against every endpoint
  pure_score_paired_auc.csv        paired AUC differences OMRI-Anthro - WHtR and - BMI (pure scores),
                                   whole cohort and normal-BMI subgroup, both cycles
  composite_weight_cosine.csv      cosine similarity of the composite and the non-waist MetS log-odds weights

Uncertainty: Rao-Wu rescaling bootstrap of PSUs within strata (the pipeline's rao_wu_replicates),
B = 500, scores held fixed. 95 % CIs are design-based t intervals (design_t_ci: estimate +/- t(design df) x
replicate SD; remediation R1); the pre-remediation percentile limits are kept in *_pct_* columns. p-values from
boot_wald_p_t (t with the design df);
Holm adjustment within each cohort x population family (7 endpoints x {BMI, WHtR} = 14, or
4 x 2 = 8 for the normal-BMI subgroup). 2021-2023 values are apparent (derivation cohort).

Usage (repository root, after Phase 3):  python3 audit/manuscript_reconciliation_analyses.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import omri_calculator as oc  # noqa: E402
from phase3_clinical_and_composite import (  # noqa: E402
    NESTED_ENDPOINTS, boot_wald_p_t, design_df, design_t_ci, holm_adjust, rao_wu_replicates, svy_auc)

P3 = Path("NHANES_2021_2023_phase3")
OUT = ROOT / "audit" / "manuscript_outputs"
B, SEED = 500, 2027
NORMAL_BMI_ENDPOINTS = ["ep_IR", "ep_MetS_NonWaist", "ep_Dysglycemia", "ep_Dyslipidemia"]
COHORTS = {"2021_2023 (derivation, apparent)": "nhanes_2021_2023_with_omri.csv",
           "2017_2020 (frozen scores, temporal validation)": "nhanes_2017_2020_with_omri.csv"}


def clinical_prob(d: pd.DataFrame) -> np.ndarray:
    return np.array([oc.compute_omri(age=r.RIDAGEYR, sex=2 if r.female == 1 else 1, weight_kg=r.BMXWT,
                                     height_cm=r.BMXHT, waist_cm=r.BMXWAIST, hip_cm=r.BMXHIP)["OMRI_Clinical_0_100"]
                     for r in d.itertuples()]) / 100.0


def boot_aucs(s: pd.DataFrame, ep: str, wc: str, scores: dict[str, np.ndarray]) -> dict[str, np.ndarray]:
    y, w = s[ep].to_numpy(), s[wc].to_numpy()
    st, ps = s["SDMVSTRA"].to_numpy(), s["SDMVPSU"].to_numpy()
    reps = {k: [] for k in scores}
    for ii, mm in rao_wu_replicates(st, ps, B, seed=SEED):
        for k, v in scores.items():
            reps[k].append(svy_auc(y[ii], v[ii], w[ii] * mm))
    return {k: np.asarray(v) for k, v in reps.items()}


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    chars, cross, paired = [], [], []
    for cohort, fname in COHORTS.items():
        d = pd.read_csv(P3 / fname)
        d["OMRI_Clinical"] = clinical_prob(d)
        chars += [
            {"cohort": cohort, "item": "anthropometric cohort n", "value": len(d)},
            {"cohort": cohort, "item": "women n", "value": int((d["female"] == 1).sum())},
            {"cohort": cohort, "item": "men n", "value": int((d["female"] == 0).sum())},
            {"cohort": cohort, "item": "HOMA-IR analytic n (WT_FAST > 0)", "value": int(d["ep_IR"].notna().sum())},
            {"cohort": cohort, "item": "triglyceride n (valid_TG, WT_FAST > 0)",
             "value": int((d["valid_TG"].astype(bool) & (d["WT_FAST"] > 0)).sum())},
            {"cohort": cohort, "item": "survey-weighted mean age (WT_MEC)",
             "value": round(float(np.average(d["RIDAGEYR"], weights=d["WT_MEC"])), 2)},
            {"cohort": cohort, "item": "survey-weighted % women (WT_MEC)",
             "value": round(100 * float(np.average(d["female"], weights=d["WT_MEC"])), 2)},
            {"cohort": cohort, "item": "survey-weighted mean BMI (WT_MEC)",
             "value": round(float(np.average(d["BMI"], weights=d["WT_MEC"])), 2)},
        ]
        for population, sub, eps in (("all adults", d, [e for e, _, _ in NESTED_ENDPOINTS]),
                                     ("normal BMI 18.5-25", d[(d["BMI"] >= 18.5) & (d["BMI"] < 25)], NORMAL_BMI_ENDPOINTS)):
            fam = []
            for ep, wc, label in NESTED_ENDPOINTS:
                if ep not in eps:
                    continue
                s = sub.loc[sub[ep].notna()].reset_index(drop=True)
                y, w = s[ep].to_numpy(), s[wc].to_numpy()
                ddf = design_df(s["SDMVSTRA"].to_numpy(), s["SDMVPSU"].to_numpy())
                scores = {"OMRI-Anthro": s["OMRI_0_100"].to_numpy(), "BMI": s["BMI"].to_numpy(),
                          "WHtR": s["WHtR"].to_numpy()}
                if population == "all adults":
                    scores["OMRI-Clinical"] = s["OMRI_Clinical"].to_numpy()
                point = {k: svy_auc(y, v, w) for k, v in scores.items()}
                reps = boot_aucs(s, ep, wc, scores)
                ci = {k: design_t_ci(point[k], reps[k], ddf) for k in scores}
                if population == "all adults":
                    c = ci["OMRI-Clinical"]
                    cross.append({"cohort": cohort, "endpoint": label, "n": len(s), "events_unw": int(y.sum()),
                                  "auc": point["OMRI-Clinical"], "ci_low": c["ci_low"], "ci_high": c["ci_high"],
                                  "ci_pct_low": c["ci_pct_low"], "ci_pct_high": c["ci_pct_high"], "design_df": ddf})
                for comp in ("WHtR", "BMI"):
                    diff = point["OMRI-Anthro"] - point[comp]
                    bd = reps["OMRI-Anthro"] - reps[comp]
                    cd = design_t_ci(diff, bd, ddf)
                    fam.append({"cohort": cohort, "population": population, "endpoint": label, "n": len(s),
                                "events_unw": int(y.sum()), "auc_omri_anthro": point["OMRI-Anthro"],
                                "auc_omri_anthro_ci_low": ci["OMRI-Anthro"]["ci_low"],
                                "auc_omri_anthro_ci_high": ci["OMRI-Anthro"]["ci_high"],
                                "comparator": comp, "auc_comparator": point[comp],
                                "auc_comparator_ci_low": ci[comp]["ci_low"],
                                "auc_comparator_ci_high": ci[comp]["ci_high"],
                                "difference": diff, "diff_ci_low": cd["ci_low"],
                                "diff_ci_high": cd["ci_high"], "design_df": ddf,
                                "p_t_df": boot_wald_p_t(diff, bd, ddf),
                                "auc_omri_anthro_ci_pct_low": ci["OMRI-Anthro"]["ci_pct_low"],
                                "auc_omri_anthro_ci_pct_high": ci["OMRI-Anthro"]["ci_pct_high"],
                                "auc_comparator_ci_pct_low": ci[comp]["ci_pct_low"],
                                "auc_comparator_ci_pct_high": ci[comp]["ci_pct_high"],
                                "diff_ci_pct_low": cd["ci_pct_low"], "diff_ci_pct_high": cd["ci_pct_high"]})
            ph = holm_adjust(np.array([r["p_t_df"] for r in fam]))
            for r, p in zip(fam, ph):
                r["p_t_df_holm"] = p
                r["holm_family_size"] = len(fam)
            paired += fam

    # composite weights vs the non-waist MetS log-odds weights (both unit vectors from Phase 3)
    cw = pd.read_csv(P3 / "stage3_composite_weights_comparison.csv").set_index("source")
    a = cw.loc["Mean_5_Biomarkers", ["unit_W", "unit_WC", "unit_HC"]].to_numpy(float)
    b = cw.loc["MetS_NonWaist_LogOdds", ["unit_W", "unit_WC", "unit_HC"]].to_numpy(float)
    cos = float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))

    pd.DataFrame(chars).to_csv(OUT / "cohort_characteristics.csv", index=False)
    pd.DataFrame(cross).to_csv(OUT / "omri_clinical_cross_endpoint.csv", index=False)
    pd.DataFrame(paired).to_csv(OUT / "pure_score_paired_auc.csv", index=False)
    pd.DataFrame([{"vector_a": "Mean_5_Biomarkers (frozen composite)", "vector_b": "MetS_NonWaist_LogOdds",
                   "cosine": cos}]).to_csv(OUT / "composite_weight_cosine.csv", index=False)
    print(f"Wrote 4 files to {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
