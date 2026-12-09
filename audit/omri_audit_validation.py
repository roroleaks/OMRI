#!/usr/bin/env python3
"""Independent implementation & validation audit for OMRI (run on real NHANES data).

This script does NOT change the OMRI equation. It checks that the frozen
specification and the deployed calculators reproduce the analysis pipeline,
and it adds the validations the original pipeline did not perform.

Checks
------
A1  Spline: calculator piecewise-polynomial age basis == patsy cr() basis
    carried by the frozen 2021-2023 design (all integer ages 18-80).
A2  Allometric coefficients & standardization: fresh refit == omri_frozen_spec.json.
A3  Composite weights & calibration constants: fresh derivation == spec.
A4  Per-participant parity: omri_calculator.compute_omri() == pipeline Z_OMRI /
    OMRI-Anthro for every participant in both cycles.
A5  OMRI-Clinical logit provenance: refit Non-Waist MetS model on 2021-2023 and
    compare coefficients/predictions with the spec and the calculator.
A6  TRUE external validation of the frozen OMRI-Clinical model on 2017-2020
    (no refitting): discrimination, calibration-in-the-large, calibration slope,
    observed/expected by decile of predicted risk.
A7  Head-to-head with transported (2021-fit, 2017-applied) Age*Sex+index models
    and paired PSU-bootstrap AUC differences, contrasted with the original
    in-sample refit comparison.

Usage (run from a directory containing the NHANES xpt folders that
phase3_clinical_and_composite.py expects):

    python audit/omri_audit_validation.py --code-dir <repo> --out <dir>

Nothing here fabricates data: if an input file is missing the script stops.
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from patsy import build_design_matrices, dmatrix
from scipy import stats


def _load_module(name: str, path: Path):
    # The phase 3 script imports omri_cv from its own folder, so that folder must be importable.
    if str(path.resolve().parent) not in sys.path:
        sys.path.insert(0, str(path.resolve().parent))
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


# ---------------------------------------------------------------------------
# Survey helpers not present in the pipeline
# ---------------------------------------------------------------------------

def logit_offset(y, X, w, offset=None, iters=50):
    """Weighted logistic regression with optional offset (point estimates)."""
    offset = np.zeros(len(y)) if offset is None else offset
    wn = w / w.mean()
    beta = np.zeros(X.shape[1])
    for _ in range(iters):
        eta = np.clip(offset + X @ beta, -30, 30)
        p = 1 / (1 + np.exp(-eta))
        H = (X.T * (wn * p * (1 - p))) @ X
        step = np.linalg.solve(H, X.T @ (wn * (y - p)))
        beta += step
        if np.max(np.abs(step)) < 1e-10:
            break
    return beta


def psu_bootstrap_indices(strata, psu, B, seed):
    """Rao-Wu (mh = nh - 1) PSU bootstrap replicate index sets (uniform weight rescale)."""
    rng = np.random.default_rng(seed)
    groups = []
    for s in np.unique(strata):
        sm = strata == s
        groups.append([np.where(sm & (psu == p))[0] for p in np.unique(psu[sm])])
    for _ in range(B):
        idx = []
        for g in groups:
            for c in rng.integers(0, len(g), size=max(1, len(g) - 1)):
                idx.append(g[c])
        yield np.concatenate(idx)


def calibration_summary(y, p, w, strata, psu, B, seed, svy_auc):
    """Discrimination + calibration of FIXED predictions, with PSU-bootstrap CIs."""
    lp = np.log(p / (1 - p))
    one = np.ones((len(y), 1))

    def _stats(ii):
        yy, pp, ww, ll = y[ii], p[ii], w[ii], lp[ii]
        obs = np.average(yy, weights=ww)
        exp_ = np.average(pp, weights=ww)
        citl = logit_offset(yy, one[ii], ww, offset=ll)[0]
        slope = logit_offset(yy, np.column_stack([one[ii], ll]), ww)[1]
        return svy_auc(yy, pp, ww), obs, exp_, obs / exp_, citl, slope

    point = _stats(np.arange(len(y)))
    boots = np.array([_stats(ii) for ii in psu_bootstrap_indices(strata, psu, B, seed)])
    names = ["auc", "observed_prev", "mean_predicted", "O_E_ratio", "calibration_in_the_large", "calibration_slope"]
    rows = []
    for k, n in enumerate(names):
        rows.append({"metric": n, "estimate": point[k],
                     "ci_low": float(np.percentile(boots[:, k], 2.5)),
                     "ci_high": float(np.percentile(boots[:, k], 97.5))})
    return rows


def weighted_deciles(y, p, w):
    order = np.argsort(p)
    cw = np.cumsum(w[order]) / w.sum()
    dec = np.minimum((cw * 10).astype(int), 9)
    out = []
    for d in range(10):
        m = order[dec == d]
        out.append({"decile": d + 1, "n": len(m),
                    "mean_predicted": np.average(p[m], weights=w[m]),
                    "observed": np.average(y[m], weights=w[m])})
    return out


def paired_auc_diff(y, p_new, p_ref, w, strata, psu, B, seed, svy_auc):
    d0 = svy_auc(y, p_new, w) - svy_auc(y, p_ref, w)
    ds = np.array([svy_auc(y[ii], p_new[ii], w[ii]) - svy_auc(y[ii], p_ref[ii], w[ii])
                   for ii in psu_bootstrap_indices(strata, psu, B, seed)])
    se = ds.std(ddof=1)
    return d0, float(np.percentile(ds, 2.5)), float(np.percentile(ds, 97.5)), float(2 * stats.norm.sf(abs(d0 / se))) if se > 0 else float("nan")


# ---------------------------------------------------------------------------

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--code-dir", required=True, type=Path, help="Directory holding phase3 script, calculator and spec")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--boot", type=int, default=500)
    args = ap.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)

    p3 = _load_module("omri_phase3", args.code_dir / "phase3_clinical_and_composite.py")
    oc = _load_module("omri_calc", args.code_dir / "omri_calculator.py")
    spec = json.loads((args.code_dir / "omri_frozen_spec.json").read_text())
    report: dict = {}

    print("Loading cohorts ...")
    raw21 = p3.load_nhanes_cycle("2021_2023")
    raw17 = p3.load_nhanes_cycle("2017_2020")
    report["n"] = {"2021_2023": len(raw21), "2017_2020": len(raw17)}

    frozen = p3.fit_and_freeze_allometry(raw21)
    df21 = p3.apply_frozen_allometry(raw21, frozen)
    df17 = p3.apply_frozen_allometry(raw17, frozen)

    # ---- A1 spline basis ---------------------------------------------------
    ages = np.arange(18, 81, 1.0)
    probe = pd.DataFrame({"age": ages, "female": 0.0, "ln_H": 0.0})
    Xp = np.asarray(build_design_matrices([frozen["design_info_h"]], probe)[0])
    cols = frozen["cols_h"]
    sp_cols = [cols.index(f"cr(age, df=4, constraints='center')[{j}]") for j in range(4)]
    patsy_basis = Xp[:, sp_cols]
    calc_basis = np.array([oc._eval_age_spline(a) for a in ages])
    a1 = float(np.max(np.abs(patsy_basis - calc_basis)))
    report["A1_spline_max_abs_diff"] = a1
    q = np.quantile(raw21["age"], [0.25, 0.5, 0.75])
    report["A1_age_quartiles_2021"] = q.tolist()
    report["A1_spec_knots"] = spec["knots"]

    # ---- A2 allometric coefficients ----------------------------------------
    a2 = {}
    for key, beta, cl in [("eq_ln_W", frozen["beta_W"], frozen["cols_h"]),
                          ("eq_ln_WC", frozen["beta_WC"], frozen["cols_hw"]),
                          ("eq_ln_HC", frozen["beta_HC"], frozen["cols_hw"])]:
        a2[key] = max(abs(spec[key][c] - b) for c, b in zip(cl, beta))
    std = spec["standardization"]
    a2["standardization"] = max(abs(std[f"{k}_mean"] - mu) + abs(std[f"{k}_sd"] - sd) for k, (mu, sd) in frozen["mu_sd"].items())
    report["A2_max_abs_diff"] = a2

    # ---- A3 composite weights ----------------------------------------------
    cal = p3.derive_and_calibrate_omri(df21)
    w_spec = [spec["omri_weights"][k] for k in ("w_eps_W", "w_eps_WC_W", "w_eps_HC_W")]
    report["A3_weights_refit"] = list(map(float, cal["weights_unit"]))
    report["A3_weights_max_abs_diff"] = float(np.max(np.abs(np.array(w_spec) - cal["weights_unit"])))
    report["A3_raw_mu_sd_diff"] = [abs(cal["raw_mu"] - spec["omri_calibration"]["raw_mu"]),
                                   abs(cal["raw_sd"] - spec["omri_calibration"]["raw_sd"])]
    report["A3_cosine_similarity"] = cal["cosine_similarity_avg_vs_mets"]
    df21 = p3.add_omri_score(df21, cal)
    df17 = p3.add_omri_score(df17, cal)

    # ---- A4 per-participant parity -----------------------------------------
    def calc_rows(df):
        r = [oc.compute_omri(a, int(s), w, h, wc, hc) for a, s, w, h, wc, hc in
             df[["RIDAGEYR", "RIAGENDR", "BMXWT", "BMXHT", "BMXWAIST", "BMXHIP"]].itertuples(index=False)]
        return pd.DataFrame(r)

    a4 = {}
    calc21 = calc_rows(df21)
    calc17 = calc_rows(df17)
    # NB: never name a local "cr" here: patsy formulas below resolve cr() from this namespace
    for name, df, calc_df in [("2021_2023", df21, calc21), ("2017_2020", df17, calc17)]:
        a4[name] = {
            "max_abs_diff_Z_OMRI": float(np.max(np.abs(calc_df["Z_OMRI"].to_numpy() - df["Z_OMRI"].to_numpy()))),
            "max_abs_diff_OMRI_Anthro": float(np.max(np.abs(calc_df["OMRI_Anthro_0_100"].to_numpy() - df["OMRI_0_100"].to_numpy()))),
            "max_abs_diff_z_eps_HC_W": float(np.max(np.abs(calc_df["z_eps_HC_W"].to_numpy() - df["z_eps_HC_W"].to_numpy()))),
        }
    report["A4_calculator_vs_pipeline"] = a4

    # ---- A5 clinical logit provenance --------------------------------------
    sub = df21.loc[df21["ep_MetS_NonWaist"].notna()].copy().reset_index(drop=True)
    y = sub["ep_MetS_NonWaist"].to_numpy()
    w = sub["WT_FAST"].to_numpy()
    st, ps = sub["SDMVSTRA"].to_numpy(), sub["SDMVPSU"].to_numpy()
    # (a) as in the original Stage 3: dmatrix rebuilt on the fasting subsample (own knots)
    dm_sub = dmatrix("1 + cr(age, df=4, constraints='center') * female + Z_OMRI", data=sub, return_type="dataframe")
    fit_sub = p3.svy_logit(y, dm_sub.to_numpy(), w, st, ps)
    # (b) using the frozen allometry spline basis (the basis the calculator uses)
    Xall = np.asarray(build_design_matrices([frozen["design_info_h"]], sub)[0])
    keep = [i for i, c in enumerate(frozen["cols_h"]) if c != "ln_H"]
    X_fz = np.column_stack([Xall[:, keep], sub["Z_OMRI"].to_numpy()])
    cols_fz = [c for c in frozen["cols_h"] if c != "ln_H"] + ["Z_OMRI"]
    fit_fz = p3.svy_logit(y, X_fz, w, st, ps)
    spec_logit = spec["omri_clinical_logit"]
    spec_vec = np.array([spec_logit[c] for c in cols_fz])
    p_calc = calc21.loc[df21["ep_MetS_NonWaist"].notna().to_numpy(), "OMRI_Clinical_0_100"].to_numpy() / 100
    report["A5_clinical_logit"] = {
        "spec_vs_refit_subsample_knots_max_abs_coef_diff": float(np.max(np.abs(spec_vec - fit_sub["beta"]))),
        "spec_vs_refit_frozen_knots_max_abs_coef_diff": float(np.max(np.abs(spec_vec - fit_fz["beta"]))),
        "calculator_vs_subsample_knot_model_max_abs_prob_diff": float(np.max(np.abs(p_calc - fit_sub["pred"]))),
        "calculator_vs_frozen_knot_model_max_abs_prob_diff": float(np.max(np.abs(p_calc - fit_fz["pred"]))),
        "subsample_age_quartiles": np.quantile(sub["age"], [0.25, 0.5, 0.75]).tolist(),
    }
    pd.DataFrame({"term": cols_fz, "spec": spec_vec, "refit_subsample_knots": fit_sub["beta"],
                  "refit_frozen_knots": fit_fz["beta"]}).to_csv(out / "A5_clinical_logit_coefficients.csv", index=False)

    # ---- A6 frozen OMRI-Clinical external validation -------------------------
    m17 = df17["ep_MetS_NonWaist"].notna().to_numpy()
    s17 = df17.loc[m17]
    p17 = calc17.loc[m17, "OMRI_Clinical_0_100"].to_numpy() / 100
    y17 = s17["ep_MetS_NonWaist"].to_numpy()
    w17 = s17["WT_FAST"].to_numpy()
    st17, ps17 = s17["SDMVSTRA"].to_numpy(), s17["SDMVPSU"].to_numpy()
    rows = calibration_summary(y17, p17, w17, st17, ps17, args.boot, 17, p3.svy_auc)
    for r in rows:
        r["cohort"] = "2017_2020_External"
    rows21 = calibration_summary(y, p_calc, w, st, ps, args.boot, 21, p3.svy_auc)
    for r in rows21:
        r["cohort"] = "2021_2023_Derivation (apparent)"
    pd.DataFrame(rows21 + rows).to_csv(out / "A6_frozen_omri_clinical_validation.csv", index=False)
    pd.DataFrame(weighted_deciles(y17, p17, w17)).to_csv(out / "A6_external_calibration_deciles.csv", index=False)
    report["A6_external_frozen_clinical"] = {r["metric"]: [r["estimate"], r["ci_low"], r["ci_high"]] for r in rows}
    report["A6_n_events_external"] = [int(len(y17)), int(y17.sum())]

    # ---- A7 transported vs refit head-to-head ---------------------------------
    endpoints = [("ep_IR", "WT_FAST"), ("ep_MetS_NonWaist", "WT_FAST"), ("ep_MetS_Full", "WT_FAST"),
                 ("ep_Dysglycemia", "WT_PHLEB"), ("ep_Diabetes", "WT_PHLEB"),
                 ("ep_Dyslipidemia", "WT_FAST"), ("ep_Hypertension", "WT_MEC")]
    preds = {"OMRI": "Z_OMRI", "BMI": "z_BMI", "WHtR": "z_WHtR"}
    a7 = []
    for ep, wc in endpoints:
        t = df21.loc[df21[ep].notna()]
        v = df17.loc[df17[ep].notna()].reset_index(drop=True)
        yv, wv = v[ep].to_numpy(), v[wc].to_numpy()
        stv, psv = v["SDMVSTRA"].to_numpy(), v["SDMVPSU"].to_numpy()
        tr_pred, re_pred = {}, {}
        for nm, col in preds.items():
            # transported: fit on 2021, frozen spline design, applied to 2017
            dm_t = dmatrix(f"1 + cr(age, df=4, constraints='center') * female + {col}", data=t, return_type="dataframe")
            fit_t = p3.svy_logit(t[ep].to_numpy(), dm_t.to_numpy(), t[wc].to_numpy(), t["SDMVSTRA"].to_numpy(), t["SDMVPSU"].to_numpy())
            Xv = np.asarray(build_design_matrices([dm_t.design_info], v)[0])
            tr_pred[nm] = 1 / (1 + np.exp(-np.clip(Xv @ fit_t["beta"], -25, 25)))
            # refit in-sample on 2017 (what the original Stage 3 reported)
            dm_r = dmatrix(f"1 + cr(age, df=4, constraints='center') * female + {col}", data=v, return_type="dataframe")
            re_pred[nm] = p3.svy_logit(yv, dm_r.to_numpy(), wv, stv, psv)["pred"]
        for mode, pr in [("transported_2021_fit", tr_pred), ("refit_in_2017 (original)", re_pred)]:
            for ref in ("BMI", "WHtR"):
                d, lo, hi, pv = paired_auc_diff(yv, pr["OMRI"], pr[ref], wv, stv, psv, args.boot, 7, p3.svy_auc)
                a7.append({"endpoint": ep, "mode": mode, "comparison": f"AgeSex+OMRI vs AgeSex+{ref}",
                           "auc_omri": p3.svy_auc(yv, pr["OMRI"], wv), "auc_ref": p3.svy_auc(yv, pr[ref], wv),
                           "auc_diff": d, "diff_ci_low": lo, "diff_ci_high": hi, "p_value": pv,
                           "n": len(v), "events_unw": int(yv.sum())})
    pd.DataFrame(a7).to_csv(out / "A7_external_auc_differences.csv", index=False)

    (out / "audit_summary.json").write_text(json.dumps(report, indent=2, default=float))
    print(json.dumps(report, indent=2, default=float))


if __name__ == "__main__":
    main()
