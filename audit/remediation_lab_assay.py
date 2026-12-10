#!/usr/bin/env python3
"""Remediation R3: laboratory assay comparability between NHANES 2017-March 2020 and August 2021-August 2023.

Official CDC/NCHS laboratory documentation (codebook pages GHB_L, GLU_L, INS_L, TRIGLY_L, HDL_L and
P_GHB, P_GLU, P_INS, P_TRIGLY, P_HDL; quoted in audit/OMRI_LAB_ASSAY_COMPARABILITY.md) states:

  * Triglycerides: the method CHANGED between the cycles (glycerol-blanked assay phased out by the
    manufacturer; Cobas 6000 -> Cobas 8000). NCHS ran a bridging study (n = 89) and published weighted Deming
    regression equations "provided for analytic use":
        Forward : LBXTLG(new) = 12.45 + 1.022 * LBXTR(old)      intercept 95% CI 11.27-13.64, slope 1.010-1.034
        Backward: LBXTR(old)  = -12.19 + 0.9785 * LBXTLG(new)   intercept 95% CI -13.46 to -10.91, slope 0.9669-0.9900
  * HDL-C: "no changes to the lab method or lab site"; within-cycle Cobas 6000 -> 8000 change, bridging
    study n = 178, mean difference 0.91 %, Deming slope CI includes 1 -> "did not have to be adjusted".
  * HbA1c: within-cycle Tosoh G8 -> Bio-Rad D-100 change; bridging study n = 201 -> "No Correction Needed".
  * Fasting glucose: "no changes to the lab method, lab equipment, or lab site"; Cobas C311 used 2017-2023.
  * Insulin: same assay named (Tosoh AIA-PACK IRI, University of Missouri); no cross-cycle comparability
    statement found -> not verifiable from the available documentation.

Only the officially published triglyceride equations are applied. No conversion is invented for any other
analyte. The measured values are preserved; every scenario recomputes endpoints from a modified copy.

Scenarios (lipid-containing endpoints: dyslipidemia, non-waist MetS, full MetS; on_lipid_meds as in the
primary pipeline):
  T0 as measured                      reproduces the pipeline exactly (asserted).
  T1 backward (2021-2023 -> old scale) 2021-2023 TG converted with the backward equation; all comparison
                                       models re-derived on 2021-2023 and applied frozen to 2017-2020 as measured.
  T2 forward (2017-2020 -> new scale)  2017-2020 TG converted with the forward equation; the ORIGINAL frozen
                                       models (derived on 2021-2023 as measured) applied unchanged. This is the
                                       harmonisation consistent with the frozen-model protocol: the deployed
                                       OMRI-Clinical v1.1 was fitted on new-method triglycerides.
  T2 lower / upper                     forward equation evaluated at the corners of its published 95 % CIs
                                       (prevalence and reclassification only) to show equation uncertainty.

Threshold-fragility counts (no correction applied) are produced for HbA1c, HDL-C and glucose, and worst-case
bounds for the two within-2021-2023 instrument changes that NCHS judged not to need adjustment (HbA1c G8 -> D-100,
2.3 %; HDL-C Cobas 6000 -> 8000, 0.91 %). The bounds are not corrections and are not applied to any primary result.

Uncertainty: Rao-Wu PSU bootstrap (B = 500, seed 2031), design-based t intervals (phase3 design_t_ci).
Usage (repository root, after Phase 3):  python3 audit/remediation_lab_assay.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from phase3_clinical_and_composite import (  # noqa: E402
    _fit_logit_formula, _predict_logit, _prob_metrics, boot_wald_p_t, design_df, design_t_ci, holm_adjust,
    metric_scale, rao_wu_replicates, svy_auc, svy_mean_se)
from scipy import stats  # noqa: E402

P3 = ROOT / "NHANES_2021_2023_phase3"
OUT = ROOT / "audit" / "remediation_outputs" / "lab_assay"
B, SEED = 500, 2031
ENDPOINTS = [("ep_Dyslipidemia", "Dyslipidemia"), ("ep_MetS_NonWaist", "Non-waist MetS"), ("ep_MetS_Full", "Full MetS")]

# NCHS TRIGLY_L documentation, "Triglyceride regression equations to compare 2017-March 2020 and
# August 2021-August 2023 data" (weighted Deming regression, Analyse-it v4.30.4).
FORWARD = {"point": (12.45, 1.022), "lower": (11.27, 1.010), "upper": (13.64, 1.034)}
BACKWARD = (-12.19, 0.9785)
TG_CUT = 150.0


def tg_forward(tg_old, which="point"):
    a, b = FORWARD[which]
    return a + b * np.asarray(tg_old, dtype=float)


def tg_backward(tg_new):
    a, b = BACKWARD
    return a + b * np.asarray(tg_new, dtype=float)


def lipid_endpoints(d: pd.DataFrame, tg: np.ndarray) -> dict[str, np.ndarray]:
    """Pipeline definitions (phase3 load_nhanes_cycle) recomputed with a supplied triglyceride vector."""
    female = d["female"].to_numpy() == 1
    hdl = d["LBDHDD"].to_numpy()
    low_hdl = np.where(female, hdl < 50, hdl < 40)
    lip_med = d["on_lipid_meds"].to_numpy().astype(bool)
    tg_hi = tg >= TG_CUT
    bp = (d["SBP"].to_numpy() >= 130) | (d["DBP"].to_numpy() >= 85) | d["on_bp_meds"].to_numpy().astype(bool)
    glu = (d["LBXGLU"].to_numpy() >= 100) | d["on_dm_meds"].to_numpy().astype(bool) | d["dx_dm"].to_numpy().astype(bool)
    wc = np.where(female, d["BMXWAIST"].to_numpy() >= 88, d["BMXWAIST"].to_numpy() >= 102)
    valid_dl = d["valid_dyslip"].to_numpy().astype(bool)
    valid_ms = d["valid_MetS_nowaist"].to_numpy().astype(bool)
    count = bp.astype(int) + glu.astype(int) + (tg_hi | lip_med).astype(int) + low_hdl.astype(int)
    return {"ep_Dyslipidemia": np.where(valid_dl, (tg_hi | low_hdl | lip_med).astype(float), np.nan),
            "ep_MetS_NonWaist": np.where(valid_ms, (count >= 2).astype(float), np.nan),
            "ep_MetS_Full": np.where(valid_ms, (count + wc >= 3).astype(float), np.nan)}


def svy_prev_ci(y, w, st, ps):
    p, se = svy_mean_se(y, w, st, ps)
    ddf = design_df(st, ps)
    lg, sel = np.log(p / (1 - p)), se / (p * (1 - p))
    tq = stats.t.ppf(0.975, ddf)
    return p, 1 / (1 + np.exp(-(lg - tq * sel))), 1 / (1 + np.exp(-(lg + tq * sel))), ddf


def fragility(d: pd.DataFrame, cyc: str) -> list[dict]:
    """Participants whose classification depends on values at or immediately next to a cut-off."""
    rows = []
    female = d["female"].to_numpy() == 1

    def add(analyte, desc, mask, wcol, valid):
        m = mask & valid
        w = d[wcol].to_numpy()
        rows.append({"cycle": cyc, "analyte": analyte, "boundary_set": desc, "n_valid": int(valid.sum()),
                     "n_in_set": int(m.sum()), "weighted_pct_of_valid": 100 * w[m].sum() / w[valid].sum()})

    gh = d["LBXGH"].to_numpy()
    v_gh = d["valid_HbA1c"].to_numpy().astype(bool) & (d["WT_PHLEB"].to_numpy() > 0)
    for c in (5.7, 6.5):
        add("HbA1c (%)", f"reported value {c - 0.1:.1f} or {c:.1f} (one reporting unit either side of >= {c})",
            np.isclose(gh, c - 0.1) | np.isclose(gh, c), "WT_PHLEB", v_gh)
    hdl = d["LBDHDD"].to_numpy()
    cut = np.where(female, 50.0, 40.0)
    v_h = d["valid_HDL"].to_numpy().astype(bool) & (d["WT_PHLEB"].to_numpy() > 0)
    # a 0.91 % proportional shift (NCHS within-cycle Cobas 6000 vs 8000 mean difference) flips these
    add("HDL-C (mg/dL)", "classification changes if values are 0.91 % lower (Cobas 6000 -> 8000 mean difference)",
        (hdl >= cut) & (hdl * (1 - 0.0091) < cut), "WT_PHLEB", v_h)
    add("HDL-C (mg/dL)", "classification changes if values are 0.91 % higher",
        (hdl < cut) & (hdl * (1 + 0.0091) >= cut), "WT_PHLEB", v_h)
    glu = d["LBXGLU"].to_numpy()
    v_g = d["valid_MetS_nowaist"].to_numpy().astype(bool)
    add("Fasting glucose (mg/dL)", "value 99 to < 101 (within 1 % of >= 100)", (glu >= 99) & (glu < 101), "WT_FAST", v_g)
    tg = d["TRIG"].to_numpy()
    v_t = d["valid_dyslip"].to_numpy().astype(bool)
    if cyc == "2021_2023":
        add("Triglycerides (mg/dL)", "new-method TG >= 150 but backward-converted TG < 150 (150 <= TG < 165.75)",
            (tg >= TG_CUT) & (tg_backward(tg) < TG_CUT), "WT_FAST", v_t)
    else:
        add("Triglycerides (mg/dL)", "old-method TG < 150 but forward-converted TG >= 150 (134.6 <= TG < 150)",
            (tg < TG_CUT) & (tg_forward(tg) >= TG_CUT), "WT_FAST", v_t)
    return rows


def bounding(d21: pd.DataFrame) -> list[dict]:
    """Upper bounds for within-2021-2023 instrument changes that NCHS judged not to need adjustment.

    The public files do not identify which specimens were run on which instrument, so no individual correction is
    possible. These bounds rescale ALL 2021-2023 values by the documented mean difference (worst case); they are not
    corrections and are not applied to any primary result.
      HbA1c: Tosoh G8 values 2.3 % higher than Bio-Rad D-100 (GHB_L). 2017-2020 used the Tosoh G8, so the bound puts
             every 2021-2023 value on the G8 scale (x 1.023, rounded to the reported 0.1 %).
      HDL-C: Cobas 6000 values 0.91 % higher than Cobas 8000 (HDL_L) -> every 2021-2023 value x 1.0091.
    """
    rows = []
    dm = d21["dx_dm"].to_numpy().astype(bool) | d21["on_dm_meds"].to_numpy().astype(bool)
    st, ps = d21["SDMVSTRA"].to_numpy(), d21["SDMVPSU"].to_numpy()

    def add(analyte, ep_label, y0, y1, wcol):
        ev = ~np.isnan(y0)
        w = d21[wcol].to_numpy()
        p0, lo0, hi0, _ = svy_prev_ci(y0[ev], w[ev], st[ev], ps[ev])
        p1, lo1, hi1, _ = svy_prev_ci(y1[ev], w[ev], st[ev], ps[ev])
        rows.append({"analyte": analyte, "endpoint": ep_label, "cycle": "2021_2023", "n": int(ev.sum()),
                     "prevalence_as_measured_pct": 100 * p0, "ci_low_as_measured": 100 * lo0, "ci_high_as_measured": 100 * hi0,
                     "prevalence_bound_pct": 100 * p1, "ci_low_bound": 100 * lo1, "ci_high_bound": 100 * hi1,
                     "reclassified_0_to_1": int((ev & (y0 == 0) & (y1 == 1)).sum()),
                     "reclassified_1_to_0": int((ev & (y0 == 1) & (y1 == 0)).sum())})

    gh0 = d21["LBXGH"].to_numpy()
    gh1 = np.round(gh0 * 1.023, 1)
    valid = d21["valid_dysgly"].to_numpy().astype(bool)
    for cut, lab in ((5.7, "Dysglycemia (HbA1c >= 5.7 % or DM)"), (6.5, "Diabetes (HbA1c >= 6.5 % or DM)")):
        y0 = np.where(valid, ((gh0 >= cut - 1e-9) | dm).astype(float), np.nan)
        y1 = np.where(valid, ((gh1 >= cut - 1e-9) | dm).astype(float), np.nan)
        add("HbA1c x 1.023 (all specimens on Tosoh G8 scale)", lab, y0, y1, "WT_PHLEB")
    hdl = d21["LBDHDD"].to_numpy()
    tg = d21["TRIG"].to_numpy()
    e0 = lipid_endpoints(d21, tg)
    d_alt = d21.assign(LBDHDD=hdl * 1.0091)
    e1 = lipid_endpoints(d_alt, tg)
    for ep, lab in ENDPOINTS:
        add("HDL-C x 1.0091 (all specimens on Cobas 6000 scale)", lab, e0[ep], e1[ep], "WT_FAST")
    # confirm the pipeline's dysglycemia / diabetes endpoints are reproduced by the as-measured rule
    for ep, cut in (("ep_Dysglycemia", 5.7), ("ep_Diabetes", 6.5)):
        y0 = np.where(valid, ((gh0 >= cut - 1e-9) | dm).astype(float), np.nan)
        b = d21[ep].to_numpy()
        if not (np.array_equal(np.isnan(y0), np.isnan(b)) and np.array_equal(y0[~np.isnan(y0)], b[~np.isnan(b)])):
            raise AssertionError(f"as-measured rule does not reproduce {ep}")
    return rows


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    d21 = pd.read_csv(P3 / "nhanes_2021_2023_with_omri.csv")
    d17 = pd.read_csv(P3 / "nhanes_2017_2020_with_omri.csv")
    data = {"2021_2023": d21, "2017_2020": d17}

    # ---- T0 must reproduce the pipeline exactly --------------------------------------------------
    for cyc, d in data.items():
        e0 = lipid_endpoints(d, d["TRIG"].to_numpy())
        for ep, _ in ENDPOINTS:
            a, b = e0[ep], d[ep].to_numpy()
            if not (np.array_equal(np.isnan(a), np.isnan(b)) and np.array_equal(a[~np.isnan(a)], b[~np.isnan(b)])):
                raise AssertionError(f"T0 does not reproduce {ep} in {cyc}")

    # ---- TG distribution and equation summary ---------------------------------------------------
    eq_rows = []
    for cyc, d in data.items():
        s = d[d["valid_dyslip"].astype(bool)]
        tg = s["TRIG"].to_numpy()
        w = s["WT_FAST"].to_numpy()
        order = np.argsort(tg)
        cw = np.cumsum(w[order]) / w.sum()
        med = tg[order][np.searchsorted(cw, 0.5)]
        eq_rows.append({"cycle": cyc, "method": "new (non-glycerol-blanked, Cobas 8000)" if cyc == "2021_2023" else "old (glycerol-blanked, Cobas 6000)",
                        "n_fasting_TG": len(s), "weighted_mean_TG": np.average(tg, weights=w), "weighted_median_TG": med,
                        "weighted_pct_TG_ge_150_as_measured": 100 * np.average(tg >= TG_CUT, weights=w)})
    pd.DataFrame(eq_rows).to_csv(OUT / "triglyceride_distribution_by_cycle.csv", index=False)
    pd.DataFrame([
        {"equation": "forward (old -> new)", "intercept": FORWARD["point"][0], "slope": FORWARD["point"][1],
         "old_value_equivalent_to_new_150": (TG_CUT - FORWARD["point"][0]) / FORWARD["point"][1],
         "new_value_of_old_150": tg_forward(TG_CUT), "source": "NCHS TRIGLY_L documentation"},
        {"equation": "backward (new -> old)", "intercept": BACKWARD[0], "slope": BACKWARD[1],
         "old_value_equivalent_to_new_150": float(tg_backward(TG_CUT)),
         "new_value_of_old_150": (TG_CUT - BACKWARD[0]) / BACKWARD[1], "source": "NCHS TRIGLY_L documentation"},
    ]).to_csv(OUT / "triglyceride_equations_at_threshold.csv", index=False)

    frag = fragility(d21, "2021_2023") + fragility(d17, "2017_2020")
    pd.DataFrame(frag).to_csv(OUT / "threshold_fragility.csv", index=False)
    pd.DataFrame(bounding(d21)).to_csv(OUT / "within_cycle_instrument_bounds_2021_2023.csv", index=False)

    # ---- scenario endpoints ----------------------------------------------------------------------
    scen = {
        "T0 as measured": {"2021_2023": d21["TRIG"].to_numpy(), "2017_2020": d17["TRIG"].to_numpy(), "refit": False},
        "T1 backward (2021-2023 on old scale), models re-derived": {
            "2021_2023": tg_backward(d21["TRIG"].to_numpy()), "2017_2020": d17["TRIG"].to_numpy(), "refit": True},
        "T2 forward (2017-2020 on new scale), original frozen models": {
            "2021_2023": d21["TRIG"].to_numpy(), "2017_2020": tg_forward(d17["TRIG"].to_numpy()), "refit": False},
        "T2 lower (forward equation at lower 95% CI corner)": {
            "2021_2023": d21["TRIG"].to_numpy(), "2017_2020": tg_forward(d17["TRIG"].to_numpy(), "lower"), "refit": False, "prev_only": True},
        "T2 upper (forward equation at upper 95% CI corner)": {
            "2021_2023": d21["TRIG"].to_numpy(), "2017_2020": tg_forward(d17["TRIG"].to_numpy(), "upper"), "refit": False, "prev_only": True},
    }
    ends = {k: {cyc: lipid_endpoints(data[cyc], v[cyc]) for cyc in data} for k, v in scen.items()}
    base = ends["T0 as measured"]

    # frozen original comparison models and the deployed OMRI-Clinical v1.1 (fitted on T0, 2021-2023)
    def fit_models(ep, y21):
        tr = d21.assign(_y=y21).loc[~np.isnan(y21)]
        return {name: _fit_logit_formula(tr, "_y", "WT_FAST", col)
                for name, col in [("AgeSex+OMRI", "Z_OMRI"), ("AgeSex+BMI", "z_BMI"), ("AgeSex+WHtR", "z_WHtR"), ("AgeSex only", None)]}

    frozen = {ep: fit_models(ep, base["2021_2023"][ep]) for ep, _ in ENDPOINTS}
    beta_c, di_c = _fit_logit_formula(d21.loc[d21["ep_MetS_NonWaist"].notna()], "ep_MetS_NonWaist", "WT_FAST", "Z_OMRI")

    prev_out, recl_out, auc_out, diff_out, cal_out, clin_out = [], [], [], [], [], []
    for sname, spec in scen.items():
        for ep, label in ENDPOINTS:
            models = fit_models(ep, ends[sname]["2021_2023"][ep]) if spec["refit"] else frozen[ep]
            for cyc, d in data.items():
                y = ends[sname][cyc][ep]
                y0 = base[cyc][ep]
                ev = ~np.isnan(y)
                recl_out.append({"scenario": sname, "endpoint": label, "cycle": cyc, "n": int(ev.sum()),
                                 "reclassified_0_to_1": int((ev & (y0 == 0) & (y == 1)).sum()),
                                 "reclassified_1_to_0": int((ev & (y0 == 1) & (y == 0)).sum())})
                s = d.assign(_y=y).loc[ev].reset_index(drop=True)
                yy, w = s["_y"].to_numpy(), s["WT_FAST"].to_numpy()
                st, ps = s["SDMVSTRA"].to_numpy(), s["SDMVPSU"].to_numpy()
                ddf = design_df(st, ps)
                p, lo, hi, _ = svy_prev_ci(yy, w, st, ps)
                prev_out.append({"scenario": sname, "endpoint": label, "cycle": cyc, "n": len(s), "events_unw": int(yy.sum()),
                                 "weighted_prevalence_pct": 100 * p, "ci_low": 100 * lo, "ci_high": 100 * hi, "design_df": ddf,
                                 "ci_method": "Taylor SE, logit t(design df)"})
                if spec.get("prev_only") or (sname.startswith("T2") and cyc == "2021_2023"):
                    continue  # T2 leaves 2021-2023 identical to T0
                preds = {name: _predict_logit(di, beta, s) for name, (beta, di) in models.items()}
                p_clin = _predict_logit(di_c, beta_c, s)

                def _rep(ii, mm, preds=preds, p_clin=p_clin, yy=yy, w=w, ep=ep):
                    y_, w_ = yy[ii], w[ii] * mm
                    r = {("auc", k): svy_auc(y_, v[ii], w_) for k, v in preds.items()}
                    for k, v in _prob_metrics(y_, preds["AgeSex+OMRI"][ii], w_).items():
                        r[("cal", k)] = v
                    if ep == "ep_MetS_NonWaist":
                        for k, v in _prob_metrics(y_, p_clin[ii], w_).items():
                            r[("clin", k)] = v
                    return r

                pt = _rep(np.arange(len(yy)), np.ones(len(yy)))
                reps = [_rep(ii, mm) for ii, mm in rao_wu_replicates(st, ps, B, seed=SEED)]
                R = {k: np.array([r[k] for r in reps]) for k in pt}
                fit_note = ("re-derived on 2021-2023 under this scenario" if spec["refit"] else "original frozen models (2021-2023 as measured)")
                for name in preds:
                    c = design_t_ci(pt[("auc", name)], R[("auc", name)], ddf)
                    auc_out.append({"scenario": sname, "endpoint": label, "cycle": cyc, "model": name, "n": len(s),
                                    "auc": pt[("auc", name)], "ci_low": c["ci_low"], "ci_high": c["ci_high"], "design_df": ddf, "fit": fit_note})
                for ref in ("AgeSex+BMI", "AgeSex+WHtR"):
                    d0 = pt[("auc", "AgeSex+OMRI")] - pt[("auc", ref)]
                    dr = R[("auc", "AgeSex+OMRI")] - R[("auc", ref)]
                    c = design_t_ci(d0, dr, ddf)
                    diff_out.append({"scenario": sname, "endpoint": label, "cycle": cyc, "comparison": f"AgeSex+OMRI - {ref}",
                                     "difference": d0, "ci_low": c["ci_low"], "ci_high": c["ci_high"],
                                     "p_t_df": boot_wald_p_t(d0, dr, ddf), "design_df": ddf})
                for k in ("O_E_ratio", "calibration_intercept", "calibration_slope", "brier", "scaled_brier"):
                    c = design_t_ci(pt[("cal", k)], R[("cal", k)], ddf, metric_scale(k))
                    cal_out.append({"scenario": sname, "endpoint": label, "cycle": cyc, "model": f"AgeSex+OMRI ({fit_note})",
                                    "metric": k, "estimate": pt[("cal", k)], "ci_low": c["ci_low"], "ci_high": c["ci_high"], "design_df": ddf})
                if ep == "ep_MetS_NonWaist":
                    for k in ("auc", "observed", "mean_predicted", "O_E_ratio", "calibration_intercept", "calibration_slope"):
                        c = design_t_ci(pt[("clin", k)], R[("clin", k)], ddf, metric_scale(k))
                        clin_out.append({"scenario": sname, "cycle": cyc, "model": "deployed OMRI-Clinical v1.1 (frozen, fitted on T0)",
                                         "metric": k, "estimate": pt[("clin", k)], "ci_low": c["ci_low"], "ci_high": c["ci_high"], "design_df": ddf})
    diff = pd.DataFrame(diff_out)
    for _, g in diff.groupby(["scenario", "cycle"]):
        diff.loc[g.index, "p_t_df_holm_6"] = holm_adjust(g["p_t_df"].to_numpy())  # 3 endpoints x {BMI, WHtR}
    for name, rows_ in [("sensitivity_prevalence.csv", prev_out), ("sensitivity_reclassification.csv", recl_out),
                        ("sensitivity_auc.csv", auc_out), ("sensitivity_calibration_omri_model.csv", cal_out),
                        ("sensitivity_omri_clinical_v1_1.csv", clin_out)]:
        pd.DataFrame(rows_).to_csv(OUT / name, index=False)
    diff.to_csv(OUT / "sensitivity_paired_auc_differences.csv", index=False)
    print(f"Wrote {len(list(OUT.glob('*.csv')))} files to {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
