#!/usr/bin/env python3
"""Remediation R2: cholesterol-medication question routing (2017-March 2020 vs 2021-2023).

Official routing (CDC/NCHS codebooks P_BPQ and BPQ_L, both downloaded and quoted in
audit/OMRI_CHOLESTEROL_ROUTING_REMEDIATION.md):

  2017-2020  BPQ080 told high cholesterol?  Yes -> BPQ070;  No/Ref/DK -> BPQ060 ever had cholesterol checked?
             BPQ060 Yes -> BPQ070; No/Ref/DK -> END of section.  BPQ070 -> BPQ090D "ever told by a doctor ...
             to take prescribed medicine?" Yes -> BPQ100D "now following this advice to take prescribed
             medicine?"; No/Ref/DK -> END.  BPQ100D is therefore asked only if BPQ090D = Yes.
  2021-2023  BPQ080 and BPQ101D "now taking any medication prescribed by a doctor to lower blood
             cholesterol?" are asked of every participant aged 16+ (BPQ060, BPQ070, BPQ090D, BPQ100D dropped).

The pipeline (phase3_clinical_and_composite.load_nhanes_cycle) sets on_lipid_meds = (BPQ100D or BPQ101D == 1),
so structurally skipped, refused, don't-know and missing answers all count as "not on medication".
That primary definition is FROZEN (the deployed OMRI-Clinical model was fitted on it) and is not changed.
This script quantifies the consequences with explicitly defined sensitivity definitions:

  D1 original           as in the pipeline (reproduced exactly; asserted).
  D1s strict missing    refused / don't know / missing medication answers are UNKNOWN, never "No": an
                        endpoint is set only if it is the same whether the person is or is not treated.
                        2017-2020 people routed out of BPQ100D because BPQ090D = No, or because they reported
                        never having had their cholesterol checked, are classified "not treated" (they were
                        never told to take prescribed cholesterol medicine); routed out after Ref/DK -> unknown.
  D2 harmonised         medication counts only if the participant ALSO reports a high-cholesterol diagnosis
                        (BPQ080 = 1) - a criterion available and asked of everyone in both cycles.
  D3 laboratory only    lipid component from measured TG >= 150 mg/dL and low HDL only (medication ignored).
                        Not the same construct as treated-or-untreated dyslipidemia.
  D4 untreated only     D1 restricted to participants not reporting lipid medication (and with a known
                        answer). Within this sample D1 = D3, so differences from D1 are due to SAMPLE
                        EXCLUSION, whereas D3 vs D1 isolates RECLASSIFICATION in the full sample.

A routing-comparable subgroup (people who would have been asked the medication question under the 2017-2020
routing) cannot be identified in 2021-2023 because BPQ060 and BPQ090D were not collected; it is not created.

For every definition the Age x Sex + {OMRI, BMI, WHtR} and Age x Sex-only logits are fitted on 2021-2023 under
that definition and applied without refitting to 2017-2020 (the frozen-model protocol), and the deployed
OMRI-Clinical v1.1 model (fitted on D1) is evaluated against the non-waist MetS endpoint of each definition.
Uncertainty: Rao-Wu PSU bootstrap (B = 500), design-based t intervals (phase3 design_t_ci).

Usage (repository root, after Phase 3):  python3 audit/remediation_cholesterol_routing.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyreadstat

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from phase3_clinical_and_composite import (  # noqa: E402
    _fit_logit_formula, _predict_logit, _prob_metrics, boot_wald_p_t, design_df, design_t_ci, holm_adjust,
    metric_scale, rao_wu_replicates, svy_auc, svy_logit, svy_mean_se)
from patsy import dmatrix  # noqa: E402
from scipy import stats  # noqa: E402

P3 = ROOT / "NHANES_2021_2023_phase3"
OUT = ROOT / "audit" / "remediation_outputs" / "cholesterol_routing"
B, SEED = 500, 2031
ENDPOINTS = [("ep_Dyslipidemia", "Dyslipidemia"), ("ep_MetS_NonWaist", "Non-waist MetS"), ("ep_MetS_Full", "Full MetS")]
DEFS = ["D1 original", "D1s strict missing", "D2 harmonised (BPQ080=1 required)", "D3 laboratory only", "D4 untreated only"]
CYCLES = {"2021_2023": ("nhanes_2021_2023_with_omri.csv", ROOT / "NHANES_2021_2023_feasibility/xpt/BPQ_L.xpt"),
          "2017_2020": ("nhanes_2017_2020_with_omri.csv", ROOT / "NHANES_2017_2020_ext/xpt/P_BPQ.xpt")}


def med_status(d: pd.DataFrame, cycle: str) -> pd.Series:
    """'yes', 'no (asked)', 'no (routed out, never told to take Rx / never checked)', 'unknown'."""
    if cycle == "2021_2023":
        a = d["BPQ101D"]
        return pd.Series(np.select([a.eq(1), a.eq(2)], ["yes", "no (asked)"], "unknown"), index=d.index)
    a, told_rx, told_high, checked = d["BPQ100D"], d["BPQ090D"], d["BPQ080"], d["BPQ060"]
    reached_090 = told_high.eq(1) | checked.eq(1)
    routed_no = (reached_090 & told_rx.eq(2)) | (~told_high.eq(1) & checked.eq(2))
    return pd.Series(np.select([a.eq(1), a.eq(2), told_rx.eq(1) & a.isna(), routed_no],
                               ["yes", "no (asked)", "unknown", "no (routed out)"], "unknown"), index=d.index)


def endpoints_for(d: pd.DataFrame, med: pd.Series, definition: str) -> dict[str, np.ndarray]:
    """Endpoint arrays (1/0/NaN) under one definition; NaN = not evaluable."""
    female = d["female"].to_numpy() == 1
    hdl, tg = d["LBDHDD"].to_numpy(), d["TRIG"].to_numpy()
    low_hdl = np.where(female, hdl < 50, hdl < 40)
    tg_hi = tg >= 150
    bp = (d["SBP"].to_numpy() >= 130) | (d["DBP"].to_numpy() >= 85) | d["on_bp_meds"].to_numpy().astype(bool)
    glu = (d["LBXGLU"].to_numpy() >= 100) | d["on_dm_meds"].to_numpy().astype(bool) | d["dx_dm"].to_numpy().astype(bool)
    wc = np.where(female, d["BMXWAIST"].to_numpy() >= 88, d["BMXWAIST"].to_numpy() >= 102)
    valid_dl = d["valid_dyslip"].to_numpy().astype(bool)
    valid_ms = d["valid_MetS_nowaist"].to_numpy().astype(bool)
    yes, unk = (med == "yes").to_numpy(), (med == "unknown").to_numpy()
    if definition == "D1 original":
        m_lo = m_hi = yes
    elif definition == "D1s strict missing":
        m_lo, m_hi = yes, yes | unk
    elif definition.startswith("D2"):
        m_lo = m_hi = yes & d["BPQ080"].eq(1).to_numpy()
    else:  # D3, D4
        m_lo = m_hi = np.zeros(len(d), dtype=bool)

    def classify(lo, hi, valid):
        out = np.where(lo == hi, lo.astype(float), np.nan)
        return np.where(valid, out, np.nan)

    dl = classify(tg_hi | low_hdl | m_lo, tg_hi | low_hdl | m_hi, valid_dl)
    base = bp.astype(int) + glu.astype(int) + low_hdl.astype(int)
    c_lo, c_hi = base + (tg_hi | m_lo).astype(int), base + (tg_hi | m_hi).astype(int)
    out = {"ep_Dyslipidemia": dl,
           "ep_MetS_NonWaist": classify(c_lo >= 2, c_hi >= 2, valid_ms),
           "ep_MetS_Full": classify(c_lo + wc >= 3, c_hi + wc >= 3, valid_ms)}
    if definition.startswith("D4"):
        keep = (med.isin(["no (asked)", "no (routed out)"])).to_numpy()
        out = {k: np.where(keep, v, np.nan) for k, v in out.items()}
    return out


def svy_prev_ci(y, w, st, ps):
    p, se = svy_mean_se(y, w, st, ps)
    ddf = design_df(st, ps)
    lg, sel = np.log(p / (1 - p)), se / (p * (1 - p))
    tq = stats.t.ppf(0.975, ddf)
    return p, 1 / (1 + np.exp(-(lg - tq * sel))), 1 / (1 + np.exp(-(lg + tq * sel))), ddf


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    data = {}
    for cyc, (fname, bpq_path) in CYCLES.items():
        d = pd.read_csv(P3 / fname)
        bpq, _ = pyreadstat.read_xport(str(bpq_path))
        keep = [c for c in ("SEQN", "BPQ060", "BPQ070", "BPQ090D", "BPQ100D", "BPQ101D") if c in bpq.columns]
        d = d.merge(bpq[keep], on="SEQN", how="left", validate="one_to_one")
        for c in ("BPQ060", "BPQ090D", "BPQ100D", "BPQ101D"):
            if c not in d.columns:
                d[c] = np.nan
        d["med_status"] = med_status(d, cyc)
        data[cyc] = (d, bpq)

    # ---- 1. verified counts (file level and analysis samples) --------------------------------------
    rows = []
    b21 = data["2021_2023"][1]
    rows.append({"cycle": "2021_2023", "population": "BPQ_L file (all aged 16+)", "item": "BPQ080 != 1 and BPQ101D == 1 (reported medication without a reported high-cholesterol diagnosis)",
                 "n": int(((b21["BPQ080"] != 1) & (b21["BPQ101D"] == 1)).sum())})
    b17 = data["2017_2020"][1]
    rows.append({"cycle": "2017_2020", "population": "P_BPQ file (all aged 16+)", "item": "BPQ080 != 1 and BPQ100D == 1 (reached via BPQ060 = 1 and BPQ090D = 1)",
                 "n": int(((b17["BPQ080"] != 1) & (b17["BPQ100D"] == 1)).sum())})
    rows.append({"cycle": "2017_2020", "population": "P_BPQ file (all aged 16+)", "item": "BPQ100D asked (BPQ090D == 1)", "n": int((b17["BPQ090D"] == 1).sum())})
    rows.append({"cycle": "2017_2020", "population": "P_BPQ file (all aged 16+)", "item": "BPQ100D structurally skipped (BPQ090D != 1)", "n": int((b17["BPQ090D"] != 1).sum())})
    for cyc, (d, _) in data.items():
        for pop, m in [("anthropometric cohort", np.ones(len(d), bool)),
                       ("non-waist / full MetS sample", d["valid_MetS_nowaist"].astype(bool).to_numpy()),
                       ("dyslipidemia sample", d["valid_dyslip"].astype(bool).to_numpy())]:
            s = d[m]
            for st_, n in s["med_status"].value_counts().items():
                rows.append({"cycle": cyc, "population": pop, "item": f"medication status = {st_}", "n": int(n)})
            rows.append({"cycle": cyc, "population": pop, "item": "BPQ080 != 1 and medication = yes",
                         "n": int(((s["BPQ080"] != 1) & (s["med_status"] == "yes")).sum())})
            # D1 reproduction check
            d1_yes = s["on_lipid_meds"].astype(bool).to_numpy()
            if not np.array_equal(d1_yes, (s["med_status"] == "yes").to_numpy()):
                raise AssertionError(f"{cyc}: med_status 'yes' does not reproduce on_lipid_meds")
    pd.DataFrame(rows).to_csv(OUT / "routing_verified_counts.csv", index=False)

    # ---- 2. weighted medication prevalence by reported diagnosis (fasting MetS sample, WT_FAST) --------
    prev_rows = []
    for cyc, (d, _) in data.items():
        s = d[d["valid_MetS_nowaist"].astype(bool)].reset_index(drop=True)
        st, ps, w = s["SDMVSTRA"].to_numpy(), s["SDMVPSU"].to_numpy(), s["WT_FAST"].to_numpy()
        for grp, gm in [("all", np.ones(len(s), bool)), ("BPQ080 = 1 (told high cholesterol)", s["BPQ080"].eq(1).to_numpy()),
                        ("BPQ080 != 1", ~s["BPQ080"].eq(1).to_numpy())]:
            y = (s["med_status"] == "yes").to_numpy().astype(float)
            p, lo, hi, ddf = svy_prev_ci(y[gm], w[gm], st[gm], ps[gm])
            prev_rows.append({"cycle": cyc, "group": grp, "n": int(gm.sum()), "n_on_meds": int(y[gm].sum()),
                              "weighted_pct_on_lipid_meds": 100 * p, "ci_low": 100 * lo, "ci_high": 100 * hi, "design_df": ddf,
                              "method": "survey-weighted proportion, Taylor SE, logit t(design df) CI"})
    pd.DataFrame(prev_rows).to_csv(OUT / "lipid_medication_prevalence.csv", index=False)

    # ---- 3. sensitivity analyses ------------------------------------------------------------------
    d21, d17 = data["2021_2023"][0], data["2017_2020"][0]
    defs = {cyc: {df_: endpoints_for(d, d["med_status"], df_) for df_ in DEFS} for cyc, (d, _) in data.items()}
    for cyc, d in (("2021_2023", d21), ("2017_2020", d17)):  # D1 must reproduce the pipeline exactly
        for ep, _ in ENDPOINTS:
            a, b = defs[cyc]["D1 original"][ep], d[ep].to_numpy()
            if not np.array_equal(np.isnan(a), np.isnan(b)) or not np.array_equal(a[~np.isnan(a)], b[~np.isnan(b)]):
                raise AssertionError(f"D1 does not reproduce {ep} in {cyc}")

    # deployed OMRI-Clinical v1.1 = D1 non-waist MetS logit fitted on 2021-2023 (frozen)
    beta_c, di_c = _fit_logit_formula(d21.loc[d21["ep_MetS_NonWaist"].notna()], "ep_MetS_NonWaist", "WT_FAST", "Z_OMRI")

    prev_out, recl_out, auc_out, diff_out, cal_out, coef_out, clin_out = [], [], [], [], [], [], []
    for ep, label in ENDPOINTS:
        for dname in DEFS:
            tr = d21.assign(_y=defs["2021_2023"][dname][ep])
            tr = tr.loc[tr["_y"].notna()]
            models = {name: _fit_logit_formula(tr, "_y", "WT_FAST", col)
                      for name, col in [("AgeSex+OMRI", "Z_OMRI"), ("AgeSex+BMI", "z_BMI"), ("AgeSex+WHtR", "z_WHtR"), ("AgeSex only", None)]}
            # log-odds per SD of Z_OMRI (2021-2023, Taylor-linearised, t(15))
            dm = dmatrix("1 + cr(age, df=4, constraints='center') * female + Z_OMRI", data=tr, return_type="dataframe")
            fit = svy_logit(tr["_y"].to_numpy(), dm.to_numpy(), tr["WT_FAST"].to_numpy(), tr["SDMVSTRA"].to_numpy(), tr["SDMVPSU"].to_numpy())
            j = list(dm.columns).index("Z_OMRI")
            tq = stats.t.ppf(0.975, fit["df"])
            coef_out.append({"endpoint": label, "definition": dname, "n": len(tr), "OR_per_SD_Z_OMRI": np.exp(fit["beta"][j]),
                             "ci_low": np.exp(fit["beta"][j] - tq * fit["se"][j]), "ci_high": np.exp(fit["beta"][j] + tq * fit["se"][j]),
                             "design_df": fit["df"], "method": "survey logit, Taylor SE, t(design df); age x sex adjusted; 2021-2023"})
            for cyc, d in (("2021_2023", d21), ("2017_2020", d17)):
                yall = defs[cyc][dname][ep]
                y1 = defs[cyc]["D1 original"][ep]
                ev1, ev = ~np.isnan(y1), ~np.isnan(yall)
                recl_out.append({"endpoint": label, "definition": dname, "cycle": cyc,
                                 "n_D1": int(ev1.sum()), "n_definition": int(ev.sum()),
                                 "excluded_vs_D1": int((ev1 & ~ev).sum()),
                                 "reclassified_1_to_0": int((ev1 & ev & (y1 == 1) & (yall == 0)).sum()),
                                 "reclassified_0_to_1": int((ev1 & ev & (y1 == 0) & (yall == 1)).sum())})
                s = d.assign(_y=yall).loc[ev].reset_index(drop=True)
                y, w = s["_y"].to_numpy(), s["WT_FAST"].to_numpy()
                st, ps = s["SDMVSTRA"].to_numpy(), s["SDMVPSU"].to_numpy()
                ddf = design_df(st, ps)
                p, lo, hi, _ = svy_prev_ci(y, w, st, ps)
                prev_out.append({"endpoint": label, "definition": dname, "cycle": cyc, "n": len(s), "events_unw": int(y.sum()),
                                 "weighted_prevalence_pct": 100 * p, "ci_low": 100 * lo, "ci_high": 100 * hi, "design_df": ddf})
                preds = {name: _predict_logit(di, beta, s) for name, (beta, di) in models.items()}
                p_clin = _predict_logit(di_c, beta_c, s)

                def _rep(ii, mm, preds=preds, p_clin=p_clin, y=y, w=w):
                    yy, ww = y[ii], w[ii] * mm
                    r = {("auc", k): svy_auc(yy, v[ii], ww) for k, v in preds.items()}
                    for k, v in _prob_metrics(yy, preds["AgeSex+OMRI"][ii], ww).items():
                        r[("cal", k)] = v
                    if ep == "ep_MetS_NonWaist":
                        for k, v in _prob_metrics(yy, p_clin[ii], ww).items():
                            r[("clin", k)] = v
                    return r

                pt = _rep(np.arange(len(y)), np.ones(len(y)))
                reps = [_rep(ii, mm) for ii, mm in rao_wu_replicates(st, ps, B, seed=SEED)]
                R = {k: np.array([r[k] for r in reps]) for k in pt}
                for name in preds:
                    c = design_t_ci(pt[("auc", name)], R[("auc", name)], ddf)
                    auc_out.append({"endpoint": label, "definition": dname, "cycle": cyc, "model": name, "n": len(s),
                                    "auc": pt[("auc", name)], "ci_low": c["ci_low"], "ci_high": c["ci_high"], "design_df": ddf,
                                    "fit": "fitted on 2021-2023 under this definition" + ("" if cyc == "2021_2023" else ", applied frozen")})
                for ref in ("AgeSex+BMI", "AgeSex+WHtR"):
                    d0 = pt[("auc", "AgeSex+OMRI")] - pt[("auc", ref)]
                    dr = R[("auc", "AgeSex+OMRI")] - R[("auc", ref)]
                    c = design_t_ci(d0, dr, ddf)
                    diff_out.append({"endpoint": label, "definition": dname, "cycle": cyc, "comparison": f"AgeSex+OMRI - {ref}",
                                     "difference": d0, "ci_low": c["ci_low"], "ci_high": c["ci_high"],
                                     "p_t_df": boot_wald_p_t(d0, dr, ddf), "design_df": ddf})
                for k in ("O_E_ratio", "calibration_intercept", "calibration_slope", "brier", "scaled_brier"):
                    c = design_t_ci(pt[("cal", k)], R[("cal", k)], ddf, metric_scale(k))
                    cal_out.append({"endpoint": label, "definition": dname, "cycle": cyc, "model": "AgeSex+OMRI (fitted on 2021-2023 under this definition)",
                                    "metric": k, "estimate": pt[("cal", k)], "ci_low": c["ci_low"], "ci_high": c["ci_high"], "design_df": ddf})
                if ep == "ep_MetS_NonWaist":
                    for k in ("auc", "observed", "mean_predicted", "O_E_ratio", "calibration_intercept", "calibration_slope"):
                        c = design_t_ci(pt[("clin", k)], R[("clin", k)], ddf, metric_scale(k))
                        clin_out.append({"definition": dname, "cycle": cyc, "model": "deployed OMRI-Clinical v1.1 (fitted on D1, frozen)",
                                         "metric": k, "estimate": pt[("clin", k)], "ci_low": c["ci_low"], "ci_high": c["ci_high"], "design_df": ddf})
    diff = pd.DataFrame(diff_out)
    for (dn, cy), g in diff.groupby(["definition", "cycle"]):
        diff.loc[g.index, "p_t_df_holm_6"] = holm_adjust(g["p_t_df"].to_numpy())  # 3 endpoints x {BMI, WHtR}
    for name, rows_ in [("sensitivity_prevalence.csv", prev_out), ("sensitivity_reclassification.csv", recl_out),
                        ("sensitivity_auc.csv", auc_out), ("sensitivity_calibration_frozen_omri_model.csv", cal_out),
                        ("sensitivity_or_per_sd_z_omri_2021.csv", coef_out), ("sensitivity_omri_clinical_v1_1.csv", clin_out)]:
        pd.DataFrame(rows_).to_csv(OUT / name, index=False)
    diff.to_csv(OUT / "sensitivity_paired_auc_differences.csv", index=False)
    print(f"Wrote {len(list(OUT.glob('*.csv')))} files to {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
