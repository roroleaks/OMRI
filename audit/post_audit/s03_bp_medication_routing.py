"""S-03: blood-pressure medication routing sensitivity analysis (post-audit; additive, exploratory).

Questionnaire routing (verified from the XPT variable labels and skip patterns in the data):
  2021-2023 BPQ_L : BPQ020 "Ever told you had high blood pressure" -> if 1: BPQ150 "Taking high blood
                    pressure medication".
  2017-2020 P_BPQ : BPQ020 -> if 1: BPQ040A "Taking prescription for hypertension" (= ever told to take a
                    prescription) -> if 1: BPQ050A "Now taking prescribed medicine for HBP".
The frozen pipeline codes on_bp_meds = (BPQ150 == 1) in 2021-2023 and (BPQ050A == 1) in 2017-2020;
everything else (asked "no", routed out, refused, don't know, missing) is coded "not on medication".

Definitions (mirroring the cholesterol-medication D-definitions):
  B1 original           : the pipeline definition (reproduced exactly; asserted below).
  B1s strict unknown    : participants whose medication status is unknown (refused/don't know/missing
                          at a question they were routed to, or BPQ020 refused/don't know/missing) are
                          classified only if the endpoint is the same whether they are on medication
                          or not; otherwise not evaluable.
  B3 measurement only   : medication ignored; endpoints from measured BP only (valid BP required).
  B4 untreated only     : participants known not to take BP medication (asked "no" or routed out).
A "harmonised" definition comparable to D2 cannot be built: 2021-2023 has no item equivalent to
BPQ040A, so the extra 2017-2020 gate cannot be imposed on 2021-2023. Its size in 2017-2020 is reported.

Endpoints: hypertension (SBP >= 130 or DBP >= 80 or medication; MEC weight), non-waist MetS and full
MetS (MetS BP component SBP >= 130 or DBP >= 85 or medication; fasting weight). Age x sex + index models
are re-fitted on 2021-2023 under each definition and applied unchanged to 2017-2020. Holm adjustment over
3 endpoints x {BMI, WHtR} = 6 comparisons per definition and cycle. The deployed OMRI-Clinical v1.1 is
also evaluated under each definition; for B3/B4 this is NOT a like-for-like calibration test, because
v1.1 targets the B1 (original) outcome.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (B, ROOT, SEED, _fit_logit_formula, _predict_logit, _prob_metrics, boot_wald_p_t,  # noqa: E402
                    cohort, design_df, design_t_ci, holm_adjust, metric_scale, package_versions, rao_wu_replicates,
                    read_xpt, svy_auc, svy_logit, svy_prop_ci)
from patsy import dmatrix  # noqa: E402
from scipy import stats  # noqa: E402

OUT = ROOT / "audit" / "post_audit_outputs" / "s03_bp_routing"
DEFS = ["B1 original", "B1s strict unknown", "B3 measurement only", "B4 untreated only"]
ENDPOINTS = [("ep_Hypertension", "Hypertension", "WT_MEC"), ("ep_MetS_NonWaist", "Non-waist MetS", "WT_FAST"),
             ("ep_MetS_Full", "Full MetS", "WT_FAST")]


def bp_med_status(d: pd.DataFrame, cycle: str) -> pd.Series:
    told = d["BPQ020"]
    if cycle == "2021_2023":
        q = d["BPQ150"]
        conds = [q.eq(1), q.eq(2), told.eq(2), told.eq(1)]
        lab = ["yes", "no (asked)", "no (routed out: never told high BP)", "unknown"]
    else:
        q, rx = d["BPQ050A"], d["BPQ040A"]
        conds = [q.eq(1), q.eq(2), told.eq(2), told.eq(1) & rx.eq(2), told.eq(1)]
        lab = ["yes", "no (asked)", "no (routed out: never told high BP)",
               "no (routed out: never told to take a prescription)", "unknown"]
    return pd.Series(np.select(conds, lab, "unknown"), index=d.index)


def endpoints_for(d: pd.DataFrame, med: pd.Series, definition: str) -> dict[str, np.ndarray]:
    female = d["female"].to_numpy() == 1
    sbp, dbp = d["SBP"].to_numpy(), d["DBP"].to_numpy()
    valid_bp = d["valid_BP"].to_numpy().astype(bool)
    hdl, tg = d["LBDHDD"].to_numpy(), d["TRIG"].to_numpy()
    low_hdl = np.where(female, hdl < 50, hdl < 40)
    tg_hi = (tg >= 150) | d["on_lipid_meds"].to_numpy().astype(bool)   # cholesterol-medication handling unchanged (D1)
    glu = (d["LBXGLU"].to_numpy() >= 100) | d["on_dm_meds"].to_numpy().astype(bool) | d["dx_dm"].to_numpy().astype(bool)
    wc = np.where(female, d["BMXWAIST"].to_numpy() >= 88, d["BMXWAIST"].to_numpy() >= 102)
    valid_ms = d["valid_MetS_nowaist"].to_numpy().astype(bool)
    yes, unk = (med == "yes").to_numpy(), (med == "unknown").to_numpy()
    with np.errstate(invalid="ignore"):
        htn_meas = (sbp >= 130) | (dbp >= 80)
        mets_meas = (sbp >= 130) | (dbp >= 85)
    if definition == "B1 original":
        m_lo = m_hi = yes
    elif definition == "B1s strict unknown":
        m_lo, m_hi = yes, yes | unk
    else:
        m_lo = m_hi = np.zeros(len(d), dtype=bool)

    def classify(lo, hi, valid):
        out = np.where(lo == hi, lo.astype(float), np.nan)
        return np.where(valid, out, np.nan)

    if definition == "B3 measurement only" or definition == "B4 untreated only":
        htn = classify(htn_meas & valid_bp, htn_meas & valid_bp, valid_bp)
    else:
        valid_htn = valid_bp | m_lo  # as the pipeline: valid BP or on medication
        htn = classify((htn_meas & valid_bp) | m_lo, (htn_meas & valid_bp) | m_hi, valid_htn)
    base = glu.astype(int) + low_hdl.astype(int) + tg_hi.astype(int)
    c_lo = base + (mets_meas | m_lo).astype(int)
    c_hi = base + (mets_meas | m_hi).astype(int)
    out = {"ep_Hypertension": htn,
           "ep_MetS_NonWaist": classify(c_lo >= 2, c_hi >= 2, valid_ms),
           "ep_MetS_Full": classify(c_lo + wc >= 3, c_hi + wc >= 3, valid_ms)}
    if definition == "B4 untreated only":
        keep = med.str.startswith("no").to_numpy()
        out = {k: np.where(keep, v, np.nan) for k, v in out.items()}
    return out


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    data, files = {}, {}
    for cyc in ("2021_2023", "2017_2020"):
        d = cohort(cyc)
        bpq = read_xpt(cyc, "BPQ")
        keep = ["SEQN"] + [c for c in ("BPQ150", "BPQ040A", "BPQ050A") if c in bpq.columns and c not in d.columns]
        d = d.merge(bpq[keep], on="SEQN", how="left", validate="one_to_one")
        for c in ("BPQ150", "BPQ040A", "BPQ050A"):
            if c not in d.columns:
                d[c] = np.nan
        d["bp_med_status"] = bp_med_status(d, cyc)
        if not np.array_equal((d["bp_med_status"] == "yes").to_numpy(), d["on_bp_meds"].astype(bool).to_numpy()):
            raise AssertionError(f"{cyc}: bp_med_status 'yes' does not reproduce on_bp_meds")
        data[cyc], files[cyc] = d, bpq

    # ---- 1. routing verification at file level and in the analysis samples ----------------------------
    rows = []
    for cyc, bpq in files.items():
        told = bpq["BPQ020"]
        if cyc == "2021_2023":
            rows += [{"cycle": cyc, "population": "BPQ_L file", "item": "BPQ150 answered while BPQ020 != 1", "n": int((bpq["BPQ150"].notna() & told.ne(1)).sum())},
                     {"cycle": cyc, "population": "BPQ_L file", "item": "BPQ150 asked (BPQ020 == 1)", "n": int(told.eq(1).sum())},
                     {"cycle": cyc, "population": "BPQ_L file", "item": "BPQ150 == 1", "n": int(bpq["BPQ150"].eq(1).sum())}]
        else:
            rows += [{"cycle": cyc, "population": "P_BPQ file", "item": "BPQ040A answered while BPQ020 != 1", "n": int((bpq["BPQ040A"].notna() & told.ne(1)).sum())},
                     {"cycle": cyc, "population": "P_BPQ file", "item": "BPQ050A answered while BPQ040A != 1", "n": int((bpq["BPQ050A"].notna() & bpq["BPQ040A"].ne(1)).sum())},
                     {"cycle": cyc, "population": "P_BPQ file", "item": "BPQ040A asked (BPQ020 == 1)", "n": int(told.eq(1).sum())},
                     {"cycle": cyc, "population": "P_BPQ file", "item": "BPQ040A == 2 (told high BP, never told to take a prescription; routed out of BPQ050A)", "n": int((told.eq(1) & bpq["BPQ040A"].eq(2)).sum())},
                     {"cycle": cyc, "population": "P_BPQ file", "item": "BPQ050A == 1", "n": int(bpq["BPQ050A"].eq(1).sum())}]
    for cyc, d in data.items():
        for pop, m in [("anthropometric cohort", np.ones(len(d), bool)), ("hypertension sample (valid BP or medication)", d["valid_HTN"].astype(bool).to_numpy()),
                       ("non-waist / full MetS sample", d["valid_MetS_nowaist"].astype(bool).to_numpy())]:
            for s_, n in d.loc[m, "bp_med_status"].value_counts().items():
                rows.append({"cycle": cyc, "population": pop, "item": f"BP medication status = {s_}", "n": int(n)})
    pd.DataFrame(rows).to_csv(OUT / "routing_verified_counts.csv", index=False)

    # ---- 2. weighted share of adults on BP medication, and medication-only classification ---------------
    med_rows = []
    for cyc, d in data.items():
        for pop, mask, wcol in [("hypertension sample", d["valid_HTN"].astype(bool), "WT_MEC"),
                                ("non-waist MetS sample", d["valid_MetS_nowaist"].astype(bool), "WT_FAST")]:
            s = d.loc[mask].reset_index(drop=True)
            st, ps, w = s["SDMVSTRA"].to_numpy(), s["SDMVPSU"].to_numpy(), s[wcol].to_numpy()
            meas_ok = s["valid_BP"].astype(bool).to_numpy()
            with np.errstate(invalid="ignore"):
                below = meas_ok & ~((s["SBP"].to_numpy() >= 130) | (s["DBP"].to_numpy() >= 80))
            for item, y in [("on BP medication", (s["bp_med_status"] == "yes").to_numpy()),
                            ("BP medication status unknown", (s["bp_med_status"] == "unknown").to_numpy()),
                            ("hypertensive by medication only (measured BP < 130/80 or not measured)", (s["bp_med_status"] == "yes").to_numpy() & (below | ~meas_ok))]:
                p, lo, hi, ddf = svy_prop_ci(y.astype(float), w, st, ps)
                med_rows.append({"cycle": cyc, "population": pop, "weight": wcol, "item": item, "n": len(s), "n_yes": int(y.sum()),
                                 "weighted_pct": 100 * p, "ci_low": 100 * lo, "ci_high": 100 * hi, "design_df": ddf})
    pd.DataFrame(med_rows).to_csv(OUT / "bp_medication_prevalence.csv", index=False)

    # ---- 3. sensitivity analyses -------------------------------------------------------------------
    d21 = data["2021_2023"]
    defs = {cyc: {k: endpoints_for(d, d["bp_med_status"], k) for k in DEFS} for cyc, d in data.items()}
    for cyc, d in data.items():
        for ep, _, _ in ENDPOINTS:
            a, b = defs[cyc]["B1 original"][ep], d[ep].to_numpy()
            if not (np.array_equal(np.isnan(a), np.isnan(b)) and np.array_equal(a[~np.isnan(a)], b[~np.isnan(b)])):
                raise AssertionError(f"B1 does not reproduce {ep} in {cyc}")
    beta_c, di_c = _fit_logit_formula(d21.loc[d21["ep_MetS_NonWaist"].notna()], "ep_MetS_NonWaist", "WT_FAST", "Z_OMRI")

    prev_out, recl_out, auc_out, diff_out, cal_out, coef_out, clin_out = [], [], [], [], [], [], []
    for ep, label, wcol in ENDPOINTS:
        for dname in DEFS:
            tr = d21.assign(_y=defs["2021_2023"][dname][ep])
            tr = tr.loc[tr["_y"].notna()]
            models = {name: _fit_logit_formula(tr, "_y", wcol, col)
                      for name, col in [("AgeSex+OMRI", "Z_OMRI"), ("AgeSex+BMI", "z_BMI"), ("AgeSex+WHtR", "z_WHtR"), ("AgeSex only", None)]}
            dm = dmatrix("1 + cr(age, df=4, constraints='center') * female + Z_OMRI", data=tr, return_type="dataframe")
            fit = svy_logit(tr["_y"].to_numpy(), dm.to_numpy(), tr[wcol].to_numpy(), tr["SDMVSTRA"].to_numpy(), tr["SDMVPSU"].to_numpy())
            j = list(dm.columns).index("Z_OMRI")
            tq = stats.t.ppf(0.975, fit["df"])
            coef_out.append({"endpoint": label, "definition": dname, "n": len(tr), "OR_per_SD_Z_OMRI": np.exp(fit["beta"][j]),
                             "ci_low": np.exp(fit["beta"][j] - tq * fit["se"][j]), "ci_high": np.exp(fit["beta"][j] + tq * fit["se"][j]),
                             "design_df": fit["df"], "method": "survey logit, Taylor SE, t(design df); age x sex adjusted; 2021-2023"})
            for cyc, d in data.items():
                yall, y1 = defs[cyc][dname][ep], defs[cyc]["B1 original"][ep]
                ev, ev1 = ~np.isnan(yall), ~np.isnan(y1)
                recl_out.append({"endpoint": label, "definition": dname, "cycle": cyc, "n_B1": int(ev1.sum()), "n_definition": int(ev.sum()),
                                 "excluded_vs_B1": int((ev1 & ~ev).sum()), "added_vs_B1": int((~ev1 & ev).sum()),
                                 "reclassified_1_to_0": int((ev1 & ev & (y1 == 1) & (yall == 0)).sum()),
                                 "reclassified_0_to_1": int((ev1 & ev & (y1 == 0) & (yall == 1)).sum())})
                s = d.assign(_y=yall).loc[ev].reset_index(drop=True)
                y, w = s["_y"].to_numpy(), s[wcol].to_numpy()
                st, ps = s["SDMVSTRA"].to_numpy(), s["SDMVPSU"].to_numpy()
                ddf = design_df(st, ps)
                p, lo, hi, _ = svy_prop_ci(y, w, st, ps)
                prev_out.append({"endpoint": label, "definition": dname, "cycle": cyc, "n": len(s), "events_unw": int(y.sum()),
                                 "weighted_prevalence_pct": 100 * p, "ci_low": 100 * lo, "ci_high": 100 * hi, "design_df": ddf, "weight": wcol})
                preds = {name: _predict_logit(di, beta, s) for name, (beta, di) in models.items()}
                p_clin = _predict_logit(di_c, beta_c, s)

                def _rep(ii, mm, preds=preds, p_clin=p_clin, y=y, w=w, ep=ep):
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
                fitnote = "fitted on 2021-2023 under this definition" + ("" if cyc == "2021_2023" else ", applied frozen")
                for name in preds:
                    c = design_t_ci(pt[("auc", name)], R[("auc", name)], ddf)
                    auc_out.append({"endpoint": label, "definition": dname, "cycle": cyc, "model": name, "n": len(s),
                                    "auc": pt[("auc", name)], "ci_low": c["ci_low"], "ci_high": c["ci_high"], "design_df": ddf, "fit": fitnote})
                for ref in ("AgeSex+BMI", "AgeSex+WHtR"):
                    d0 = pt[("auc", "AgeSex+OMRI")] - pt[("auc", ref)]
                    dr = R[("auc", "AgeSex+OMRI")] - R[("auc", ref)]
                    c = design_t_ci(d0, dr, ddf)
                    diff_out.append({"endpoint": label, "definition": dname, "cycle": cyc, "comparison": f"AgeSex+OMRI - {ref}",
                                     "difference": d0, "ci_low": c["ci_low"], "ci_high": c["ci_high"],
                                     "p_t_df": boot_wald_p_t(d0, dr, ddf), "design_df": ddf})
                for k in ("O_E_ratio", "calibration_intercept", "calibration_slope", "brier", "scaled_brier"):
                    c = design_t_ci(pt[("cal", k)], R[("cal", k)], ddf, metric_scale(k))
                    cal_out.append({"endpoint": label, "definition": dname, "cycle": cyc, "model": "AgeSex+OMRI (" + fitnote + ")",
                                    "metric": k, "estimate": pt[("cal", k)], "ci_low": c["ci_low"], "ci_high": c["ci_high"], "design_df": ddf})
                if ep == "ep_MetS_NonWaist":
                    for k in ("auc", "observed", "mean_predicted", "O_E_ratio", "calibration_intercept", "calibration_slope"):
                        c = design_t_ci(pt[("clin", k)], R[("clin", k)], ddf, metric_scale(k))
                        clin_out.append({"definition": dname, "cycle": cyc, "model": "deployed OMRI-Clinical v1.1 (fitted on B1 = original, frozen)",
                                         "like_for_like": dname in ("B1 original", "B1s strict unknown"),
                                         "metric": k, "estimate": pt[("clin", k)], "ci_low": c["ci_low"], "ci_high": c["ci_high"], "design_df": ddf})
    diff = pd.DataFrame(diff_out)
    for _, g in diff.groupby(["definition", "cycle"]):
        diff.loc[g.index, "p_t_df_holm_6"] = holm_adjust(g["p_t_df"].to_numpy())  # 3 endpoints x {BMI, WHtR}
    for name, rows_ in [("sensitivity_prevalence.csv", prev_out), ("sensitivity_reclassification.csv", recl_out),
                        ("sensitivity_auc.csv", auc_out), ("sensitivity_calibration_refitted_omri_model.csv", cal_out),
                        ("sensitivity_or_per_sd_z_omri_2021.csv", coef_out), ("sensitivity_omri_clinical_v1_1.csv", clin_out)]:
        pd.DataFrame(rows_).to_csv(OUT / name, index=False)
    diff.to_csv(OUT / "sensitivity_paired_auc_differences.csv", index=False)
    (OUT / "run_info.json").write_text(json.dumps({"script": "audit/post_audit/s03_bp_medication_routing.py", "B": B, "seed": SEED,
                                                   "packages": package_versions()}, indent=1))
    print(f"Wrote {len(list(OUT.glob('*')))} files to {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
