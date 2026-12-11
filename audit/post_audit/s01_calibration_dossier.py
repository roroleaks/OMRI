"""S-01: OMRI-Clinical calibration decision dossier — analyses (post-audit; advisory, exploratory).

NOTHING here changes the deployed model. OMRI-Clinical v1.1 (omri_frozen_spec.json, omri_calculator.py,
assets/omri.js) is reproduced and evaluated; candidate updates are estimated and evaluated only.

Outcome scales
  "as measured"            : the pipeline non-waist MetS outcome in 2017-2020 (triglycerides on the
                             2017-2020 assay scale).
  "TG-harmonised (forward)": 2017-2020 triglycerides converted to the 2021-2023 scale with the NCHS
                             forward equation LBXTLG = 12.45 + 1.022 x LBXTR (TRIGLY_L documentation),
                             i.e. the scale on which v1.1 was derived. This is the like-for-like scale.

Scenario A  retain v1.1          : calibration of v1.1 overall and by age group and sex, on both scales.
Scenario B  versioned update     : on the TG-harmonised scale, M1 intercept-only and M2 logistic
                                   recalibration of logit(p_v1.1), estimated in 2017-2020 alone and in both
                                   cycles pooled (equal weight per cycle). Optimism: apparent vs PSU-grouped
                                   5-fold out-of-fold performance within 2017-2020; transport: the
                                   2017-2020 update applied back to 2021-2023.
Scenario C  age term             : M3 = M1 + c * 1[age < 40]; M4 = M1 + c * (age - 50)/10. The age
                                   coefficient is estimated separately in each cycle (consistency check)
                                   with design-based t intervals, plus out-of-fold evaluation.
Inference: Rao-Wu PSU bootstrap (B = 500), design-df t intervals (df 15 / 25); domain estimation over the
full design for subgroups.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (B, ROOT, SEED, _fit_logit_formula, _predict_logit, cohort, design_df, design_t_ci,  # noqa: E402
                    metric_scale, package_versions, rao_wu_replicates)
import phase3_clinical_and_composite as p3  # noqa: E402
from omri_calculator import compute_omri  # noqa: E402
from omri_cv import check_psu_grouping, make_psu_grouped_folds, training_weight_factors  # noqa: E402

sys.path.insert(0, str(ROOT / "audit"))
from remediation_lab_assay import lipid_endpoints, tg_forward  # noqa: E402

OUT = ROOT / "audit" / "post_audit_outputs" / "s01_calibration"
AGE_GROUPS = [("18-39", 18, 40), ("40-59", 40, 60), ("60-80", 60, 200)]
METRICS = ["observed", "mean_predicted", "O_E_ratio", "calibration_intercept", "calibration_slope", "brier",
           "scaled_brier", "auc", "mean_abs_decile_error"]


def lp(p):
    return np.log(p / (1 - p))


def expit(x):
    return 1 / (1 + np.exp(-np.clip(x, -25, 25)))


def fit_update(y, p, w, method, age=None):
    """Weighted ML for the update parameters; offset logit(p_v1.1) for M1/M3/M4."""
    one = np.ones((len(y), 1))
    if method == "M1":
        a = p3._logit_point(y, one, w, offset=lp(p))
        return np.array([a[0], 1.0, 0.0])
    if method == "M2":
        ab = p3._logit_point(y, np.column_stack([one, lp(p)]), w)
        return np.array([ab[0], ab[1], 0.0])
    x = age_term(age, method)
    ac = p3._logit_point(y, np.column_stack([one, x]), w, offset=lp(p))
    return np.array([ac[0], 1.0, ac[1]])


def age_term(age, method):
    return (age < 40).astype(float) if method == "M3" else (age - 50.0) / 10.0


def apply_update(par, p, age, method):
    x = age_term(age, method) if method in ("M3", "M4") else 0.0
    return expit(par[0] + par[1] * lp(p) + par[2] * x)


def metrics(y, p, w):
    return {k: v for k, v in p3._clinical_cal_metrics(y, p, w).items() if k in METRICS}


def boot_metrics(sample, preds: dict, B=B, seed=SEED, domains=None):
    """Point and design-t CI for metrics of each prediction vector; optional domains (masks)."""
    st, ps = sample["SDMVSTRA"].to_numpy(), sample["SDMVPSU"].to_numpy()
    y, w = sample["_y"].to_numpy(), sample["WT_FAST"].to_numpy()
    ddf = design_df(st, ps)
    domains = domains or {"All": np.ones(len(sample), bool)}

    def one(mult):
        r = {}
        for dn, m in domains.items():
            ww = (w * mult)[m]
            keep = ww > 0
            for pn, p in preds.items():
                for k, v in metrics(y[m][keep], p[m][keep], ww[keep]).items():
                    r[(dn, pn, k)] = v
        return r

    pt = one(np.ones(len(y)))
    reps = []
    for ii, mm in rao_wu_replicates(st, ps, B, seed=seed):
        mult = np.zeros(len(y))
        np.add.at(mult, ii, mm)
        reps.append(one(mult))
    rows = []
    for key, v in pt.items():
        arr = np.array([r[key] for r in reps], float)
        c = design_t_ci(v, arr, ddf, metric_scale(key[2]))
        rows.append({"domain": key[0], "prediction": key[1], "metric": key[2], "estimate": v,
                     "ci_low": c["ci_low"], "ci_high": c["ci_high"], "design_df": ddf,
                     "n": int(domains[key[0]].sum()), "events": int(y[domains[key[0]]].sum())})
    return rows


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    d21, d17 = cohort("2021_2023"), cohort("2017_2020")
    s21 = d21.loc[d21["ep_MetS_NonWaist"].notna()].reset_index(drop=True)
    beta, di = _fit_logit_formula(s21, "ep_MetS_NonWaist", "WT_FAST", "Z_OMRI")

    # --- v1.1 reproduction check against the deployed Python calculator ---------------------------------
    chk = s21.sample(200, random_state=1)
    calc = np.array([compute_omri(r.age, int(r.RIAGENDR), r.BMXWT, r.BMXHT, r.BMXWAIST, r.BMXHIP)["OMRI_Clinical_0_100"]
                     for r in chk.itertuples()]) / 100
    max_dev = float(np.max(np.abs(calc - _predict_logit(di, beta, chk))))
    if max_dev > 1e-6:
        raise AssertionError(f"v1.1 reproduction differs from omri_calculator by {max_dev}")

    s17 = d17.loc[d17["ep_MetS_NonWaist"].notna()].reset_index(drop=True)
    harm = lipid_endpoints(s17, tg_forward(s17["TRIG"].to_numpy()))["ep_MetS_NonWaist"]
    if np.isnan(harm).any():
        raise AssertionError("harmonised outcome undefined for evaluable participants")
    p17, p21 = _predict_logit(di, beta, s17), _predict_logit(di, beta, s21)
    a17, a21 = s17["age"].to_numpy(), s21["age"].to_numpy()
    data = {"2021_2023": s21.assign(_y=s21["ep_MetS_NonWaist"]),
            "2017_2020 as measured": s17.assign(_y=s17["ep_MetS_NonWaist"]),
            "2017_2020 TG-harmonised": s17.assign(_y=harm)}

    def domains(s):
        dm = {"All": np.ones(len(s), bool)}
        for g, lo, hi in AGE_GROUPS:
            dm[f"age {g}"] = s["age"].between(lo, hi - 1e-9).to_numpy()
        dm["men"], dm["women"] = s["female"].eq(0).to_numpy(), s["female"].eq(1).to_numpy()
        return dm

    # --- Scenario A ------------------------------------------------------------------------------------
    rows = []
    for name, s in data.items():
        p = p21 if name == "2021_2023" else p17
        for r in boot_metrics(s, {"v1.1": p}, domains=domains(s)):
            rows.append({"scenario": "A retain v1.1", "evaluated_in": name, **r})
    scen_a = pd.DataFrame(rows)
    scen_a.to_csv(OUT / "scenario_A_v1_1_calibration.csv", index=False)

    # --- Scenario B / C: parameter estimates ----------------------------------------------------------
    y17h, w17, y21, w21 = harm, s17["WT_FAST"].to_numpy(), s21["ep_MetS_NonWaist"].to_numpy(), s21["WT_FAST"].to_numpy()
    st17, ps17 = s17["SDMVSTRA"].to_numpy(), s17["SDMVPSU"].to_numpy()
    st21, ps21 = s21["SDMVSTRA"].to_numpy(), s21["SDMVPSU"].to_numpy()
    ypool = np.concatenate([y21, y17h])
    ppool = np.concatenate([p21, p17])
    apool = np.concatenate([a21, a17])
    wpool = np.concatenate([w21 / w21.sum(), w17 / w17.sum()])
    par_rows, params = [], {}
    for method in ("M1", "M2", "M3", "M4"):
        for est_in, (y, p, w, age, st, ps) in {"2017_2020 TG-harmonised": (y17h, p17, w17, a17, st17, ps17),
                                               "2021_2023": (y21, p21, w21, a21, st21, ps21)}.items():
            if method in ("M1", "M2") and est_in == "2021_2023":
                continue  # v1.1 is the ML fit in 2021-2023: M1/M2 there are a = 0, b = 1 by construction
            par = fit_update(y, p, w, method, age)
            boots = np.array([fit_update(y[ii], p[ii], w[ii] * mm, method, age[ii]) for ii, mm in rao_wu_replicates(st, ps, B, seed=SEED)])
            ddf = design_df(st, ps)
            for j, pname in enumerate(["a (intercept)", "b (slope on logit p_v1.1)", "c (age term)"]):
                if (method in ("M1", "M3", "M4") and j == 1) or (method in ("M1", "M2") and j == 2):
                    continue
                c = design_t_ci(par[j], boots[:, j], ddf)
                null = 1.0 if j == 1 else 0.0
                par_rows.append({"method": method, "estimated_in": est_in, "parameter": pname, "estimate": par[j],
                                 "ci_low": c["ci_low"], "ci_high": c["ci_high"], "design_df": ddf,
                                 "p_t_df_vs_null": p3.boot_wald_p_t(par[j] - null, boots[:, j] - null, ddf), "null_value": null,
                                 "n": len(y), "events": int(y.sum()), "parameters_estimated": int(1 + (method != "M1"))})
            params[(method, est_in)] = par
        if method in ("M1", "M2"):
            pp = fit_update(ypool, ppool, wpool, method, apool)
            params[(method, "pooled")] = pp
            par_rows.append({"method": method, "estimated_in": "pooled (equal weight per cycle)", "parameter": "a (intercept)",
                             "estimate": pp[0], "n": len(ypool), "events": int(ypool.sum())})
            if method == "M2":
                par_rows.append({"method": method, "estimated_in": "pooled (equal weight per cycle)", "parameter": "b (slope on logit p_v1.1)",
                                 "estimate": pp[1], "n": len(ypool), "events": int(ypool.sum())})
    pd.DataFrame(par_rows).to_csv(OUT / "scenario_BC_update_parameters.csv", index=False)

    # --- Out-of-fold (PSU-grouped) predictions within 2017-2020 ------------------------------------------
    folds = np.asarray(make_psu_grouped_folds(st17.astype(int).tolist(), ps17.astype(int).tolist(), k=5, seed=2026))
    check_psu_grouping(st17.astype(int).tolist(), ps17.astype(int).tolist(), folds.tolist())
    oof = {}
    for method in ("M1", "M2", "M3", "M4"):
        o = np.empty(len(y17h))
        for f in range(5):
            tr = folds != f
            fac = np.asarray(training_weight_factors(st17.astype(int).tolist(), ps17.astype(int).tolist(), folds.tolist(), f))[tr]
            par = fit_update(y17h[tr], p17[tr], w17[tr] * fac, method, a17[tr])
            o[~tr] = apply_update(par, p17[~tr], a17[~tr], method)
        oof[method] = o

    preds17 = {"v1.1 (no update)": p17}
    for m in ("M1", "M2", "M3", "M4"):
        preds17[f"{m} apparent (estimated in 2017-2020)"] = apply_update(params[(m, "2017_2020 TG-harmonised")], p17, a17, m)
        preds17[f"{m} PSU-grouped 5-fold out-of-fold"] = oof[m]
    for m in ("M1", "M2"):
        preds17[f"{m} pooled update (apparent)"] = apply_update(params[(m, "pooled")], p17, a17, m)
    preds21 = {"v1.1 (no update)": p21}
    for m in ("M1", "M2", "M3", "M4"):
        preds21[f"{m} estimated in 2017-2020, applied to 2021-2023"] = apply_update(params[(m, "2017_2020 TG-harmonised")], p21, a21, m)
    for m in ("M1", "M2"):
        preds21[f"{m} pooled update (apparent)"] = apply_update(params[(m, "pooled")], p21, a21, m)
    ev = []
    for r in boot_metrics(data["2017_2020 TG-harmonised"], preds17, domains=domains(s17)):
        ev.append({"evaluated_in": "2017_2020 TG-harmonised", **r})
    for r in boot_metrics(data["2021_2023"], preds21, domains=domains(s21)):
        ev.append({"evaluated_in": "2021_2023", **r})
    ev = pd.DataFrame(ev)
    ev.to_csv(OUT / "scenario_BC_evaluation.csv", index=False)

    # --- Events per parameter -------------------------------------------------------------------------
    epp = []
    for name, y in [("2017_2020 TG-harmonised", y17h), ("2021_2023", y21)]:
        a = a17 if name.startswith("2017") else a21
        for g, lo, hi in AGE_GROUPS:
            m = (a >= lo) & (a < hi)
            epp.append({"sample": name, "age_group": g, "n": int(m.sum()), "events": int(y[m].sum()), "non_events": int((1 - y[m]).sum())})
    pd.DataFrame(epp).to_csv(OUT / "events_by_age_group.csv", index=False)

    plot(s17, harm, w17, preds17, p21, y21, w21)
    (OUT / "run_info.json").write_text(json.dumps({
        "script": "audit/post_audit/s01_calibration_dossier.py", "B": B, "seed": SEED,
        "v1_1_reproduction_max_abs_deviation_vs_omri_calculator": max_dev,
        "tg_forward_equation": "LBXTLG = 12.45 + 1.022 * LBXTR (NCHS TRIGLY_L documentation)",
        "status": "ADVISORY ONLY - no candidate is used by the calculators or the frozen specification",
        "packages": package_versions()}, indent=1))
    print(f"Wrote {len(list(OUT.glob('*')))} files to {OUT}")
    return 0


def plot(s17, y17, w17, preds17, p21, y21, w21):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    def deciles(y, p, w):
        o = np.argsort(p)
        d = np.minimum((np.cumsum(w[o]) / w.sum() * 10).astype(int), 9)
        return [(np.average(p[o][d == k], weights=w[o][d == k]), np.average(y[o][d == k], weights=w[o][d == k])) for k in range(10)]

    fig, axes = plt.subplots(1, 3, figsize=(15, 5))
    panels = [("2021-2023 (derivation; apparent)", [("v1.1", p21)], y21, w21),
              ("2017-2020, TG-harmonised outcome", [("v1.1 (no update)", preds17["v1.1 (no update)"]),
                                                   ("M1 intercept update, out-of-fold", preds17["M1 PSU-grouped 5-fold out-of-fold"]),
                                                   ("M3 intercept + age<40 term, out-of-fold", preds17["M3 PSU-grouped 5-fold out-of-fold"])], y17, w17),
              ("2017-2020 by age group, v1.1", None, y17, w17)]
    for ax, (title, series, y, w) in zip(axes, panels):
        ax.plot([0, 1], [0, 1], color="#999", lw=1, ls="--")
        if series is None:
            age = s17["age"].to_numpy()
            for (g, lo, hi), col in zip(AGE_GROUPS, ["#1f6fb2", "#d08a2c", "#4c9a5a"]):
                m = (age >= lo) & (age < hi)
                pts = np.array(deciles(y[m], preds17["v1.1 (no update)"][m], w[m]))
                ax.plot(pts[:, 0], pts[:, 1], "o-", color=col, ms=4, label=f"age {g}")
        else:
            for (lab, p), col in zip(series, ["#1f6fb2", "#d08a2c", "#4c9a5a"]):
                pts = np.array(deciles(y, p, w))
                ax.plot(pts[:, 0], pts[:, 1], "o-", color=col, ms=4, label=lab)
        ax.set_title(title, fontsize=10)
        ax.set_xlabel("Mean predicted probability (weighted decile)")
        ax.set_ylabel("Observed proportion")
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.legend(fontsize=8, loc="upper left")
    fig.suptitle("OMRI-Clinical calibration: decision dossier (advisory; v1.1 unchanged)", fontsize=11)
    fig.tight_layout()
    fig.savefig(OUT / "calibration_dossier.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    sys.exit(main())
