"""S-05: race and Hispanic origin reporting and subgroup performance (post-audit; additive, descriptive).

RIDRETH3 ("Race/Hispanic origin w/ NH Asian") has identical codes and labels in DEMO_L and P_DEMO
(verified from the CDC codebooks): 1 Mexican American, 2 Other Hispanic, 3 Non-Hispanic White,
4 Non-Hispanic Black, 6 Non-Hispanic Asian, 7 Other race - including multi-racial (code 5 unused).
It is a recode of self-reported race and Hispanic origin. It is a social classification, not a
biological variable, and nothing here is interpreted biologically.

Outputs
  * Survey-weighted distribution (n, weighted %, design-df t interval) in each cohort and analysis sample.
  * Subgroup discrimination (AUC) of the frozen models (OMRI-Clinical v1.1 and the age x sex + index
    models fitted on 2021-2023) and calibration of v1.1 (O/E, calibration intercept and slope) within
    each group. Domain estimation: Rao-Wu replicates are drawn over the full design and statistics are
    computed on the group members inside each replicate, so design df are those of the full cohort.
  * Every subgroup estimate carries a reliability flag: "limited" if the group has < 100 events or
    < 100 non-events, or fewer than 2 PSUs with members in more than half of the strata.
No model is refitted within a group. No fairness, equity or generalisability claim follows from these
tables; group differences are not tested as hypotheses (exploratory description only).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (B, RACE, ROOT, SEED, _fit_logit_formula, _predict_logit, _prob_metrics, cohort,  # noqa: E402
                    design_df, design_t_ci, metric_scale, package_versions, rao_wu_replicates, svy_auc, svy_prop_ci)

OUT = ROOT / "audit" / "post_audit_outputs" / "s05_race_ethnicity"
ENDPOINTS = [("ep_MetS_NonWaist", "Non-waist MetS", "WT_FAST"), ("ep_MetS_Full", "Full MetS", "WT_FAST"),
             ("ep_Diabetes", "Diabetes", "WT_PHLEB"), ("ep_Hypertension", "Hypertension", "WT_MEC")]
MODELS = [("AgeSex+OMRI", "Z_OMRI"), ("AgeSex+BMI", "z_BMI"), ("AgeSex+WHtR", "z_WHtR")]


def distribution(cyc, d):
    rows = []
    st, ps = d["SDMVSTRA"].to_numpy(), d["SDMVPSU"].to_numpy()
    ddf = design_df(st, ps)
    samples = [("anthropometric cohort", np.ones(len(d), bool), "WT_MEC")] + [
        (f"{lab} sample", d[ep].notna().to_numpy(), wc) for ep, lab, wc in ENDPOINTS]
    for sname, m, wc in samples:
        w = np.where(m, d[wc].fillna(0).to_numpy(), 0.0)
        rows.append({"cycle": cyc, "sample": sname, "group": "missing RIDRETH3", "n": int((m & d["RIDRETH3"].isna()).sum()),
                     "weighted_pct": np.nan, "ci_low": np.nan, "ci_high": np.nan, "design_df": ddf, "weight": wc})
        for code, name in RACE.items():
            y = np.where(m, d["RIDRETH3"].eq(code).to_numpy(float), 0.0)
            p, lo, hi, _ = svy_prop_ci(y, w, st, ps, ddf)
            rows.append({"cycle": cyc, "sample": sname, "group": name, "n": int((m & d["RIDRETH3"].eq(code)).sum()),
                         "weighted_pct": 100 * p, "ci_low": 100 * lo, "ci_high": 100 * hi, "design_df": ddf, "weight": wc})
    return rows


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    data = {c: cohort(c) for c in ("2021_2023", "2017_2020")}
    d21 = data["2021_2023"]
    dist = []
    for cyc, d in data.items():
        dist += distribution(cyc, d)
    pd.DataFrame(dist).to_csv(OUT / "race_ethnicity_distribution.csv", index=False)

    models = {ep: {n: _fit_logit_formula(d21.loc[d21[ep].notna()], ep, wc, col) for n, col in MODELS} for ep, _, wc in ENDPOINTS}
    beta_c, di_c = _fit_logit_formula(d21.loc[d21["ep_MetS_NonWaist"].notna()], "ep_MetS_NonWaist", "WT_FAST", "Z_OMRI")
    perf, flags = [], []
    for cyc, d in data.items():
        d = d.reset_index(drop=True)
        st, ps = d["SDMVSTRA"].to_numpy(), d["SDMVPSU"].to_numpy()
        ddf = design_df(st, ps)
        reps_idx = list(rao_wu_replicates(st, ps, B, seed=SEED))
        for ep, lab, wc in ENDPOINTS:
            ev = d[ep].notna().to_numpy()
            preds = {n: np.full(len(d), np.nan) for n, _ in MODELS}
            for n in preds:
                beta, di = models[ep][n]
                preds[n][ev] = _predict_logit(di, beta, d.loc[ev])
            if ep == "ep_MetS_NonWaist":
                preds["OMRI-Clinical v1.1"] = np.full(len(d), np.nan)
                preds["OMRI-Clinical v1.1"][ev] = _predict_logit(di_c, beta_c, d.loc[ev])
            y_all, w_all = d[ep].to_numpy(), d[wc].fillna(0).to_numpy()
            groups = [("All adults", ev)] + [(name, ev & d["RIDRETH3"].eq(code).to_numpy()) for code, name in RACE.items()]
            for gname, m in groups:
                y = y_all[m]
                n_ev, n_ne = int((y == 1).sum()), int((y == 0).sum())
                strata_ok = pd.Series(ps[m]).groupby(st[m]).nunique()
                frac_2psu = float((strata_ok >= 2).sum() / len(np.unique(st)))
                limited = n_ev < 100 or n_ne < 100 or frac_2psu < 0.5
                flags.append({"cycle": cyc, "endpoint": lab, "group": gname, "n": int(m.sum()), "events": n_ev, "non_events": n_ne,
                              "fraction_of_strata_with_2_psus_represented": frac_2psu, "reliability": "limited" if limited else "adequate"})
                idx = np.flatnonzero(m)

                def stat(mult, idx=idx, preds=preds, y_all=y_all, w_all=w_all, ep=ep):
                    w = w_all[idx] * mult[idx]
                    yy = y_all[idx]
                    keep = w > 0
                    yy, w = yy[keep], w[keep]
                    r = {}
                    if yy.min() == yy.max():
                        return None
                    for n, p in preds.items():
                        r[("auc", n)] = svy_auc(yy, p[idx][keep], w)
                    for ref in ("AgeSex+BMI", "AgeSex+WHtR"):
                        r[("diff", ref)] = r[("auc", "AgeSex+OMRI")] - r[("auc", ref)]
                    r[("prev", "")] = np.average(yy, weights=w)
                    if ep == "ep_MetS_NonWaist":
                        mm = _prob_metrics(yy, preds["OMRI-Clinical v1.1"][idx][keep], w)
                        for k in ("O_E_ratio", "calibration_intercept", "calibration_slope", "mean_predicted"):
                            r[("cal", k)] = mm[k]
                    return r

                pt = stat(np.ones(len(d)))
                reps = []
                for ii, mm in reps_idx:
                    mult = np.zeros(len(d))
                    np.add.at(mult, ii, mm)
                    r = stat(mult)
                    if r is not None:
                        reps.append(r)
                for k, v in pt.items():
                    arr = np.array([r[k] for r in reps], float)
                    kind, name = k
                    scale = (metric_scale("auc") if kind == "auc" else metric_scale("observed") if kind == "prev"
                             else metric_scale(name) if kind == "cal" else "identity")
                    c = design_t_ci(v, arr, ddf, scale)
                    metric = {"auc": f"AUC {name}", "diff": f"AUC difference AgeSex+OMRI - {name}", "prev": "weighted prevalence",
                              "cal": f"OMRI-Clinical v1.1 {name}"}[kind]
                    perf.append({"cycle": cyc, "endpoint": lab, "group": gname, "metric": metric, "estimate": v,
                                 "ci_low": c["ci_low"], "ci_high": c["ci_high"], "design_df": ddf, "n": int(m.sum()), "events": n_ev,
                                 "valid_replicates": len(reps), "reliability": "limited" if limited else "adequate",
                                 "models": "frozen (fitted on all 2021-2023 adults; not refitted within groups)"})
    pd.DataFrame(perf).to_csv(OUT / "subgroup_performance.csv", index=False)
    pd.DataFrame(flags).to_csv(OUT / "subgroup_reliability_flags.csv", index=False)
    (OUT / "run_info.json").write_text(json.dumps({"script": "audit/post_audit/s05_race_ethnicity.py", "B": B, "seed": SEED,
                                                   "packages": package_versions()}, indent=1))
    print(f"Wrote {len(list(OUT.glob('*')))} files to {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
