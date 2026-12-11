"""S-04: missing-measurement exclusions — structured missing-data assessment (post-audit; additive).

What it does
  1. Participant flow with exact denominators (DEMO -> examined -> adults -> MEC weight -> pregnancy ->
     complete anthropometry -> analysis samples).
  2. Item-level missingness for every anthropometric and laboratory input, with the NHANES BMX comment
     codes for the missing body measures.
  3. Included vs excluded adults (eligible adults who lack >= 1 of weight, height, waist, hip):
     survey-weighted comparisons (MEC weight, design-df t intervals) of age, sex, age >= 80, race and
     Hispanic origin, family income-to-poverty ratio, education, BMI where weight and height exist,
     blood pressure, HbA1c, HDL, medication use, and the endpoints that do not need body measures.
  4. A survey-weighted logistic model of exclusion on fully observed covariates.
  5. Inverse-probability-of-inclusion weighting (IPW) as a sensitivity analysis: an inclusion model on
     fully observed covariates (age spline x sex, race and Hispanic origin), re-estimated inside every
     bootstrap replicate, multiplies the original weights of included adults. The frozen models
     (OMRI-Clinical v1.1, and the age x sex + index models fitted on 2021-2023) are applied UNCHANGED;
     nothing is refitted and no anthropometric input is imputed.
  6. A direction check (bounding): endpoints that need no body measure (hypertension, diabetes,
     dysglycemia, dyslipidemia, non-waist MetS) are computed for excluded adults with the same
     definitions, so their prevalence can be compared with that of included adults.

The endpoint definitions are reproduced by running the pipeline's own `load_nhanes_cycle` with only the
"complete anthropometry" condition removed (source-level substitution, asserted below), and the result
is checked to match the pipeline's participant-level file exactly on the included adults.
"""
from __future__ import annotations

import inspect
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (B, RACE, ROOT, SEED, _fit_logit_formula, _predict_logit, _prob_metrics, cohort,  # noqa: E402
                    design_df, design_t_ci, metric_scale, package_versions, rao_wu_replicates, read_xpt, svy_auc,
                    svy_logit, svy_mean_ci, svy_prop_ci)
import phase3_clinical_and_composite as p3  # noqa: E402
from patsy import dmatrix  # noqa: E402
from scipy import stats  # noqa: E402

OUT = ROOT / "audit" / "post_audit_outputs" / "s04_missingness"
ANTHRO = ["BMXWT", "BMXHT", "BMXWAIST", "BMXHIP"]
COMMENT = {"BMXWT": "BMIWT", "BMXHT": "BMIHT", "BMXWAIST": "BMIWAIST", "BMXHIP": "BMIHIP"}
# Comment-code labels verified from the CDC codebooks BMX_L and P_BMX (identical in both cycles)
CODE_LABEL = {"BMIWT": {1: "Could not obtain", 3: "Clothing", 4: "Medical appliance"},
              "BMIHT": {1: "Could not obtain", 3: "Not straight"},
              "BMIWAIST": {1: "Could not obtain"}, "BMIHIP": {1: "Could not obtain"}}
ENDPOINTS = [("ep_IR", "HOMA-IR >= 2.5", "WT_FAST"), ("ep_MetS_NonWaist", "Non-waist MetS", "WT_FAST"),
             ("ep_MetS_Full", "Full MetS", "WT_FAST"), ("ep_Dysglycemia", "Dysglycemia", "WT_PHLEB"),
             ("ep_Diabetes", "Diabetes", "WT_PHLEB"), ("ep_Dyslipidemia", "Dyslipidemia", "WT_FAST"),
             ("ep_Hypertension", "Hypertension", "WT_MEC")]
NO_ANTHRO_ENDPOINTS = ["ep_MetS_NonWaist", "ep_Dysglycemia", "ep_Diabetes", "ep_Dyslipidemia", "ep_Hypertension"]
IPW_FORMULA = "1 + cr(age, df=4, constraints='center') * female + C(race)"


def load_all_eligible(cycle: str) -> pd.DataFrame:
    """Pipeline loader with only the complete-anthropometry condition removed."""
    src = inspect.getsource(p3.load_nhanes_cycle)
    target = "adults[anthro].notna().all(axis=1)\n        & "
    if src.count(target) != 1:
        raise AssertionError("pipeline filter not found exactly once; loader changed")
    src = src.replace(target, "").replace("def load_nhanes_cycle(", "def _load_all_eligible(")
    ns = dict(vars(p3))
    exec(compile(src, "<load_all_eligible>", "exec"), ns)  # noqa: S102 - audited source, one substitution
    with np.errstate(divide="ignore", invalid="ignore"):
        d = ns["_load_all_eligible"](cycle)
    d["included"] = d[ANTHRO].notna().all(axis=1)
    return d


def check_reproduces_pipeline(d: pd.DataFrame, cyc: str) -> None:
    ref = cohort(cyc).set_index("SEQN")
    inc = d.loc[d["included"]].set_index("SEQN")
    if set(inc.index) != set(ref.index):
        raise AssertionError(f"{cyc}: included adults differ from the pipeline cohort")
    for ep, _, _ in ENDPOINTS:
        a, b = inc.loc[ref.index, ep].to_numpy(float), ref[ep].to_numpy(float)
        if not (np.array_equal(np.isnan(a), np.isnan(b)) and np.allclose(a[~np.isnan(a)], b[~np.isnan(b)])):
            raise AssertionError(f"{cyc}: {ep} differs from the pipeline file")


def flow(cyc: str, d: pd.DataFrame) -> list[dict]:
    demo = read_xpt(cyc, "DEMO", ["SEQN", "RIDSTATR", "RIDAGEYR", "RIDEXPRG"])
    bmx = read_xpt(cyc, "BMX", ["SEQN"])
    ex = demo.loc[demo["RIDSTATR"].eq(2)]
    ad = ex.loc[ex["RIDAGEYR"].ge(18)]
    preg = ad["RIDEXPRG"].eq(1)
    full = d  # adults >= 18, positive MEC weight, not pregnant (no anthropometry condition)
    inc = d.loc[d["included"]]
    rows = [("All participants in DEMO file", len(demo)), ("Interviewed only (not examined, RIDSTATR = 1)", int(demo["RIDSTATR"].eq(1).sum())),
            ("Examined at MEC (RIDSTATR = 2)", len(ex)), ("Body-measures file records", len(bmx)),
            ("Examined adults aged >= 18", len(ad)), ("  excluded: pregnant at exam (RIDEXPRG = 1)", int(preg.sum())),
            ("  excluded: MEC weight missing or zero", int(len(ad) - preg.sum() - len(full))),
            ("Eligible adults (examined, >= 18, not pregnant, MEC weight > 0)", len(full)),
            ("  excluded: missing >= 1 of weight, height, waist, hip", int((~d["included"]).sum())),
            ("Anthropometric analysis cohort", len(inc)),
            ("  with positive fasting weight (fasting subsample)", int(inc["WT_FAST"].fillna(0).gt(0).sum())),
            ("  non-waist / full MetS evaluable", int(inc["ep_MetS_NonWaist"].notna().sum())),
            ("  HOMA-IR evaluable", int(inc["ep_IR"].notna().sum())),
            ("  dyslipidemia evaluable", int(inc["ep_Dyslipidemia"].notna().sum())),
            ("  dysglycemia / diabetes evaluable (positive phlebotomy weight)", int(inc["ep_Dysglycemia"].notna().sum())),
            ("  hypertension evaluable", int(inc["ep_Hypertension"].notna().sum()))]
    return [{"cycle": cyc, "step": i + 1, "description": s, "n": int(n)} for i, (s, n) in enumerate(rows)]


def item_missingness(cyc: str, d: pd.DataFrame, bmx: pd.DataFrame) -> list[dict]:
    dd = d.merge(bmx[["SEQN"] + list(COMMENT.values())], on="SEQN", how="left", validate="one_to_one")
    n = len(dd)
    rows = []
    for v in ANTHRO:
        miss = dd[v].isna()
        codes = dd.loc[miss, COMMENT[v]].value_counts(dropna=False).to_dict()
        rows.append({"cycle": cyc, "population": "eligible adults", "variable": v, "n": n, "n_missing": int(miss.sum()),
                     "pct_missing": 100 * miss.mean(),
                     "comment_codes_among_missing": "; ".join(f"{'no comment recorded' if pd.isna(k) else CODE_LABEL[COMMENT[v]].get(int(k), int(k))}: {c}" for k, c in codes.items())})
    only = dd.loc[~dd["included"], ANTHRO].isna()
    rows.append({"cycle": cyc, "population": "excluded adults", "variable": "number of body measures missing", "n": int((~dd["included"]).sum()),
                 "n_missing": np.nan, "pct_missing": np.nan,
                 "comment_codes_among_missing": "; ".join(f"{k} missing: {c}" for k, c in only.sum(axis=1).value_counts().sort_index().items())})
    patt = only.apply(lambda r: "+".join(c.replace("BMX", "") for c in ANTHRO if r[c]), axis=1).value_counts()
    rows.append({"cycle": cyc, "population": "excluded adults", "variable": "missingness pattern", "n": int(len(only)), "n_missing": np.nan,
                 "pct_missing": np.nan, "comment_codes_among_missing": "; ".join(f"{k}: {c}" for k, c in patt.items())})
    inc = dd.loc[dd["included"]]
    labs = [("LBXGH", "HbA1c", "WT_PHLEB"), ("LBDHDD", "HDL cholesterol", "WT_PHLEB"), ("LBXGLU", "Fasting glucose", "WT_FAST"),
            ("TRIG", "Triglycerides", "WT_FAST"), ("LBXIN", "Fasting insulin", "WT_FAST"), ("SBP", "Systolic BP (mean of readings)", "WT_MEC")]
    for v, lab, wc in labs:
        elig = inc[wc].fillna(0).gt(0)
        miss = inc.loc[elig, v].isna()
        rows.append({"cycle": cyc, "population": f"cohort members with positive {wc}", "variable": f"{v} ({lab})", "n": int(elig.sum()),
                     "n_missing": int(miss.sum()), "pct_missing": 100 * miss.mean(), "comment_codes_among_missing": ""})
    return rows


def describe(cyc: str, d: pd.DataFrame) -> list[dict]:
    st_all, ps_all = d["SDMVSTRA"].to_numpy(), d["SDMVPSU"].to_numpy()
    ddf = design_df(st_all, ps_all)
    rows = []

    def add(var, label, kind, values, mask_valid, wcol="WT_MEC"):
        for grp, gmask in (("included", d["included"].to_numpy()), ("excluded", ~d["included"].to_numpy())):
            m = gmask & mask_valid
            # domain estimate over the full design: zero weight outside the domain
            w = np.where(m, d[wcol].fillna(0).to_numpy(), 0.0)
            x = np.where(m, values, 0.0)
            if kind == "prop":
                est, lo, hi, _ = svy_prop_ci(x, w, st_all, ps_all, ddf)
                est, lo, hi = 100 * est, 100 * lo, 100 * hi
            else:
                est, lo, hi, _ = svy_mean_ci(x, w, st_all, ps_all, ddf)
            rows.append({"cycle": cyc, "variable": label, "statistic": "weighted %" if kind == "prop" else "weighted mean",
                         "group": grp, "n_valid": int(m.sum()), "estimate": est, "ci_low": lo, "ci_high": hi,
                         "weight": wcol, "design_df": ddf})

    true = np.ones(len(d), bool)
    add("age", "Age (years)", "mean", d["age"].to_numpy(float), true)
    add("age80", "Age recorded as 80 (top-coded, >= 80)", "prop", d["age"].ge(80).to_numpy(float), true)
    add("female", "Female", "prop", d["female"].to_numpy(float), true)
    for code, name in RACE.items():
        add("race", f"Race and Hispanic origin: {name}", "prop", d["RIDRETH3"].eq(code).to_numpy(float), true)
    ok = d["INDFMPIR"].notna().to_numpy()
    add("pir", "Family income-to-poverty ratio", "mean", d["INDFMPIR"].fillna(0).to_numpy(float), ok)
    add("pir_lt1", "Family income below poverty line (PIR < 1)", "prop", d["INDFMPIR"].lt(1).to_numpy(float), ok)
    ed = d["DMDEDUC2"].isin([1, 2, 3, 4, 5]).to_numpy()
    add("edu", "Education <= high school (adults >= 20)", "prop", d["DMDEDUC2"].isin([1, 2, 3]).to_numpy(float), ed)
    bmi = (d["BMXWT"] / (d["BMXHT"] / 100) ** 2)
    add("bmi", "BMI (kg/m^2), where weight and height measured", "mean", bmi.fillna(0).to_numpy(float), bmi.notna().to_numpy())
    add("bmi30", "BMI >= 30, where measured", "prop", bmi.ge(30).to_numpy(float), bmi.notna().to_numpy())
    wtonly = d["BMXWT"].notna().to_numpy()
    add("wt", "Weight (kg), where measured", "mean", d["BMXWT"].fillna(0).to_numpy(float), wtonly)
    sbp_ok = d["valid_BP"].to_numpy(bool)
    add("sbp", "Systolic BP (mmHg)", "mean", d["SBP"].fillna(0).to_numpy(float), sbp_ok)
    add("bpmed", "Taking BP medication (pipeline coding)", "prop", d["on_bp_meds"].to_numpy(float), true)
    add("dmdx", "Self-reported diagnosed diabetes", "prop", d["dx_dm"].to_numpy(float), true)
    hb = d["valid_HbA1c"].to_numpy(bool)
    add("hba1c", "HbA1c (%)", "mean", d["LBXGH"].fillna(0).to_numpy(float), hb, "WT_PHLEB")
    hd = d["valid_HDL"].to_numpy(bool)
    add("hdl", "HDL cholesterol (mg/dL)", "mean", d["LBDHDD"].fillna(0).to_numpy(float), hd, "WT_PHLEB")
    for ep, label, wcol in ENDPOINTS:
        if ep in NO_ANTHRO_ENDPOINTS:
            v = d[ep].notna().to_numpy()
            add(ep, f"Endpoint: {label}", "prop", d[ep].fillna(0).to_numpy(float), v, wcol)
    return rows


def _ipw_design(d: pd.DataFrame):
    return dmatrix(IPW_FORMULA, data=d.assign(race=d["RIDRETH3"].astype(int)), return_type="dataframe")


def _wlogit(y, X, w, iters=50):
    beta = np.zeros(X.shape[1])
    for _ in range(iters):
        eta = np.clip(X @ beta, -25, 25)
        p = 1 / (1 + np.exp(-eta))
        W = w * p * (1 - p)
        H = X.T @ (X * W[:, None])
        g = X.T @ (w * (y - p))
        step = np.linalg.solve(H + 1e-10 * np.eye(len(beta)), g)
        beta += step
        if np.max(np.abs(step)) < 1e-10:
            break
    return beta


def exclusion_model(cyc: str, d: pd.DataFrame) -> list[dict]:
    X = _ipw_design(d)
    y = (~d["included"]).to_numpy(float)
    fit = svy_logit(y, X.to_numpy(), d["WT_MEC"].to_numpy(), d["SDMVSTRA"].to_numpy(), d["SDMVPSU"].to_numpy())
    tq = stats.t.ppf(0.975, fit["df"])
    rows = []
    for j, name in enumerate(X.columns):
        b, se = fit["beta"][j], fit["se"][j]
        rows.append({"cycle": cyc, "outcome": "excluded (missing >= 1 body measure)", "term": name, "log_odds": b, "se": se,
                     "odds_ratio": np.exp(b), "or_ci_low": np.exp(b - tq * se), "or_ci_high": np.exp(b + tq * se),
                     "p_t_df": 2 * stats.t.sf(abs(b / se), fit["df"]), "design_df": fit["df"]})
    # age-group summary, easier to read than spline terms
    for lo_, hi_ in [(18, 40), (40, 60), (60, 80), (80, 200)]:
        m = d["age"].between(lo_, hi_ - 1e-9).to_numpy()
        w = np.where(m, d["WT_MEC"].to_numpy(), 0.0)
        p, l, h, ddf = svy_prop_ci(np.where(m, y, 0.0), w, d["SDMVSTRA"].to_numpy(), d["SDMVPSU"].to_numpy())
        rows.append({"cycle": cyc, "outcome": "weighted % excluded within age group", "term": f"age {lo_}-{'80+' if lo_ == 80 else hi_ - 1}",
                     "log_odds": np.nan, "se": np.nan, "odds_ratio": 100 * p, "or_ci_low": 100 * l, "or_ci_high": 100 * h,
                     "p_t_df": np.nan, "design_df": ddf, "n": int(m.sum()), "n_excluded": int((m & (y == 1)).sum())})
    return rows


def ipw_analysis(data: dict, models: dict, clin) -> tuple[list[dict], list[dict]]:
    beta_c, di_c = clin
    out, wsum = [], []
    for cyc, d in data.items():
        d = d.reset_index(drop=True)
        st, ps = d["SDMVSTRA"].to_numpy(), d["SDMVPSU"].to_numpy()
        ddf = design_df(st, ps)
        X = _ipw_design(d).to_numpy()
        inc = d["included"].to_numpy()
        wmec = d["WT_MEC"].to_numpy()
        inc_idx = np.flatnonzero(inc)
        ci = d.loc[inc].reset_index(drop=True)
        # predictions of frozen models on included adults (computed once; models never refitted)
        preds = {}
        for ep, _, wcol in ENDPOINTS:
            ev = ci[ep].notna().to_numpy()
            s = ci.loc[ev]
            pr = {name: _predict_logit(di, beta, s) for name, (beta, di) in models[ep].items()}
            if ep == "ep_MetS_NonWaist":
                pr["OMRI-Clinical v1.1"] = _predict_logit(di_c, beta_c, s)
            preds[ep] = (ev, pr)

        def stats_for(mult_full, ipw_factor_inc):
            r = {}
            for ep, _, wcol in ENDPOINTS:
                ev, pr = preds[ep]
                y = ci.loc[ev, ep].to_numpy()
                base_w = ci.loc[ev, wcol].to_numpy() * mult_full[inc_idx][ev]
                for scheme, f in (("original weights", np.ones(ev.sum())), ("IPW-adjusted weights", ipw_factor_inc[ev])):
                    w = base_w * f
                    r[(ep, scheme, "prevalence")] = np.average(y, weights=w) if w.sum() > 0 else np.nan
                    for name, p in pr.items():
                        r[(ep, scheme, f"auc {name}")] = svy_auc(y, p, w)
                    if ep == "ep_MetS_NonWaist":
                        m = _prob_metrics(y, pr["OMRI-Clinical v1.1"], w)
                        for k in ("O_E_ratio", "calibration_intercept", "calibration_slope"):
                            r[(ep, scheme, f"v1.1 {k}")] = m[k]
                    if "AgeSex+OMRI" in pr:
                        r[(ep, scheme, "AgeSex+OMRI O_E_ratio")] = _prob_metrics(y, pr["AgeSex+OMRI"], w)["O_E_ratio"]
                    for ref in ("AgeSex+BMI", "AgeSex+WHtR"):
                        r[(ep, scheme, f"diff OMRI-{ref}")] = r[(ep, scheme, "auc AgeSex+OMRI")] - r[(ep, scheme, f"auc {ref}")]
            return r

        def ipw_factor(mult):
            w = wmec * mult
            beta = _wlogit(inc.astype(float), X, w)
            p = 1 / (1 + np.exp(-np.clip(X @ beta, -25, 25)))
            f = 1 / p[inc_idx]
            # normalise so included adults carry the eligible population's weighted total
            return f * (w.sum() / (w[inc_idx] * f).sum()) if w[inc_idx].sum() > 0 else f, p

        f0, p0 = ipw_factor(np.ones(len(d)))
        wsum.append({"cycle": cyc, "n_eligible": len(d), "n_included": int(inc.sum()),
                     "min_inclusion_probability": float(p0[inc_idx].min()), "max_ipw_factor_normalised": float(f0.max()),
                     "p99_ipw_factor_normalised": float(np.quantile(f0, 0.99)),
                     "kish_effective_n_original": float(wmec[inc_idx].sum() ** 2 / (wmec[inc_idx] ** 2).sum()),
                     "kish_effective_n_ipw": float((wmec[inc_idx] * f0).sum() ** 2 / ((wmec[inc_idx] * f0) ** 2).sum()),
                     "inclusion_model": IPW_FORMULA + " (weighted by MEC weight; re-estimated in every replicate)"})
        pt = stats_for(np.ones(len(d)), f0)
        reps = []
        for ii, mm in rao_wu_replicates(st, ps, B, seed=SEED):
            mult = np.zeros(len(d))
            np.add.at(mult, ii, mm)
            reps.append(stats_for(mult, ipw_factor(mult)[0]))
        for k, v in pt.items():
            ep, scheme, metric = k
            arr = np.array([r[k] for r in reps], float)
            scale = metric_scale("O_E_ratio") if "O_E" in metric else ("identity" if metric.startswith("diff") or "calibration" in metric else metric_scale("auc") if metric.startswith("auc") else metric_scale("observed"))
            c = design_t_ci(v, arr, ddf, scale)
            out.append({"cycle": cyc, "endpoint": dict((e, l) for e, l, _ in ENDPOINTS)[ep], "weights": scheme, "metric": metric,
                        "estimate": v, "ci_low": c["ci_low"], "ci_high": c["ci_high"], "design_df": ddf,
                        "models": "frozen: fitted on 2021-2023 original weights; never refitted"})
    return out, wsum


def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    data, fl, im, de, em = {}, [], [], [], []
    for cyc in ("2021_2023", "2017_2020"):
        d = load_all_eligible(cyc)
        check_reproduces_pipeline(d, cyc)
        demo = read_xpt(cyc, "DEMO", ["SEQN", "INDFMPIR", "DMDEDUC2"])
        d = d.merge(demo, on="SEQN", how="left", validate="one_to_one")
        # frozen scores of included adults, taken from the pipeline file (never recomputed or imputed)
        d = d.merge(cohort(cyc)[["SEQN", "Z_OMRI", "z_BMI", "z_WHtR"]], on="SEQN", how="left", validate="one_to_one").reset_index(drop=True)
        data[cyc] = d
        fl += flow(cyc, d)
        im += item_missingness(cyc, d, read_xpt(cyc, "BMX"))
        de += describe(cyc, d)
        em += exclusion_model(cyc, d)
    pd.DataFrame(fl).to_csv(OUT / "participant_flow.csv", index=False)
    pd.DataFrame(im).to_csv(OUT / "item_missingness.csv", index=False)
    pd.DataFrame(de).to_csv(OUT / "included_vs_excluded_profile.csv", index=False)
    pd.DataFrame(em).to_csv(OUT / "exclusion_model.csv", index=False)

    d21 = cohort("2021_2023")
    models = {}
    for ep, _, wcol in ENDPOINTS:
        tr = d21.loc[d21[ep].notna()]
        models[ep] = {name: _fit_logit_formula(tr, ep, wcol, col)
                      for name, col in [("AgeSex+OMRI", "Z_OMRI"), ("AgeSex+BMI", "z_BMI"), ("AgeSex+WHtR", "z_WHtR")]}
    clin = _fit_logit_formula(d21.loc[d21["ep_MetS_NonWaist"].notna()], "ep_MetS_NonWaist", "WT_FAST", "Z_OMRI")
    ipw, wsum = ipw_analysis(data, models, clin)
    pd.DataFrame(ipw).to_csv(OUT / "ipw_sensitivity.csv", index=False)
    pd.DataFrame(wsum).to_csv(OUT / "ipw_weight_diagnostics.csv", index=False)
    plot_flow(pd.DataFrame(fl))
    (OUT / "run_info.json").write_text(json.dumps({"script": "audit/post_audit/s04_missingness.py", "B": B, "seed": SEED,
                                                   "ipw_formula": IPW_FORMULA, "packages": package_versions()}, indent=1))
    print(f"Wrote {len(list(OUT.glob('*')))} files to {OUT}")
    return 0


def plot_flow(fl: pd.DataFrame) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(13, 9))
    labels = {"2021_2023": "NHANES August 2021 - August 2023 (derivation)", "2017_2020": "NHANES 2017 - March 2020 (temporal validation)"}
    for ax, (cyc, g) in zip(axes, fl.groupby("cycle", sort=False)):
        g = g.reset_index(drop=True)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, len(g) + 1)
        ax.axis("off")
        ax.set_title(labels[cyc], fontsize=11, fontweight="bold")
        y = len(g)
        for _, r in g.iterrows():
            side = r["description"].startswith("  ")
            x = 0.12 if side else 0.02
            txt = f"{r['description'].strip()}\nn = {r['n']:,}"
            ax.text(x, y, txt, fontsize=8.5, va="center", ha="left",
                    bbox=dict(boxstyle="round,pad=0.35", fc="#eef3fb" if not side else "#fbf3ee", ec="#4a6fa5" if not side else "#b0773f"))
            y -= 1
    fig.tight_layout()
    fig.savefig(OUT / "participant_flow.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    sys.exit(main())
