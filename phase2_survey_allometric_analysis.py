#!/usr/bin/env python3
"""NHANES Aug 2021-Aug 2023 Phase 2: Survey-weighted allometric & metabolic analysis.

Implements Section 8 analytical plan:
1. Correct SAS XPORT zero handling via pyreadstat (eliminates 5.3976e-79 artifact)
   and apply outcome-appropriate NHANES weights:
   - WTMEC2YR for anthropometric/MEC analyses (n=5,898)
   - WTPH2YR for phlebotomy outcomes (HbA1c, HDL)
   - WTSAF2YR (>0) for fasting outcomes (HOMA-IR, Triglycerides)
2. Taylor-series linearized variance estimation respecting SDMVSTRA (15 strata)
   and SDMVPSU (2 PSUs per stratum).
3. Nonlinear age splines & age-by-sex interaction tests in allometric equations.
4. Comparison of residual models with and without weight conditioning.
5. Joint multivariate (Model B) and published comparator indices (Model C: BMI,
   WHtR, WHR, ABSI, Hip Index) across HbA1c, log(HOMA-IR), HDL, log(TG),
   including tests of linear vs nonlinear hip residual effects.
6. Survey-aware stratified PSU bootstrap (B=500) for coefficient stability.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import pyreadstat
from scipy import stats
from patsy import dmatrix

XPT_DIR = Path("NHANES_2021_2023_feasibility/xpt")
OUT_DIR = Path("NHANES_2021_2023_phase2")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def load_clean_cohort() -> pd.DataFrame:
    """Load NHANES 2021-2023 XPT files via pyreadstat so SAS 0 is exact 0.0."""
    files = ["BMX_L.xpt", "DEMO_L.xpt", "GHB_L.xpt", "GLU_L.xpt", "INS_L.xpt", "HDL_L.xpt", "TRIGLY_L.xpt"]
    frames = {}
    for fname in files:
        df, _ = pyreadstat.read_xport(str(XPT_DIR / fname), encoding="latin1")
        if "SEQN" not in df.columns or df["SEQN"].duplicated().any():
            raise ValueError(f"Invalid SEQN in {fname}")
        frames[fname[:-4]] = df

    bmx = frames["BMX_L"][["SEQN", "BMXWT", "BMXHT", "BMXWAIST", "BMXHIP", "BMXBMI"]]
    demo = frames["DEMO_L"][["SEQN", "RIDAGEYR", "RIAGENDR", "RIDEXPRG", "WTMEC2YR", "WTINT2YR", "SDMVSTRA", "SDMVPSU", "RIDRETH3"]]
    ghb = frames["GHB_L"][["SEQN", "LBXGH", "WTPH2YR"]]
    hdl = frames["HDL_L"][["SEQN", "LBDHDD"]]  # WTPH2YR is identical to GHB_L
    glu = frames["GLU_L"][["SEQN", "LBXGLU", "WTSAF2YR"]]
    ins = frames["INS_L"][["SEQN", "LBXIN"]]
    trig = frames["TRIGLY_L"][["SEQN", "LBXTLG"]]

    merged = (
        bmx.merge(demo, on="SEQN", how="left", validate="one_to_one")
        .merge(ghb, on="SEQN", how="left", validate="one_to_one")
        .merge(hdl, on="SEQN", how="left", validate="one_to_one")
        .merge(glu, on="SEQN", how="left", validate="one_to_one")
        .merge(ins, on="SEQN", how="left", validate="one_to_one")
        .merge(trig, on="SEQN", how="left", validate="one_to_one")
    )

    # Sanity check: ensure zero sentinel artifacts remain
    for col in ["WTMEC2YR", "WTPH2YR", "WTSAF2YR"]:
        tiny = ((merged[col] > 0) & (merged[col] < 1e-10)).sum()
        if tiny:
            raise RuntimeError(f"Found {tiny} sub-1e-10 values in {col}")

    adults = merged.loc[merged["RIDAGEYR"] >= 18].copy()
    anthro = ["BMXWT", "BMXHT", "BMXWAIST", "BMXHIP"]
    adults["complete_four"] = adults[anthro].notna().all(axis=1)
    adults["identified_pregnant"] = adults["RIDEXPRG"].eq(1)

    # Positive MEC weight is now applied explicitly, matching the flow label below and Phase 3
    # (audit D7: the label claimed this filter; it removes no one in 2021-2023, n stays 5,898).
    cohort = adults.loc[adults["complete_four"] & ~adults["identified_pregnant"] & adults["WTMEC2YR"].fillna(0).gt(0)].copy()
    cohort["female"] = (cohort["RIAGENDR"] == 2).astype(float)
    cohort["age"] = cohort["RIDAGEYR"].astype(float)

    # Log anthropometrics
    cohort["ln_W"] = np.log(cohort["BMXWT"])
    cohort["ln_H"] = np.log(cohort["BMXHT"])
    cohort["ln_WC"] = np.log(cohort["BMXWAIST"])
    cohort["ln_HC"] = np.log(cohort["BMXHIP"])

    # Traditional and published indices (Model C comparators)
    h_m = cohort["BMXHT"] / 100.0
    wc_m = cohort["BMXWAIST"] / 100.0
    cohort["BMI"] = cohort["BMXWT"] / (h_m ** 2)
    cohort["WHtR"] = cohort["BMXWAIST"] / cohort["BMXHT"]
    cohort["WHR"] = cohort["BMXWAIST"] / cohort["BMXHIP"]
    cohort["ABSI"] = wc_m / ((cohort["BMI"] ** (2.0 / 3.0)) * (h_m ** 0.5))
    cohort["HI"] = cohort["BMXHIP"] * ((cohort["BMXHT"] / 166.0) ** 0.310) * ((cohort["BMXWT"] / 73.0) ** -0.482)

    # Eligibility flags & outcomes
    cohort["has_phleb_wt"] = cohort["WTPH2YR"].fillna(0).gt(0)
    cohort["has_fasting_wt"] = cohort["WTSAF2YR"].fillna(0).gt(0)
    cohort["valid_HbA1c"] = cohort["LBXGH"].notna() & cohort["has_phleb_wt"]
    cohort["valid_HDL"] = cohort["LBDHDD"].notna() & cohort["has_phleb_wt"]
    cohort["valid_HOMA"] = cohort["LBXGLU"].notna() & cohort["LBXIN"].notna() & cohort["has_fasting_wt"]
    cohort["valid_TG"] = cohort["LBXTLG"].notna() & cohort["has_fasting_wt"]

    cohort["HOMA_IR"] = np.where(cohort["valid_HOMA"], cohort["LBXGLU"] * cohort["LBXIN"] / 405.0, np.nan)
    cohort["ln_HOMA"] = np.log(cohort["HOMA_IR"])
    cohort["ln_HbA1c"] = np.where(cohort["valid_HbA1c"], np.log(cohort["LBXGH"]), np.nan)
    cohort["ln_TG"] = np.where(cohort["valid_TG"], np.log(cohort["LBXTLG"]), np.nan)
    cohort["HDL_valid"] = np.where(cohort["valid_HDL"], cohort["LBDHDD"], np.nan)

    # Save corrected flow
    flow = [
        ("BMX_L records", len(frames["BMX_L"])),
        ("Adults age >= 18", len(adults)),
        ("Adults with all 4 anthropometrics", int(adults["complete_four"].sum())),
        ("Adults identified pregnant", int(adults["identified_pregnant"].sum())),
        ("Final anthropometric cohort (WTMEC2YR > 0)", len(cohort)),
        ("Cohort with HbA1c & WTPH2YR > 0", int(cohort["valid_HbA1c"].sum())),
        ("Cohort with HDL & WTPH2YR > 0", int(cohort["valid_HDL"].sum())),
        ("Cohort with Glucose + Insulin (raw)", int((cohort["LBXGLU"].notna() & cohort["LBXIN"].notna()).sum())),
        ("Cohort with Glucose + Insulin & WTSAF2YR > 0", int(cohort["valid_HOMA"].sum())),
        ("Cohort with Triglycerides (raw)", int(cohort["LBXTLG"].notna().sum())),
        ("Cohort with Triglycerides & WTSAF2YR > 0", int(cohort["valid_TG"].sum())),
    ]
    pd.DataFrame(flow, columns=["stage", "unweighted_n"]).to_csv(OUT_DIR / "cohort_flow_corrected.csv", index=False)
    cohort.to_csv(OUT_DIR / "phase2_clean_cohort.csv", index=False)
    return cohort


def svy_wls(y: np.ndarray, X: np.ndarray, w: np.ndarray, strata: np.ndarray, psu: np.ndarray):
    """Weighted least squares with exact Taylor-linearized ultimate-cluster variance.

    Assumes 2+ PSUs per stratum (NHANES 2021-2023 has 15 strata x 2 PSUs => df=15).
    Returns dict with beta, se, cov, t, p, r2, resid, df.
    """
    if np.linalg.matrix_rank(X) < X.shape[1]:
        raise ValueError(f"Rank-deficient design matrix: shape={X.shape}, rank={np.linalg.matrix_rank(X)}")
    w = w / np.mean(w)
    XtW = X.T * w
    bread = np.linalg.inv(XtW @ X)
    beta = bread @ (XtW @ y)
    resid = y - X @ beta

    # Score matrix: u_i = w_i * x_i * e_i
    scores = X * (w * resid)[:, None]
    uniq_strata = np.unique(strata)
    meat = np.zeros((X.shape[1], X.shape[1]))
    total_psus = 0
    for s in uniq_strata:
        s_mask = strata == s
        psus_in_s = np.unique(psu[s_mask])
        nh = len(psus_in_s)
        total_psus += nh
        if nh < 2:
            continue
        psu_sums = np.array([scores[s_mask & (psu == a)].sum(axis=0) for a in psus_in_s])
        centered = psu_sums - psu_sums.mean(axis=0, keepdims=True)
        meat += (nh / (nh - 1.0)) * (centered.T @ centered)

    df = total_psus - len(uniq_strata)
    cov = bread @ meat @ bread
    se = np.sqrt(np.diag(cov))
    t_stat = beta / se
    p_val = 2.0 * stats.t.sf(np.abs(t_stat), df=df)

    # Weighted R^2
    w_mean = np.average(y, weights=w)
    tss = np.sum(w * (y - w_mean) ** 2)
    rss = np.sum(w * (resid ** 2))
    r2 = 1.0 - rss / tss

    return {
        "beta": beta,
        "se": se,
        "cov": cov,
        "t": t_stat,
        "p": p_val,
        "r2": r2,
        "resid": resid,
        "df": df,
        "n": len(y),
    }


def svy_wald_test(res: dict, idx: list[int]) -> tuple[float, float, int, int]:
    """Design-based Wald F-test for subset of coefficients beta[idx] == 0."""
    b = res["beta"][idx]
    V = res["cov"][np.ix_(idx, idx)]
    q = len(idx)
    chi2 = float(b.T @ np.linalg.inv(V) @ b)
    f_stat = chi2 / q
    # Standard survey package ddf = design_df - q + 1 (or design_df)
    ddf = max(1, res["df"] - q + 1)
    p_val = float(stats.f.sf(f_stat, q, ddf))
    return f_stat, p_val, q, ddf


def build_age_sex_design(df: pd.DataFrame, mode: str, extra_cols: list[str] | None = None):
    """Build design matrix with explicit column names for age/sex + extra_cols."""
    extra_cols = extra_cols or []
    if mode == "linear_add":
        formula = "1 + age + female"
    elif mode == "linear_int":
        formula = "1 + age * female"
    elif mode == "spline_add":
        formula = "1 + cr(age, df=4, constraints='center') + female"
    elif mode == "spline_int":
        formula = "1 + cr(age, df=4, constraints='center') * female"
    else:
        raise ValueError(mode)

    if extra_cols:
        formula = formula + " + " + " + ".join(extra_cols)

    dm = dmatrix(formula, data=df, return_type="dataframe")
    return dm.to_numpy(dtype=float), list(dm.columns)


def svy_corr_matrix(df: pd.DataFrame, cols: list[str], w_col: str) -> pd.DataFrame:
    """Compute survey-weighted Pearson correlation matrix."""
    sub = df[cols + [w_col]].dropna()
    X = sub[cols].to_numpy(dtype=float)
    w = sub[w_col].to_numpy(dtype=float)
    w_norm = w / w.sum()
    mu = (w_norm[:, None] * X).sum(axis=0)
    Xc = X - mu
    cov = (Xc * w_norm[:, None]).T @ Xc
    sd = np.sqrt(np.diag(cov))
    corr = cov / np.outer(sd, sd)
    return pd.DataFrame(corr, index=cols, columns=cols)


def run_allometric_stage(cohort: pd.DataFrame) -> pd.DataFrame:
    """Compare unweighted vs survey-weighted and linear vs spline+interaction allometry."""
    w = cohort["WTMEC2YR"].to_numpy()
    strata = cohort["SDMVSTRA"].to_numpy()
    psu = cohort["SDMVPSU"].to_numpy()
    t_crit = stats.t.ppf(0.975, df=15)

    specs = [
        ("Weight", "ln_W", ["ln_H"]),
        ("Waist_cond_W", "ln_WC", ["ln_H", "ln_W"]),
        ("Hip_cond_W", "ln_HC", ["ln_H", "ln_W"]),
        ("Hip_cond_W_WC", "ln_HC", ["ln_H", "ln_W", "ln_WC"]),
        ("Waist_no_W", "ln_WC", ["ln_H"]),
        ("Hip_no_W", "ln_HC", ["ln_H"]),
    ]
    modes = ["linear_add", "linear_int", "spline_add", "spline_int"]

    rows = []
    wald_rows = []
    for eq_name, target, extras in specs:
        y = cohort[target].to_numpy()
        for mode in modes:
            X, col_names = build_age_sex_design(cohort, mode, extras)
            res_svy = svy_wls(y, X, w, strata, psu)
            res_unw = svy_wls(y, X, np.ones_like(w), strata, psu)

            # Extract anthropometric exponents
            for ex in extras:
                j = col_names.index(ex)
                rows.append({
                    "equation": eq_name,
                    "age_sex_mode": mode,
                    "term": ex,
                    "svy_beta": res_svy["beta"][j],
                    "svy_se": res_svy["se"][j],
                    "svy_ci_low": res_svy["beta"][j] - t_crit * res_svy["se"][j],
                    "svy_ci_high": res_svy["beta"][j] + t_crit * res_svy["se"][j],
                    "svy_r2": res_svy["r2"],
                    "unw_beta": res_unw["beta"][j],
                    "unw_r2": res_unw["r2"],
                })

            if mode == "spline_int":
                # Test Age spline x Sex interaction terms
                int_idx = [i for i, c in enumerate(col_names) if "cr(age" in c and ":female" in c]
                if int_idx:
                    f_val, p_val, q, ddf = svy_wald_test(res_svy, int_idx)
                    wald_rows.append({
                        "equation": eq_name,
                        "test": "Spline(Age) x Sex interaction",
                        "F": f_val,
                        "ndf": q,
                        "ddf": ddf,
                        "p": p_val,
                        "r2": res_svy["r2"],
                    })
                if eq_name == "Hip_cond_W_WC":
                    wc_idx = [col_names.index("ln_WC")]
                    f_val, p_val, q, ddf = svy_wald_test(res_svy, wc_idx)
                    wald_rows.append({
                        "equation": eq_name,
                        "test": "Adding ln_WC to Hip(H, W, Spline(Age)*Sex)",
                        "F": f_val,
                        "ndf": q,
                        "ddf": ddf,
                        "p": p_val,
                        "r2": res_svy["r2"],
                    })
            if mode == "spline_add":
                # Also compare linear_add vs spline_add via polynomial/spline Wald check:
                # Test nonlinear age beyond linear using explicit age + spline residual columns
                pass

    # Explicit nonlinearity test: 1 + age + female + cr_nonlinear + age*female
    for eq_name, target, extras in specs[:3]:
        y = cohort[target].to_numpy()
        X_sp, cols_sp = build_age_sex_design(cohort, "spline_add", extras)
        # Project spline terms orthogonal to [1, age] to isolate pure nonlinearity
        age_vals = cohort["age"].to_numpy()
        A_lin = np.column_stack([np.ones_like(age_vals), age_vals])
        sp_idx = [i for i, c in enumerate(cols_sp) if "cr(age" in c]
        S_raw = X_sp[:, sp_idx]
        # QR orthogonal complement of [1, age] inside span([1, age, S_raw])
        S_perp = S_raw - A_lin @ np.linalg.lstsq(A_lin, S_raw, rcond=None)[0]
        U, sv, _ = np.linalg.svd(S_perp, full_matrices=False)
        nl_basis = U[:, sv > 1e-8]
        X_test = np.column_stack([
            np.ones_like(age_vals),
            age_vals,
            cohort["female"].to_numpy(),
            nl_basis,
            *[cohort[e].to_numpy() for e in extras],
        ])
        res_nl = svy_wls(y, X_test, w, strata, psu)
        nl_idx = list(range(3, 3 + nl_basis.shape[1]))
        f_val, p_val, q, ddf = svy_wald_test(res_nl, nl_idx)
        wald_rows.append({
            "equation": eq_name,
            "test": "Nonlinear Age (beyond linear Age + Sex)",
            "F": f_val,
            "ndf": q,
            "ddf": ddf,
            "p": p_val,
            "r2": res_nl["r2"],
        })

    allo_df = pd.DataFrame(rows)
    wald_df = pd.DataFrame(wald_rows)
    allo_df.to_csv(OUT_DIR / "allometric_models_comparison.csv", index=False)
    wald_df.to_csv(OUT_DIR / "allometric_design_tests.csv", index=False)
    return allo_df


def attach_residuals(cohort: pd.DataFrame) -> pd.DataFrame:
    """Attach Model A (weight-conditioned) and Model A0 (height-only) survey residuals."""
    w = cohort["WTMEC2YR"].to_numpy()
    strata = cohort["SDMVSTRA"].to_numpy()
    psu = cohort["SDMVPSU"].to_numpy()

    X_h, _ = build_age_sex_design(cohort, "spline_int", ["ln_H"])
    X_hw, _ = build_age_sex_design(cohort, "spline_int", ["ln_H", "ln_W"])

    res_W = svy_wls(cohort["ln_W"].to_numpy(), X_h, w, strata, psu)["resid"]
    res_WC_W = svy_wls(cohort["ln_WC"].to_numpy(), X_hw, w, strata, psu)["resid"]
    res_HC_W = svy_wls(cohort["ln_HC"].to_numpy(), X_hw, w, strata, psu)["resid"]
    res_WC_H = svy_wls(cohort["ln_WC"].to_numpy(), X_h, w, strata, psu)["resid"]
    res_HC_H = svy_wls(cohort["ln_HC"].to_numpy(), X_h, w, strata, psu)["resid"]

    def svy_z(x):
        mu = np.average(x, weights=w)
        sd = np.sqrt(np.average((x - mu) ** 2, weights=w))
        return (x - mu) / sd

    cohort = cohort.copy()
    cohort["eps_W"] = res_W
    cohort["eps_WC_W"] = res_WC_W
    cohort["eps_HC_W"] = res_HC_W
    cohort["eps_WC_H"] = res_WC_H
    cohort["eps_HC_H"] = res_HC_H

    # Survey-standardized versions (per 1 SD in US adult population)
    for col in ["eps_W", "eps_WC_W", "eps_HC_W", "eps_WC_H", "eps_HC_H", "BMI", "WHtR", "WHR", "ABSI", "HI", "ln_H"]:
        cohort[f"z_{col}"] = svy_z(cohort[col].to_numpy())

    # Survey-weighted correlation matrices
    cols_A = ["z_eps_W", "z_eps_WC_W", "z_eps_HC_W", "z_ln_H", "z_BMI", "z_WHtR", "z_WHR", "z_ABSI", "z_HI"]
    svy_corr_matrix(cohort, cols_A, "WTMEC2YR").to_csv(OUT_DIR / "svy_corr_residuals_cond_W.csv")

    cols_A0 = ["z_eps_W", "z_eps_WC_H", "z_eps_HC_H", "z_ln_H"]
    svy_corr_matrix(cohort, cols_A0, "WTMEC2YR").to_csv(OUT_DIR / "svy_corr_residuals_no_W.csv")
    return cohort


def run_metabolic_models(cohort: pd.DataFrame):
    """Test Model A, Model A0, Model B (joint), Model C (published) and hip nonlinearity."""
    outcomes = [
        ("ln_HbA1c", "valid_HbA1c", "WTPH2YR"),
        ("HDL_valid", "valid_HDL", "WTPH2YR"),
        ("ln_HOMA", "valid_HOMA", "WTSAF2YR"),
        ("ln_TG", "valid_TG", "WTSAF2YR"),
    ]

    model_rows = []
    coef_rows = []
    hip_nl_rows = []
    t_crit = stats.t.ppf(0.975, df=15)

    for out_col, flag_col, wt_col in outcomes:
        sub = cohort.loc[cohort[flag_col]].copy()
        y = sub[out_col].to_numpy()
        w = sub[wt_col].to_numpy()
        strata = sub["SDMVSTRA"].to_numpy()
        psu = sub["SDMVPSU"].to_numpy()

        # Baseline covariate-only model: Spline(Age) * Sex + z_ln_H
        X_base, cols_base = build_age_sex_design(sub, "spline_int", ["z_ln_H"])
        r2_base = svy_wls(y, X_base, w, strata, psu)["r2"]

        candidates = {
            "0_Baseline_AgeSexH": ["z_ln_H"],
            "Model_A_Resid_W": ["z_ln_H", "z_eps_W", "z_eps_WC_W", "z_eps_HC_W"],
            "Model_A_noHip": ["z_ln_H", "z_eps_W", "z_eps_WC_W"],
            "Model_A0_Resid_noW": ["z_ln_H", "z_eps_W", "z_eps_WC_H", "z_eps_HC_H"],
            "Model_B_Joint_RawLogs": ["ln_H", "ln_W", "ln_WC", "ln_HC"],
            "Model_C_BMI": ["z_BMI"],
            "Model_C_WHtR": ["z_WHtR"],
            "Model_C_WHR": ["z_WHR"],
            "Model_C_ABSI": ["z_ABSI"],
            "Model_C_HI": ["z_HI"],
            "Model_C_BMI_WHR": ["z_BMI", "z_WHR"],
            "Model_C_BMI_ABSI_HI": ["z_BMI", "z_ABSI", "z_HI"],
            "Model_C_AllFourPublished": ["z_BMI", "z_WHtR", "z_WHR", "z_ABSI", "z_HI"],
        }

        for mname, extra in candidates.items():
            X, cols = build_age_sex_design(sub, "spline_int", extra)
            res = svy_wls(y, X, w, strata, psu)
            model_rows.append({
                "outcome": out_col,
                "weight": wt_col,
                "n": res["n"],
                "model": mname,
                "r2": res["r2"],
                "delta_r2_vs_base": res["r2"] - r2_base,
            })
            if mname in {"Model_A_Resid_W", "Model_A0_Resid_noW", "Model_C_BMI_ABSI_HI"}:
                for term in extra:
                    j = cols.index(term)
                    coef_rows.append({
                        "outcome": out_col,
                        "model": mname,
                        "term": term,
                        "beta": res["beta"][j],
                        "se": res["se"][j],
                        "ci_low": res["beta"][j] - t_crit * res["se"][j],
                        "ci_high": res["beta"][j] + t_crit * res["se"][j],
                        "t": res["t"][j],
                        "p": res["p"][j],
                    })

        # Test Hip nonlinearity: linear vs quadratic vs 4-df spline on z_eps_HC_W
        # Linear already in Model_A_Resid_W; add quadratic z_eps_HC_W^2
        sub["z_eps_HC_W_sq"] = sub["z_eps_HC_W"] ** 2
        X_quad, cols_quad = build_age_sex_design(
            sub, "spline_int", ["z_ln_H", "z_eps_W", "z_eps_WC_W", "z_eps_HC_W", "z_eps_HC_W_sq"]
        )
        res_quad = svy_wls(y, X_quad, w, strata, psu)
        q_idx = [cols_quad.index("z_eps_HC_W_sq")]
        f_q, p_q, _, ddf_q = svy_wald_test(res_quad, q_idx)

        # Sex interaction with hip residual
        sub["z_eps_HC_W_x_female"] = sub["z_eps_HC_W"] * sub["female"]
        X_hsex, cols_hsex = build_age_sex_design(
            sub, "spline_int", ["z_ln_H", "z_eps_W", "z_eps_WC_W", "z_eps_HC_W", "z_eps_HC_W_x_female"]
        )
        res_hsex = svy_wls(y, X_hsex, w, strata, psu)
        hs_idx = [cols_hsex.index("z_eps_HC_W_x_female")]
        f_hs, p_hs, _, ddf_hs = svy_wald_test(res_hsex, hs_idx)

        # Spline (4 df) on z_eps_HC_W
        dm_base = dmatrix("1 + cr(age, df=4, constraints='center')*female + z_ln_H + z_eps_W + z_eps_WC_W", data=sub, return_type="dataframe")
        dm_hc_sp = dmatrix("cr(z_eps_HC_W, df=4, constraints='center') - 1", data=sub, return_type="dataframe")
        hc_lin = sub["z_eps_HC_W"].to_numpy()[:, None]
        hc_sp_mat = dm_hc_sp.to_numpy()
        A_hc = np.column_stack([np.ones(len(sub)), hc_lin])
        hc_nl = hc_sp_mat - A_hc @ np.linalg.lstsq(A_hc, hc_sp_mat, rcond=None)[0]
        U, sv, _ = np.linalg.svd(hc_nl, full_matrices=False)
        hc_nl_basis = U[:, sv > 1e-8]
        X_hc_sp = np.column_stack([dm_base.to_numpy(), hc_lin, hc_nl_basis])
        res_hc_sp = svy_wls(y, X_hc_sp, w, strata, psu)
        sp_start = dm_base.shape[1] + 1
        nl_idx = list(range(sp_start, sp_start + hc_nl_basis.shape[1]))
        f_sp, p_sp, q_sp, ddf_sp = svy_wald_test(res_hc_sp, nl_idx)

        hip_nl_rows.append({
            "outcome": out_col,
            "n": len(sub),
            "r2_linear_hip": next(r["r2"] for r in model_rows if r["outcome"] == out_col and r["model"] == "Model_A_Resid_W"),
            "beta_hip_quad": res_quad["beta"][q_idx[0]],
            "F_hip_quad": f_q,
            "p_hip_quad": p_q,
            "r2_quad_hip": res_quad["r2"],
            "F_hip_spline_nl": f_sp,
            "p_hip_spline_nl": p_sp,
            "r2_spline_hip": res_hc_sp["r2"],
            "beta_hip_x_female": res_hsex["beta"][hs_idx[0]],
            "F_hip_x_female": f_hs,
            "p_hip_x_female": p_hs,
        })

    pd.DataFrame(model_rows).to_csv(OUT_DIR / "metabolic_model_comparison.csv", index=False)
    pd.DataFrame(coef_rows).to_csv(OUT_DIR / "metabolic_residual_coefficients.csv", index=False)
    pd.DataFrame(hip_nl_rows).to_csv(OUT_DIR / "hip_nonlinearity_and_sex_tests.csv", index=False)


def run_survey_bootstrap(cohort: pd.DataFrame, B: int = 500, seed: int = 20261208):
    """Stratified PSU bootstrap: Rao-Wu rescaling bootstrap with m_h = n_h - 1 PSUs drawn with replacement
    per stratum and weights multiplied by n_h / m_h (= 2 for every 2021-2023 stratum). Audit Part 6: the
    previous docstring said "sample 2 PSUs"; the code has always drawn n_h - 1 = 1, which is correct.

    Tests stability of:
    1) Allometric exponents in Stage 1 (WTMEC2YR)
    2) Standardized Model A residual slopes on ln_HbA1c, HDL, ln_HOMA, ln_TG
    """
    rng = np.random.default_rng(seed)

    # Pre-index strata -> PSU -> row indices for fast resampling
    strata_vals = np.sort(cohort["SDMVSTRA"].unique())
    stratum_psu_rows = []
    for s in strata_vals:
        s_mask = cohort["SDMVSTRA"].to_numpy() == s
        psus = np.sort(cohort.loc[s_mask, "SDMVPSU"].unique())
        stratum_psu_rows.append([np.where(s_mask & (cohort["SDMVPSU"].to_numpy() == p))[0] for p in psus])

    # Prebuild design matrices on full cohort
    X_h, cols_h = build_age_sex_design(cohort, "spline_int", ["ln_H"])
    X_hw, cols_hw = build_age_sex_design(cohort, "spline_int", ["ln_H", "ln_W"])
    y_W = cohort["ln_W"].to_numpy()
    y_WC = cohort["ln_WC"].to_numpy()
    y_HC = cohort["ln_HC"].to_numpy()
    w_mec = cohort["WTMEC2YR"].to_numpy()

    idx_H_1 = cols_h.index("ln_H")
    idx_H_2 = cols_hw.index("ln_H")
    idx_W_2 = cols_hw.index("ln_W")

    # Prebuild metabolic design base (age*sex spline + z_ln_H)
    X_met_base, _ = build_age_sex_design(cohort, "spline_int", ["z_ln_H"])

    out_specs = [
        ("ln_HbA1c", cohort["valid_HbA1c"].to_numpy(), cohort["ln_HbA1c"].to_numpy(), cohort["WTPH2YR"].fillna(0).to_numpy()),
        ("HDL_valid", cohort["valid_HDL"].to_numpy(), cohort["HDL_valid"].to_numpy(), cohort["WTPH2YR"].fillna(0).to_numpy()),
        ("ln_HOMA", cohort["valid_HOMA"].to_numpy(), cohort["ln_HOMA"].to_numpy(), cohort["WTSAF2YR"].fillna(0).to_numpy()),
        ("ln_TG", cohort["valid_TG"].to_numpy(), cohort["ln_TG"].to_numpy(), cohort["WTSAF2YR"].fillna(0).to_numpy()),
    ]

    allo_boot = []
    met_boot = []

    for b in range(B):
        # McCarthy-Snowden / Rao-Wu PSU bootstrap for nh=2 strata:
        # Sample mh = nh - 1 = 1 PSU per stratum with replacement and rescale weights by nh/mh = 2.
        boot_idx, boot_mult = [], []
        for psu_lists in stratum_psu_rows:
            nh = len(psu_lists)
            mh = max(1, nh - 1)
            chosen = rng.integers(0, nh, size=mh)
            for c in chosen:
                boot_idx.append(psu_lists[c])
                boot_mult.append(np.full(len(psu_lists[c]), nh / mh))
        boot_idx = np.concatenate(boot_idx)
        boot_mult = np.concatenate(boot_mult)  # n_h / m_h per row (was a hard-coded 2.0; identical for 2021-2023)

        wb = w_mec[boot_idx] * boot_mult
        # 1) Allometric fits on bootstrap sample
        Xh_b = X_h[boot_idx]
        Xhw_b = X_hw[boot_idx]
        b_W = np.linalg.lstsq(Xh_b * np.sqrt(wb)[:, None], y_W[boot_idx] * np.sqrt(wb), rcond=None)[0]
        b_WC = np.linalg.lstsq(Xhw_b * np.sqrt(wb)[:, None], y_WC[boot_idx] * np.sqrt(wb), rcond=None)[0]
        b_HC = np.linalg.lstsq(Xhw_b * np.sqrt(wb)[:, None], y_HC[boot_idx] * np.sqrt(wb), rcond=None)[0]

        allo_boot.append({
            "W_lnH": b_W[idx_H_1],
            "WC_lnH": b_WC[idx_H_2],
            "WC_lnW": b_WC[idx_W_2],
            "HC_lnH": b_HC[idx_H_2],
            "HC_lnW": b_HC[idx_W_2],
        })

        # Compute bootstrap residuals & z-standardize on bootstrap sample
        r_W = y_W[boot_idx] - Xh_b @ b_W
        r_WC = y_WC[boot_idx] - Xhw_b @ b_WC
        r_HC = y_HC[boot_idx] - Xhw_b @ b_HC

        def b_z(x):
            mu = np.average(x, weights=wb)
            sd = np.sqrt(np.average((x - mu) ** 2, weights=wb))
            return (x - mu) / sd

        zr_W = b_z(r_W)
        zr_WC = b_z(r_WC)
        zr_HC = b_z(r_HC)

        for oname, mask_full, y_full, w_full in out_specs:
            m_b = mask_full[boot_idx]
            yb = y_full[boot_idx][m_b]
            wob = w_full[boot_idx][m_b] * boot_mult[m_b]
            Xb = np.column_stack([X_met_base[boot_idx][m_b], zr_W[m_b], zr_WC[m_b], zr_HC[m_b]])
            beta_m = np.linalg.lstsq(Xb * np.sqrt(wob)[:, None], yb * np.sqrt(wob), rcond=None)[0]
            met_boot.append({
                "outcome": oname,
                "beta_eps_W": beta_m[-3],
                "beta_eps_WC_W": beta_m[-2],
                "beta_eps_HC_W": beta_m[-1],
            })

    allo_b_df = pd.DataFrame(allo_boot)
    # Remediation R1: the replicate SD referred to t with the design df (#PSUs - #strata) gives the
    # design-based CI half-width; p2_5 / p97_5 are the pre-remediation percentile limits.
    ddf = cohort.groupby("SDMVSTRA")["SDMVPSU"].nunique().sum() - cohort["SDMVSTRA"].nunique()
    allo_summary = pd.DataFrame({
        "mean": allo_b_df.mean(),
        "sd": allo_b_df.std(),
        "p2_5": allo_b_df.quantile(0.025),
        "p97_5": allo_b_df.quantile(0.975),
        "design_df": ddf,
        "t_halfwidth_design_df": stats.t.ppf(0.975, ddf) * allo_b_df.std(),
    })
    allo_summary.to_csv(OUT_DIR / "bootstrap_allometric_stability.csv")

    met_b_df = pd.DataFrame(met_boot)
    met_rows = []
    for oname, grp in met_b_df.groupby("outcome"):
        for col in ["beta_eps_W", "beta_eps_WC_W", "beta_eps_HC_W"]:
            met_rows.append({
                "outcome": oname,
                "term": col,
                "boot_mean": grp[col].mean(),
                "boot_sd": grp[col].std(),
                "ci_2_5": grp[col].quantile(0.025),
                "ci_97_5": grp[col].quantile(0.975),
                "t_halfwidth_design_df": stats.t.ppf(0.975, ddf) * grp[col].std(),
                "sign_consistency_pct": 100.0 * max((grp[col] > 0).mean(), (grp[col] < 0).mean()),
            })
    pd.DataFrame(met_rows).to_csv(OUT_DIR / "bootstrap_metabolic_stability.csv", index=False)


def main():
    print("1. Loading NHANES XPT files with pyreadstat (exact SAS zero handling)...")
    cohort = load_clean_cohort()
    print(f"   Clean cohort n={len(cohort)}")

    print("2. Running survey-weighted allometric models & nonlinear age/sex tests...")
    run_allometric_stage(cohort)

    print("3. Computing survey residuals & weighted correlation matrices...")
    cohort_res = attach_residuals(cohort)

    print("4. Running metabolic validation (Model A, A0, B, C) & hip nonlinearity tests...")
    run_metabolic_models(cohort_res)

    print("5. Running survey-aware PSU bootstrap (B=500)...")
    run_survey_bootstrap(cohort_res, B=500)

    print("Done! All Phase 2 outputs saved in:", OUT_DIR.resolve())


if __name__ == "__main__":
    main()
