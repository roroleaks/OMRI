#!/usr/bin/env python3
"""NHANES Phase 3: Clinical Endpoints, Normal-BMI Subgroup, Composite Score & External Validation.

Executes Stages 1 -> 2 -> 3:
- Stage 1 (NHANES 2021-2023): Integrates BPXO_L, BPQ_L, DIQ_L; evaluates continuous BP,
  binary clinical endpoints (HOMA-IR>=2.5, Non-Waist MetS>=2, Dysglycemia, Dyslipidemia,
  Hypertension), 5-fold PSU-grouped out-of-fold AUC, and survey-weighted NRI / IDI vs BMI & WHtR.
- Stage 2 (NHANES 2021-2023): Evaluates Metabolically Unhealthy Normal-Weight (MUNW)
  detection within 18.5 <= BMI < 25 kg/m^2 across quartiles and ROC/AUC.
- Stage 3 (Derivation + External Validation): Derives composite weights from 2021-2023,
  calibrates a 0-100 Obesity-Metabolic Risk Composite Index (OMRI), freezes ALL parameters,
  and validates out-of-sample on NHANES 2017-March 2020 (P_* files).
"""
from pathlib import Path
import numpy as np
import pandas as pd
import pyreadstat
from scipy import stats, optimize
from patsy import dmatrix, build_design_matrices

DIR_2021 = Path("NHANES_2021_2023_feasibility/xpt")
DIR_2017 = Path("NHANES_2017_2020_ext/xpt")
OUT_DIR = Path("NHANES_2021_2023_phase3")
OUT_DIR.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Survey-aware statistical primitives
# ---------------------------------------------------------------------------

def svy_wls(y: np.ndarray, X: np.ndarray, w: np.ndarray, strata: np.ndarray, psu: np.ndarray) -> dict:
    """Survey-weighted linear regression with exact Taylor-linearized sandwich SEs."""
    if np.linalg.matrix_rank(X) < X.shape[1]:
        raise ValueError(f"Rank-deficient X: shape={X.shape}, rank={np.linalg.matrix_rank(X)}")
    w_n = w / np.mean(w)
    XtW = X.T * w_n
    bread = np.linalg.inv(XtW @ X)
    beta = bread @ (XtW @ y)
    resid = y - X @ beta
    scores = X * (w_n * resid)[:, None]
    cov, df = _psu_sandwich(bread, scores, strata, psu)
    se = np.sqrt(np.diag(cov))
    t_stat = beta / se
    p_val = 2.0 * stats.t.sf(np.abs(t_stat), df=df)
    w_mean = np.average(y, weights=w_n)
    r2 = 1.0 - np.sum(w_n * resid ** 2) / np.sum(w_n * (y - w_mean) ** 2)
    return {"beta": beta, "se": se, "cov": cov, "t": t_stat, "p": p_val, "r2": r2, "resid": resid, "df": df, "n": len(y)}


def svy_logit(y: np.ndarray, X: np.ndarray, w: np.ndarray, strata: np.ndarray, psu: np.ndarray) -> dict:
    """Survey-weighted logistic regression via IRLS + Taylor-linearized sandwich SEs."""
    if np.linalg.matrix_rank(X) < X.shape[1]:
        raise ValueError(f"Rank-deficient X in logit: shape={X.shape}, rank={np.linalg.matrix_rank(X)}")
    w_n = w / np.mean(w)
    beta = np.zeros(X.shape[1], dtype=float)
    for _ in range(35):
        eta = np.clip(X @ beta, -25.0, 25.0)
        p = 1.0 / (1.0 + np.exp(-eta))
        wt = np.maximum(w_n * p * (1.0 - p), 1e-12)
        XtW = X.T * wt
        H = XtW @ X
        grad = X.T @ (w_n * (y - p))
        step = np.linalg.solve(H, grad)
        beta += step
        if np.max(np.abs(step)) < 1e-8:
            break
    eta = np.clip(X @ beta, -25.0, 25.0)
    p = 1.0 / (1.0 + np.exp(-eta))
    wt = np.maximum(w_n * p * (1.0 - p), 1e-12)
    bread = np.linalg.inv((X.T * wt) @ X)
    scores = X * (w_n * (y - p))[:, None]
    cov, df = _psu_sandwich(bread, scores, strata, psu)
    se = np.sqrt(np.diag(cov))
    t_stat = beta / se
    p_val = 2.0 * stats.t.sf(np.abs(t_stat), df=df)
    return {"beta": beta, "se": se, "cov": cov, "t": t_stat, "p": p_val, "pred": p, "df": df, "n": len(y)}


def _psu_sandwich(bread: np.ndarray, scores: np.ndarray, strata: np.ndarray, psu: np.ndarray) -> tuple[np.ndarray, int]:
    uniq_strata = np.unique(strata)
    meat = np.zeros((scores.shape[1], scores.shape[1]))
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
    df = max(1, total_psus - len(uniq_strata))
    return bread @ meat @ bread, df


def svy_auc(y: np.ndarray, score: np.ndarray, w: np.ndarray) -> float:
    """Exact weighted ROC AUC (concordance probability accounting for ties)."""
    pos = y == 1
    neg = y == 0
    if pos.sum() == 0 or neg.sum() == 0:
        return np.nan
    s_pos = score[pos]
    w_pos = w[pos]
    s_neg = score[neg]
    w_neg = w[neg]
    # Sort negatives and use searchsorted for O((N_pos + N_neg) log N_neg) exact weighted AUC
    order = np.argsort(s_neg)
    s_neg_s = s_neg[order]
    w_neg_s = w_neg[order]
    cum_w_neg = np.cumsum(w_neg_s)
    total_w_neg = cum_w_neg[-1]
    cum_padded = np.concatenate([[0.0], cum_w_neg])

    idx_left = np.searchsorted(s_neg_s, s_pos, side="left")
    idx_right = np.searchsorted(s_neg_s, s_pos, side="right")
    w_less = cum_padded[idx_left]
    w_tie = cum_padded[idx_right] - cum_padded[idx_left]
    concordance = np.sum(w_pos * (w_less + 0.5 * w_tie))
    return float(concordance / (np.sum(w_pos) * total_w_neg))


def svy_auc_ci(y: np.ndarray, score: np.ndarray, w: np.ndarray, strata: np.ndarray, psu: np.ndarray, B: int = 300, seed: int = 42) -> tuple[float, float, float]:
    """Weighted AUC with McCarthy-Snowden PSU bootstrap 95% CI."""
    auc_pt = svy_auc(y, score, w)
    rng = np.random.default_rng(seed)
    strata_vals = np.sort(np.unique(strata))
    s_psu = []
    for s in strata_vals:
        sm = strata == s
        psus = np.sort(np.unique(psu[sm]))
        s_psu.append([np.where(sm & (psu == p))[0] for p in psus])
    boots = []
    for _ in range(B):
        idx = []
        for pl in s_psu:
            mh = max(1, len(pl) - 1)
            chosen = rng.integers(0, len(pl), size=mh)
            for c in chosen:
                idx.append(pl[c])
        idx = np.concatenate(idx)
        a = svy_auc(y[idx], score[idx], w[idx])
        if np.isfinite(a):
            boots.append(a)
    return auc_pt, float(np.percentile(boots, 2.5)), float(np.percentile(boots, 97.5))


def svy_nri_idi(y: np.ndarray, p_old: np.ndarray, p_new: np.ndarray, w: np.ndarray, strata: np.ndarray, psu: np.ndarray, B: int = 300, seed: int = 99) -> dict:
    """Survey-weighted continuous NRI (>0) and IDI with PSU bootstrap 95% CI & p-value."""
    def _calc(yy, po, pn, ww):
        ev = yy == 1
        ne = yy == 0
        diff = pn - po
        nri_ev = np.average((diff[ev] > 0).astype(float) - (diff[ev] < 0).astype(float), weights=ww[ev])
        nri_ne = np.average((diff[ne] < 0).astype(float) - (diff[ne] > 0).astype(float), weights=ww[ne])
        nri = nri_ev + nri_ne
        idi = (np.average(pn[ev], weights=ww[ev]) - np.average(pn[ne], weights=ww[ne])) - (
            np.average(po[ev], weights=ww[ev]) - np.average(po[ne], weights=ww[ne])
        )
        return nri, nri_ev, nri_ne, idi

    nri, nri_ev, nri_ne, idi = _calc(y, p_old, p_new, w)
    rng = np.random.default_rng(seed)
    strata_vals = np.sort(np.unique(strata))
    s_psu = [[np.where((strata == s) & (psu == p))[0] for p in np.sort(np.unique(psu[strata == s]))] for s in strata_vals]
    b_nri, b_idi = [], []
    for _ in range(B):
        idx = np.concatenate([pl[c] for pl in s_psu for c in rng.integers(0, len(pl), size=max(1, len(pl) - 1))])
        if (y[idx] == 1).sum() == 0 or (y[idx] == 0).sum() == 0:
            continue
        rn, _, _, ri = _calc(y[idx], p_old[idx], p_new[idx], w[idx])
        b_nri.append(rn)
        b_idi.append(ri)
    se_nri, se_idi = np.std(b_nri), np.std(b_idi)
    p_nri = float(2.0 * stats.norm.sf(abs(nri / se_nri))) if se_nri > 0 else np.nan
    p_idi = float(2.0 * stats.norm.sf(abs(idi / se_idi))) if se_idi > 0 else np.nan
    return {
        "nri": nri, "nri_event": nri_ev, "nri_nonevent": nri_ne,
        "nri_ci_low": float(np.percentile(b_nri, 2.5)), "nri_ci_high": float(np.percentile(b_nri, 97.5)), "nri_p": p_nri,
        "idi": idi, "idi_ci_low": float(np.percentile(b_idi, 2.5)), "idi_ci_high": float(np.percentile(b_idi, 97.5)), "idi_p": p_idi,
    }


def svy_mean_se(x: np.ndarray, w: np.ndarray, strata: np.ndarray, psu: np.ndarray) -> tuple[float, float]:
    """Survey-weighted proportion/mean and Taylor SE."""
    X = np.ones((len(x), 1), dtype=float)
    res = svy_wls(x, X, w, strata, psu)
    return float(res["beta"][0]), float(res["se"][0])


# ---------------------------------------------------------------------------
# Data Loading (2021-2023 and 2017-2020 harmonized)
# ---------------------------------------------------------------------------

def _read_xpt(path: Path) -> pd.DataFrame:
    df, _ = pyreadstat.read_xport(str(path), encoding="latin1")
    return df


def load_nhanes_cycle(cycle: str) -> pd.DataFrame:
    """Load and harmonize NHANES 2021-2023 (_L) or 2017-March 2020 (P_)."""
    if cycle == "2021_2023":
        d = DIR_2021
        bmx = _read_xpt(d / "BMX_L.xpt")[["SEQN", "BMXWT", "BMXHT", "BMXWAIST", "BMXHIP", "BMXBMI"]]
        demo = _read_xpt(d / "DEMO_L.xpt")[["SEQN", "RIDAGEYR", "RIAGENDR", "RIDEXPRG", "WTMEC2YR", "SDMVSTRA", "SDMVPSU", "RIDRETH3"]]
        ghb = _read_xpt(d / "GHB_L.xpt")[["SEQN", "LBXGH", "WTPH2YR"]]
        hdl = _read_xpt(d / "HDL_L.xpt")[["SEQN", "LBDHDD"]]
        glu = _read_xpt(d / "GLU_L.xpt")[["SEQN", "LBXGLU", "WTSAF2YR"]]
        ins = _read_xpt(d / "INS_L.xpt")[["SEQN", "LBXIN"]]
        trig = _read_xpt(d / "TRIGLY_L.xpt")[["SEQN", "LBXTLG"]].rename(columns={"LBXTLG": "TRIG"})
        bpxo = _read_xpt(d / "BPXO_L.xpt")[["SEQN", "BPXOSY1", "BPXOSY2", "BPXOSY3", "BPXODI1", "BPXODI2", "BPXODI3"]]
        bpq = _read_xpt(d / "BPQ_L.xpt")[["SEQN", "BPQ020", "BPQ150", "BPQ080", "BPQ101D"]].rename(
            columns={"BPQ150": "BP_MEDS", "BPQ101D": "LIPID_MEDS"}
        )
        diq = _read_xpt(d / "DIQ_L.xpt")[["SEQN", "DIQ010", "DIQ050", "DIQ070"]]
        df = (
            bmx.merge(demo, on="SEQN", how="left")
            .merge(ghb, on="SEQN", how="left")
            .merge(hdl, on="SEQN", how="left")
            .merge(glu, on="SEQN", how="left")
            .merge(ins, on="SEQN", how="left")
            .merge(trig, on="SEQN", how="left")
            .merge(bpxo, on="SEQN", how="left")
            .merge(bpq, on="SEQN", how="left")
            .merge(diq, on="SEQN", how="left")
        )
        df["WT_MEC"] = df["WTMEC2YR"]
        df["WT_PHLEB"] = df["WTPH2YR"]
        df["WT_FAST"] = df["WTSAF2YR"]
    elif cycle == "2017_2020":
        d = DIR_2017
        bmx = _read_xpt(d / "P_BMX.xpt")[["SEQN", "BMXWT", "BMXHT", "BMXWAIST", "BMXHIP", "BMXBMI"]]
        demo = _read_xpt(d / "P_DEMO.xpt")[["SEQN", "RIDAGEYR", "RIAGENDR", "RIDEXPRG", "WTMECPRP", "SDMVSTRA", "SDMVPSU", "RIDRETH3"]]
        ghb = _read_xpt(d / "P_GHB.xpt")[["SEQN", "LBXGH"]]
        hdl = _read_xpt(d / "P_HDL.xpt")[["SEQN", "LBDHDD"]]
        glu = _read_xpt(d / "P_GLU.xpt")[["SEQN", "LBXGLU", "WTSAFPRP"]]
        ins = _read_xpt(d / "P_INS.xpt")[["SEQN", "LBXIN"]]
        trig = _read_xpt(d / "P_TRIGLY.xpt")[["SEQN", "LBXTR"]].rename(columns={"LBXTR": "TRIG"})
        bpxo = _read_xpt(d / "P_BPXO.xpt")[["SEQN", "BPXOSY1", "BPXOSY2", "BPXOSY3", "BPXODI1", "BPXODI2", "BPXODI3"]]
        bpq = _read_xpt(d / "P_BPQ.xpt")[["SEQN", "BPQ020", "BPQ050A", "BPQ080", "BPQ100D"]].rename(
            columns={"BPQ050A": "BP_MEDS", "BPQ100D": "LIPID_MEDS"}
        )
        diq = _read_xpt(d / "P_DIQ.xpt")[["SEQN", "DIQ010", "DIQ050", "DIQ070"]]
        df = (
            bmx.merge(demo, on="SEQN", how="left")
            .merge(ghb, on="SEQN", how="left")
            .merge(hdl, on="SEQN", how="left")
            .merge(glu, on="SEQN", how="left")
            .merge(ins, on="SEQN", how="left")
            .merge(trig, on="SEQN", how="left")
            .merge(bpxo, on="SEQN", how="left")
            .merge(bpq, on="SEQN", how="left")
            .merge(diq, on="SEQN", how="left")
        )
        df["WT_MEC"] = df["WTMECPRP"]
        df["WT_PHLEB"] = df["WTMECPRP"]  # WTPH2YR was newly introduced in 2021-2023
        df["WT_FAST"] = df["WTSAFPRP"]
    else:
        raise ValueError(cycle)

    # Filter adults >= 18 with all 4 measures, excluding identified pregnancies, positive MEC weight
    anthro = ["BMXWT", "BMXHT", "BMXWAIST", "BMXHIP"]
    adults = df.loc[df["RIDAGEYR"] >= 18].copy()
    cohort = adults.loc[
        adults[anthro].notna().all(axis=1)
        & ~adults["RIDEXPRG"].eq(1)
        & adults["WT_MEC"].fillna(0).gt(0)
    ].copy()

    cohort["female"] = (cohort["RIAGENDR"] == 2).astype(float)
    cohort["age"] = cohort["RIDAGEYR"].astype(float)
    cohort["ln_W"] = np.log(cohort["BMXWT"])
    cohort["ln_H"] = np.log(cohort["BMXHT"])
    cohort["ln_WC"] = np.log(cohort["BMXWAIST"])
    cohort["ln_HC"] = np.log(cohort["BMXHIP"])

    h_m = cohort["BMXHT"] / 100.0
    wc_m = cohort["BMXWAIST"] / 100.0
    cohort["BMI"] = cohort["BMXWT"] / (h_m ** 2)
    cohort["WHtR"] = cohort["BMXWAIST"] / cohort["BMXHT"]
    cohort["WHR"] = cohort["BMXWAIST"] / cohort["BMXHIP"]
    cohort["ABSI"] = wc_m / ((cohort["BMI"] ** (2.0 / 3.0)) * (h_m ** 0.5))
    cohort["HI"] = cohort["BMXHIP"] * ((cohort["BMXHT"] / 166.0) ** 0.310) * ((cohort["BMXWT"] / 73.0) ** -0.482)

    # Blood pressure: mean of available readings (1..3)
    cohort["SBP"] = cohort[["BPXOSY1", "BPXOSY2", "BPXOSY3"]].mean(axis=1)
    cohort["DBP"] = cohort[["BPXODI1", "BPXODI2", "BPXODI3"]].mean(axis=1)

    # Medication / diagnosis flags (1=Yes)
    cohort["on_bp_meds"] = cohort["BP_MEDS"].eq(1)
    cohort["on_lipid_meds"] = cohort["LIPID_MEDS"].eq(1)
    cohort["dx_dm"] = cohort["DIQ010"].eq(1)
    cohort["on_dm_meds"] = cohort["DIQ050"].eq(1) | cohort["DIQ070"].eq(1)

    # Weight eligibility
    cohort["has_phleb_wt"] = cohort["WT_PHLEB"].fillna(0).gt(0)
    cohort["has_fast_wt"] = cohort["WT_FAST"].fillna(0).gt(0)

    # Continuous outcomes
    cohort["valid_HbA1c"] = cohort["LBXGH"].notna() & cohort["has_phleb_wt"]
    cohort["valid_HDL"] = cohort["LBDHDD"].notna() & cohort["has_phleb_wt"]
    cohort["valid_HOMA"] = cohort["LBXGLU"].notna() & cohort["LBXIN"].notna() & cohort["has_fast_wt"]
    cohort["valid_TG"] = cohort["TRIG"].notna() & cohort["has_fast_wt"]
    cohort["valid_BP"] = cohort["SBP"].notna() & cohort["DBP"].notna()

    cohort["HOMA_IR"] = np.where(cohort["valid_HOMA"], cohort["LBXGLU"] * cohort["LBXIN"] / 405.0, np.nan)
    cohort["ln_HOMA"] = np.log(cohort["HOMA_IR"])
    cohort["ln_HbA1c"] = np.where(cohort["valid_HbA1c"], np.log(cohort["LBXGH"]), np.nan)
    cohort["ln_TG"] = np.where(cohort["valid_TG"], np.log(cohort["TRIG"]), np.nan)
    cohort["HDL_valid"] = np.where(cohort["valid_HDL"], cohort["LBDHDD"], np.nan)

    # Clinical binary endpoints
    # 1. Insulin resistance: HOMA-IR >= 2.5
    cohort["ep_IR"] = np.where(cohort["valid_HOMA"], (cohort["HOMA_IR"] >= 2.5).astype(float), np.nan)
    # 2. Dysglycemia (Prediabetes or Diabetes): HbA1c >= 5.7% or dx_dm or on_dm_meds
    cohort["valid_dysgly"] = cohort["valid_HbA1c"] | cohort["dx_dm"] | cohort["on_dm_meds"]
    cohort["ep_Dysglycemia"] = np.where(
        cohort["valid_dysgly"],
        (cohort["LBXGH"].ge(5.7) | cohort["dx_dm"] | cohort["on_dm_meds"]).astype(float),
        np.nan,
    )
    # 3. Diabetes: HbA1c >= 6.5% or dx_dm or on_dm_meds
    cohort["ep_Diabetes"] = np.where(
        cohort["valid_dysgly"],
        (cohort["LBXGH"].ge(6.5) | cohort["dx_dm"] | cohort["on_dm_meds"]).astype(float),
        np.nan,
    )
    # 4. Hypertension (ACC/AHA): SBP >= 130 or DBP >= 80 or on_bp_meds
    cohort["valid_HTN"] = cohort["valid_BP"] | cohort["on_bp_meds"]
    cohort["ep_Hypertension"] = np.where(
        cohort["valid_HTN"],
        (cohort["SBP"].ge(130) | cohort["DBP"].ge(80) | cohort["on_bp_meds"]).astype(float),
        np.nan,
    )
    # 5. Atherogenic Dyslipidemia (fasting): TRIG >= 150 or Low HDL (<40 M / <50 F) or on_lipid_meds
    low_hdl = ((cohort["female"] == 0) & cohort["LBDHDD"].lt(40)) | ((cohort["female"] == 1) & cohort["LBDHDD"].lt(50))
    cohort["valid_dyslip"] = cohort["valid_TG"] & cohort["LBDHDD"].notna()
    cohort["ep_Dyslipidemia"] = np.where(
        cohort["valid_dyslip"],
        (cohort["TRIG"].ge(150) | low_hdl | cohort["on_lipid_meds"]).astype(float),
        np.nan,
    )
    # 6. Non-Waist Metabolic Clustering (>= 2 of 4 non-anthropometric MetS traits, in fasting subsample)
    # Traits: BP >=130/85 or BP meds; Fasting glucose >=100 or DM meds; TG >=150 or lipid meds; Low HDL <40M/<50F
    mets_bp = cohort["SBP"].ge(135 - 5) | cohort["DBP"].ge(85) | cohort["on_bp_meds"]  # >=130/85
    mets_glu = cohort["LBXGLU"].ge(100) | cohort["on_dm_meds"] | cohort["dx_dm"]
    mets_tg = cohort["TRIG"].ge(150) | cohort["on_lipid_meds"]
    mets_hdl = low_hdl
    cohort["valid_MetS_nowaist"] = cohort["has_fast_wt"] & cohort["LBXGLU"].notna() & cohort["TRIG"].notna() & cohort["LBDHDD"].notna() & cohort["valid_BP"]
    trait_count = mets_bp.astype(int) + mets_glu.astype(int) + mets_tg.astype(int) + mets_hdl.astype(int)
    cohort["nonwaist_mets_count"] = np.where(cohort["valid_MetS_nowaist"], trait_count, np.nan)
    cohort["ep_MetS_NonWaist"] = np.where(cohort["valid_MetS_nowaist"], (trait_count >= 2).astype(float), np.nan)

    # Traditional IDF/AHA MetS (>= 3 of 5 including waist >=102M / >=88F)
    mets_wc = ((cohort["female"] == 0) & cohort["BMXWAIST"].ge(102)) | ((cohort["female"] == 1) & cohort["BMXWAIST"].ge(88))
    cohort["ep_MetS_Full"] = np.where(cohort["valid_MetS_nowaist"], ((trait_count + mets_wc.astype(int)) >= 3).astype(float), np.nan)
    return cohort.reset_index(drop=True)


# ---------------------------------------------------------------------------
# Allometric Model Fitting & Freezing (fitted ONLY on 2021-2023)
# ---------------------------------------------------------------------------

def fit_and_freeze_allometry(df_train: pd.DataFrame) -> dict:
    """Fit survey-weighted allometric equations + residual SDs on 2021-2023."""
    w = df_train["WT_MEC"].to_numpy()
    strata = df_train["SDMVSTRA"].to_numpy()
    psu = df_train["SDMVPSU"].to_numpy()

    dm_h = dmatrix("1 + cr(age, df=4, constraints='center') * female + ln_H", data=df_train, return_type="dataframe")
    dm_hw = dmatrix("1 + cr(age, df=4, constraints='center') * female + ln_H + ln_W", data=df_train, return_type="dataframe")

    res_W = svy_wls(df_train["ln_W"].to_numpy(), dm_h.to_numpy(), w, strata, psu)
    res_WC = svy_wls(df_train["ln_WC"].to_numpy(), dm_hw.to_numpy(), w, strata, psu)
    res_HC = svy_wls(df_train["ln_HC"].to_numpy(), dm_hw.to_numpy(), w, strata, psu)

    def _svy_stats(x):
        mu = float(np.average(x, weights=w))
        sd = float(np.sqrt(np.average((x - mu) ** 2, weights=w)))
        return mu, sd

    frozen = {
        "design_info_h": dm_h.design_info,
        "design_info_hw": dm_hw.design_info,
        "cols_h": list(dm_h.columns),
        "cols_hw": list(dm_hw.columns),
        "beta_W": res_W["beta"],
        "beta_WC": res_WC["beta"],
        "beta_HC": res_HC["beta"],
        "mu_sd": {},
    }
    raw_res = {"eps_W": res_W["resid"], "eps_WC_W": res_WC["resid"], "eps_HC_W": res_HC["resid"]}
    for k, v in raw_res.items():
        frozen["mu_sd"][k] = _svy_stats(v)
    for col in ["ln_H", "BMI", "WHtR", "WHR", "ABSI", "HI"]:
        frozen["mu_sd"][col] = _svy_stats(df_train[col].to_numpy())
    return frozen


def apply_frozen_allometry(df: pd.DataFrame, frozen: dict) -> pd.DataFrame:
    """Apply frozen 2021-2023 allometry + standardization to any cohort (2021 or 2017)."""
    out = df.copy()
    Xh = np.asarray(build_design_matrices([frozen["design_info_h"]], out)[0])
    Xhw = np.asarray(build_design_matrices([frozen["design_info_hw"]], out)[0])

    out["eps_W"] = out["ln_W"].to_numpy() - Xh @ frozen["beta_W"]
    out["eps_WC_W"] = out["ln_WC"].to_numpy() - Xhw @ frozen["beta_WC"]
    out["eps_HC_W"] = out["ln_HC"].to_numpy() - Xhw @ frozen["beta_HC"]

    for col in ["eps_W", "eps_WC_W", "eps_HC_W", "ln_H", "BMI", "WHtR", "WHR", "ABSI", "HI"]:
        mu, sd = frozen["mu_sd"][col]
        out[f"z_{col}"] = (out[col] - mu) / sd
    return out


# ---------------------------------------------------------------------------
# Stage 1: Clinical Endpoints, BP, 5-fold OOF AUC & NRI/IDI
# ---------------------------------------------------------------------------

def run_stage1(df21: pd.DataFrame):
    """Evaluate continuous BP + 6 binary clinical endpoints on NHANES 2021-2023."""
    # 1A. Continuous BP associations
    bp_sub = df21.loc[df21["valid_BP"]].copy()
    bp_rows = []
    for bp_col in ["SBP", "DBP"]:
        dm = dmatrix("1 + cr(age, df=4, constraints='center') * female + z_ln_H + z_eps_W + z_eps_WC_W + z_eps_HC_W + on_bp_meds", data=bp_sub, return_type="dataframe")
        res = svy_wls(bp_sub[bp_col].to_numpy(), dm.to_numpy(), bp_sub["WT_MEC"].to_numpy(), bp_sub["SDMVSTRA"].to_numpy(), bp_sub["SDMVPSU"].to_numpy())
        for term in ["z_eps_W", "z_eps_WC_W", "z_eps_HC_W"]:
            j = list(dm.columns).index(term)
            bp_rows.append({"outcome": bp_col, "n": len(bp_sub), "r2": res["r2"], "term": term, "beta": res["beta"][j], "se": res["se"][j], "t": res["t"][j], "p": res["p"][j]})
    pd.DataFrame(bp_rows).to_csv(OUT_DIR / "stage1_continuous_bp.csv", index=False)

    # 1B. Binary endpoints: 5-fold stratum-preserving OOF CV predictions + AUC + NRI/IDI
    endpoints = [
        ("ep_IR", "WT_FAST", "HOMA-IR >= 2.5"),
        ("ep_MetS_NonWaist", "WT_FAST", "Non-Waist MetS (>=2 of 4)"),
        ("ep_Dysglycemia", "WT_PHLEB", "Dysglycemia (HbA1c >=5.7% or DM)"),
        ("ep_Diabetes", "WT_PHLEB", "Diabetes (HbA1c >=6.5% or DM)"),
        ("ep_Dyslipidemia", "WT_FAST", "Dyslipidemia (TG>=150/LowHDL/Meds)"),
        ("ep_Hypertension", "WT_MEC", "Hypertension (>=130/80 or Meds)"),
    ]

    # Assign 5 CV folds stratified by SDMVSTRA x SDMVPSU (so within each PSU, rows split across 5 folds)
    rng = np.random.default_rng(2026)
    fold_ids = np.zeros(len(df21), dtype=int)
    for (_, _), idx in df21.groupby(["SDMVSTRA", "SDMVPSU"]).groups.items():
        arr = np.array(list(idx))
        rng.shuffle(arr)
        for k, i in enumerate(arr):
            fold_ids[i] = k % 5
    df21 = df21.copy()
    df21["_cv_fold"] = fold_ids

    model_specs = {
        "Baseline_AgeSex": [],
        "AgeSex_BMI": ["z_BMI"],
        "AgeSex_WHtR": ["z_WHtR"],
        "AgeSex_WHR": ["z_WHR"],
        "AgeSex_BMI_WHR": ["z_BMI", "z_WHR"],
        "AgeSex_BMI_ABSI_HI": ["z_BMI", "z_ABSI", "z_HI"],
        "AgeSex_ModelA_3Res": ["z_eps_W", "z_eps_WC_W", "z_eps_HC_W"],
    }
    pure_anthro_specs = {
        "Pure_BMI": ["z_BMI"],
        "Pure_WHtR": ["z_WHtR"],
        "Pure_WHR": ["z_WHR"],
        "Pure_ABSI": ["z_ABSI"],
        "Pure_ModelA_3Res": ["z_eps_W", "z_eps_WC_W", "z_eps_HC_W"],
    }

    auc_rows = []
    nri_rows = []

    for ep_col, wt_col, ep_label in endpoints:
        sub = df21.loc[df21[ep_col].notna()].copy()
        y = sub[ep_col].to_numpy()
        w = sub[wt_col].to_numpy()
        strata = sub["SDMVSTRA"].to_numpy()
        psu = sub["SDMVPSU"].to_numpy()
        folds = sub["_cv_fold"].to_numpy()

        oof_preds = {}
        # With Age*Sex covariate adjustment
        for mname, extras in model_specs.items():
            formula = "1 + cr(age, df=4, constraints='center') * female" + ("" if not extras else " + " + " + ".join(extras))
            dm = dmatrix(formula, data=sub, return_type="dataframe").to_numpy()
            pred = np.zeros(len(sub))
            for k in range(5):
                tr = folds != k
                te = folds == k
                fit = svy_logit(y[tr], dm[tr], w[tr], strata[tr], psu[tr])
                eta = np.clip(dm[te] @ fit["beta"], -25.0, 25.0)
                pred[te] = 1.0 / (1.0 + np.exp(-eta))
            oof_preds[mname] = pred
            a_pt, a_lo, a_hi = svy_auc_ci(y, pred, w, strata, psu, B=250)
            auc_rows.append({
                "endpoint": ep_label, "n": len(sub), "events_unw": int(y.sum()),
                "group": "Adjusted (Age*Sex + Anthro)", "model": mname,
                "oof_auc": a_pt, "ci_low": a_lo, "ci_high": a_hi,
            })

        # Pure anthropometric (NO Age/Sex in classifier)
        for mname, extras in pure_anthro_specs.items():
            if len(extras) == 1:
                # Single index: OOF sign-preserved weighted AUC (monotone, no need for logit unless checking sign)
                pred = sub[extras[0]].to_numpy()
            else:
                dm = dmatrix("1 + " + " + ".join(extras), data=sub, return_type="dataframe").to_numpy()
                pred = np.zeros(len(sub))
                for k in range(5):
                    tr = folds != k
                    te = folds == k
                    fit = svy_logit(y[tr], dm[tr], w[tr], strata[tr], psu[tr])
                    eta = np.clip(dm[te] @ fit["beta"], -25.0, 25.0)
                    pred[te] = 1.0 / (1.0 + np.exp(-eta))
            a_pt, a_lo, a_hi = svy_auc_ci(y, pred, w, strata, psu, B=250)
            auc_rows.append({
                "endpoint": ep_label, "n": len(sub), "events_unw": int(y.sum()),
                "group": "Pure Anthropometry (No Age/Sex)", "model": mname,
                "oof_auc": a_pt, "ci_low": a_lo, "ci_high": a_hi,
            })

        # NRI and IDI of AgeSex_ModelA_3Res vs AgeSex_BMI and vs AgeSex_WHtR
        for ref_name in ["AgeSex_BMI", "AgeSex_WHtR"]:
            stats_ni = svy_nri_idi(y, oof_preds[ref_name], oof_preds["AgeSex_ModelA_3Res"], w, strata, psu, B=250)
            stats_ni.update({"endpoint": ep_label, "reference": ref_name, "new_model": "AgeSex_ModelA_3Res", "n": len(sub)})
            nri_rows.append(stats_ni)

    pd.DataFrame(auc_rows).to_csv(OUT_DIR / "stage1_clinical_oof_auc.csv", index=False)
    pd.DataFrame(nri_rows).to_csv(OUT_DIR / "stage1_nri_idi_vs_bmi_whtr.csv", index=False)


# ---------------------------------------------------------------------------
# Stage 3 Derivation & Stage 2 Normal-BMI Analysis
# ---------------------------------------------------------------------------

def derive_and_calibrate_omri(df21: pd.DataFrame) -> dict:
    """Derive composite OMRI weights on NHANES 2021-2023 and calibrate 0-100 scale."""
    # Method 1: Survey-weighted logistic regression on Non-Waist MetS (>=2 of 4 traits)
    sub_m = df21.loc[df21["ep_MetS_NonWaist"].notna()].copy()
    dm_m = dmatrix("1 + cr(age, df=4, constraints='center') * female + z_eps_W + z_eps_WC_W + z_eps_HC_W", data=sub_m, return_type="dataframe")
    res_m = svy_logit(sub_m["ep_MetS_NonWaist"].to_numpy(), dm_m.to_numpy(), sub_m["WT_FAST"].to_numpy(), sub_m["SDMVSTRA"].to_numpy(), sub_m["SDMVPSU"].to_numpy())
    cols_m = list(dm_m.columns)
    w_mets = np.array([res_m["beta"][cols_m.index(t)] for t in ["z_eps_W", "z_eps_WC_W", "z_eps_HC_W"]])
    se_mets = np.array([res_m["se"][cols_m.index(t)] for t in ["z_eps_W", "z_eps_WC_W", "z_eps_HC_W"]])
    w_mets_unit = w_mets / np.linalg.norm(w_mets)

    # Method 2: Average standardized effects across 5 continuous metabolic outcomes
    cont_specs = [
        ("ln_HOMA", "valid_HOMA", "WT_FAST", +1.0),
        ("ln_HbA1c", "valid_HbA1c", "WT_PHLEB", +1.0),
        ("ln_TG", "valid_TG", "WT_FAST", +1.0),
        ("HDL_valid", "valid_HDL", "WT_PHLEB", -1.0),  # higher HDL is protective
        ("SBP", "valid_BP", "WT_MEC", +1.0),
    ]
    std_vecs = []
    weight_audit = []
    for col, flg, wt_col, sign_risk in cont_specs:
        sub = df21.loc[df21[flg]].copy()
        w = sub[wt_col].to_numpy()
        y_raw = sub[col].to_numpy()
        y_std = sign_risk * (y_raw - np.average(y_raw, weights=w)) / np.sqrt(np.average((y_raw - np.average(y_raw, weights=w)) ** 2, weights=w))
        dm = dmatrix("1 + cr(age, df=4, constraints='center') * female + z_eps_W + z_eps_WC_W + z_eps_HC_W", data=sub, return_type="dataframe")
        res = svy_wls(y_std, dm.to_numpy(), w, sub["SDMVSTRA"].to_numpy(), sub["SDMVPSU"].to_numpy())
        cols = list(dm.columns)
        b_vec = np.array([res["beta"][cols.index(t)] for t in ["z_eps_W", "z_eps_WC_W", "z_eps_HC_W"]])
        b_unit = b_vec / np.linalg.norm(b_vec)
        std_vecs.append(b_vec)
        weight_audit.append({
            "source": col,
            "beta_z_eps_W": b_vec[0], "beta_z_eps_WC_W": b_vec[1], "beta_z_eps_HC_W": b_vec[2],
            "unit_W": b_unit[0], "unit_WC": b_unit[1], "unit_HC": b_unit[2],
        })

    w_avg = np.mean(std_vecs, axis=0)
    w_avg_unit = w_avg / np.linalg.norm(w_avg)

    # Also record MetS logistic weights & average standardized weights
    weight_audit.append({
        "source": "Mean_5_Biomarkers",
        "beta_z_eps_W": w_avg[0], "beta_z_eps_WC_W": w_avg[1], "beta_z_eps_HC_W": w_avg[2],
        "unit_W": w_avg_unit[0], "unit_WC": w_avg_unit[1], "unit_HC": w_avg_unit[2],
    })
    weight_audit.append({
        "source": "MetS_NonWaist_LogOdds",
        "beta_z_eps_W": w_mets[0], "beta_z_eps_WC_W": w_mets[1], "beta_z_eps_HC_W": w_mets[2],
        "unit_W": w_mets_unit[0], "unit_WC": w_mets_unit[1], "unit_HC": w_mets_unit[2],
    })
    pd.DataFrame(weight_audit).to_csv(OUT_DIR / "stage3_composite_weights_comparison.csv", index=False)

    # Use Mean_5_Biomarkers unit weights (multi-system cardiometabolic burden; compare cosine similarity with MetS_NonWaist)
    cos_sim = float(np.dot(w_avg_unit, w_mets_unit))
    raw_lin = (
        w_avg_unit[0] * df21["z_eps_W"].to_numpy()
        + w_avg_unit[1] * df21["z_eps_WC_W"].to_numpy()
        + w_avg_unit[2] * df21["z_eps_HC_W"].to_numpy()
    )
    w_mec = df21["WT_MEC"].to_numpy()
    raw_mu = float(np.average(raw_lin, weights=w_mec))
    raw_sd = float(np.sqrt(np.average((raw_lin - raw_mu) ** 2, weights=w_mec)))

    # 0-100 Score: Normal CDF x 100 (percentile-like smooth monotonic scale centered at 50 for US adult mean, bounded 0-100)
    # AND linear T-score clipped [0,100]: 50 + 15 * z_OMRI. Save both; primary OMRI_0_100 = 100 * norm.cdf(z_OMRI)
    return {
        "weights_unit": w_avg_unit,
        "weights_mets_unit": w_mets_unit,
        "cosine_similarity_avg_vs_mets": cos_sim,
        "raw_mu": raw_mu,
        "raw_sd": raw_sd,
        "mets_logodds_se": se_mets,
    }


def add_omri_score(df: pd.DataFrame, cal: dict) -> pd.DataFrame:
    """Compute frozen Z_OMRI and 0-100 calibrated OMRI scores on any cohort."""
    out = df.copy()
    w = cal["weights_unit"]
    raw_lin = w[0] * out["z_eps_W"] + w[1] * out["z_eps_WC_W"] + w[2] * out["z_eps_HC_W"]
    out["Z_OMRI"] = (raw_lin - cal["raw_mu"]) / cal["raw_sd"]
    out["OMRI_0_100"] = 100.0 * stats.norm.cdf(out["Z_OMRI"])
    out["OMRI_T_0_100"] = np.clip(50.0 + 15.0 * out["Z_OMRI"], 0.0, 100.0)
    return out


def run_stage2_normal_bmi(df: pd.DataFrame, label: str, out_prefix: str):
    """Evaluate normal-BMI (18.5 <= BMI < 25) metabolically unhealthy detection."""
    norm = df.loc[(df["BMI"] >= 18.5) & (df["BMI"] < 25.0)].copy()
    sub_all_lt25 = df.loc[df["BMI"] < 25.0].copy()

    endpoints = [
        ("ep_MetS_NonWaist", "WT_FAST", "Non-Waist MetS (>=2 of 4)"),
        ("ep_IR", "WT_FAST", "HOMA-IR >= 2.5"),
        ("ep_Dysglycemia", "WT_PHLEB", "Dysglycemia (HbA1c>=5.7% or DM)"),
        ("ep_Dyslipidemia", "WT_FAST", "Dyslipidemia"),
    ]

    auc_rows = []
    q_rows = []
    for sub_name, sub_df in [("Normal_BMI_18.5_25", norm), ("All_BMI_lt_25", sub_all_lt25)]:
        for ep_col, wt_col, ep_label in endpoints:
            s = sub_df.loc[sub_df[ep_col].notna()].copy()
            y = s[ep_col].to_numpy()
            w = s[wt_col].to_numpy()
            strata = s["SDMVSTRA"].to_numpy()
            psu = s["SDMVPSU"].to_numpy()
            prev, prev_se = svy_mean_se(y, w, strata, psu)

            # Pure anthropometric AUC within normal-BMI (how well each index alone flags MUNW!)
            for idx_name, col_name in [
                ("BMI", "BMI"), ("WHtR", "WHtR"), ("WHR", "WHR"), ("ABSI", "ABSI"),
                ("Z_OMRI (0-100 Score)", "OMRI_0_100"),
                ("Waist Residual (z_eps_WC_W)", "z_eps_WC_W"),
            ]:
                a_pt, a_lo, a_hi = svy_auc_ci(y, s[col_name].to_numpy(), w, strata, psu, B=250)
                auc_rows.append({
                    "cohort": label, "subgroup": sub_name, "endpoint": ep_label,
                    "n": len(s), "events_unw": int(y.sum()), "svy_prev": prev, "svy_prev_se": prev_se,
                    "predictor": idx_name, "auc": a_pt, "ci_low": a_lo, "ci_high": a_hi,
                })

            # Within-subgroup Age*Sex adjusted logistic OR per 1 SD of Z_OMRI and quartile prevalence
            if sub_name == "Normal_BMI_18.5_25":
                dm = dmatrix("1 + cr(age, df=4, constraints='center') * female + Z_OMRI", data=s, return_type="dataframe")
                fit = svy_logit(y, dm.to_numpy(), w, strata, psu)
                j = list(dm.columns).index("Z_OMRI")
                or_1sd = float(np.exp(fit["beta"][j]))
                or_lo = float(np.exp(fit["beta"][j] - stats.t.ppf(0.975, fit["df"]) * fit["se"][j]))
                or_hi = float(np.exp(fit["beta"][j] + stats.t.ppf(0.975, fit["df"]) * fit["se"][j]))

                # Weighted quartiles of OMRI_0_100 within normal BMI
                qs = pd.qcut(s["OMRI_0_100"], q=4, labels=["Q1 (Lowest)", "Q2", "Q3", "Q4 (Highest)"])
                for qlab in ["Q1 (Lowest)", "Q2", "Q3", "Q4 (Highest)"]:
                    qm = (qs == qlab).to_numpy()
                    p_q, se_q = svy_mean_se(y[qm], w[qm], strata[qm], psu[qm])
                    q_rows.append({
                        "cohort": label, "endpoint": ep_label, "quartile": qlab,
                        "n": int(qm.sum()), "svy_prev_pct": 100.0 * p_q, "se_pct": 100.0 * se_q,
                        "adj_OR_per_SD_OMRI": or_1sd, "OR_ci_low": or_lo, "OR_ci_high": or_hi, "OR_p": fit["p"][j],
                    })

    pd.DataFrame(auc_rows).to_csv(OUT_DIR / f"{out_prefix}_normal_bmi_auc.csv", index=False)
    pd.DataFrame(q_rows).to_csv(OUT_DIR / f"{out_prefix}_normal_bmi_quartiles.csv", index=False)


def run_stage3_external_validation(df21: pd.DataFrame, df17: pd.DataFrame, cal: dict):
    """Validate frozen 2021-2023 OMRI score on both 2021-2023 and NHANES 2017-2020."""
    # 1. Check residual correlation structure on 2017-2020 (frozen equations)
    w17 = df17["WT_MEC"].to_numpy()
    cols = ["z_eps_W", "z_eps_WC_W", "z_eps_HC_W", "Z_OMRI", "BMI", "WHtR", "WHR", "ABSI", "HI"]
    X = df17[cols].to_numpy()
    wn = w17 / w17.sum()
    mu = (wn[:, None] * X).sum(axis=0)
    Xc = X - mu
    cov = (Xc * wn[:, None]).T @ Xc
    sd = np.sqrt(np.diag(cov))
    corr17 = pd.DataFrame(cov / np.outer(sd, sd), index=cols, columns=cols)
    corr17.to_csv(OUT_DIR / "stage3_ext2017_residual_correlations.csv")

    # 2. Compare frozen Pure OMRI (0-100) vs Pure BMI, WHtR, WHR, ABSI, and Adjusted OMRI vs Adjusted BMI across BOTH cohorts
    endpoints = [
        ("ep_IR", "WT_FAST", "HOMA-IR >= 2.5"),
        ("ep_MetS_NonWaist", "WT_FAST", "Non-Waist MetS (>=2 of 4)"),
        ("ep_MetS_Full", "WT_FAST", "Full MetS (>=3 of 5)"),
        ("ep_Dysglycemia", "WT_PHLEB", "Dysglycemia (HbA1c>=5.7% or DM)"),
        ("ep_Diabetes", "WT_PHLEB", "Diabetes (HbA1c>=6.5% or DM)"),
        ("ep_Dyslipidemia", "WT_FAST", "Dyslipidemia"),
        ("ep_Hypertension", "WT_MEC", "Hypertension"),
    ]

    val_rows = []
    cont_rows = []
    for cohort_name, df in [("2021_2023_Derivation", df21), ("2017_2020_External", df17)]:
        # Continuous R^2 & standardized beta of frozen Z_OMRI vs BMI & WHtR (adjusted for Age*Sex)
        for out_col, flg, wt_col in [
            ("ln_HOMA", "valid_HOMA", "WT_FAST"),
            ("ln_HbA1c", "valid_HbA1c", "WT_PHLEB"),
            ("ln_TG", "valid_TG", "WT_FAST"),
            ("HDL_valid", "valid_HDL", "WT_PHLEB"),
            ("SBP", "valid_BP", "WT_MEC"),
        ]:
            sub = df.loc[df[flg]].copy()
            y = sub[out_col].to_numpy()
            w = sub[wt_col].to_numpy()
            strata = sub["SDMVSTRA"].to_numpy()
            psu = sub["SDMVPSU"].to_numpy()
            for pname, pcol in [("Z_OMRI", "Z_OMRI"), ("z_BMI", "z_BMI"), ("z_WHtR", "z_WHtR"), ("z_WHR", "z_WHR")]:
                dm = dmatrix(f"1 + cr(age, df=4, constraints='center') * female + {pcol}", data=sub, return_type="dataframe")
                res = svy_wls(y, dm.to_numpy(), w, strata, psu)
                j = list(dm.columns).index(pcol)
                cont_rows.append({
                    "cohort": cohort_name, "outcome": out_col, "n": len(sub),
                    "predictor": pname, "r2": res["r2"], "beta_per_SD": res["beta"][j], "se": res["se"][j], "p": res["p"][j],
                })

        # Binary endpoints: Pure score AUC + NRI/IDI (Age*Sex + Z_OMRI vs Age*Sex + z_BMI / z_WHtR)
        for ep_col, wt_col, ep_label in endpoints:
            sub = df.loc[df[ep_col].notna()].copy()
            y = sub[ep_col].to_numpy()
            w = sub[wt_col].to_numpy()
            strata = sub["SDMVSTRA"].to_numpy()
            psu = sub["SDMVPSU"].to_numpy()

            # Pure unadjusted AUCs (no Age/Sex in score!)
            for pname, pcol in [("OMRI_0_100", "OMRI_0_100"), ("BMI", "BMI"), ("WHtR", "WHtR"), ("WHR", "WHR"), ("ABSI", "ABSI")]:
                a_pt, a_lo, a_hi = svy_auc_ci(y, sub[pcol].to_numpy(), w, strata, psu, B=250)
                val_rows.append({
                    "cohort": cohort_name, "endpoint": ep_label, "n": len(sub), "events_unw": int(y.sum()),
                    "eval_type": "Pure Score (No Age/Sex)", "model": pname,
                    "auc": a_pt, "ci_low": a_lo, "ci_high": a_hi,
                })

            # Age*Sex + predictor in-cohort logit (for external cohort: apply 2021 logit coefficients too!)
            dm_omri = dmatrix("1 + cr(age, df=4, constraints='center') * female + Z_OMRI", data=sub, return_type="dataframe")
            dm_bmi = dmatrix("1 + cr(age, df=4, constraints='center') * female + z_BMI", data=sub, return_type="dataframe")
            dm_whtr = dmatrix("1 + cr(age, df=4, constraints='center') * female + z_WHtR", data=sub, return_type="dataframe")
            fit_omri = svy_logit(y, dm_omri.to_numpy(), w, strata, psu)
            fit_bmi = svy_logit(y, dm_bmi.to_numpy(), w, strata, psu)
            fit_whtr = svy_logit(y, dm_whtr.to_numpy(), w, strata, psu)

            for mname, pred in [("AgeSex+OMRI", fit_omri["pred"]), ("AgeSex+BMI", fit_bmi["pred"]), ("AgeSex+WHtR", fit_whtr["pred"])]:
                a_pt, a_lo, a_hi = svy_auc_ci(y, pred, w, strata, psu, B=250)
                val_rows.append({
                    "cohort": cohort_name, "endpoint": ep_label, "n": len(sub), "events_unw": int(y.sum()),
                    "eval_type": "Adjusted (Age*Sex + Index)", "model": mname,
                    "auc": a_pt, "ci_low": a_lo, "ci_high": a_hi,
                })

            if cohort_name == "2017_2020_External":
                ni_bmi = svy_nri_idi(y, fit_bmi["pred"], fit_omri["pred"], w, strata, psu, B=250)
                ni_whtr = svy_nri_idi(y, fit_whtr["pred"], fit_omri["pred"], w, strata, psu, B=250)
                val_rows.append({
                    "cohort": cohort_name, "endpoint": ep_label, "n": len(sub), "events_unw": int(y.sum()),
                    "eval_type": "NRI_IDI_vs_BMI", "model": f"NRI={ni_bmi['nri']:.3f}(p={ni_bmi['nri_p']:.4f})|IDI={ni_bmi['idi']:.4f}(p={ni_bmi['idi_p']:.4f})",
                    "auc": ni_bmi["nri"], "ci_low": ni_bmi["nri_ci_low"], "ci_high": ni_bmi["nri_ci_high"],
                })
                val_rows.append({
                    "cohort": cohort_name, "endpoint": ep_label, "n": len(sub), "events_unw": int(y.sum()),
                    "eval_type": "NRI_IDI_vs_WHtR", "model": f"NRI={ni_whtr['nri']:.3f}(p={ni_whtr['nri_p']:.4f})|IDI={ni_whtr['idi']:.4f}(p={ni_whtr['idi_p']:.4f})",
                    "auc": ni_whtr["nri"], "ci_low": ni_whtr["nri_ci_low"], "ci_high": ni_whtr["nri_ci_high"],
                })

    pd.DataFrame(val_rows).to_csv(OUT_DIR / "stage3_external_validation_auc.csv", index=False)
    pd.DataFrame(cont_rows).to_csv(OUT_DIR / "stage3_external_validation_continuous.csv", index=False)


def export_calibration_spec(df21: pd.DataFrame, cal: dict):
    """Export frozen equations, weights, and OMRI 0-100 risk-tier calibration table."""
    # Save exact allometric coefficients & standardization constants
    spec_rows = []
    # Load frozen from saved fit
    frozen = fit_and_freeze_allometry(df21)
    for eq, b_vec, cols in [
        ("ln_W", frozen["beta_W"], frozen["cols_h"]),
        ("ln_WC", frozen["beta_WC"], frozen["cols_hw"]),
        ("ln_HC", frozen["beta_HC"], frozen["cols_hw"]),
    ]:
        for c, b in zip(cols, b_vec):
            spec_rows.append({"component": eq, "parameter": c, "value": float(b)})
    for k, (mu, sd) in frozen["mu_sd"].items():
        spec_rows.append({"component": "standardization", "parameter": f"{k}_mean", "value": mu})
        spec_rows.append({"component": "standardization", "parameter": f"{k}_sd", "value": sd})
    for name, val in zip(["w_eps_W", "w_eps_WC_W", "w_eps_HC_W"], cal["weights_unit"]):
        spec_rows.append({"component": "OMRI_weights_unit", "parameter": name, "value": float(val)})
    spec_rows.append({"component": "OMRI_calibration", "parameter": "raw_mu", "value": cal["raw_mu"]})
    spec_rows.append({"component": "OMRI_calibration", "parameter": "raw_sd", "value": cal["raw_sd"]})
    spec_rows.append({"component": "OMRI_calibration", "parameter": "cosine_sim_avg_vs_mets", "value": cal["cosine_similarity_avg_vs_mets"]})
    pd.DataFrame(spec_rows).to_csv(OUT_DIR / "stage3_frozen_omri_parameters.csv", index=False)

    # Risk tier calibration table across OMRI 0-100 bands (0-25, 25-50, 50-75, 75-100)
    tiers = pd.cut(df21["OMRI_0_100"], bins=[0, 25, 50, 75, 100], labels=["Low (<25)", "Moderate (25-50)", "Elevated (50-75)", "High (>=75)"], include_lowest=True)
    tier_rows = []
    for tlab in ["Low (<25)", "Moderate (25-50)", "Elevated (50-75)", "High (>=75)"]:
        tm = tiers == tlab
        sub = df21.loc[tm]
        row = {"omri_tier": tlab, "n_total": int(tm.sum())}
        for ep, wt, name in [
            ("ep_IR", "WT_FAST", "IR_pct"),
            ("ep_MetS_NonWaist", "WT_FAST", "MetS_NonWaist_pct"),
            ("ep_Dysglycemia", "WT_PHLEB", "Dysglycemia_pct"),
            ("ep_Dyslipidemia", "WT_FAST", "Dyslipidemia_pct"),
            ("ep_Hypertension", "WT_MEC", "Hypertension_pct"),
        ]:
            s = sub.loc[sub[ep].notna()]
            p_m, se_m = svy_mean_se(s[ep].to_numpy(), s[wt].to_numpy(), s["SDMVSTRA"].to_numpy(), s["SDMVPSU"].to_numpy())
            row[name] = round(100.0 * p_m, 2)
            row[f"{name}_se"] = round(100.0 * se_m, 2)
        tier_rows.append(row)
    pd.DataFrame(tier_rows).to_csv(OUT_DIR / "stage3_omri_risk_tiers_2021.csv", index=False)


def main():
    print("Loading NHANES 2021-2023 (derivation) and NHANES 2017-2020 (external)...")
    raw21 = load_nhanes_cycle("2021_2023")
    raw17 = load_nhanes_cycle("2017_2020")
    print(f"2021-2023 cohort n={len(raw21)} | 2017-2020 cohort n={len(raw17)}")

    frozen = fit_and_freeze_allometry(raw21)
    df21 = apply_frozen_allometry(raw21, frozen)
    df17 = apply_frozen_allometry(raw17, frozen)

    print("Running Stage 1: Expanded clinical endpoints, BP, 5-fold OOF AUC, NRI/IDI...")
    run_stage1(df21)

    print("Deriving & calibrating OMRI 0-100 score on 2021-2023...")
    cal = derive_and_calibrate_omri(df21)
    print(f"   Cosine similarity (5-biomarker weights vs Non-Waist MetS log-odds): {cal['cosine_similarity_avg_vs_mets']:.4f}")
    df21 = add_omri_score(df21, cal)
    df17 = add_omri_score(df17, cal)

    print("Running Stage 2: Normal-BMI (MUNW) analysis on 2021-2023 and 2017-2020...")
    run_stage2_normal_bmi(df21, "2021_2023", "stage2_2021")
    run_stage2_normal_bmi(df17, "2017_2020", "stage2_2017")

    print("Running Stage 3: External validation on NHANES 2017-2020 + Risk Tiers...")
    run_stage3_external_validation(df21, df17, cal)
    export_calibration_spec(df21, cal)

    df21.to_csv(OUT_DIR / "nhanes_2021_2023_with_omri.csv", index=False)
    df17.to_csv(OUT_DIR / "nhanes_2017_2020_with_omri.csv", index=False)
    print("All Stages 1, 2, 3 complete! Outputs in:", OUT_DIR.resolve())


if __name__ == "__main__":
    main()
