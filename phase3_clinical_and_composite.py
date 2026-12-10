#!/usr/bin/env python3
"""NHANES Phase 3: Clinical Endpoints, Normal-BMI Subgroup, Composite Score & External Validation.

Executes Stages 1 -> 2 -> 3:
- Stage 1 (NHANES 2021-2023): Integrates BPXO_L, BPQ_L, DIQ_L; evaluates continuous BP,
  binary clinical endpoints (HOMA-IR>=2.5, Non-Waist MetS>=2, Dysglycemia, Dyslipidemia,
  Hypertension), 5-fold PSU-grouped, stratum-aware out-of-fold AUC (omri_cv.py; every PSU is
  wholly in one fold) and survey-weighted NRI / IDI vs BMI & WHtR. The residual equations used in
  Stage 1 are the full-sample ones (outcome-free); see the nested CV below for a fully nested analysis.
- Stage 2 (NHANES 2021-2023): Evaluates Metabolically Unhealthy Normal-Weight (MUNW)
  detection within 18.5 <= BMI < 25 kg/m^2 across quartiles and ROC/AUC.
- Stage 3 (Derivation + External Validation): Derives composite weights from 2021-2023,
  calibrates a 0-100 Obesity-Metabolic Risk Composite Index (OMRI), freezes ALL parameters,
  and validates out-of-sample on NHANES 2017-March 2020 (P_* files).
- Audit Part 2 (NHANES 2021-2023): fully nested, PSU-grouped internal validation in which the
  allometric residual equations, residual standardisation, composite weights, 0-100 calibration
  and every endpoint logit are re-estimated in each training fold and applied unchanged to the
  held-out PSUs (run_nested_psu_cv). The frozen specification itself is never modified.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
import pyreadstat
from scipy import stats
from patsy import dmatrix, build_design_matrices

from omri_cv import check_psu_grouping, make_psu_grouped_folds, training_weight_factors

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


def rao_wu_replicates(strata: np.ndarray, psu: np.ndarray, B: int, seed: int):
    """Rao-Wu (1988) rescaling bootstrap replicates for a stratified multistage design.

    Within each stratum h with n_h PSUs, m_h = n_h - 1 PSUs are drawn with replacement
    (m_h = 1 when n_h = 1). Yields (row_index, weight_multiplier): multiply the analysis weight
    of each selected row by `weight_multiplier` (= n_h / m_h). The multiplier matters whenever
    n_h differs between strata (NHANES 2017-2020 has one 3-PSU stratum); with n_h = 2 everywhere
    (2021-2023) it is a constant and ratio statistics are unaffected.
    (Audit D11: the pre-audit bootstraps omitted the rescaling.)
    """
    rng = np.random.default_rng(seed)
    groups = []
    for s_ in np.sort(np.unique(strata)):
        sm = strata == s_
        pl = [np.where(sm & (psu == p_))[0] for p_ in np.sort(np.unique(psu[sm]))]
        mh = max(1, len(pl) - 1)
        groups.append((pl, mh, len(pl) / mh))
    for _ in range(B):
        idx, mult = [], []
        for pl, mh, f in groups:
            for c in rng.integers(0, len(pl), size=mh):
                idx.append(pl[c])
                mult.append(np.full(len(pl[c]), f))
        yield np.concatenate(idx), np.concatenate(mult)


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


# ---------------------------------------------------------------------------
# Remediation R1 (confidence intervals): design-based t intervals from replicate SEs
# ---------------------------------------------------------------------------
# Before remediation every bootstrap CI was a PERCENTILE interval of the Rao-Wu replicates. A
# percentile interval behaves like estimate +/- z_0.975 * SE: it uses the replicate spread for the SE
# but a NORMAL reference, so it ignores that the variance estimate itself rests on only
# (#PSUs - #strata) degrees of freedom (15 in 2021-2023, 25 in 2017-2020). NCHS analytic guidance and
# Korn & Graubard (1999) refer design-based statistics to t with the design df. The corrected interval is
#     g^-1( g(estimate) +/- t_{df, 0.975} * SD_r[ g(estimate_r) ] )
# with SD over the SAME Rao-Wu replicates (ddof = 1) and a scale g chosen per statistic: identity for
# AUCs, differences, calibration intercepts/slopes, Brier scores, NRI and IDI; log for ratios (O/E, odds
# ratios); logit for proportions (prevalence, sensitivity, specificity, PPV, NPV, observed risk). This is
# the same reference distribution the pipeline already used for bootstrap p-values (boot_wald_p_t, audit
# D12), so CIs and p-values now agree. The percentile limits are kept as ci_pct_low / ci_pct_high.
CI_METHOD = ("design-based t interval: g^-1(g(est) +/- t(design df, 0.975) * SD of g over Rao-Wu PSU-bootstrap "
             "replicates [m_h = n_h - 1, weights x n_h/m_h]); g = identity/log/logit by statistic (remediation R1)")
# Primary p values (remediation R1 follow-up): bootstrap Wald statistic referred to t(design df), Holm-adjusted
# within each stated family. Columns named *_normal_ref_*_supplementary hold the pre-audit N(0,1) values and are
# diagnostics only; no table, manuscript statement or conclusion may use them.
P_METHOD = "bootstrap Wald (Rao-Wu PSU-bootstrap SE, ddof=1) referred to t(design df); Holm-adjusted within the stated family"
_LOG_METRICS = {"O_E_ratio", "OR", "odds_ratio"}
_LOGIT_METRICS = {"observed", "observed_prevalence", "mean_predicted", "sensitivity", "specificity", "ppv", "npv",
                  "positive_fraction", "prevalence", "observed_logistic_curve"}


def metric_scale(metric: str) -> str:
    """Scale on which the t interval of `metric` is formed (see CI_METHOD)."""
    if metric in _LOG_METRICS:
        return "log"
    if metric in _LOGIT_METRICS:
        return "logit"
    return "identity"


def design_t_ci(estimate: float, replicates, ddf: int, scale: str = "identity", level: float = 0.95) -> dict:
    """Design-based CI from replicate estimates; also returns the old percentile limits for comparison."""
    reps = np.asarray(replicates, dtype=float)
    reps = reps[np.isfinite(reps)]
    out = {"ci_low": np.nan, "ci_high": np.nan, "se_rep": np.nan, "se_scale": np.nan, "t_crit": np.nan,
           "design_df": int(ddf), "ci_scale": scale, "ci_pct_low": np.nan, "ci_pct_high": np.nan,
           "n_replicates": int(len(reps))}
    if len(reps) < 2 or not np.isfinite(estimate):
        return out
    a = (1.0 - level) / 2.0
    out["ci_pct_low"], out["ci_pct_high"] = float(np.percentile(reps, 100 * a)), float(np.percentile(reps, 100 * (1 - a)))
    fwd, inv = {
        "identity": (lambda x: x, lambda x: x),
        "log": (np.log, np.exp),
        "logit": (lambda x: np.log(x / (1.0 - x)), lambda x: 1.0 / (1.0 + np.exp(-x))),
    }[scale]
    with np.errstate(divide="ignore", invalid="ignore"):
        g0, gr = fwd(estimate), fwd(reps)
    bounds = {"identity": (-np.inf, np.inf), "log": (0.0, np.inf), "logit": (0.0, 1.0)}[scale]
    if not (np.isfinite(g0) and np.all(np.isfinite(gr))):  # boundary value (a proportion of 0 or 1 in some replicate)
        out["ci_scale"] = scale = "identity (boundary fallback, truncated)"
        fwd, inv = (lambda x: x, lambda x: x)
        g0, gr = estimate, reps
    se = float(np.std(gr, ddof=1))
    tq = float(stats.t.ppf(1.0 - a, ddf))
    lo, hi = float(inv(g0 - tq * se)), float(inv(g0 + tq * se))
    lo, hi = max(lo, bounds[0]), min(hi, bounds[1])
    # se_rep is always the replicate SD on the natural scale; se_scale is the SD on the CI scale
    out.update({"ci_low": lo, "ci_high": hi, "se_rep": float(np.std(reps, ddof=1)), "se_scale": se, "t_crit": tq})
    return out


def svy_auc_ci_cols(y: np.ndarray, score: np.ndarray, w: np.ndarray, strata: np.ndarray, psu: np.ndarray,
                    B: int = 300, seed: int = 42) -> dict:
    """Weighted AUC with a design-based t 95% CI from Rao-Wu PSU-bootstrap replicates (see CI_METHOD)."""
    auc_pt = svy_auc(y, score, w)
    boots = [svy_auc(y[idx], score[idx], w[idx] * mult) for idx, mult in rao_wu_replicates(strata, psu, B, seed)]
    return {"auc": auc_pt, **design_t_ci(auc_pt, boots, design_df(strata, psu))}


def ci_extra(c: dict) -> dict:
    """The CI columns of a svy_auc_ci_cols() result (everything except the point estimate)."""
    return {k: v for k, v in c.items() if k != "auc"}


def svy_auc_ci(y: np.ndarray, score: np.ndarray, w: np.ndarray, strata: np.ndarray, psu: np.ndarray, B: int = 300, seed: int = 42) -> tuple[float, float, float]:
    """(AUC, CI low, CI high); the CI is the design-based t interval (remediation R1)."""
    c = svy_auc_ci_cols(y, score, w, strata, psu, B=B, seed=seed)
    return c["auc"], c["ci_low"], c["ci_high"]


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
    b_nri, b_idi = [], []
    for idx, mult in rao_wu_replicates(strata, psu, B, seed):
        if (y[idx] == 1).sum() == 0 or (y[idx] == 0).sum() == 0:
            continue
        rn, _, _, ri = _calc(y[idx], p_old[idx], p_new[idx], w[idx] * mult)
        b_nri.append(rn)
        b_idi.append(ri)
    ddf = design_df(strata, psu)
    c_nri, c_idi = design_t_ci(nri, b_nri, ddf), design_t_ci(idi, b_idi, ddf)
    # Primary inference: bootstrap Wald statistic (SE with ddof=1) referred to t(design df), the same SE and
    # reference distribution as the design-based t CI, so CI and p agree. The pre-audit N(0,1) p values
    # (SE with ddof=0) are kept only as a labelled supplementary diagnostic and must not be reported as results.
    se_nri0, se_idi0 = np.std(b_nri), np.std(b_idi)
    return {
        "nri": nri, "nri_event": nri_ev, "nri_nonevent": nri_ne,
        "nri_ci_low": c_nri["ci_low"], "nri_ci_high": c_nri["ci_high"],
        "idi": idi, "idi_ci_low": c_idi["ci_low"], "idi_ci_high": c_idi["ci_high"],
        "nri_p_t_df": boot_wald_p_t(nri, b_nri, ddf), "idi_p_t_df": boot_wald_p_t(idi, b_idi, ddf), "design_df": ddf,
        "p_method": P_METHOD,
        "nri_p_normal_ref_supplementary": float(2.0 * stats.norm.sf(abs(nri / se_nri0))) if se_nri0 > 0 else np.nan,
        "idi_p_normal_ref_supplementary": float(2.0 * stats.norm.sf(abs(idi / se_idi0))) if se_idi0 > 0 else np.nan,
        "nri_ci_pct_low": c_nri["ci_pct_low"], "nri_ci_pct_high": c_nri["ci_pct_high"],
        "idi_ci_pct_low": c_idi["ci_pct_low"], "idi_ci_pct_high": c_idi["ci_pct_high"],
        "ci_method": CI_METHOD,
    }


def holm_adjust(p: np.ndarray) -> np.ndarray:
    """Holm step-down adjusted p-values (family = all values passed)."""
    p = np.asarray(p, dtype=float)
    out, running = np.empty(len(p)), 0.0
    for rank, i in enumerate(np.argsort(p)):
        running = max(running, min(1.0, (len(p) - rank) * p[i]))
        out[i] = running
    return out


def design_df(strata: np.ndarray, psu: np.ndarray) -> int:
    """Design degrees of freedom: number of PSUs minus number of strata (NCHS analytic guidance).

    2021-2023: 30 - 15 = 15; 2017-March 2020: 49 - 24 = 25.
    """
    pairs = {(a, b) for a, b in zip(np.asarray(strata).tolist(), np.asarray(psu).tolist())}
    return max(1, len(pairs) - len(set(np.asarray(strata).tolist())))


def boot_wald_p_t(estimate: float, boot: np.ndarray, ddf: int) -> float:
    """Two-sided Wald p-value from a bootstrap SE (ddof=1) referred to t with the design df.

    Audit D12: the pre-audit bootstrap tests referred estimate/SE to N(0,1), which ignores that the
    survey supplies only 15 (2021-2023) or 25 (2017-2020) degrees of freedom for variance estimation.
    """
    boot = np.asarray(boot, dtype=float)
    se = boot.std(ddof=1) if len(boot) > 1 else np.nan
    return float(2.0 * stats.t.sf(abs(estimate / se), df=ddf)) if se > 0 else np.nan


def svy_mean_se(x: np.ndarray, w: np.ndarray, strata: np.ndarray, psu: np.ndarray) -> tuple[float, float]:
    """Survey-weighted proportion/mean and Taylor SE."""
    X = np.ones((len(x), 1), dtype=float)
    res = svy_wls(x, X, w, strata, psu)
    return float(res["beta"][0]), float(res["se"][0])


# ---------------------------------------------------------------------------
# Data Loading (2021-2023 and 2017-2020 harmonized)
# ---------------------------------------------------------------------------

def _read_xpt(path: Path) -> pd.DataFrame:
    """Read SAS XPORT with pyreadstat, which decodes SAS zero as exact 0.0.

    pandas.read_sas decodes IBM-float zeros as ~5.4e-79, so a "weight > 0" filter would wrongly
    admit non-eligible records (verified in audit Part 6: 3,073 WTMEC2YR, 635 WTSAF2YR, 449/752
    WTPH2YR zeros in 2021-2023). Guard against that artefact and against duplicate SEQN.
    """
    df, _ = pyreadstat.read_xport(str(path), encoding="latin1")
    if "SEQN" not in df.columns or df["SEQN"].duplicated().any():
        raise ValueError(f"Missing or duplicated SEQN in {path}")
    for col in [c for c in df.columns if c.startswith("WT")]:
        if ((df[col] > 0) & (df[col] < 1e-10)).any():
            raise RuntimeError(f"Sub-1e-10 weights in {path}:{col} (SAS-zero decoding artefact)")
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
            bmx.merge(demo, on="SEQN", how="left", validate="one_to_one")
            .merge(ghb, on="SEQN", how="left", validate="one_to_one")
            .merge(hdl, on="SEQN", how="left", validate="one_to_one")
            .merge(glu, on="SEQN", how="left", validate="one_to_one")
            .merge(ins, on="SEQN", how="left", validate="one_to_one")
            .merge(trig, on="SEQN", how="left", validate="one_to_one")
            .merge(bpxo, on="SEQN", how="left", validate="one_to_one")
            .merge(bpq, on="SEQN", how="left", validate="one_to_one")
            .merge(diq, on="SEQN", how="left", validate="one_to_one")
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
            bmx.merge(demo, on="SEQN", how="left", validate="one_to_one")
            .merge(ghb, on="SEQN", how="left", validate="one_to_one")
            .merge(hdl, on="SEQN", how="left", validate="one_to_one")
            .merge(glu, on="SEQN", how="left", validate="one_to_one")
            .merge(ins, on="SEQN", how="left", validate="one_to_one")
            .merge(trig, on="SEQN", how="left", validate="one_to_one")
            .merge(bpxo, on="SEQN", how="left", validate="one_to_one")
            .merge(bpq, on="SEQN", how="left", validate="one_to_one")
            .merge(diq, on="SEQN", how="left", validate="one_to_one")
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
    # Analysed with WT_PHLEB, so a positive phlebotomy weight is required. (Audit D6: 35 participants in
    # 2021-2023 qualified through self-reported diabetes alone with WT_PHLEB == 0; they carried zero weight
    # in every estimate but inflated the reported n and unweighted event counts.)
    cohort["valid_dysgly"] = cohort["has_phleb_wt"] & (cohort["valid_HbA1c"] | cohort["dx_dm"] | cohort["on_dm_meds"])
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
    mets_bp = cohort["SBP"].ge(130) | cohort["DBP"].ge(85) | cohort["on_bp_meds"]  # >=130/85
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

def assign_psu_grouped_folds(df: pd.DataFrame, k: int = 5, seed: int = 2026) -> np.ndarray:
    """PSU-grouped, stratum-aware fold ids (see omri_cv.py); verified before returning."""
    strata = df["SDMVSTRA"].astype(int).tolist()
    psu = df["SDMVPSU"].astype(int).tolist()
    folds = make_psu_grouped_folds(strata, psu, k=k, seed=seed)
    summary = check_psu_grouping(strata, psu, folds)  # raises if any PSU spans two folds
    if any(v["shared_psus"] or v["strata_absent_from_training"] for v in summary.values()):
        raise AssertionError(f"Invalid PSU-grouped folds: {summary}")
    return np.asarray(folds, dtype=int)


def fold_weight_factors(df: pd.DataFrame, test_fold: int) -> np.ndarray:
    """Rescale training weights for strata that lost a PSU to the test fold (n_h / n_h,train).

    Computed on the full design of `df` (all rows, whatever the analytic subset) so the factor
    reflects PSUs, not the availability of a particular outcome.
    """
    return np.asarray(training_weight_factors(df["SDMVSTRA"].astype(int).tolist(), df["SDMVPSU"].astype(int).tolist(),
                                              df["_cv_fold"].astype(int).tolist(), test_fold), dtype=float)


def write_fold_table(df: pd.DataFrame, name: str):
    tab = (df.groupby(["SDMVSTRA", "SDMVPSU"]).agg(fold=("_cv_fold", "first"), n_folds=("_cv_fold", "nunique"), n_rows=("_cv_fold", "size"))
           .reset_index())
    if (tab["n_folds"] != 1).any():
        raise AssertionError("PSU split across folds")
    tab.to_csv(OUT_DIR / name, index=False)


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

    # 1B. Binary endpoints: 5-fold PSU-grouped OOF CV predictions + AUC + NRI/IDI
    endpoints = [
        ("ep_IR", "WT_FAST", "HOMA-IR >= 2.5"),
        ("ep_MetS_NonWaist", "WT_FAST", "Non-Waist MetS (>=2 of 4)"),
        ("ep_Dysglycemia", "WT_PHLEB", "Dysglycemia (HbA1c >=5.7% or DM)"),
        ("ep_Diabetes", "WT_PHLEB", "Diabetes (HbA1c >=6.5% or DM)"),
        ("ep_Dyslipidemia", "WT_FAST", "Dyslipidemia (TG>=150/LowHDL/Meds)"),
        ("ep_Hypertension", "WT_MEC", "Hypertension (>=130/80 or Meds)"),
    ]

    # PSU-grouped, stratum-aware 5-fold CV (audit Part 2.1). The pre-audit code split the rows of
    # EVERY PSU across all 5 folds (verified: 30/30 PSUs shared between training and test).
    # Now each PSU is wholly in one fold and the two PSUs of a stratum go to different folds.
    df21 = df21.copy()
    df21["_cv_fold"] = assign_psu_grouped_folds(df21, k=5, seed=2026)
    write_fold_table(df21, "stage1_cv_fold_assignment.csv")
    if not df21.index.equals(pd.RangeIndex(len(df21))):
        raise AssertionError("df21 must have a RangeIndex so fold factors can be indexed by position")
    fold_factors = {k: fold_weight_factors(df21, k) for k in range(5)}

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
                w_tr = w[tr] * fold_factors[k][sub.index.to_numpy()][tr]
                fit = svy_logit(y[tr], dm[tr], w_tr, strata[tr], psu[tr])
                eta = np.clip(dm[te] @ fit["beta"], -25.0, 25.0)
                pred[te] = 1.0 / (1.0 + np.exp(-eta))
            oof_preds[mname] = pred
            c = svy_auc_ci_cols(y, pred, w, strata, psu, B=250)
            auc_rows.append({
                "endpoint": ep_label, "n": len(sub), "events_unw": int(y.sum()),
                "group": "Adjusted (Age*Sex + Anthro)", "model": mname,
                "oof_auc": c["auc"], **ci_extra(c),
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
                    w_tr = w[tr] * fold_factors[k][sub.index.to_numpy()][tr]
                    fit = svy_logit(y[tr], dm[tr], w_tr, strata[tr], psu[tr])
                    eta = np.clip(dm[te] @ fit["beta"], -25.0, 25.0)
                    pred[te] = 1.0 / (1.0 + np.exp(-eta))
            c = svy_auc_ci_cols(y, pred, w, strata, psu, B=250)
            auc_rows.append({
                "endpoint": ep_label, "n": len(sub), "events_unw": int(y.sum()),
                "group": "Pure Anthropometry (No Age/Sex)", "model": mname,
                "oof_auc": c["auc"], **ci_extra(c),
            })

        # NRI and IDI of AgeSex_ModelA_3Res vs AgeSex_BMI and vs AgeSex_WHtR
        for ref_name in ["AgeSex_BMI", "AgeSex_WHtR"]:
            stats_ni = svy_nri_idi(y, oof_preds[ref_name], oof_preds["AgeSex_ModelA_3Res"], w, strata, psu, B=250)
            stats_ni.update({"endpoint": ep_label, "reference": ref_name, "new_model": "AgeSex_ModelA_3Res", "n": len(sub)})
            nri_rows.append(stats_ni)

    pd.DataFrame(auc_rows).to_csv(OUT_DIR / "stage1_clinical_oof_auc.csv", index=False)
    nri1 = pd.DataFrame(nri_rows)
    # primary: Holm over all endpoint x reference comparisons of the design-df t p values
    nri1["nri_p_t_df_holm"] = holm_adjust(nri1["nri_p_t_df"])
    nri1["idi_p_t_df_holm"] = holm_adjust(nri1["idi_p_t_df"])
    nri1["holm_family_size"] = len(nri1)
    nri1.to_csv(OUT_DIR / "stage1_nri_idi_vs_bmi_whtr.csv", index=False)


# ---------------------------------------------------------------------------
# Stage 3 Derivation & Stage 2 Normal-BMI Analysis
# ---------------------------------------------------------------------------

def derive_and_calibrate_omri(df21: pd.DataFrame, write_audit: bool = True) -> dict:
    """Derive composite OMRI weights on NHANES 2021-2023 and calibrate 0-100 scale.

    Uses only the rows of `df21` and its weight columns, so it can be called on a training fold.
    `write_audit=False` suppresses the weights-comparison CSV (used inside cross-validation).
    """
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
    if write_audit:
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
                c = svy_auc_ci_cols(y, s[col_name].to_numpy(), w, strata, psu, B=250)
                auc_rows.append({
                    "cohort": label, "subgroup": sub_name, "endpoint": ep_label,
                    "n": len(s), "events_unw": int(y.sum()), "svy_prev": prev, "svy_prev_se": prev_se,
                    "predictor": idx_name, "auc": c["auc"], **ci_extra(c),
                })

            # Within-subgroup Age*Sex adjusted logistic OR per 1 SD of Z_OMRI and quartile prevalence
            if sub_name == "Normal_BMI_18.5_25":
                dm = dmatrix("1 + cr(age, df=4, constraints='center') * female + Z_OMRI", data=s, return_type="dataframe")
                fit = svy_logit(y, dm.to_numpy(), w, strata, psu)
                j = list(dm.columns).index("Z_OMRI")
                or_1sd = float(np.exp(fit["beta"][j]))
                or_lo = float(np.exp(fit["beta"][j] - stats.t.ppf(0.975, fit["df"]) * fit["se"][j]))
                or_hi = float(np.exp(fit["beta"][j] + stats.t.ppf(0.975, fit["df"]) * fit["se"][j]))

                # Quartiles are UNWEIGHTED sample quartiles of OMRI_0_100 within normal BMI (equal n per
                # quartile); prevalence within each quartile is survey-weighted. (Audit D5: the original
                # comment called these "weighted quartiles"; the method is kept, the label is corrected.)
                qs = pd.qcut(s["OMRI_0_100"], q=4, labels=["Q1 (Lowest)", "Q2", "Q3", "Q4 (Highest)"])
                for qlab in ["Q1 (Lowest)", "Q2", "Q3", "Q4 (Highest)"]:
                    qm = (qs == qlab).to_numpy()
                    p_q, se_q = svy_mean_se(y[qm], w[qm], strata[qm], psu[qm])
                    q_rows.append({
                        "cohort": label, "endpoint": ep_label, "quartile": qlab,
                        "quartile_basis": "unweighted sample quartiles; survey-weighted prevalence",
                        "n": int(qm.sum()), "svy_prev_pct": 100.0 * p_q, "se_pct": 100.0 * se_q,
                        "adj_OR_per_SD_OMRI": or_1sd, "OR_ci_low": or_lo, "OR_ci_high": or_hi, "OR_p": fit["p"][j],
                        "OR_estimation": "association re-estimated in this cohort (not a frozen-model validation)",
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

    # Audit D2 / Part 3: Age*Sex + index logits are fitted ONCE, on 2021-2023, and frozen. In 2017-2020
    # the frozen models are applied without refitting (strict temporal validation). The pre-audit
    # refit-in-2017 models are still reported, labelled, as a contrast only.
    frozen_logits = {
        ep_col: {m: _fit_age_sex_logit(df21.loc[df21[ep_col].notna()], ep_col, wt_col, col)
                 for m, col in [("AgeSex+OMRI", "Z_OMRI"), ("AgeSex+BMI", "z_BMI"), ("AgeSex+WHtR", "z_WHtR")]}
        for ep_col, wt_col, _ in endpoints
    }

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
                    "estimation": "association re-estimated in this cohort (not a frozen-model validation)",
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

            # Pure unadjusted AUCs (no Age/Sex in score!). OMRI_0_100 uses the frozen 2021-2023
            # allometry, standardisation, weights and calibration; raw indices have no parameters.
            for pname, pcol in [("OMRI_0_100", "OMRI_0_100"), ("BMI", "BMI"), ("WHtR", "WHtR"), ("WHR", "WHR"), ("ABSI", "ABSI")]:
                c = svy_auc_ci_cols(y, sub[pcol].to_numpy(), w, strata, psu, B=250)
                val_rows.append({
                    "cohort": cohort_name, "endpoint": ep_label, "n": len(sub), "events_unw": int(y.sum()),
                    "eval_type": "Pure Score (No Age/Sex)", "model": pname,
                    "auc": c["auc"], **ci_extra(c),
                    "logit_fit_source": "no logit; frozen 2021-2023 scoring parameters" if pname == "OMRI_0_100" else "no fitted parameters",
                })

            # Age*Sex + predictor logit refitted IN THIS COHORT (apparent AUC). The transported 2021-fit
            # models are evaluated separately in run_stage3_transported_validation().
            dm_omri = dmatrix("1 + cr(age, df=4, constraints='center') * female + Z_OMRI", data=sub, return_type="dataframe")
            dm_bmi = dmatrix("1 + cr(age, df=4, constraints='center') * female + z_BMI", data=sub, return_type="dataframe")
            dm_whtr = dmatrix("1 + cr(age, df=4, constraints='center') * female + z_WHtR", data=sub, return_type="dataframe")
            fit_omri = svy_logit(y, dm_omri.to_numpy(), w, strata, psu)
            fit_bmi = svy_logit(y, dm_bmi.to_numpy(), w, strata, psu)
            fit_whtr = svy_logit(y, dm_whtr.to_numpy(), w, strata, psu)

            refit = {"AgeSex+OMRI": fit_omri["pred"], "AgeSex+BMI": fit_bmi["pred"], "AgeSex+WHtR": fit_whtr["pred"]}
            frozen = {m: _predict_logit(di, beta, sub) for m, (beta, di) in frozen_logits[ep_col].items()}
            if cohort_name == "2021_2023_Derivation":
                # derivation fit = frozen model, evaluated on its own rows (apparent)
                versions = [("Adjusted (Age*Sex + Index)", "frozen_2021_2023 = derivation fit (apparent, in-sample)", frozen)]
            else:
                versions = [
                    ("Adjusted (Age*Sex + Index)", "frozen_2021_2023 (strict temporal validation, no refitting)", frozen),
                    ("Adjusted, REFIT in validation cohort [contrast only, NOT frozen validation]",
                     "refit_in_this_cohort (apparent, in-sample)", refit),
                ]
            for eval_type, source, preds in versions:
                for mname, pred in preds.items():
                    c = svy_auc_ci_cols(y, pred, w, strata, psu, B=250)
                    val_rows.append({
                        "cohort": cohort_name, "endpoint": ep_label, "n": len(sub), "events_unw": int(y.sum()),
                        "eval_type": eval_type, "model": mname,
                        "auc": c["auc"], **ci_extra(c),
                        "logit_fit_source": source,
                    })

            if cohort_name == "2017_2020_External":
                # NRI / IDI from the FROZEN 2021-2023 models (pre-audit code used refitted 2017 models)
                ni_bmi = svy_nri_idi(y, frozen["AgeSex+BMI"], frozen["AgeSex+OMRI"], w, strata, psu, B=250)
                ni_whtr = svy_nri_idi(y, frozen["AgeSex+WHtR"], frozen["AgeSex+OMRI"], w, strata, psu, B=250)
                val_rows.append({
                    "cohort": cohort_name, "endpoint": ep_label, "n": len(sub), "events_unw": int(y.sum()),
                    "eval_type": "NRI_IDI_vs_BMI", "model": f"NRI={ni_bmi['nri']:.3f}(p_t{ni_bmi['design_df']}={ni_bmi['nri_p_t_df']:.4f})|IDI={ni_bmi['idi']:.4f}(p_t{ni_bmi['design_df']}={ni_bmi['idi_p_t_df']:.4f})",
                    "auc": ni_bmi["nri"], "ci_low": ni_bmi["nri_ci_low"], "ci_high": ni_bmi["nri_ci_high"],
                    "logit_fit_source": "frozen_2021_2023 (strict temporal validation, no refitting)",
                })
                val_rows.append({
                    "cohort": cohort_name, "endpoint": ep_label, "n": len(sub), "events_unw": int(y.sum()),
                    "eval_type": "NRI_IDI_vs_WHtR", "model": f"NRI={ni_whtr['nri']:.3f}(p_t{ni_whtr['design_df']}={ni_whtr['nri_p_t_df']:.4f})|IDI={ni_whtr['idi']:.4f}(p_t{ni_whtr['design_df']}={ni_whtr['idi_p_t_df']:.4f})",
                    "auc": ni_whtr["nri"], "ci_low": ni_whtr["nri_ci_low"], "ci_high": ni_whtr["nri_ci_high"],
                    "logit_fit_source": "frozen_2021_2023 (strict temporal validation, no refitting)",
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


# ---------------------------------------------------------------------------
# Audit additions (2026-12): transported external validation, calibration of the
# frozen OMRI-Clinical model, and regeneration of omri_frozen_spec.json.
# None of these change the OMRI equation or any frozen coefficient.
# ---------------------------------------------------------------------------

SPLINE_TERM = "cr(age, df=4, constraints='center')"


def _psu_boot_index_sets(strata: np.ndarray, psu: np.ndarray, B: int, seed: int):
    """Rao-Wu replicates as (row_index, weight_multiplier); see rao_wu_replicates()."""
    yield from rao_wu_replicates(strata, psu, B, seed)


def _logit_point(y: np.ndarray, X: np.ndarray, w: np.ndarray, offset: np.ndarray | None = None) -> np.ndarray:
    """Weighted logistic regression point estimates, with optional offset (for calibration)."""
    off = np.zeros(len(y)) if offset is None else offset
    wn = w / w.mean()
    beta = np.zeros(X.shape[1])
    for _ in range(50):
        p = 1.0 / (1.0 + np.exp(-np.clip(off + X @ beta, -30.0, 30.0)))
        step = np.linalg.solve((X.T * (wn * p * (1.0 - p))) @ X, X.T @ (wn * (y - p)))
        beta += step
        if np.max(np.abs(step)) < 1e-10:
            break
    return beta


def _fit_age_sex_logit(train: pd.DataFrame, y_col: str, w_col: str, predictor: str):
    """Fit logit(y) ~ Spline(Age)*Sex + predictor on `train`; return (beta, design_info).

    The patsy design is built on `train`, so knots AND the centring constraint come from the
    training rows; build_design_matrices() re-applies them unchanged to any other cohort.
    """
    dm = dmatrix(f"1 + {SPLINE_TERM} * female + {predictor}", data=train, return_type="dataframe")
    fit = svy_logit(train[y_col].to_numpy(), dm.to_numpy(), train[w_col].to_numpy(),
                    train["SDMVSTRA"].to_numpy(), train["SDMVPSU"].to_numpy())
    return fit["beta"], dm.design_info


def _predict_logit(design_info, beta: np.ndarray, df: pd.DataFrame) -> np.ndarray:
    X = np.asarray(build_design_matrices([design_info], df)[0])
    return 1.0 / (1.0 + np.exp(-np.clip(X @ beta, -25.0, 25.0)))


def run_stage3_transported_validation(df21: pd.DataFrame, df17: pd.DataFrame, B: int = 500):
    """True external (temporal) validation: models fitted on 2021-2023 are applied UNCHANGED to 2017-2020.

    The original Stage 3 refits every Age*Sex + index logit inside 2017-2020 and reports apparent
    (in-sample) AUCs; those rows are kept, labelled, in stage3_external_validation_auc.csv.
    This function adds (i) transported AUCs, (ii) paired PSU-bootstrap AUC differences
    (OMRI vs BMI / WHtR) and (iii) calibration of the frozen OMRI-Clinical model.
    """
    endpoints = [
        ("ep_IR", "WT_FAST", "HOMA-IR >= 2.5"),
        ("ep_MetS_NonWaist", "WT_FAST", "Non-Waist MetS (>=2 of 4)"),
        ("ep_MetS_Full", "WT_FAST", "Full MetS (>=3 of 5)"),
        ("ep_Dysglycemia", "WT_PHLEB", "Dysglycemia (HbA1c>=5.7% or DM)"),
        ("ep_Diabetes", "WT_PHLEB", "Diabetes (HbA1c>=6.5% or DM)"),
        ("ep_Dyslipidemia", "WT_FAST", "Dyslipidemia"),
        ("ep_Hypertension", "WT_MEC", "Hypertension"),
    ]
    predictors = {"OMRI": "Z_OMRI", "BMI": "z_BMI", "WHtR": "z_WHtR"}
    rows = []
    for ep, wc, label in endpoints:
        tr = df21.loc[df21[ep].notna()]
        va = df17.loc[df17[ep].notna()].reset_index(drop=True)
        y, w = va[ep].to_numpy(), va[wc].to_numpy()
        st, ps = va["SDMVSTRA"].to_numpy(), va["SDMVPSU"].to_numpy()
        pred = {}
        for name, col in predictors.items():
            beta, di = _fit_age_sex_logit(tr, ep, wc, col)
            pred[name] = _predict_logit(di, beta, va)
        auc = {k: svy_auc(y, v, w) for k, v in pred.items()}
        for ref in ("BMI", "WHtR"):
            diffs = np.array([svy_auc(y[ii], pred["OMRI"][ii], w[ii] * mm) - svy_auc(y[ii], pred[ref][ii], w[ii] * mm)
                              for ii, mm in _psu_boot_index_sets(st, ps, B, seed=7)])
            d0 = auc["OMRI"] - auc[ref]
            se = diffs.std(ddof=1)
            ci = design_t_ci(d0, diffs, design_df(st, ps))
            rows.append({
                "endpoint": label, "n": len(va), "events_unw": int(y.sum()),
                "comparison": f"AgeSex+OMRI vs AgeSex+{ref}",
                "auc_omri_transported": auc["OMRI"], "auc_ref_transported": auc[ref],
                "auc_difference": d0,
                "diff_ci_low": ci["ci_low"], "diff_ci_high": ci["ci_high"],
                "diff_ci_pct_low": ci["ci_pct_low"], "diff_ci_pct_high": ci["ci_pct_high"], "se_rep": ci["se_rep"],
                "p_value_t_df": boot_wald_p_t(d0, diffs, design_df(st, ps)), "design_df": design_df(st, ps),
                "p_value_normal_ref_supplementary": float(2.0 * stats.norm.sf(abs(d0 / se))) if se > 0 else np.nan,
                "B": B,
            })
    tab = pd.DataFrame(rows)
    tab["p_value_t_df_holm_14"] = holm_adjust(tab["p_value_t_df"])  # primary: 7 endpoints x {BMI, WHtR}
    tab["p_value_normal_ref_holm_14_supplementary"] = holm_adjust(tab["p_value_normal_ref_supplementary"])  # diagnostic only
    tab["p_method"] = P_METHOD
    tab["uncertainty_method"] = (f"{UNCERTAINTY_METHOD}; B={B}; CI: {CI_METHOD}; primary p: p_value_t_df(_holm_14); "
                                 "p_value_normal_ref_*_supplementary: pre-audit N(0,1) reference, diagnostic only")
    tab.to_csv(OUT_DIR / "stage3_external_transported_auc_differences.csv", index=False)

    # Frozen OMRI-Clinical (the model deployed in the calculators), applied without refitting
    beta, di = _fit_age_sex_logit(df21.loc[df21["ep_MetS_NonWaist"].notna()], "ep_MetS_NonWaist", "WT_FAST", "Z_OMRI")
    cal_rows, dec_rows = [], []
    for cohort_name, df in [("2021_2023_Derivation (apparent)", df21), ("2017_2020_External (frozen model)", df17)]:
        s = df.loc[df["ep_MetS_NonWaist"].notna()].reset_index(drop=True)
        y, w = s["ep_MetS_NonWaist"].to_numpy(), s["WT_FAST"].to_numpy()
        st, ps = s["SDMVSTRA"].to_numpy(), s["SDMVPSU"].to_numpy()
        p = _predict_logit(di, beta, s)
        lp = np.log(p / (1.0 - p))
        one = np.ones((len(y), 1))

        def _metrics(ii, mm):
            ww = w[ii] * mm
            obs, exp_ = np.average(y[ii], weights=ww), np.average(p[ii], weights=ww)
            return (svy_auc(y[ii], p[ii], ww), obs, exp_, obs / exp_,
                    _logit_point(y[ii], one[ii], ww, offset=lp[ii])[0],
                    _logit_point(y[ii], np.column_stack([one[ii], lp[ii]]), ww)[1])

        point = _metrics(np.arange(len(y)), 1.0)
        boots = np.array([_metrics(ii, mm) for ii, mm in _psu_boot_index_sets(st, ps, B, seed=17)])
        for k, m in enumerate(["auc", "observed_prevalence", "mean_predicted", "O_E_ratio",
                               "calibration_in_the_large", "calibration_slope"]):
            cal_rows.append({"cohort": cohort_name, "n": len(s), "events_unw": int(y.sum()), "metric": m,
                             "estimate": point[k], **design_t_ci(point[k], boots[:, k], design_df(st, ps), metric_scale(m))})
        order = np.argsort(p)
        dec = np.minimum((np.cumsum(w[order]) / w.sum() * 10).astype(int), 9)
        for d in range(10):
            m = order[dec == d]
            dec_rows.append({"cohort": cohort_name, "decile_weighted": d + 1, "n": len(m),
                             "mean_predicted": np.average(p[m], weights=w[m]),
                             "observed": np.average(y[m], weights=w[m])})
    pd.DataFrame(cal_rows).to_csv(OUT_DIR / "stage3_frozen_omri_clinical_calibration.csv", index=False)
    pd.DataFrame(dec_rows).to_csv(OUT_DIR / "stage3_frozen_omri_clinical_calibration_deciles.csv", index=False)


# ---------------------------------------------------------------------------
# Audit Part 3: strict frozen-model temporal validation (2021-2023 -> 2017-March 2020)
# ---------------------------------------------------------------------------

FROZEN_MODELS = {"AgeSex+OMRI": "Z_OMRI", "AgeSex+BMI": "z_BMI", "AgeSex+WHtR": "z_WHtR", "AgeSex only": None}
# Pre-specified cut-points for the pure scores (published / a priori; never chosen from these data)
PURE_THRESHOLDS = [
    ("OMRI-Anthro", "OMRI_0_100", 50.0, "OMRI tier boundary (Elevated, a priori)"),
    ("OMRI-Anthro", "OMRI_0_100", 75.0, "OMRI tier boundary (High, a priori)"),
    ("BMI", "BMI", 25.0, "WHO overweight"),
    ("BMI", "BMI", 30.0, "WHO obesity"),
    ("WHtR", "WHtR", 0.5, "Ashwell 'consider action'"),
    ("WHtR", "WHtR", 0.6, "Ashwell 'take action'"),
]
UNCERTAINTY_METHOD = ("Rao-Wu rescaling bootstrap of PSUs within strata (m_h = n_h - 1, weights x n_h/m_h); "
                      "predictions of the frozen models are held fixed (conditional on the frozen model)")


def _binary_metrics(y, pred_pos, w):
    tp = np.sum(w * (pred_pos & (y == 1)))
    fn = np.sum(w * (~pred_pos & (y == 1)))
    tn = np.sum(w * (~pred_pos & (y == 0)))
    fp = np.sum(w * (pred_pos & (y == 0)))
    div = lambda a, b: a / b if b > 0 else np.nan  # noqa: E731
    return {"sensitivity": div(tp, tp + fn), "specificity": div(tn, tn + fp),
            "ppv": div(tp, tp + fp), "npv": div(tn, tn + fn), "positive_fraction": div(tp + fp, tp + fp + tn + fn)}


def _prob_metrics(y, p, w):
    lp = np.log(p / (1.0 - p))
    one = np.ones((len(y), 1))
    obs, exp_ = np.average(y, weights=w), np.average(p, weights=w)
    brier = np.average((p - y) ** 2, weights=w)
    return {"auc": svy_auc(y, p, w), "brier": brier, "scaled_brier": 1.0 - brier / (obs * (1.0 - obs)),
            "observed": obs, "mean_predicted": exp_, "O_E_ratio": obs / exp_,
            "calibration_intercept": _logit_point(y, one, w, offset=lp)[0],
            "calibration_slope": _logit_point(y, np.column_stack([one, lp]), w)[1]}


def run_stage3_frozen_temporal_validation(df21: pd.DataFrame, df17: pd.DataFrame, B: int = 500):
    """Strict frozen-model temporal validation (audit Part 3).

    Everything is estimated on 2021-2023 only and applied to 2017-March 2020 without refitting:
    allometric residual equations, residual means/SDs, composite weights, 0-100 calibration (already
    applied to df17 by main()), the patsy age-spline basis (knots AND centring, via design_info) and
    every Age*Sex + index logistic model. No svy_logit / svy_wls call touches df17 here.
    Probability thresholds are the 2021-2023 survey-weighted prevalence of each endpoint (frozen);
    pure-score thresholds are published cut-points (PURE_THRESHOLDS).
    Reported for 2017-2020 (frozen) and, for reference, 2021-2023 (apparent, derivation rows).
    """
    metric_rows, thr_rows, nri_rows, dec_rows, frozen_params = [], [], [], [], []
    for ep, wc, label in NESTED_ENDPOINTS:
        tr = df21.loc[df21[ep].notna()]
        models = {name: _fit_logit_formula(tr, ep, wc, col) for name, col in FROZEN_MODELS.items()}
        prev21 = float(np.average(tr[ep], weights=tr[wc]))  # frozen probability threshold
        for name, (beta, di) in models.items():
            frozen_params.append({"endpoint": label, "model": name, "threshold_prevalence_2021": prev21,
                                  **{f"beta[{c}]": b for c, b in zip(di.column_names, beta)}})
        for cohort_name, df in [("2017_2020 (frozen 2021-2023 models, strict temporal validation)", df17),
                                ("2021_2023 (derivation, apparent)", df21)]:
            s = df.loc[df[ep].notna()].reset_index(drop=True)
            y, w = s[ep].to_numpy(), s[wc].to_numpy()
            st, ps = s["SDMVSTRA"].to_numpy(), s["SDMVPSU"].to_numpy()
            preds = {name: _predict_logit(di, beta, s) for name, (beta, di) in models.items()}
            pure = {"OMRI-Anthro": s["OMRI_0_100"].to_numpy(), "BMI": s["BMI"].to_numpy(), "WHtR": s["WHtR"].to_numpy()}
            # weighted deciles of predicted risk, fixed on the full cohort (assignment held in replicates)
            dec = {}
            for name, p in preds.items():
                o = np.argsort(p)
                d = np.empty(len(p), dtype=int)
                d[o] = np.minimum((np.cumsum(w[o]) / w.sum() * 10).astype(int), 9)
                dec[name] = d

            def _all(ii, mm):
                yy, ww = y[ii], w[ii] * mm
                out = {}
                for name, p in preds.items():
                    for k, v in _prob_metrics(yy, p[ii], ww).items():
                        out[(name, k)] = v
                    for k, v in _binary_metrics(yy, p[ii] >= prev21, ww).items():
                        out[(name, "thr", k)] = v
                    for dd in range(10):
                        m = dec[name][ii] == dd
                        out[(name, "dec", dd)] = np.average(yy[m], weights=ww[m]) if ww[m].sum() > 0 else np.nan
                for name, sc in pure.items():
                    out[(f"Pure {name}", "auc")] = svy_auc(yy, sc[ii], ww)
                for pname, col, t, _ in PURE_THRESHOLDS:
                    for k, v in _binary_metrics(yy, pure[pname][ii] >= t, ww).items():
                        out[(f"Pure {pname}", "thr", t, k)] = v
                return out

            point = _all(np.arange(len(y)), np.ones(len(y)))
            reps = [_all(ii, mm) for ii, mm in rao_wu_replicates(st, ps, B, seed=23)]

            ddf = design_df(st, ps)

            def _ci(key, val):
                metric = "observed" if key[1] == "dec" else key[-1]
                return design_t_ci(val, [r[key] for r in reps], ddf, metric_scale(metric))

            base = {"cohort": cohort_name, "endpoint": label, "n": len(s), "events_unw": int(y.sum())}
            for key, val in point.items():
                c = _ci(key, val)
                lo, hi = c["ci_low"], c["ci_high"]
                extra = {"ci_pct_low": c["ci_pct_low"], "ci_pct_high": c["ci_pct_high"], "se_rep": c["se_rep"],
                         "design_df": ddf, "ci_scale": c["ci_scale"]}
                if len(key) == 2:
                    metric_rows.append({**base, "model": key[0], "metric": key[1], "estimate": val, "ci_low": lo, "ci_high": hi, **extra})
                elif key[1] == "thr" and len(key) == 3:
                    thr_rows.append({**base, "model": key[0], "threshold_rule": "predicted risk >= 2021-2023 weighted prevalence",
                                     "threshold": prev21, "metric": key[2], "estimate": val, "ci_low": lo, "ci_high": hi, **extra})
                elif key[1] == "thr":
                    rule = next(r for pn, _, t, r in PURE_THRESHOLDS if f"Pure {pn}" == key[0] and t == key[2])
                    thr_rows.append({**base, "model": key[0], "threshold_rule": rule, "threshold": key[2],
                                     "metric": key[3], "estimate": val, "ci_low": lo, "ci_high": hi, **extra})
                elif key[1] == "dec":
                    m = dec[key[0]] == key[2]
                    dec_rows.append({**base, "model": key[0], "decile": key[2] + 1, "n_decile": int(m.sum()),
                                     "mean_predicted": float(np.average(preds[key[0]][m], weights=w[m])),
                                     "observed": val, "observed_ci_low": lo, "observed_ci_high": hi,
                                     "observed_ci_pct_low": c["ci_pct_low"], "observed_ci_pct_high": c["ci_pct_high"]})
            # NRI / IDI, frozen models only
            for ref in ("AgeSex+BMI", "AgeSex+WHtR"):
                r = svy_nri_idi(y, preds[ref], preds["AgeSex+OMRI"], w, st, ps, B=B, seed=29)
                nri_rows.append({**base, "comparison": f"AgeSex+OMRI vs {ref}", **r})
    nri_df = pd.DataFrame(nri_rows)
    for cohort_name in nri_df["cohort"].unique():
        m = nri_df["cohort"] == cohort_name
        # primary: Holm over the 14 comparisons (7 endpoints x {BMI, WHtR}) of the design-df t p values
        nri_df.loc[m, "nri_p_t_df_holm_14"] = holm_adjust(nri_df.loc[m, "nri_p_t_df"])
        nri_df.loc[m, "idi_p_t_df_holm_14"] = holm_adjust(nri_df.loc[m, "idi_p_t_df"])
        # supplementary diagnostic only (pre-audit normal reference)
        nri_df.loc[m, "nri_p_normal_ref_holm_14_supplementary"] = holm_adjust(nri_df.loc[m, "nri_p_normal_ref_supplementary"])
        nri_df.loc[m, "idi_p_normal_ref_holm_14_supplementary"] = holm_adjust(nri_df.loc[m, "idi_p_normal_ref_supplementary"])
    nri_rows = nri_df.to_dict("records")
    for rows in (metric_rows, thr_rows, nri_rows, dec_rows):
        for r in rows:
            r["uncertainty_method"] = f"{UNCERTAINTY_METHOD}; B={B}; CI: {CI_METHOD}"
    pd.DataFrame(metric_rows).to_csv(OUT_DIR / "stage3_frozen_validation_metrics.csv", index=False)
    pd.DataFrame(thr_rows).to_csv(OUT_DIR / "stage3_frozen_validation_thresholds.csv", index=False)
    pd.DataFrame(nri_rows).to_csv(OUT_DIR / "stage3_frozen_validation_nri_idi.csv", index=False)
    pd.DataFrame(dec_rows).to_csv(OUT_DIR / "stage3_frozen_validation_calibration_deciles.csv", index=False)
    pd.DataFrame(frozen_params).to_csv(OUT_DIR / "stage3_frozen_validation_model_coefficients.csv", index=False)
    plot_frozen_calibration(pd.DataFrame(dec_rows), pd.DataFrame(metric_rows))


def plot_frozen_calibration(dec: pd.DataFrame, met: pd.DataFrame):
    """Calibration plots (weighted deciles, bootstrap 95% CI) for the frozen models in 2017-2020."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("   WARNING: matplotlib not installed; calibration plots NOT produced (CSV tables were written)")
        return
    fig_dir = OUT_DIR / "figures"
    fig_dir.mkdir(exist_ok=True)
    ext = dec["cohort"].str.startswith("2017")
    endpoints = list(dict.fromkeys(dec["endpoint"]))
    colors = {"AgeSex+OMRI": "#1f5fa8", "AgeSex+BMI": "#c0392b", "AgeSex+WHtR": "#2e8b57", "AgeSex only": "#7f7f7f"}
    fig, axes = plt.subplots(2, 4, figsize=(16, 8.4))
    for ax, ep in zip(axes.flat, endpoints):
        for model in ("AgeSex+OMRI", "AgeSex+BMI", "AgeSex+WHtR"):
            d = dec.loc[ext & (dec["endpoint"] == ep) & (dec["model"] == model)].sort_values("decile")
            mm = met.loc[met["cohort"].str.startswith("2017") & (met["endpoint"] == ep) & (met["model"] == model)].set_index("metric")["estimate"]
            ax.errorbar(d["mean_predicted"], d["observed"],
                        yerr=[np.clip(d["observed"] - d["observed_ci_low"], 0, None), np.clip(d["observed_ci_high"] - d["observed"], 0, None)],
                        fmt="o-", ms=3.5, lw=1, capsize=2, color=colors[model],
                        label=f"{model} (CITL {mm['calibration_intercept']:+.2f}, slope {mm['calibration_slope']:.2f})")
        ax.plot([0, 1], [0, 1], ls="--", c="k", lw=0.8)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_title(ep, fontsize=10)
        ax.set_xlabel("Mean predicted risk (frozen 2021-2023 model)", fontsize=8)
        ax.set_ylabel("Observed, 2017-2020 (weighted)", fontsize=8)
        ax.legend(fontsize=6.5, loc="upper left")
    axes.flat[-1].axis("off")
    axes.flat[-1].text(0.0, 0.5, "Strict temporal validation\nNHANES 2017-March 2020\n\nModels fitted on 2021-2023,\n"
                       "applied without refitting.\nPoints: survey-weighted deciles\nof predicted risk.\n"
                       "Bars: 95% CI, Rao-Wu PSU\nbootstrap (B=500).", fontsize=9, va="center")
    fig.tight_layout()
    fig.savefig(fig_dir / "calibration_frozen_models_2017_2020.png", dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Audit Part 4: calibration of the deployed OMRI-Clinical model + versioned recalibration PROPOSAL
# ---------------------------------------------------------------------------

def _lp(p: np.ndarray) -> np.ndarray:
    return np.log(p / (1.0 - p))


def _clinical_cal_metrics(y, p, w):
    out = _prob_metrics(y, p, w)
    # observed-vs-predicted over weighted deciles of predicted risk (computed within the sample given)
    o = np.argsort(p)
    d = np.minimum((np.cumsum(w[o]) / w.sum() * 10).astype(int), 9)
    dev = []
    for k in range(10):
        m = o[d == k]
        if w[m].sum() > 0:
            dev.append((w[m].sum(), np.average(y[m], weights=w[m]) - np.average(p[m], weights=w[m])))
    dw = np.array(dev)
    out["mean_abs_decile_error"] = float(np.average(np.abs(dw[:, 1]), weights=dw[:, 0]))
    out["max_abs_decile_error"] = float(np.max(np.abs(dw[:, 1])))
    return out


def run_omri_clinical_calibration_audit(df21: pd.DataFrame, df17: pd.DataFrame, B: int = 500, check_spec: bool = True):
    """Audit Part 4: is the displayed OMRI-Clinical percentage calibrated in 2017-2020?

    OMRI-Clinical = survey-weighted logistic regression of CURRENT non-waist MetS clustering (>=2 of 4
    traits, fasting subsample, WT_FAST) on Spline(age)*sex + Z_OMRI, fitted on 2021-2023. There is no
    separate calibration step: "calibrated" in the manuscript means fitted by weighted maximum
    pseudo-likelihood, which forces calibration-in-the-large = 0 in the derivation sample only.
    The frozen model is NOT modified here. A recalibrated model is estimated only as a separately
    versioned PROPOSAL (omri_clinical_recalibration_proposal.json), never read by the calculators.
    """
    ep, wc = "ep_MetS_NonWaist", "WT_FAST"
    tr = df21.loc[df21[ep].notna()]
    beta, di = _fit_logit_formula(tr, ep, wc, "Z_OMRI")
    if check_spec:  # the model audited here must be the deployed one
        spec = json.loads((Path(__file__).resolve().parent / "omri_frozen_spec.json").read_text())["omri_clinical_logit"]
        max_dev = float(np.max(np.abs(np.array([spec[c] for c in di.column_names]) - beta)))
        if max_dev > 1e-8:
            raise AssertionError(f"OMRI-Clinical refit differs from the committed spec by {max_dev}")

    cohorts = {"2021_2023 (derivation, apparent)": df21, "2017_2020 (frozen model, temporal validation)": df17}
    data = {}
    for name, df in cohorts.items():
        s = df.loc[df[ep].notna()].reset_index(drop=True)
        data[name] = (s, s[ep].to_numpy(), s[wc].to_numpy(), _predict_logit(di, beta, s))

    rows, sub_rows, dec_rows, curve_rows = [], [], [], []
    grid = np.linspace(0.02, 0.98, 49)
    for name, (s, y, w, p) in data.items():
        st, ps = s["SDMVSTRA"].to_numpy(), s["SDMVPSU"].to_numpy()
        lp = _lp(p)
        o = np.argsort(p)
        dec = np.empty(len(p), dtype=int)
        dec[o] = np.minimum((np.cumsum(w[o]) / w.sum() * 10).astype(int), 9)

        def _rep(ii, mm):
            yy, ww, pp = y[ii], w[ii] * mm, p[ii]
            r = _clinical_cal_metrics(yy, pp, ww)
            for k in range(10):
                m = dec[ii] == k
                r[("dec", k)] = np.average(yy[m], weights=ww[m]) if ww[m].sum() > 0 else np.nan
            # logistic calibration curve: observed = expit(a + b * logit(p)) on a grid
            ab = _logit_point(yy, np.column_stack([np.ones(len(yy)), lp[ii]]), ww)
            for g in grid:
                r[("curve", g)] = 1.0 / (1.0 + np.exp(-(ab[0] + ab[1] * np.log(g / (1 - g)))))
            return r

        point = _rep(np.arange(len(y)), np.ones(len(y)))
        reps = [_rep(ii, mm) for ii, mm in rao_wu_replicates(st, ps, B, seed=31)]

        ddf = design_df(st, ps)

        def _ci(k, v):
            metric = k if isinstance(k, str) else ("observed" if k[0] == "dec" else "observed_logistic_curve")
            return design_t_ci(v, [r[k] for r in reps], ddf, metric_scale(metric))

        for k, v in point.items():
            c = _ci(k, v)
            lo, hi = c["ci_low"], c["ci_high"]
            pct = {"ci_pct_low": c["ci_pct_low"], "ci_pct_high": c["ci_pct_high"], "design_df": ddf, "ci_scale": c["ci_scale"]}
            if isinstance(k, str):
                if k.endswith("decile_error"):  # absolute-error summaries: replicate-based CIs are biased, report point only
                    lo = hi = np.nan
                    pct = {"ci_pct_low": np.nan, "ci_pct_high": np.nan, "design_df": ddf, "ci_scale": "none"}
                rows.append({"cohort": name, "n": len(s), "events_unw": int(y.sum()), "metric": k, "estimate": v, "ci_low": lo, "ci_high": hi, **pct})
            elif k[0] == "dec":
                m = dec == k[1]
                dec_rows.append({"cohort": name, "decile": k[1] + 1, "n": int(m.sum()),
                                 "mean_predicted": float(np.average(p[m], weights=w[m])),
                                 "observed": v, "observed_ci_low": lo, "observed_ci_high": hi,
                                 "observed_ci_pct_low": c["ci_pct_low"], "observed_ci_pct_high": c["ci_pct_high"]})
            else:
                curve_rows.append({"cohort": name, "predicted": k[1], "observed_logistic_curve": v, "ci_low": lo, "ci_high": hi})

        # subgroups (point estimates + CIs from the same replicate scheme)
        groups = {"Men": s["female"].to_numpy() == 0, "Women": s["female"].to_numpy() == 1,
                  "Age 18-39": s["age"].to_numpy() < 40, "Age 40-59": (s["age"].to_numpy() >= 40) & (s["age"].to_numpy() < 60),
                  "Age 60-80": s["age"].to_numpy() >= 60}
        for gname, gm in groups.items():
            def _g(ii, mm):
                m = gm[ii]
                yy, ww, pp = y[ii][m], (w[ii] * mm)[m], p[ii][m]
                obs, exp_ = np.average(yy, weights=ww), np.average(pp, weights=ww)
                return obs, exp_, obs / exp_, _logit_point(yy, np.ones((len(yy), 1)), ww, offset=_lp(pp))[0]
            pt = _g(np.arange(len(y)), np.ones(len(y)))
            bs = np.array([_g(ii, mm) for ii, mm in rao_wu_replicates(st, ps, B, seed=37)])
            for j, mname in enumerate(["observed", "mean_predicted", "O_E_ratio", "calibration_intercept"]):
                sub_rows.append({"cohort": name, "subgroup": gname, "n": int(gm.sum()), "metric": mname, "estimate": pt[j],
                                 **design_t_ci(pt[j], bs[:, j], ddf, metric_scale(mname))})

    for r in rows + sub_rows + dec_rows + curve_rows:
        r["uncertainty_method"] = f"{UNCERTAINTY_METHOD}; B={B}; CI: {CI_METHOD}"
    pd.DataFrame(rows).to_csv(OUT_DIR / "omri_clinical_calibration_metrics.csv", index=False)
    pd.DataFrame(sub_rows).to_csv(OUT_DIR / "omri_clinical_calibration_subgroups.csv", index=False)
    pd.DataFrame(dec_rows).to_csv(OUT_DIR / "omri_clinical_calibration_deciles.csv", index=False)
    pd.DataFrame(curve_rows).to_csv(OUT_DIR / "omri_clinical_calibration_curve.csv", index=False)

    proposal = omri_clinical_recalibration_proposal(data, beta, di, B=B)
    plot_omri_clinical_calibration(pd.DataFrame(dec_rows), pd.DataFrame(curve_rows), pd.DataFrame(rows), data)
    return proposal


def omri_clinical_recalibration_proposal(data: dict, beta, di, B: int = 500) -> dict:
    """Estimate (do NOT apply) logistic recalibration of the frozen OMRI-Clinical model.

    Two standard updating methods (Steyerberg, Clinical Prediction Models, ch. 20):
      M1 intercept-only:  logit(p_new) = logit(p_frozen) + a
      M2 logistic recal:  logit(p_new) = a + b * logit(p_frozen)
    Each is estimated in (i) 2017-2020 alone and (ii) both cycles pooled (each cycle's fasting weights
    rescaled to sum to 1, i.e. equal weight per cycle). Performance of the 2017-2020-estimated updates
    is assessed by 5-fold PSU-grouped cross-validation within 2017-2020 (omri_cv), so the reported
    out-of-fold calibration is not apparent. The frozen OMRI-Clinical model is unchanged.
    """
    k21, k17 = list(data)
    s17, y17, w17, p17 = data[k17]
    s21, y21, w21, p21 = data[k21]

    def _fit(y, p, w, method):
        lp = _lp(p)
        one = np.ones((len(y), 1))
        if method == "M1":
            return np.array([_logit_point(y, one, w, offset=lp)[0], 1.0])
        return _logit_point(y, np.column_stack([one, lp]), w)

    def _apply(ab, p):
        return 1.0 / (1.0 + np.exp(-(ab[0] + ab[1] * _lp(p))))

    st, ps = s17["SDMVSTRA"].to_numpy(), s17["SDMVPSU"].to_numpy()
    folds = np.asarray(make_psu_grouped_folds(st.astype(int).tolist(), ps.astype(int).tolist(), k=5, seed=2026))
    check_psu_grouping(st.astype(int).tolist(), ps.astype(int).tolist(), folds.tolist())
    y_pool = np.concatenate([y21, y17])
    p_pool = np.concatenate([p21, p17])
    w_pool = np.concatenate([w21 / w21.sum(), w17 / w17.sum()])

    rows, params = [], {}
    for method in ("M1", "M2"):
        ab17 = _fit(y17, p17, w17, method)
        abpool = _fit(y_pool, p_pool, w_pool, method)
        boots = np.array([_fit(y17[ii], p17[ii], w17[ii] * mm, method) for ii, mm in rao_wu_replicates(st, ps, B, seed=41)])
        ca, cb = design_t_ci(ab17[0], boots[:, 0], design_df(st, ps)), design_t_ci(ab17[1], boots[:, 1], design_df(st, ps))
        params[method] = {
            "estimated_in_2017_2020": {"a": float(ab17[0]), "b": float(ab17[1]),
                                       "a_ci95": [ca["ci_low"], ca["ci_high"]],
                                       "b_ci95": [cb["ci_low"], cb["ci_high"]] if method == "M2" else [1.0, 1.0],
                                       "a_ci95_percentile_pre_remediation": [ca["ci_pct_low"], ca["ci_pct_high"]],
                                       "b_ci95_percentile_pre_remediation": [cb["ci_pct_low"], cb["ci_pct_high"]],
                                       "design_df": design_df(st, ps)},
            "estimated_in_pooled_2017_2023": {"a": float(abpool[0]), "b": float(abpool[1])},
        }
        # out-of-fold (PSU-grouped) within 2017-2020
        oof = np.empty(len(y17))
        for f in range(5):
            trm = folds != f
            fac = np.asarray(training_weight_factors(st.astype(int).tolist(), ps.astype(int).tolist(), folds.tolist(), f))[trm]
            oof[~trm] = _apply(_fit(y17[trm], p17[trm], w17[trm] * fac, method), p17[~trm])
        evals = [
            ("2017_2020", "frozen v1.1 (no update)", y17, p17, w17),
            ("2017_2020", f"{method} estimated in 2017-2020, PSU-grouped 5-fold OOF", y17, oof, w17),
            ("2021_2023", f"{method} estimated in 2017-2020, applied back to 2021-2023", y21, _apply(ab17, p21), w21),
            ("2017_2020", f"{method} estimated in pooled 2017-2023 (apparent)", y17, _apply(abpool, p17), w17),
            ("2021_2023", f"{method} estimated in pooled 2017-2023 (apparent)", y21, _apply(abpool, p21), w21),
        ]
        for cohort, label, y, p, w in evals:
            if method == "M2" and label.startswith("frozen"):
                continue
            m = _clinical_cal_metrics(y, p, w)
            rows.append({"evaluated_in": cohort, "model": label, **m})
    pd.DataFrame(rows).to_csv(OUT_DIR / "omri_clinical_recalibration_evaluation.csv", index=False)
    proposal = {
        "status": "PROPOSAL ONLY - not used by omri_calculator.py, assets/omri.js or omri_frozen_spec.json",
        "proposed_version": "OMRI-Clinical v1.2-candidate (recalibrated); the deployed v1.1 model is unchanged",
        "base_model": "omri_frozen_spec.json -> omri_clinical_logit + clinical_spline (fitted on NHANES 2021-2023)",
        "transform": "p_new = 1 / (1 + exp(-(a + b * logit(p_v1.1))))",
        "methods": {"M1": "intercept-only update (b fixed at 1)", "M2": "logistic recalibration (intercept and slope)"},
        "parameters": params,
        "evaluation_file": "omri_clinical_recalibration_evaluation.csv",
        "uncertainty_method": f"{UNCERTAINTY_METHOD}; B={B}; CI: {CI_METHOD}",
        "decision_required": "Choose the target population (pre-pandemic 2017-2020, post-pandemic 2021-2023, or pooled) "
                             "before adopting any update; see audit/AUDIT_REPORT.md section 12.",
    }
    (OUT_DIR / "omri_clinical_recalibration_proposal.json").write_text(json.dumps(proposal, indent=2))
    return proposal


def plot_omri_clinical_calibration(dec: pd.DataFrame, curve: pd.DataFrame, met: pd.DataFrame, data: dict):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("   WARNING: matplotlib not installed; OMRI-Clinical calibration plot NOT produced (CSV tables were written)")
        return
    fig_dir = OUT_DIR / "figures"
    fig_dir.mkdir(exist_ok=True)
    fig, axes = plt.subplots(2, 2, figsize=(12, 9.5), gridspec_kw={"height_ratios": [3, 1]}, sharex="col")
    for col, (cohort, color) in enumerate(zip(data, ("#555555", "#1f5fa8"))):
        ax = axes[0, col]
        c = curve.loc[curve["cohort"] == cohort]
        d = dec.loc[dec["cohort"] == cohort]
        m = met.loc[met["cohort"] == cohort].set_index("metric")
        ax.fill_between(c["predicted"], c["ci_low"], c["ci_high"], color=color, alpha=0.18, lw=0, label="Logistic calibration curve, 95% CI")
        ax.plot(c["predicted"], c["observed_logistic_curve"], color=color, lw=1.6)
        ax.errorbar(d["mean_predicted"], d["observed"],
                    yerr=[np.clip(d["observed"] - d["observed_ci_low"], 0, None), np.clip(d["observed_ci_high"] - d["observed"], 0, None)],
                    fmt="o", ms=4.5, color=color, capsize=2.5, label="Weighted deciles, 95% CI")
        ax.plot([0, 1], [0, 1], "k--", lw=0.8, label="Perfect calibration")
        e = m["estimate"]
        txt = (f"AUC {e['auc']:.3f}\nCalibration intercept {e['calibration_intercept']:+.2f} "
               f"({m.loc['calibration_intercept', 'ci_low']:+.2f}, {m.loc['calibration_intercept', 'ci_high']:+.2f})\n"
               f"Calibration slope {e['calibration_slope']:.2f} ({m.loc['calibration_slope', 'ci_low']:.2f}, {m.loc['calibration_slope', 'ci_high']:.2f})\n"
               f"O/E {e['O_E_ratio']:.3f}   Brier {e['brier']:.3f}")
        ax.text(0.98, 0.03, txt, ha="right", va="bottom", fontsize=8.5, transform=ax.transAxes,
                bbox=dict(boxstyle="round", fc="white", ec="#cccccc"))
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_title(cohort, fontsize=11)
        ax.set_ylabel("Observed prevalence (survey-weighted)")
        ax.legend(fontsize=8, loc="upper left")
        s, y, w, p = data[cohort]
        axes[1, col].hist(p, bins=40, range=(0, 1), weights=w / w.sum(), color=color, alpha=0.7)
        axes[1, col].set_xlabel("OMRI-Clinical predicted probability (frozen v1.1 model)")
        axes[1, col].set_ylabel("Weighted share")
    fig.suptitle("OMRI-Clinical: current non-waist MetS clustering (>=2 of 4 traits). Rao-Wu PSU bootstrap, B=500", fontsize=11)
    fig.tight_layout()
    fig.savefig(fig_dir / "omri_clinical_calibration.png", dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Audit Part 5: evidence for terminology (near-orthogonality, score bands, age top-code)
# ---------------------------------------------------------------------------

def run_interpretation_checks(df21: pd.DataFrame, df17: pd.DataFrame):
    """Descriptive checks behind the audit's terminology review (section 13). Survey-weighted (WT_MEC)."""
    rows = []
    comps = ["z_eps_W", "z_eps_WC_W", "z_eps_HC_W"]
    for name, df in [("2021_2023", df21), ("2017_2020", df17)]:
        w = df["WT_MEC"].to_numpy()
        for kind, X in [("linear r", df[comps].to_numpy()), ("r of absolute values", np.abs(df[comps].to_numpy()))]:
            c = np.cov(X.T, aweights=w)
            r = c / np.outer(np.sqrt(np.diag(c)), np.sqrt(np.diag(c)))
            for i in range(3):
                for j in range(i + 1, 3):
                    rows.append({"cohort": name, "check": f"residual {kind}", "item": f"{comps[i]} vs {comps[j]}", "value": r[i, j]})
        a = df["OMRI_0_100"].to_numpy()
        for lo, hi in [(0, 25), (25, 50), (50, 75), (75, 100.0001)]:
            m = (a >= lo) & (a < hi)
            rows.append({"cohort": name, "check": "OMRI-Anthro band weighted share", "item": f"[{lo},{min(hi, 100):.0f})", "value": w[m].sum() / w.sum()})
        z = df["Z_OMRI"].to_numpy()
        mu = np.average(z, weights=w)
        sd = np.sqrt(np.average((z - mu) ** 2, weights=w))
        rows.append({"cohort": name, "check": "Z_OMRI shape", "item": "weighted skewness", "value": np.average(((z - mu) / sd) ** 3, weights=w)})
        rows.append({"cohort": name, "check": "Z_OMRI shape", "item": "weighted kurtosis", "value": np.average(((z - mu) / sd) ** 4, weights=w)})
        top = df["age"].to_numpy() >= 80
        rows.append({"cohort": name, "check": "age top-code (RIDAGEYR = 80)", "item": "n", "value": float(top.sum())})
        rows.append({"cohort": name, "check": "age top-code (RIDAGEYR = 80)", "item": "weighted share", "value": w[top].sum() / w.sum()})
    pd.DataFrame(rows).to_csv(OUT_DIR / "interpretation_checks.csv", index=False)


# ---------------------------------------------------------------------------
# Audit Part 2.2: fully nested, PSU-grouped derivation-and-validation of OMRI
# ---------------------------------------------------------------------------

NESTED_ENDPOINTS = [
    ("ep_IR", "WT_FAST", "HOMA-IR >= 2.5"),
    ("ep_MetS_NonWaist", "WT_FAST", "Non-Waist MetS (>=2 of 4)"),
    ("ep_MetS_Full", "WT_FAST", "Full MetS (>=3 of 5)"),
    ("ep_Dysglycemia", "WT_PHLEB", "Dysglycemia (HbA1c>=5.7% or DM)"),
    ("ep_Diabetes", "WT_PHLEB", "Diabetes (HbA1c>=6.5% or DM)"),
    ("ep_Dyslipidemia", "WT_FAST", "Dyslipidemia"),
    ("ep_Hypertension", "WT_MEC", "Hypertension"),
]
NESTED_PREDICTORS = {"OMRI": "Z_OMRI", "BMI": "z_BMI", "WHtR": "z_WHtR", "AgeSex": None}
WEIGHT_COLS = ["WT_MEC", "WT_PHLEB", "WT_FAST"]


def _fit_logit_formula(train: pd.DataFrame, ep: str, wc: str, predictor: str | None):
    formula = f"1 + {SPLINE_TERM} * female" + (f" + {predictor}" if predictor else "")
    dm = dmatrix(formula, data=train, return_type="dataframe")
    fit = svy_logit(train[ep].to_numpy(), dm.to_numpy(), train[wc].to_numpy(),
                    train["SDMVSTRA"].to_numpy(), train["SDMVPSU"].to_numpy())
    return fit["beta"], dm.design_info


def fit_nested_fold(train_raw: pd.DataFrame) -> dict:
    """Estimate EVERY OMRI quantity from training rows only.

    1. allometric residual equations (WT_MEC);  2. residual (and comparator) means/SDs;
    3. composite weights from the 5 biomarker regressions;  4. raw-score mean/SD (0-100 calibration);
    5. Age*Sex + index logits for every endpoint (OMRI-Clinical analogue and comparators).
    No threshold is selected: OMRI tiers (25/50/75) are fixed a priori, not estimated.
    """
    frozen = fit_and_freeze_allometry(train_raw)
    tr = apply_frozen_allometry(train_raw, frozen)
    cal = derive_and_calibrate_omri(tr, write_audit=False)
    tr = add_omri_score(tr, cal)
    logits = {}
    for ep, wc, _ in NESTED_ENDPOINTS:
        t = tr.loc[tr[ep].notna()]
        logits[ep] = {name: _fit_logit_formula(t, ep, wc, col) for name, col in NESTED_PREDICTORS.items()}
    return {"frozen": frozen, "cal": cal, "logits": logits}


def apply_nested_fold(model: dict, test_raw: pd.DataFrame) -> pd.DataFrame:
    """Apply training-fold parameters unchanged to test rows (row-wise; outcomes are not used)."""
    te = add_omri_score(apply_frozen_allometry(test_raw, model["frozen"]), model["cal"])
    out = pd.DataFrame({"Z_OMRI": te["Z_OMRI"].to_numpy(), "OMRI_0_100": te["OMRI_0_100"].to_numpy()}, index=test_raw.index)
    for ep, fits in model["logits"].items():
        for name, (beta, di) in fits.items():
            out[f"p__{ep}__{name}"] = _predict_logit(di, beta, te)
    return out


def _reweighted_training(df: pd.DataFrame, fold: int) -> pd.DataFrame:
    fac = fold_weight_factors(df, fold)
    tr = df.loc[df["_cv_fold"] != fold].copy()
    f_tr = fac[(df["_cv_fold"] != fold).to_numpy()]
    for c in WEIGHT_COLS:
        tr[c] = tr[c] * f_tr
    return tr


def nested_oof_predictions(raw21: pd.DataFrame, seed: int, k: int = 5, frozen_df21: pd.DataFrame | None = None):
    """Out-of-fold predictions from the fully nested procedure (and, if frozen_df21 is given, from the
    frozen full-sample OMRI with fold-trained logits). Returns (oof DataFrame, fold-parameter rows)."""
    df = raw21.reset_index(drop=True).copy()
    df["_cv_fold"] = assign_psu_grouped_folds(df, k=k, seed=seed)
    oof = pd.DataFrame(index=df.index)
    oof["_cv_fold"] = df["_cv_fold"]
    params = []
    for f in range(k):
        model = fit_nested_fold(_reweighted_training(df, f))
        te_idx = df.index[df["_cv_fold"] == f]
        pred = apply_nested_fold(model, df.loc[te_idx])
        for c in pred.columns:
            oof.loc[te_idx, c] = pred[c].to_numpy()
        fz, cal = model["frozen"], model["cal"]
        params.append({
            "seed": seed, "fold": f, "n_train": int((df["_cv_fold"] != f).sum()), "n_test": len(te_idx),
            "w_eps_W": cal["weights_unit"][0], "w_eps_WC_W": cal["weights_unit"][1], "w_eps_HC_W": cal["weights_unit"][2],
            "raw_mu": cal["raw_mu"], "raw_sd": cal["raw_sd"],
            "W_lnH": fz["beta_W"][fz["cols_h"].index("ln_H")],
            "WC_lnW": fz["beta_WC"][fz["cols_hw"].index("ln_W")], "HC_lnW": fz["beta_HC"][fz["cols_hw"].index("ln_W")],
        })
        if frozen_df21 is not None:
            # Frozen original specification (Z_OMRI from the full-sample derivation); only the logit is fold-trained
            fz_df = frozen_df21.reset_index(drop=True).copy()
            fz_df["_cv_fold"] = df["_cv_fold"]
            tr = _reweighted_training(fz_df, f)
            for ep, wc, _ in NESTED_ENDPOINTS:
                beta, di = _fit_logit_formula(tr.loc[tr[ep].notna()], ep, wc, "Z_OMRI")
                oof.loc[te_idx, f"p__{ep}__OMRI_frozenspec"] = _predict_logit(di, beta, fz_df.loc[te_idx])
    return df, oof, params


def run_nested_psu_cv(raw21: pd.DataFrame, df21_frozen: pd.DataFrame, seed: int = 2026, repeat_seeds: int = 20, B: int = 500):
    """Audit Part 2.2: internal validation with no test-fold information in any estimated quantity.

    Three clearly separated evaluations (2021-2023, survey-weighted with the ORIGINAL weights):
      A. Frozen original specification, apparent: full-sample Z_OMRI + full-sample logit (as reported pre-audit).
      B. Frozen original specification, PSU-grouped OOF logit: full-sample Z_OMRI; logit trained on folds.
         (Z_OMRI itself still contains the full-sample derivation: partial leakage, shown for decomposition.)
      C. Fully nested derivation procedure, PSU-grouped OOF: everything re-estimated per training fold.
    Comparators (Age*Sex + BMI / WHtR) are evaluated the same way. Repeated fold assignments
    (`repeat_seeds`) are a sensitivity analysis of fold-assignment variability.
    """
    df, oof, params = nested_oof_predictions(raw21, seed, frozen_df21=df21_frozen)
    write_fold_table(df, "nested_cv_fold_assignment.csv")
    fz = df21_frozen.reset_index(drop=True)
    auc_rows, diff_rows, cal_rows, nb_rows = [], [], [], []
    for ep, wc, label in NESTED_ENDPOINTS:
        m = df[ep].notna().to_numpy()
        y, w = df.loc[m, ep].to_numpy(), df.loc[m, wc].to_numpy()
        st, ps = df.loc[m, "SDMVSTRA"].to_numpy(), df.loc[m, "SDMVPSU"].to_numpy()
        preds = {}
        # A. apparent (full-sample fit, in-sample evaluation) - frozen spec and comparators
        for name, col in [("OMRI", "Z_OMRI"), ("BMI", "z_BMI"), ("WHtR", "z_WHtR")]:
            beta, di = _fit_logit_formula(fz.loc[m], ep, wc, col)
            preds[("A. Frozen spec / full-sample model, apparent", f"AgeSex+{name}")] = _predict_logit(di, beta, fz.loc[m])
        preds[("B. Frozen spec Z_OMRI, PSU-grouped OOF logit", "AgeSex+OMRI")] = oof.loc[m, f"p__{ep}__OMRI_frozenspec"].to_numpy()
        for name in ("OMRI", "BMI", "WHtR", "AgeSex"):
            preds[("C. Fully nested, PSU-grouped OOF", f"AgeSex+{name}" if name != "AgeSex" else "AgeSex only")] = oof.loc[m, f"p__{ep}__{name}"].to_numpy()
        # pure scores (no Age/Sex): frozen OMRI-Anthro (apparent) vs nested OOF OMRI-Anthro; raw indices need no fitting
        preds[("A. Frozen spec / full-sample model, apparent", "Pure OMRI-Anthro")] = fz.loc[m, "OMRI_0_100"].to_numpy()
        preds[("C. Fully nested, PSU-grouped OOF", "Pure OMRI-Anthro")] = oof.loc[m, "OMRI_0_100"].to_numpy()
        for raw in ("BMI", "WHtR"):
            preds[("No fitted parameters", f"Pure {raw}")] = df.loc[m, raw].to_numpy()
        for (approach, model), p in preds.items():
            c = svy_auc_ci_cols(y, p, w, st, ps, B=B)
            auc_rows.append({"endpoint": label, "n": int(m.sum()), "events_unw": int(y.sum()), "approach": approach,
                             "model": model, "auc": c["auc"], **ci_extra(c), "fold_seed": seed})
        c_key = "C. Fully nested, PSU-grouped OOF"
        for ref in ("BMI", "WHtR"):
            p_new, p_ref = preds[(c_key, "AgeSex+OMRI")], preds[(c_key, f"AgeSex+{ref}")]
            d = np.array([svy_auc(y[ii], p_new[ii], w[ii] * mm) - svy_auc(y[ii], p_ref[ii], w[ii] * mm)
                          for ii, mm in _psu_boot_index_sets(st, ps, B, seed=7)])
            d0 = svy_auc(y, p_new, w) - svy_auc(y, p_ref, w)
            se = d.std(ddof=1)
            ci = design_t_ci(d0, d, design_df(st, ps))
            diff_rows.append({"endpoint": label, "comparison": f"AgeSex+OMRI vs AgeSex+{ref}", "approach": c_key,
                              "auc_difference": d0, "ci_low": ci["ci_low"], "ci_high": ci["ci_high"],
                              "ci_pct_low": ci["ci_pct_low"], "ci_pct_high": ci["ci_pct_high"], "se_rep": ci["se_rep"],
                              "p_value_t_df": boot_wald_p_t(d0, d, design_df(st, ps)), "design_df": design_df(st, ps),
                              "p_value_normal_ref_supplementary": float(2 * stats.norm.sf(abs(d0 / se))) if se > 0 else np.nan})
        if ep == "ep_MetS_NonWaist":
            p = preds[(c_key, "AgeSex+OMRI")]
            lp = np.log(p / (1 - p))
            one = np.ones((len(y), 1))
            obs, exp_ = np.average(y, weights=w), np.average(p, weights=w)
            cal_rows.append({"endpoint": label, "approach": c_key, "model": "AgeSex+OMRI (OMRI-Clinical analogue)",
                             "observed": obs, "mean_predicted": exp_, "O_E_ratio": obs / exp_,
                             "calibration_in_the_large": _logit_point(y, one, w, offset=lp)[0],
                             "calibration_slope": _logit_point(y, np.column_stack([one, lp]), w)[1]})
        # normal-BMI subgroup (pure scores)
        nb = m & (df["BMI"] >= 18.5).to_numpy() & (df["BMI"] < 25.0).to_numpy()
        if ep in ("ep_IR", "ep_MetS_NonWaist"):
            yy, ww = df.loc[nb, ep].to_numpy(), df.loc[nb, wc].to_numpy()
            s2, p2 = df.loc[nb, "SDMVSTRA"].to_numpy(), df.loc[nb, "SDMVPSU"].to_numpy()
            for approach, model, sc in [
                ("A. Frozen spec, apparent", "Pure OMRI-Anthro", fz.loc[nb, "OMRI_0_100"].to_numpy()),
                ("C. Fully nested, PSU-grouped OOF", "Pure OMRI-Anthro", oof.loc[nb, "OMRI_0_100"].to_numpy()),
                ("No fitted parameters", "Pure BMI", df.loc[nb, "BMI"].to_numpy()),
                ("No fitted parameters", "Pure WHtR", df.loc[nb, "WHtR"].to_numpy()),
            ]:
                c = svy_auc_ci_cols(yy, sc, ww, s2, p2, B=B)
                nb_rows.append({"subgroup": "Normal BMI 18.5-25", "endpoint": label, "n": int(nb.sum()), "events_unw": int(yy.sum()),
                                "approach": approach, "model": model, "auc": c["auc"], **ci_extra(c)})
    pd.DataFrame(auc_rows).to_csv(OUT_DIR / "nested_cv_auc.csv", index=False)
    diff = pd.DataFrame(diff_rows)
    diff["p_value_t_df_holm_14"] = holm_adjust(diff["p_value_t_df"])  # primary: 7 endpoints x {BMI, WHtR}
    diff["p_value_normal_ref_holm_14_supplementary"] = holm_adjust(diff["p_value_normal_ref_supplementary"])  # diagnostic only
    diff["p_method"] = P_METHOD
    diff.to_csv(OUT_DIR / "nested_cv_auc_differences.csv", index=False)
    pd.DataFrame(cal_rows).to_csv(OUT_DIR / "nested_cv_calibration.csv", index=False)
    pd.DataFrame(nb_rows).to_csv(OUT_DIR / "nested_cv_normal_bmi.csv", index=False)

    # Sensitivity: repeated PSU-grouped fold assignments (point estimates only)
    rep_rows, all_params = [], list(params)
    for r in range(repeat_seeds):
        s = seed + 1000 + r
        dfr, oofr, pr = nested_oof_predictions(raw21, s)
        all_params += pr
        for ep, wc, label in NESTED_ENDPOINTS:
            m = dfr[ep].notna().to_numpy()
            y, w = dfr.loc[m, ep].to_numpy(), dfr.loc[m, wc].to_numpy()
            row = {"fold_seed": s, "endpoint": label}
            for name in ("OMRI", "BMI", "WHtR", "AgeSex"):
                key = "auc_AgeSex_only" if name == "AgeSex" else f"auc_AgeSex+{name}"
                row[key] = svy_auc(y, oofr.loc[m, f"p__{ep}__{name}"].to_numpy(), w)
            row["auc_pure_OMRI_Anthro"] = svy_auc(y, oofr.loc[m, "OMRI_0_100"].to_numpy(), w)
            rep_rows.append(row)
    pd.DataFrame(rep_rows).to_csv(OUT_DIR / "nested_cv_repeated_folds.csv", index=False)
    pd.DataFrame(all_params).to_csv(OUT_DIR / "nested_cv_fold_parameters.csv", index=False)


def spline_segments_from_design(design_info, zero_cols: list[str]) -> tuple[list[float], list[dict]]:
    """Piecewise-cubic form of the stored patsy cr() basis (knots + centring constraint).

    Each knot interval [a, b] is sampled and fitted with an exact cubic in t = age - a.
    Returns (knots, segments) with segments[i]["coefs"][k][j] = coefficient of t**k for basis j.
    """
    cr_obj = None
    for fi in design_info.factor_infos.values():
        for v in (fi.state or {}).get("transforms", {}).values():
            if type(v).__name__ == "CR":
                cr_obj = v
    if cr_obj is None:
        raise RuntimeError("No cr() transform found in design")
    knots = [float(k) for k in cr_obj._all_knots]
    cols = [design_info.column_names.index(f"{SPLINE_TERM}[{j}]") for j in range(4)]
    segments = []
    for a, b in zip(knots[:-1], knots[1:]):
        t = np.linspace(0.0, b - a, 13)
        frame = pd.DataFrame({"age": a + t, "female": 0.0, **{c: 0.0 for c in zero_cols}})
        basis = np.asarray(build_design_matrices([design_info], frame)[0])[:, cols]
        coefs = np.zeros((4, 4))
        for j in range(4):
            c = np.polyfit(t, basis[:, j], 3)[::-1]
            if np.max(np.abs(np.polyval(c[::-1], t) - basis[:, j])) > 1e-9:
                raise RuntimeError("cr() basis is not a single cubic on a knot interval")
            coefs[:, j] = c
        segments.append({"a": a, "b": b, "coefs": coefs.tolist()})
    return knots, segments


def export_frozen_spec_json(df21: pd.DataFrame, cal: dict) -> dict:
    """Regenerate the calculator specification from data and compare it with omri_frozen_spec.json.

    Writes OUT_DIR/omri_frozen_spec_generated.json and OUT_DIR/spec_regeneration_check.csv.
    The OMRI-Clinical logit is fitted on the fasting subsample with its OWN patsy design (as in the
    original Stage 3); its centring differs from the allometry design, so its piecewise basis is
    exported separately as "clinical_spline" (audit defect D1).
    """
    frozen = fit_and_freeze_allometry(df21)
    knots, segs = spline_segments_from_design(frozen["design_info_h"], ["ln_H"])
    beta_c, di_c = _fit_age_sex_logit(df21.loc[df21["ep_MetS_NonWaist"].notna()], "ep_MetS_NonWaist", "WT_FAST", "Z_OMRI")
    c_knots, c_segs = spline_segments_from_design(di_c, ["Z_OMRI"])
    std = {}
    for k, (mu, sd) in frozen["mu_sd"].items():
        std[f"{k}_mean"], std[f"{k}_sd"] = mu, sd
    gen = {
        "knots": knots,
        "spline_segments": segs,
        "eq_ln_W": dict(zip(frozen["cols_h"], map(float, frozen["beta_W"]))),
        "eq_ln_WC": dict(zip(frozen["cols_hw"], map(float, frozen["beta_WC"]))),
        "eq_ln_HC": dict(zip(frozen["cols_hw"], map(float, frozen["beta_HC"]))),
        "standardization": std,
        "omri_weights": dict(zip(["w_eps_W", "w_eps_WC_W", "w_eps_HC_W"], map(float, cal["weights_unit"]))),
        "omri_calibration": {"raw_mu": cal["raw_mu"], "raw_sd": cal["raw_sd"],
                             "cosine_sim_avg_vs_mets": cal["cosine_similarity_avg_vs_mets"]},
        "omri_clinical_logit": dict(zip(di_c.column_names, map(float, beta_c))),
        "clinical_spline": {"knots": c_knots, "spline_segments": c_segs},
    }
    (OUT_DIR / "omri_frozen_spec_generated.json").write_text(json.dumps(gen, indent=2))

    # Compare with the committed spec (numeric leaves only)
    repo_spec_path = Path(__file__).resolve().parent / "omri_frozen_spec.json"
    rows = []
    if repo_spec_path.exists():
        repo = json.loads(repo_spec_path.read_text())

        def _walk(a, b, path):
            if isinstance(a, dict):
                for k in a:
                    _walk(a[k], b.get(k) if isinstance(b, dict) else None, f"{path}/{k}")
            elif isinstance(a, list):
                for i, x in enumerate(a):
                    _walk(x, b[i] if isinstance(b, list) and i < len(b) else None, f"{path}[{i}]")
            elif isinstance(a, (int, float)):
                rows.append({"path": path, "generated": a, "committed": b,
                             "abs_diff": abs(a - b) if isinstance(b, (int, float)) else np.nan})

        _walk(gen, repo, "")
    else:
        print(f"   WARNING: {repo_spec_path} not found; spec regeneration check NOT performed")
    chk = pd.DataFrame(rows, columns=["path", "generated", "committed", "abs_diff"])
    chk.to_csv(OUT_DIR / "spec_regeneration_check.csv", index=False)
    if len(chk):
        missing = int(chk["committed"].isna().sum())
        print(f"   Spec regeneration: max |diff| = {chk['abs_diff'].max():.2e} over {chk['abs_diff'].notna().sum()} values; "
              f"{missing} generated values absent from the committed spec")
    return gen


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

    print("Audit additions: transported external validation, OMRI-Clinical calibration, spec regeneration...")
    run_stage3_transported_validation(df21, df17)
    export_frozen_spec_json(df21, cal)

    print("Audit Part 3: strict frozen-model temporal validation (2021-2023 models -> 2017-2020)...")
    run_stage3_frozen_temporal_validation(df21, df17)

    print("Audit Part 4: OMRI-Clinical calibration and (unapplied) recalibration proposal...")
    run_omri_clinical_calibration_audit(df21, df17)

    print("Audit Part 5: interpretation checks (residual correlation, score bands, age top-code)...")
    run_interpretation_checks(df21, df17)

    print("Audit Part 2: fully nested, PSU-grouped internal validation (2021-2023)...")
    run_nested_psu_cv(raw21, df21)

    df21.to_csv(OUT_DIR / "nhanes_2021_2023_with_omri.csv", index=False)
    df17.to_csv(OUT_DIR / "nhanes_2017_2020_with_omri.csv", index=False)
    print("All Stages 1, 2, 3 complete! Outputs in:", OUT_DIR.resolve())


if __name__ == "__main__":
    main()
