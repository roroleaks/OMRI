"""Shared helpers for the post-audit analyses (S-01, S-03, S-04, S-05).

These scripts add analyses; they never modify the frozen specification, the calculators, the
pipeline outputs or the preserved audit outputs. All inference reuses the audited helpers in
`phase3_clinical_and_composite.py` (Rao-Wu PSU bootstrap, design-df t intervals and p values,
Holm adjustment, survey-weighted logistic regression with Taylor SEs).

Domain (subgroup) estimation: bootstrap replicates are always drawn over the FULL design of the
cohort (all strata and PSUs), and the statistic is then computed on the members of the domain
inside each replicate. Design df therefore stay those of the full cohort (15 or 25), as NCHS
recommends for subpopulation analysis, instead of being recomputed from the subset.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pyreadstat

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from phase3_clinical_and_composite import (  # noqa: E402,F401
    _fit_logit_formula, _predict_logit, _prob_metrics, boot_wald_p_t, design_df, design_t_ci, holm_adjust,
    metric_scale, rao_wu_replicates, svy_auc, svy_logit, svy_mean_se)
from scipy import stats  # noqa: E402

P3 = ROOT / "NHANES_2021_2023_phase3"
XPT = {"2021_2023": ROOT / "NHANES_2021_2023_feasibility" / "xpt", "2017_2020": ROOT / "NHANES_2017_2020_ext" / "xpt"}
FILES = {"2021_2023": {"DEMO": "DEMO_L", "BMX": "BMX_L", "BPQ": "BPQ_L", "GHB": "GHB_L", "GLU": "GLU_L", "HDL": "HDL_L",
                       "TRIGLY": "TRIGLY_L", "INS": "INS_L", "BPXO": "BPXO_L", "DIQ": "DIQ_L"},
         "2017_2020": {"DEMO": "P_DEMO", "BMX": "P_BMX", "BPQ": "P_BPQ", "GHB": "P_GHB", "GLU": "P_GLU", "HDL": "P_HDL",
                       "TRIGLY": "P_TRIGLY", "INS": "P_INS", "BPXO": "P_BPXO", "DIQ": "P_DIQ"}}
MEC_WT = {"2021_2023": "WTMEC2YR", "2017_2020": "WTMECPRP"}
B, SEED = 500, 2031
# RIDRETH3 categories (identical coding in DEMO_L and P_DEMO; NCHS codebooks)
RACE = {1: "Mexican American", 2: "Other Hispanic", 3: "Non-Hispanic White", 4: "Non-Hispanic Black",
        6: "Non-Hispanic Asian", 7: "Other race, incl. multiracial"}


def read_xpt(cycle: str, key: str, cols: list[str] | None = None) -> pd.DataFrame:
    df, _ = pyreadstat.read_xport(str(XPT[cycle] / f"{FILES[cycle][key]}.xpt"), encoding="latin1")
    return df if cols is None else df[[c for c in cols if c in df.columns]]


def cohort(cycle: str) -> pd.DataFrame:
    """Participant-level analysis file written by the frozen pipeline (never modified here)."""
    return pd.read_csv(P3 / f"nhanes_{cycle}_with_omri.csv")


def svy_prop_ci(y, w, st, ps, ddf=None):
    """Survey-weighted proportion, Taylor SE, logit-scale t(design df) interval."""
    y = np.asarray(y, float)
    p, se = svy_mean_se(y, w, st, ps)
    ddf = design_df(st, ps) if ddf is None else ddf
    if p <= 0 or p >= 1:
        return p, np.nan, np.nan, ddf
    lg, sel = np.log(p / (1 - p)), se / (p * (1 - p))
    tq = stats.t.ppf(0.975, ddf)
    return p, 1 / (1 + np.exp(-(lg - tq * sel))), 1 / (1 + np.exp(-(lg + tq * sel))), ddf


def svy_mean_ci(x, w, st, ps, ddf=None):
    m, se = svy_mean_se(np.asarray(x, float), w, st, ps)
    ddf = design_df(st, ps) if ddf is None else ddf
    tq = stats.t.ppf(0.975, ddf)
    return m, m - tq * se, m + tq * se, ddf


def domain_replicates(st_full, ps_full, B=B, seed=SEED):
    """Rao-Wu replicates over the full design: list of (row_index, multiplier)."""
    return list(rao_wu_replicates(np.asarray(st_full), np.asarray(ps_full), B, seed=seed))


def ci_row(est, reps, ddf, metric="identity"):
    c = design_t_ci(est, reps, ddf, metric_scale(metric) if metric != "identity" else "identity")
    return c["ci_low"], c["ci_high"]


def package_versions() -> dict:
    import matplotlib
    import patsy
    import scipy
    return {"python": sys.version.split()[0], "numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__,
            "pyreadstat": pyreadstat.__version__, "patsy": patsy.__version__, "matplotlib": matplotlib.__version__}
