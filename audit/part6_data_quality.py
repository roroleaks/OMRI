#!/usr/bin/env python3
"""Audit Part 6: NHANES data-quality and survey-design checks for the OMRI pipeline.

Run from the folder that holds NHANES_2021_2023_feasibility/xpt and NHANES_2017_2020_ext/xpt
(download_nhanes.py fetches every file, including FASTQX and RHQ, which only this script reads):

    python audit/part6_data_quality.py [output_dir]

Writes (default audit/part6_outputs/ next to this script):
  xpt_decoding.csv          pyreadstat vs pandas.read_sas: exact zeros vs ~5.4e-79 artefacts, per weight
  weight_files.csv          agreement of the fasting weight across GLU/INS/TRIGLY and of WTPH2YR across GHB/HDL
  eligibility.csv           fasting / phlebotomy / MEC eligibility of every analysed record, fasting hours
  pregnancy.csv             pregnancy-status categories in the analysis cohorts, self-report cross-check
  pregnancy_sensitivity.csv frozen-model 2017-2020 AUC with and without women of unknown pregnancy status
  design.csv                strata, PSUs, design df and smallest PSU per analysis sample
  bootstrap_checks.csv      Rao-Wu bootstrap: PSU integrity, weight scaling, SE vs Taylor, reproducibility

Every number is computed from the files; nothing is typed in.
"""
from __future__ import annotations

import itertools
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pyreadstat
from patsy import dmatrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import phase3_clinical_and_composite as p3  # noqa: E402

warnings.filterwarnings("ignore")
D21, D17 = Path("NHANES_2021_2023_feasibility/xpt"), Path("NHANES_2017_2020_ext/xpt")
CYCLES = {
    "2021_2023": dict(d=D21, demo="DEMO_L", mec="WTMEC2YR", fast="WTSAF2YR", glu="GLU_L", ins="INS_L", tg="TRIGLY_L",
                      ghb="GHB_L", hdl="HDL_L", fq="FASTQX_L", rhq="RHQ_L",
                      files=["DEMO_L", "BMX_L", "GHB_L", "HDL_L", "GLU_L", "INS_L", "TRIGLY_L"]),
    "2017_2020": dict(d=D17, demo="P_DEMO", mec="WTMECPRP", fast="WTSAFPRP", glu="P_GLU", ins="P_INS", tg="P_TRIGLY",
                      ghb="P_GHB", hdl="P_HDL", fq="P_FASTQX", rhq="P_RHQ",
                      files=["P_DEMO", "P_BMX", "P_GHB", "P_HDL", "P_GLU", "P_INS", "P_TRIGLY"]),
}
ENDPOINTS = [("ep_IR", "WT_FAST"), ("ep_MetS_NonWaist", "WT_FAST"), ("ep_MetS_Full", "WT_FAST"),
             ("ep_Dysglycemia", "WT_PHLEB"), ("ep_Diabetes", "WT_PHLEB"), ("ep_Dyslipidemia", "WT_FAST"),
             ("ep_Hypertension", "WT_MEC")]


def rd(path: Path) -> pd.DataFrame:
    return pyreadstat.read_xport(str(path), encoding="latin1")[0]


def xpt_decoding() -> pd.DataFrame:
    rows = []
    for cyc, c in CYCLES.items():
        for f in c["files"]:
            a = rd(c["d"] / f"{f}.xpt")
            b = pd.read_sas(c["d"] / f"{f}.xpt", format="xport")
            for col in [x for x in a.columns if x.startswith("WT")]:
                rows.append({"cycle": cyc, "file": f, "variable": col, "records": len(a),
                             "pyreadstat_exact_zero": int((a[col] == 0).sum()),
                             "pyreadstat_0_lt_x_lt_1e-10": int(((a[col] > 0) & (a[col] < 1e-10)).sum()),
                             "read_sas_exact_zero": int((b[col] == 0).sum()),
                             "read_sas_0_lt_x_lt_1e-10": int(((b[col] > 0) & (b[col] < 1e-10)).sum()),
                             "read_sas_artefact_value": float(b[col][(b[col] > 0) & (b[col] < 1e-10)].max())
                             if ((b[col] > 0) & (b[col] < 1e-10)).any() else np.nan,
                             "missing": int(a[col].isna().sum()),
                             "smallest_positive": float(a[col][a[col] > 0].min())})
            num = [x for x in a.columns if a[x].dtype != object]
            other = sum(int((~np.isclose(a[x].fillna(-9), b[x].where(~((b[x] > 0) & (b[x] < 1e-10)), 0).fillna(-9))).sum())
                        for x in num)
            rows.append({"cycle": cyc, "file": f, "variable": "(all numeric, after mapping artefacts to 0)",
                         "records": len(a), "read_sas_0_lt_x_lt_1e-10": int(sum(((b[x] > 0) & (b[x] < 1e-10)).sum() for x in num)),
                         "pyreadstat_0_lt_x_lt_1e-10": int(sum(((a[x] > 0) & (a[x] < 1e-10)).sum() for x in num)),
                         "other_value_differences": other})
    return pd.DataFrame(rows)


def weight_files() -> pd.DataFrame:
    rows = []
    for cyc, c in CYCLES.items():
        g, i, t = (rd(c["d"] / f"{c[k]}.xpt") for k in ("glu", "ins", "tg"))
        w = c["fast"]
        m = g[["SEQN", w]].merge(i[["SEQN", w]], on="SEQN", suffixes=("_glu", "_ins")).merge(t[["SEQN", w]], on="SEQN")
        rows.append({"cycle": cyc, "check": f"{w} identical in GLU/INS/TRIGLY (same SEQN set)",
                     "result": bool(len(m) == len(g) == len(i) == len(t) and (m[w + "_glu"] == m[w + "_ins"]).all()
                                    and (m[w + "_glu"] == m[w]).all()), "n": len(m)})
        rows.append({"cycle": cyc, "check": f"GLU records with {w} == 0 that still have a glucose value",
                     "result": int(((g[w] == 0) & g["LBXGLU"].notna()).sum()), "n": int((g[w] == 0).sum())})
        rows.append({"cycle": cyc, "check": f"GLU records with {w} > 0 lacking a glucose value",
                     "result": int(((g[w] > 0) & g["LBXGLU"].isna()).sum()), "n": int((g[w] > 0).sum())})
        if cyc == "2021_2023":
            gh, hd, de = rd(c["d"] / "GHB_L.xpt"), rd(c["d"] / "HDL_L.xpt"), rd(c["d"] / "DEMO_L.xpt")
            mm = gh[["SEQN", "WTPH2YR"]].merge(hd[["SEQN", "WTPH2YR"]], on="SEQN")
            rows.append({"cycle": cyc, "check": "WTPH2YR identical in GHB_L and HDL_L where both exist",
                         "result": bool((mm.WTPH2YR_x == mm.WTPH2YR_y).all()), "n": len(mm)})
            only = hd[~hd.SEQN.isin(gh.SEQN)].merge(de[["SEQN", "RIDAGEYR"]], on="SEQN")
            rows.append({"cycle": cyc, "check": "HDL_L records absent from GHB_L: max age (pipeline takes WTPH2YR from GHB_L)",
                         "result": float(only.RIDAGEYR.max()), "n": len(only)})
        else:
            rows.append({"cycle": cyc, "check": "Phlebotomy weight: none released for 2017-March 2020; WTMECPRP used (NCHS guidance)",
                         "result": "n/a", "n": np.nan})
    return pd.DataFrame(rows)


def eligibility(cohorts: dict) -> pd.DataFrame:
    rows = []
    for cyc, df in cohorts.items():
        c = CYCLES[cyc]
        fq = rd(c["d"] / f"{c['fq']}.xpt")[["SEQN", "PHAFSTHR", "PHAFSTMN"]]
        x = df.merge(fq, on="SEQN", how="left")
        h = x.PHAFSTHR + x.PHAFSTMN.fillna(0) / 60.0
        pos, zero = x.WT_FAST.fillna(0).gt(0), x.WT_FAST.eq(0)
        add = lambda k, v, n=np.nan: rows.append({"cycle": cyc, "check": k, "value": v, "n": n})  # noqa: E731
        add("analysis cohort (adults >= 18, 4 anthropometrics, not identified pregnant, MEC weight > 0)", len(x))
        add("cohort records with MEC weight <= 0 or missing", int((~x.WT_MEC.fillna(0).gt(0)).sum()))
        add("cohort records with missing SDMVSTRA/SDMVPSU", int(x.SDMVSTRA.isna().sum() + x.SDMVPSU.isna().sum()))
        add("cohort age range (RIDAGEYR)", f"{x.RIDAGEYR.min():.0f}-{x.RIDAGEYR.max():.0f}")
        add("fasting weight > 0", int(pos.sum()))
        add("fasting weight > 0: fasting hours min-max", f"{h[pos].min():.2f}-{h[pos].max():.2f}")
        add("fasting weight > 0 with fasting < 8 h or > 24 h or unknown", int(((h < 8) | (h > 24) | h.isna())[pos].sum()))
        add("fasting weight exactly 0 (in fasting subsample file, excluded)", int(zero.sum()))
        add("fasting weight missing (not in fasting subsample file, excluded)", int(x.WT_FAST.isna().sum()))
        add("fasting weight == 0 but glucose present (non-fasting draws, correctly excluded)", int((zero & x.LBXGLU.notna()).sum()))
        add("fasting weight == 0 and fasted < 8 h", int((zero & (h < 8)).sum()))
        for ep, wc in ENDPOINTS:
            bad = x[ep].notna() & ~x[wc].fillna(0).gt(0)
            add(f"{ep}: analysed records with {wc} <= 0 or missing", int(bad.sum()), int(x[ep].notna().sum()))
    return pd.DataFrame(rows)


def _preg_group(x: pd.DataFrame) -> pd.Series:
    fem = x.female == 1
    return pd.Series(np.select(
        [~fem, x.age < 20, x.RIDEXPRG.eq(2), x.RIDEXPRG.eq(3), x.age > 44],
        ["male", "female 18-19: RIDEXPRG not released", "female 20-44: not pregnant (2)",
         "female 20-44: cannot ascertain (3)", "female 45+: RIDEXPRG not released"], "other"), index=x.index)


def pregnancy(cohorts: dict) -> pd.DataFrame:
    rows = []
    for cyc, df in cohorts.items():
        c = CYCLES[cyc]
        rq = rd(c["d"] / f"{c['rhq']}.xpt")[["SEQN", "RHD143"]]
        x = df.merge(rq, on="SEQN", how="left")
        g = _preg_group(x)
        w = x.WT_MEC
        for k in sorted(g.unique()):
            m = g == k
            rows.append({"cycle": cyc, "group": k, "n": int(m.sum()), "weighted_share": float(w[m].sum() / w.sum()),
                         "self_report_pregnant_now_RHD143_eq_1": int((m & x.RHD143.eq(1)).sum()),
                         "self_report_not_pregnant_RHD143_eq_2": int((m & x.RHD143.eq(2)).sum()),
                         "self_report_missing_or_dk": int((m & ~x.RHD143.isin([1, 2])).sum())})
    return pd.DataFrame(rows)


def pregnancy_sensitivity(df21: pd.DataFrame, df17: pd.DataFrame) -> pd.DataFrame:
    """Frozen 2021-2023 models evaluated in 2017-2020 with and without women of uncertain pregnancy status.

    The frozen parameters are NOT refitted; this only asks whether the validation estimates depend on
    the 18-19 y women (no released pregnancy status) and the 'cannot ascertain' group.
    """
    rows = []
    g = _preg_group(df17)
    uncertain = g.isin(["female 18-19: RIDEXPRG not released", "female 20-44: cannot ascertain (3)"]).to_numpy()
    for ep, wc in ENDPOINTS:
        tr = df21.loc[df21[ep].notna()]
        beta, di = p3._fit_age_sex_logit(tr, ep, wc, "Z_OMRI")
        m = df17[ep].notna().to_numpy()
        va = df17.loc[m]
        p = p3._predict_logit(di, beta, va)
        y, w = va[ep].to_numpy(), va[wc].to_numpy()
        keep = ~uncertain[m]
        a_all, a_ex = p3.svy_auc(y, p, w), p3.svy_auc(y[keep], p[keep], w[keep])
        rows.append({"endpoint": ep, "n_all": int(m.sum()), "n_excluded": int((~keep).sum()),
                     "auc_frozen_AgeSex+OMRI_all": a_all, "auc_excluding_uncertain_pregnancy": a_ex,
                     "difference": a_ex - a_all,
                     "O_E_all": float(np.average(y, weights=w) / np.average(p, weights=w)),
                     "O_E_excluding": float(np.average(y[keep], weights=w[keep]) / np.average(p[keep], weights=w[keep]))})
    return pd.DataFrame(rows)


def design(cohorts: dict) -> pd.DataFrame:
    rows = []
    for cyc, df in cohorts.items():
        samples = [("anthropometric cohort", "WT_MEC", np.ones(len(df), bool))]
        samples += [(ep, wc, df[ep].notna().to_numpy()) for ep, wc in ENDPOINTS]
        nb = ((df.BMI >= 18.5) & (df.BMI < 25)).to_numpy()
        samples += [("normal BMI & ep_IR", "WT_FAST", nb & df.ep_IR.notna().to_numpy()),
                    ("normal BMI & ep_MetS_NonWaist", "WT_FAST", nb & df.ep_MetS_NonWaist.notna().to_numpy())]
        for lab, wc, m in samples:
            s = df.loc[m]
            k = s.groupby(["SDMVSTRA", "SDMVPSU"]).size()
            rows.append({"cycle": cyc, "sample": lab, "weight": wc, "n": int(m.sum()),
                         "strata": int(s.SDMVSTRA.nunique()), "psus": int(len(k)),
                         "design_df": p3.design_df(s.SDMVSTRA.to_numpy(), s.SDMVPSU.to_numpy()),
                         "smallest_psu_n": int(k.min()), "t_0975": float(p3.stats.t.ppf(0.975, p3.design_df(
                             s.SDMVSTRA.to_numpy(), s.SDMVPSU.to_numpy())))})
    return pd.DataFrame(rows)


def bootstrap_checks(cohorts: dict) -> pd.DataFrame:
    out = []
    add = lambda cyc, k, v: out.append({"cycle": cyc, "check": k, "result": v})  # noqa: E731
    for cyc, df in cohorts.items():
        st, ps, w = df.SDMVSTRA.to_numpy(), df.SDMVPSU.to_numpy(), df.WT_MEC.to_numpy()
        key = pd.Series(list(zip(st, ps)))
        size = key.value_counts()
        whole, tot, tot0 = True, [], []
        for idx, mult in p3.rao_wu_replicates(st, ps, 300, 1):
            k = key.iloc[idx].value_counts()
            whole &= all(k[c] % size[c] == 0 for c in k.index)
            tot.append((w[idx] * mult).sum())
            tot0.append(w[idx].sum())
        add(cyc, "(a) every replicate is a union of whole PSUs, m_h = n_h - 1 draws per stratum", bool(whole))
        add(cyc, "(b) mean replicate total weight / full-sample total (B=300)", round(float(np.mean(tot) / w.sum()), 4))
        add(cyc, "(b) same without the n_h/m_h rescaling (pre-D11 behaviour)", round(float(np.mean(tot0) / w.sum()), 4))
        for lab, col, wc in [("mean BMI", "BMI", "WT_MEC"), ("prevalence non-waist MetS", "ep_MetS_NonWaist", "WT_FAST"),
                             ("prevalence hypertension", "ep_Hypertension", "WT_MEC")]:
            s = df[df[col].notna()]
            y, ww, a, b = s[col].to_numpy(float), s[wc].to_numpy(), s.SDMVSTRA.to_numpy(), s.SDMVPSU.to_numpy()
            _, se_t = p3.svy_mean_se(y, ww, a, b)
            g = pd.DataFrame({"a": a, "b": b, "wy": ww * y, "w": ww}).groupby(["a", "b"]).sum()
            strata = [(g.loc[h, "wy"].to_numpy(), g.loc[h, "w"].to_numpy()) for h in g.index.get_level_values(0).unique()]
            if all(len(t[0]) == 2 for t in strata):
                H = len(strata)
                WY, W = np.array([t[0] for t in strata]), np.array([t[1] for t in strata])
                combos = np.array(list(itertools.product([0, 1], repeat=H)))
                rep = WY[np.arange(H), combos].sum(1) / W[np.arange(H), combos].sum(1)
                how = f"exact enumeration of all {len(rep)} replicates"
            else:
                rng, rep = np.random.default_rng(5), []
                for _ in range(20000):
                    num = den = 0.0
                    for wy, wv in strata:
                        n = len(wy)
                        c = rng.integers(0, n, n - 1)
                        num += wy[c].sum() * n / (n - 1)
                        den += wv[c].sum() * n / (n - 1)
                    rep.append(num / den)
                rep, how = np.asarray(rep), "Monte Carlo, B=20000"
            add(cyc, f"(c) {lab}: Taylor SE vs Rao-Wu bootstrap SE ({how})",
                f"{se_t:.5f} vs {rep.std():.5f} (ratio {rep.std() / se_t:.3f})")
        s = df[df.ep_MetS_NonWaist.notna()].reset_index(drop=True)
        X = dmatrix("1 + cr(age, df=4, constraints='center') * female + BMI", s, return_type="dataframe").to_numpy()
        y, ww, a, b = s.ep_MetS_NonWaist.to_numpy(), s.WT_FAST.to_numpy(), s.SDMVSTRA.to_numpy(), s.SDMVPSU.to_numpy()
        fit, j = p3.svy_logit(y, X, ww, a, b), X.shape[1] - 1
        bb = [p3.svy_logit(y[i], X[i], ww[i] * m, a[i], b[i])["beta"][j] for i, m in p3.rao_wu_replicates(a, b, 500, 3)]
        add(cyc, "(d) logit coefficient of BMI for non-waist MetS: Taylor SE vs bootstrap SE (B=500)",
            f"{fit['se'][j]:.5f} vs {np.std(bb, ddof=1):.5f} (ratio {np.std(bb, ddof=1) / fit['se'][j]:.3f}); design df {fit['df']}")
        sc = s.BMI.to_numpy()
        r1 = p3.svy_auc_ci(y, sc, ww, a, b, B=500, seed=42)
        r2 = p3.svy_auc_ci(y, sc, ww, a, b, B=500, seed=42)
        add(cyc, "(e) same seed, two runs: identical 95% CI (design-based t interval since remediation R1)", bool(r1 == r2))
        lo, hi = zip(*[p3.svy_auc_ci(y, sc, ww, a, b, B=500, seed=1000 + k)[1:] for k in range(20)])
        add(cyc, "(e) AUC(BMI) for non-waist MetS: Monte Carlo SD of 95% CI limits (design-based t interval, R1) over 20 seeds (B=500)",
            f"AUC {r1[0]:.4f}; lower limit SD {np.std(lo, ddof=1):.4f} (range {min(lo):.4f}-{max(lo):.4f}); "
            f"upper limit SD {np.std(hi, ddof=1):.4f} (range {min(hi):.4f}-{max(hi):.4f})")
    return pd.DataFrame(out)


def main() -> None:
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "part6_outputs"
    out.mkdir(parents=True, exist_ok=True)
    raw = {c: p3.load_nhanes_cycle(c) for c in CYCLES}
    frozen = p3.fit_and_freeze_allometry(raw["2021_2023"])
    d21, d17 = (p3.apply_frozen_allometry(raw[c], frozen) for c in CYCLES)
    cal = p3.derive_and_calibrate_omri(d21)
    d21, d17 = p3.add_omri_score(d21, cal), p3.add_omri_score(d17, cal)
    cohorts = {"2021_2023": d21, "2017_2020": d17}
    xpt_decoding().to_csv(out / "xpt_decoding.csv", index=False)
    weight_files().to_csv(out / "weight_files.csv", index=False)
    eligibility(cohorts).to_csv(out / "eligibility.csv", index=False)
    pregnancy(cohorts).to_csv(out / "pregnancy.csv", index=False)
    pregnancy_sensitivity(d21, d17).to_csv(out / "pregnancy_sensitivity.csv", index=False)
    design(cohorts).to_csv(out / "design.csv", index=False)
    bootstrap_checks(cohorts).to_csv(out / "bootstrap_checks.csv", index=False)
    print("Part 6 data-quality outputs written to", out)


if __name__ == "__main__":
    main()
