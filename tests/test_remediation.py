"""Tests for remediations R1-R3 (confidence intervals, cholesterol-medication routing, laboratory assays).

Software tests on constructed inputs, plus data-dependent checks that are skipped when the NHANES files or the
pipeline outputs are absent. No result is reported from the constructed inputs.
"""
from __future__ import annotations

import hashlib
import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(ROOT / "audit"))
from test_nested_cv import HAVE_DEPS  # noqa: E402

if HAVE_DEPS:
    import numpy as np
    import pandas as pd
    from scipy import stats
    from test_nested_cv import p3
    import remediation_cholesterol_routing as rr
    import remediation_lab_assay as rl

P3_OUT = ROOT / "NHANES_2021_2023_phase3"
REM = ROOT / "audit" / "remediation_outputs"
XPT21 = ROOT / "NHANES_2021_2023_feasibility" / "xpt"
XPT17 = ROOT / "NHANES_2017_2020_ext" / "xpt"


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


class TestFrozenArtefactsUnchanged(unittest.TestCase):
    """The remediation must not touch the frozen equation, coefficients or calculators."""

    def test_hashes_equal_pre_remediation_record(self):
        rec = REM / "baseline" / "file_hashes_before_remediation.sha256"
        if not rec.exists():
            self.skipTest("baseline hash record not present")
        recorded = {}
        for line in rec.read_text().splitlines():
            if line.strip() and not line.startswith("#"):
                h, name = line.split(maxsplit=1)
                recorded[name.strip()] = h
        for name in ("omri_frozen_spec.json", "omri_calculator.py", "assets/omri.js", "omri_cv.py"):
            with self.subTest(file=name):
                self.assertEqual(_sha(ROOT / name), recorded[name])


@unittest.skipUnless(HAVE_DEPS, "analysis dependencies not installed")
class TestDesignTInterval(unittest.TestCase):
    def setUp(self):
        self.reps = np.random.default_rng(1).normal(0.70, 0.02, 500)

    def test_identity_scale_uses_t_with_design_df(self):
        for ddf in (15, 25):
            c = p3.design_t_ci(0.70, self.reps, ddf)
            tq = stats.t.ppf(0.975, ddf)
            sd = self.reps.std(ddof=1)
            self.assertAlmostEqual(c["ci_low"], 0.70 - tq * sd, places=12)
            self.assertAlmostEqual(c["ci_high"], 0.70 + tq * sd, places=12)
            self.assertEqual(c["design_df"], ddf)
            self.assertAlmostEqual(c["t_crit"], tq, places=12)

    def test_t_interval_wider_than_normal(self):
        c15, c25 = p3.design_t_ci(0.7, self.reps, 15), p3.design_t_ci(0.7, self.reps, 25)
        w = lambda c: c["ci_high"] - c["ci_low"]  # noqa: E731
        self.assertAlmostEqual(w(c15) / (2 * 1.959963985 * self.reps.std(ddof=1)), stats.t.ppf(0.975, 15) / 1.959963985, places=9)
        self.assertGreater(w(c15), w(c25))

    def test_percentile_limits_preserved_for_comparison(self):
        c = p3.design_t_ci(0.70, self.reps, 15)
        self.assertAlmostEqual(c["ci_pct_low"], np.percentile(self.reps, 2.5), places=12)
        self.assertAlmostEqual(c["ci_pct_high"], np.percentile(self.reps, 97.5), places=12)

    def test_log_scale_for_ratios(self):
        reps = np.exp(np.random.default_rng(2).normal(np.log(1.07), 0.02, 500))
        c = p3.design_t_ci(1.07, reps, 25, "log")
        tq, sd = stats.t.ppf(0.975, 25), np.log(reps).std(ddof=1)
        self.assertAlmostEqual(c["ci_low"], np.exp(np.log(1.07) - tq * sd), places=12)
        self.assertAlmostEqual(np.sqrt(c["ci_low"] * c["ci_high"]), 1.07, places=12)  # symmetric on the log scale

    def test_logit_scale_for_proportions_stays_in_unit_interval(self):
        reps = np.clip(np.random.default_rng(3).normal(0.03, 0.015, 500), 1e-4, None)
        c = p3.design_t_ci(0.03, reps, 15, "logit")
        self.assertGreater(c["ci_low"], 0.0)
        self.assertLess(c["ci_high"], 1.0)
        self.assertEqual(c["ci_scale"], "logit")

    def test_boundary_fallback_is_labelled_and_truncated(self):
        reps = np.r_[np.zeros(10), np.full(490, 0.02)]
        c = p3.design_t_ci(0.02, reps, 15, "logit")
        self.assertTrue(c["ci_scale"].startswith("identity (boundary fallback"))
        self.assertGreaterEqual(c["ci_low"], 0.0)

    def test_metric_scale_mapping(self):
        self.assertEqual(p3.metric_scale("O_E_ratio"), "log")
        for m in ("observed", "sensitivity", "specificity", "ppv", "npv", "mean_predicted"):
            self.assertEqual(p3.metric_scale(m), "logit")
        for m in ("auc", "calibration_intercept", "calibration_slope", "brier", "nri", "idi"):
            self.assertEqual(p3.metric_scale(m), "identity")

    def test_ci_and_t_p_value_agree(self):
        rng = np.random.default_rng(4)
        for est in (0.001, 0.004, 0.006, 0.02):
            reps = rng.normal(est, 0.003, 500)
            c = p3.design_t_ci(est, reps, 25)
            p = p3.boot_wald_p_t(est, reps, 25)
            self.assertEqual(c["ci_low"] > 0, p < 0.05)


@unittest.skipUnless(HAVE_DEPS, "analysis dependencies not installed")
class TestStrataPsuHandling(unittest.TestCase):
    def test_design_df_is_per_sample(self):
        st = np.repeat(np.arange(4), 6)
        ps = np.tile(np.repeat([1, 2, 3], 2), 4)
        self.assertEqual(p3.design_df(st, ps), 12 - 4)
        keep = ~((st == 0) & (ps == 3))  # a sample that loses one PSU loses one df
        self.assertEqual(p3.design_df(st[keep], ps[keep]), 11 - 4)

    def test_rao_wu_whole_psus_within_strata_and_rescaling(self):
        st = np.r_[np.repeat([1, 1, 2, 2, 2], 5)]
        ps = np.r_[np.repeat([1, 2, 1, 2, 3], 5)]
        for idx, mult in p3.rao_wu_replicates(st, ps, 50, seed=7):
            for s_, n_h in ((1, 2), (2, 3)):
                sel = st[idx] == s_
                self.assertEqual(sel.sum(), (n_h - 1) * 5)  # m_h = n_h - 1 whole PSUs of 5 rows
                np.testing.assert_allclose(mult[sel], n_h / (n_h - 1))
            # PSU identity is the (stratum, PSU) pair: PSU code 1 of stratum 1 and of stratum 2 never mix
            pairs = list(zip(st[idx].tolist(), ps[idx].tolist()))
            for k in range(0, len(pairs), 5):
                self.assertEqual(len(set(pairs[k:k + 5])), 1)


@unittest.skipUnless(HAVE_DEPS, "analysis dependencies not installed")
class TestMedicationRouting(unittest.TestCase):
    def test_status_2017_2020(self):
        d = pd.DataFrame({
            "BPQ080": [1, 1, 2, 2, 2, 9, 1],
            "BPQ060": [np.nan, np.nan, 1, 2, 9, 1, np.nan],
            "BPQ090D": [1, 2, 1, np.nan, np.nan, 9, 1],
            "BPQ100D": [1, np.nan, 2, np.nan, np.nan, np.nan, np.nan],
        })
        got = rr.med_status(d, "2017_2020").tolist()
        self.assertEqual(got, ["yes", "no (routed out)", "no (asked)", "no (routed out)", "unknown", "unknown", "unknown"])

    def test_status_2021_2023_never_converts_missing_to_no(self):
        d = pd.DataFrame({"BPQ101D": [1, 2, 7, 9, np.nan]})
        self.assertEqual(rr.med_status(d, "2021_2023").tolist(), ["yes", "no (asked)", "unknown", "unknown", "unknown"])

    def _rows(self):
        # one person per row; every one meets 1 non-lipid MetS trait (BP) and nothing else, waist below cut-off
        n = 4
        return pd.DataFrame({
            "female": [0] * n, "LBDHDD": [60.0] * n, "TRIG": [100.0] * n, "SBP": [140] * n, "DBP": [70] * n,
            "on_bp_meds": [0] * n, "LBXGLU": [90.0] * n, "on_dm_meds": [0] * n, "dx_dm": [0] * n, "BMXWAIST": [90.0] * n,
            "valid_dyslip": [True] * n, "valid_MetS_nowaist": [True] * n, "BPQ080": [1, 2, 1, 1]})

    def test_definitions(self):
        d = self._rows()
        med = pd.Series(["yes", "yes", "unknown", "no (asked)"])
        e = {k: rr.endpoints_for(d, med, k) for k in rr.DEFS}
        nw = "ep_MetS_NonWaist"
        np.testing.assert_array_equal(e["D1 original"][nw], [1, 1, 0, 0])  # unknown counted as "no"
        np.testing.assert_array_equal(np.isnan(e["D1s strict missing"][nw]), [False, False, True, False])
        np.testing.assert_array_equal(e["D2 harmonised (BPQ080=1 required)"][nw], [1, 0, 0, 0])
        np.testing.assert_array_equal(e["D3 laboratory only"][nw], [0, 0, 0, 0])
        np.testing.assert_array_equal(np.isnan(e["D4 untreated only"][nw]), [True, True, True, False])
        np.testing.assert_array_equal(e["D1 original"]["ep_Dyslipidemia"], [1, 1, 0, 0])

    def test_strict_missing_keeps_unknowns_whose_class_is_determined(self):
        d = self._rows().assign(TRIG=[200.0] * 4)  # TG >= 150: lipid trait present regardless of medication
        med = pd.Series(["unknown"] * 4)
        out = rr.endpoints_for(d, med, "D1s strict missing")["ep_Dyslipidemia"]
        np.testing.assert_array_equal(out, [1, 1, 1, 1])


@unittest.skipUnless(HAVE_DEPS, "analysis dependencies not installed")
class TestLabAssay(unittest.TestCase):
    def test_nchs_triglyceride_equations(self):
        self.assertEqual(rl.FORWARD["point"], (12.45, 1.022))
        self.assertEqual(rl.BACKWARD, (-12.19, 0.9785))
        self.assertAlmostEqual(float(rl.tg_forward(150.0)), 165.75, places=10)
        self.assertAlmostEqual(float(rl.tg_backward(150.0)), 134.585, places=10)
        self.assertLess(float(rl.tg_forward(150.0, "lower")), float(rl.tg_forward(150.0, "upper")))

    def test_lipid_endpoints_threshold_arithmetic(self):
        d = pd.DataFrame({
            "female": [0, 1, 0, 0], "LBDHDD": [39.0, 49.0, 45.0, 45.0], "TRIG": [100.0, 100.0, 150.0, 149.0],
            "on_lipid_meds": [0, 0, 0, 0], "SBP": [120] * 4, "DBP": [70] * 4, "on_bp_meds": [0] * 4,
            "LBXGLU": [90.0] * 4, "on_dm_meds": [0] * 4, "dx_dm": [0] * 4, "BMXWAIST": [80.0] * 4,
            "valid_dyslip": [True] * 4, "valid_MetS_nowaist": [True] * 4})
        e = rl.lipid_endpoints(d, d["TRIG"].to_numpy())
        np.testing.assert_array_equal(e["ep_Dyslipidemia"], [1, 1, 1, 0])  # HDL <40 M, <50 F; TG >= 150
        e2 = rl.lipid_endpoints(d, rl.tg_forward(d["TRIG"].to_numpy()))
        np.testing.assert_array_equal(e2["ep_Dyslipidemia"], [1, 1, 1, 1])  # 149 old-method -> 164.7 new-method

    @unittest.skipUnless((XPT21 / "TRIGLY_L.xpt").exists() and (XPT17 / "P_TRIGLY.xpt").exists(), "NHANES files absent")
    def test_cycle_specific_triglyceride_variables(self):
        import pyreadstat
        _, m21 = pyreadstat.read_xport(str(XPT21 / "TRIGLY_L.xpt"), metadataonly=True)
        _, m17 = pyreadstat.read_xport(str(XPT17 / "P_TRIGLY.xpt"), metadataonly=True)
        self.assertIn("LBXTLG", m21.column_names)
        self.assertNotIn("LBXTR", m21.column_names)
        self.assertIn("LBXTR", m17.column_names)
        self.assertNotIn("LBXTLG", m17.column_names)


@unittest.skipUnless(HAVE_DEPS, "analysis dependencies not installed")
class TestOutputsOnRealData(unittest.TestCase):
    """Data-dependent: run only after the pipeline and the remediation scripts."""

    def _need(self, *paths):
        for p in paths:
            if not p.exists():
                self.skipTest(f"missing {p.relative_to(ROOT)}")

    def test_no_temporal_refitting_of_omri_clinical(self):
        stage3 = P3_OUT / "stage3_frozen_omri_clinical_calibration.csv"
        rout = REM / "cholesterol_routing" / "sensitivity_omri_clinical_v1_1.csv"
        lab = REM / "lab_assay" / "sensitivity_omri_clinical_v1_1.csv"
        self._need(stage3, rout, lab)
        s = pd.read_csv(stage3).set_index(["cohort", "metric"])["estimate"]
        oe_pipeline = s[("2017_2020_External (frozen model)", "O_E_ratio")]
        r = pd.read_csv(rout)
        oe_routing = r[(r.definition == "D1 original") & (r.cycle == "2017_2020") & (r.metric == "O_E_ratio")]["estimate"].item()
        l_ = pd.read_csv(lab)
        oe_lab = l_[(l_.scenario == "T0 as measured") & (l_.cycle == "2017_2020") & (l_.metric == "O_E_ratio")]["estimate"].item()
        # a model refitted on 2017-2020 would have O/E exactly 1; the frozen model does not
        self.assertAlmostEqual(oe_routing, oe_pipeline, places=10)
        self.assertAlmostEqual(oe_lab, oe_pipeline, places=10)
        self.assertGreater(abs(oe_pipeline - 1.0), 0.01)

    def test_ci_remediation_changed_only_intervals(self):
        chk = REM / "ci" / "ci_identity_checks.csv"
        self._need(chk)
        c = pd.read_csv(chk)
        self.assertEqual(float(c["max_abs_point_estimate_change"].max()), 0.0)
        self.assertLessEqual(float(c["max_abs_original_vs_recomputed_percentile"].max()), 1e-12)  # float rounding only

    def test_pipeline_outputs_carry_design_df(self):
        f = P3_OUT / "stage3_frozen_validation_metrics.csv"
        self._need(f)
        d = pd.read_csv(f)
        got = d.groupby(d["cohort"].str[:9])["design_df"].unique().to_dict()
        self.assertEqual([int(x) for x in got["2021_2023"]], [15])
        self.assertEqual([int(x) for x in got["2017_2020"]], [25])


@unittest.skipUnless(HAVE_DEPS, "analysis dependencies not installed")
class TestPrimaryPValuesAreDesignT(unittest.TestCase):
    """The design-df t p values are the primary inference; the pre-audit N(0,1) values exist only as
    explicitly labelled supplementary diagnostics and never feed a Holm family, a table or the manuscript."""

    OBSOLETE = {"nri_p", "idi_p", "nri_p_holm_14", "idi_p_holm_14", "p_value_wald", "p_value_holm_14"}

    def _synthetic(self, seed=3):
        rng = np.random.default_rng(seed)
        strata = np.repeat(np.arange(15), 60)
        psu = np.tile(np.repeat([1, 2], 30), 15)
        x = rng.normal(size=strata.size)
        y = (rng.random(strata.size) < 1 / (1 + np.exp(-x))).astype(float)
        p_old = 1 / (1 + np.exp(-0.5 * x))
        p_new = 1 / (1 + np.exp(-(x + 0.2 * rng.normal(size=x.size))))
        w = rng.uniform(0.5, 2.0, size=x.size)
        return y, p_old, p_new, w, strata, psu

    def test_svy_nri_idi_primary_p_is_t_with_design_df(self):
        y, po, pn, w, st, ps = self._synthetic()
        r = p3.svy_nri_idi(y, po, pn, w, st, ps, B=200, seed=5)
        self.assertFalse(self.OBSOLETE & set(r), "ambiguous p-value keys must not be returned")
        self.assertEqual(r["design_df"], 15)
        # recompute the primary p from the same replicates
        b_nri = []
        for idx, mult in p3.rao_wu_replicates(st, ps, 200, 5):
            if (y[idx] == 1).sum() == 0 or (y[idx] == 0).sum() == 0:
                continue
            ev, ne = y[idx] == 1, y[idx] == 0
            d = pn[idx] - po[idx]
            ww = w[idx] * mult
            b_nri.append(np.average((d[ev] > 0).astype(float) - (d[ev] < 0), weights=ww[ev])
                         + np.average((d[ne] < 0).astype(float) - (d[ne] > 0), weights=ww[ne]))
        se = np.std(b_nri, ddof=1)
        self.assertAlmostEqual(r["nri_p_t_df"], 2 * stats.t.sf(abs(r["nri"] / se), 15), places=12)
        self.assertIn("t(design df)", r["p_method"])
        # CI and primary p agree about the null value 0
        for k in ("nri", "idi"):
            excl = r[f"{k}_ci_low"] > 0 or r[f"{k}_ci_high"] < 0
            self.assertEqual(excl, r[f"{k}_p_t_df"] < 0.05, k)
        # the normal-reference value is present only under its supplementary name, and is smaller
        self.assertIn("nri_p_normal_ref_supplementary", r)
        self.assertLessEqual(r["nri_p_normal_ref_supplementary"], r["nri_p_t_df"] + 1e-12)

    def test_source_normal_reference_only_in_supplementary_columns(self):
        src = (ROOT / "phase3_clinical_and_composite.py").read_text()
        for line in src.splitlines():
            if "stats.norm.sf" in line:
                self.assertRegex(line, r"normal_ref_supplementary", f"N(0,1) p value outside a supplementary column: {line.strip()}")
        for m in re.finditer(r'(\w+)\["([^"]+)"\]\s*=\s*holm_adjust\((?:\w+)(?:\.loc\[[^\]]*\])?\[?"?([^"\])]+)', src):
            target, source_col = m.group(2), m.group(3)
            if "supplementary" in target:
                self.assertIn("normal_ref", source_col)
            else:
                self.assertIn("t_df", source_col, f"primary Holm family {target} built from {source_col}")
        for name in self.OBSOLETE:
            self.assertNotRegex(src, rf'"{name}"\s*:', f"obsolete column {name} still written")

    def test_outputs_have_primary_t_holm_and_no_obsolete_columns(self):
        files = {"stage3_frozen_validation_nri_idi.csv": [("nri_p_t_df", "nri_p_t_df_holm_14"), ("idi_p_t_df", "idi_p_t_df_holm_14")],
                 "stage3_external_transported_auc_differences.csv": [("p_value_t_df", "p_value_t_df_holm_14")],
                 "nested_cv_auc_differences.csv": [("p_value_t_df", "p_value_t_df_holm_14")],
                 "stage1_nri_idi_vs_bmi_whtr.csv": [("nri_p_t_df", "nri_p_t_df_holm"), ("idi_p_t_df", "idi_p_t_df_holm")]}
        for fname, pairs in files.items():
            f = P3_OUT / fname
            if not f.exists():
                self.skipTest(f"missing {f.relative_to(ROOT)}")
            d = pd.read_csv(f)
            self.assertFalse(self.OBSOLETE & set(d.columns), f"{fname}: obsolete columns {self.OBSOLETE & set(d.columns)}")
            for c in d.select_dtypes("number").columns:  # numeric p columns; p_method is a text label
                if re.search(r"(^p_|_p_|_p$)", c):
                    self.assertTrue("t_df" in c or c.endswith("supplementary"), f"{fname}: unlabelled p column {c}")
            groups = [d] if "cohort" not in d.columns else [g for _, g in d.groupby("cohort")]
            for g in groups:
                for raw, adj in pairs:
                    np.testing.assert_allclose(g[adj].to_numpy(), p3.holm_adjust(g[raw].to_numpy()), rtol=0, atol=1e-15)
        lab = pd.read_csv(P3_OUT / "stage3_external_validation_auc.csv")
        nri_labels = lab.loc[lab["eval_type"].str.startswith("NRI_IDI"), "model"]
        self.assertTrue(len(nri_labels) and nri_labels.str.contains(r"p_t25=").all())

    def test_manuscript_table9_quotes_primary_holm_values(self):
        f = P3_OUT / "stage3_frozen_validation_nri_idi.csv"
        if not f.exists():
            self.skipTest("missing stage3_frozen_validation_nri_idi.csv")
        d = pd.read_csv(f)
        d = d[d.cohort.str.startswith("2017_2020")].set_index(["endpoint", "comparison"])
        ms = (ROOT / "MANUSCRIPT_METHODS_AND_RESULTS.md").read_text()
        # (endpoint row in Table 9, comparison, statistic, value quoted in the manuscript)
        quoted = [("HOMA-IR >= 2.5", "WHtR", "nri", "0.33"), ("Dysglycemia (HbA1c>=5.7% or DM)", "WHtR", "nri", "0.021"),
                  ("Diabetes (HbA1c>=6.5% or DM)", "WHtR", "idi", "0.048"), ("Hypertension", "BMI", "nri", "0.066"),
                  ("Hypertension", "BMI", "idi", "0.11"), ("Hypertension", "WHtR", "nri", "0.20")]
        for ep, ref, stat, txt in quoted:
            row = d.loc[(ep, f"AgeSex+OMRI vs AgeSex+{ref}")]
            dec = len(txt.split(".")[1])
            self.assertEqual(f"{row[f'{stat}_p_t_df_holm_14']:.{dec}f}", txt, (ep, ref, stat))
            self.assertNotEqual(f"{row[f'{stat}_p_normal_ref_holm_14_supplementary']:.{dec}f}", txt, (ep, ref, stat))
            self.assertIn(f"p {txt}", ms)
