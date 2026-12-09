"""Leakage tests for the fully nested, PSU-grouped OMRI cross-validation (phase3, audit Part 2.2).

These are *software* tests. The cohort below is a randomly generated stand-in with the column
layout the pipeline expects; it exists only to check that held-out rows cannot influence any
quantity estimated in a training fold. It produces no validation result and none is reported.

Requires numpy, pandas, scipy, patsy and pyreadstat (requirements-analysis.txt); skipped otherwise.
"""
from __future__ import annotations

import os
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

try:
    import numpy as np
    import pandas as pd
    _cwd = os.getcwd()
    _tmp = tempfile.mkdtemp()
    os.chdir(_tmp)  # phase3 creates its output folder on import
    try:
        import phase3_clinical_and_composite as p3
    finally:
        os.chdir(_cwd)
    HAVE_DEPS = True
except ImportError:  # pragma: no cover
    HAVE_DEPS = False

EP_COLS = ["ep_IR", "ep_MetS_NonWaist", "ep_MetS_Full", "ep_Dysglycemia", "ep_Diabetes", "ep_Dyslipidemia", "ep_Hypertension"]


def _stand_in_cohort(n_strata=15, psu_per_stratum=2, rows_per_psu=60, seed=0) -> "pd.DataFrame":
    rng = np.random.default_rng(seed)
    n = n_strata * psu_per_stratum * rows_per_psu
    strata = np.repeat(np.arange(173, 173 + n_strata), psu_per_stratum * rows_per_psu)
    psu = np.tile(np.repeat(np.arange(1, psu_per_stratum + 1), rows_per_psu), n_strata)
    age = np.concatenate([np.arange(18, 81), rng.integers(18, 81, n - 63)]).astype(float)
    rng.shuffle(age)
    female = rng.integers(0, 2, n)
    ln_H = np.log(rng.normal(170 - 12 * female, 8))
    ln_W = 2 * ln_H + np.log(rng.normal(27, 5, n).clip(15)) + 0.002 * age
    ln_WC = 0.6 * ln_W + 0.3 * ln_H + rng.normal(0, 0.06, n) + 1.1
    ln_HC = 0.5 * ln_W + 0.4 * ln_H + rng.normal(0, 0.05, n) + 1.0
    H, W, WC, HC = (np.exp(v) for v in (ln_H, ln_W, ln_WC, ln_HC))
    lin = 0.03 * (age - 50) + 8 * (ln_WC - ln_WC.mean()) + rng.normal(0, 1, n)
    d = pd.DataFrame({
        "SDMVSTRA": strata, "SDMVPSU": psu, "age": age, "female": female,
        "ln_H": ln_H, "ln_W": ln_W, "ln_WC": ln_WC, "ln_HC": ln_HC,
        "BMI": W / H ** 2, "WHtR": WC / H, "WHR": WC / HC, "ABSI": WC / (W / H ** 2) ** (2 / 3) / H ** 0.5, "HI": HC,
        "WT_MEC": rng.uniform(1e3, 5e4, n),
        "ln_HOMA": lin + rng.normal(0, 1, n), "ln_HbA1c": 0.1 * lin + rng.normal(1.7, 0.1, n),
        "ln_TG": 0.3 * lin + rng.normal(4.6, 0.4, n), "HDL_valid": 50 - 4 * lin + rng.normal(0, 8, n),
        "SBP": 120 + 5 * lin + rng.normal(0, 12, n),
    })
    d["WT_PHLEB"] = d["WT_MEC"] * rng.uniform(0.9, 1.1, n)
    d["WT_FAST"] = np.where(rng.random(n) < 0.5, d["WT_MEC"] * 2.1, 0.0)
    fast = d["WT_FAST"] > 0
    for c in ("valid_HOMA", "valid_TG"):
        d[c] = fast
    d["valid_HbA1c"] = d["valid_HDL"] = True
    d["valid_BP"] = rng.random(n) < 0.95
    for i, ep in enumerate(EP_COLS):
        y = (lin + rng.normal(0, 1, n) > 0.3 * i).astype(float)
        mask = fast if ep in ("ep_IR", "ep_MetS_NonWaist", "ep_MetS_Full", "ep_Dyslipidemia") else (
            d["valid_BP"] if ep == "ep_Hypertension" else np.ones(n, bool))
        d[ep] = np.where(mask, y, np.nan)
    return d


@unittest.skipUnless(HAVE_DEPS, "analysis dependencies not installed")
class TestNestedCVNoLeakage(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.raw = _stand_in_cohort()
        cls.df, cls.oof, cls.params = p3.nested_oof_predictions(cls.raw, seed=2026)

    def test_folds_are_psu_grouped(self):
        n_folds = self.df.groupby(["SDMVSTRA", "SDMVPSU"])["_cv_fold"].nunique()
        self.assertTrue((n_folds == 1).all())

    def _perturbed(self, fold):
        """Scramble everything a test fold could leak: outcomes and biomarkers of held-out rows."""
        rng = np.random.default_rng(99)
        raw = self.raw.copy()
        te = (self.df["_cv_fold"] == fold).to_numpy()
        for ep in EP_COLS:
            v = raw.loc[te, ep]
            raw.loc[te, ep] = np.where(v.notna(), 1.0 - v, np.nan)
        for c in ("ln_HOMA", "ln_HbA1c", "ln_TG", "HDL_valid", "SBP"):
            raw.loc[te, c] = rng.permutation(raw.loc[te, c].to_numpy()) * 3.0
        return raw, te

    def test_test_fold_outcomes_do_not_change_its_predictions(self):
        for fold in (0, 3):
            raw, te = self._perturbed(fold)
            _, oof2, params2 = p3.nested_oof_predictions(raw, seed=2026)
            pred_cols = [c for c in self.oof.columns if c != "_cv_fold"]
            np.testing.assert_allclose(oof2.loc[te, pred_cols].to_numpy(float), self.oof.loc[te, pred_cols].to_numpy(float),
                                       rtol=0, atol=1e-12, err_msg=f"fold {fold} predictions depend on its own outcomes")
            p_old = pd.DataFrame(self.params).set_index("fold").loc[fold]
            p_new = pd.DataFrame(params2).set_index("fold").loc[fold]
            pd.testing.assert_series_equal(p_old, p_new, check_exact=False, rtol=1e-12)
            # sanity: the perturbation does reach the other folds' training sets
            other = (fold + 1) % 5
            self.assertFalse(np.allclose(pd.DataFrame(params2).set_index("fold").loc[other, "w_eps_W"],
                                         pd.DataFrame(self.params).set_index("fold").loc[other, "w_eps_W"], rtol=0, atol=1e-12))

    def test_training_fold_parameters_differ_from_full_sample(self):
        """Each fold re-estimates the weights; they must not be copies of the full-sample vector."""
        frozen = p3.fit_and_freeze_allometry(self.raw)
        cal = p3.derive_and_calibrate_omri(p3.apply_frozen_allometry(self.raw, frozen), write_audit=False)
        fold_w = pd.DataFrame(self.params)[["w_eps_W", "w_eps_WC_W", "w_eps_HC_W"]].to_numpy()
        self.assertTrue(all(np.abs(row - cal["weights_unit"]).max() > 1e-8 for row in fold_w))

    def test_every_row_predicted_once(self):
        self.assertFalse(self.oof["OMRI_0_100"].isna().any())
        for ep in EP_COLS:
            m = self.raw[ep].notna()
            self.assertFalse(self.oof.loc[m, f"p__{ep}__OMRI"].isna().any())


if __name__ == "__main__":
    unittest.main()
