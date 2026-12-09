"""Tests for the strict frozen-model temporal validation (phase3, audit Part 3).

Software tests on a randomly generated stand-in cohort (see test_nested_cv.py); no result is reported.
They prove that (1) no regression is ever fitted on validation-cohort rows, (2) the frozen models and
thresholds do not depend on validation-cohort outcomes, and (3) the Rao-Wu replicate weights are
rescaled correctly.
"""
from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_nested_cv import EP_COLS, HAVE_DEPS, _stand_in_cohort  # noqa: E402

if HAVE_DEPS:
    import numpy as np
    import pandas as pd
    from test_nested_cv import p3

VALIDATION_WEIGHT_TAG = 1e7  # every validation-cohort weight is >= this; derivation weights are < 1e6


@unittest.skipUnless(HAVE_DEPS, "analysis dependencies not installed")
class TestFrozenTemporalValidation(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self._out = p3.OUT_DIR
        p3.OUT_DIR = self.tmp
        raw21 = _stand_in_cohort(seed=1)
        raw17 = _stand_in_cohort(n_strata=12, seed=2)
        # one 3-PSU stratum, as in NHANES 2017-2020
        raw17.loc[raw17["SDMVSTRA"] == raw17["SDMVSTRA"].max(), "SDMVPSU"] = np.resize([1, 2, 3], int((raw17["SDMVSTRA"] == raw17["SDMVSTRA"].max()).sum()))
        for c in ("WT_MEC", "WT_PHLEB", "WT_FAST"):
            raw17[c] = np.where(raw17[c] > 0, raw17[c] + VALIDATION_WEIGHT_TAG, 0.0)
        frozen = p3.fit_and_freeze_allometry(raw21)
        self.df21 = p3.apply_frozen_allometry(raw21, frozen)
        cal = p3.derive_and_calibrate_omri(self.df21, write_audit=False)
        self.df21 = p3.add_omri_score(self.df21, cal)
        self.df17 = p3.add_omri_score(p3.apply_frozen_allometry(raw17, frozen), cal)

    def tearDown(self):
        p3.OUT_DIR = self._out

    def _run(self, df17):
        calls = []
        orig_logit, orig_wls = p3.svy_logit, p3.svy_wls

        def spy_logit(y, X, w, *a, **k):
            calls.append(float(np.max(w)))
            return orig_logit(y, X, w, *a, **k)

        def spy_wls(y, X, w, *a, **k):
            calls.append(float(np.max(w)))
            return orig_wls(y, X, w, *a, **k)

        p3.svy_logit, p3.svy_wls = spy_logit, spy_wls
        try:
            p3.run_stage3_frozen_temporal_validation(self.df21, df17, B=4)
        finally:
            p3.svy_logit, p3.svy_wls = orig_logit, orig_wls
        return calls, {f: pd.read_csv(self.tmp / f) for f in (
            "stage3_frozen_validation_model_coefficients.csv", "stage3_frozen_validation_metrics.csv")}

    def test_no_model_is_fitted_on_validation_rows(self):
        calls, _ = self._run(self.df17)
        self.assertTrue(calls, "expected derivation fits")
        self.assertLess(max(calls), VALIDATION_WEIGHT_TAG, "a regression was fitted on validation-cohort rows")

    def test_frozen_models_ignore_validation_outcomes(self):
        _, a = self._run(self.df17)
        flipped = self.df17.copy()
        for ep in EP_COLS:
            v = flipped[ep]
            flipped[ep] = np.where(v.notna(), 1.0 - v, np.nan)
        _, b = self._run(flipped)
        pd.testing.assert_frame_equal(a["stage3_frozen_validation_model_coefficients.csv"],
                                      b["stage3_frozen_validation_model_coefficients.csv"])
        # the validation AUC must respond to the flip (sanity: the outcomes are actually used for evaluation)
        m = lambda d: d.query("cohort.str.startswith('2017') and model == 'AgeSex+OMRI' and metric == 'auc'", engine="python")["estimate"].to_numpy()  # noqa: E731
        np.testing.assert_allclose(m(a["stage3_frozen_validation_metrics.csv"]) + m(b["stage3_frozen_validation_metrics.csv"]), 1.0, atol=1e-9)

    def test_recalibration_is_a_separate_proposal(self):
        """Part 4: the recalibration proposal is written separately; the frozen spec and calculators are untouched."""
        import hashlib
        root = Path(__file__).resolve().parents[1]
        files = [root / "omri_frozen_spec.json", root / "omri_calculator.py", root / "assets" / "omri.js"]
        before = [hashlib.sha256(f.read_bytes()).hexdigest() for f in files]
        proposal = p3.run_omri_clinical_calibration_audit(self.df21, self.df17, B=4, check_spec=False)
        self.assertEqual(before, [hashlib.sha256(f.read_bytes()).hexdigest() for f in files])
        self.assertTrue(proposal["status"].startswith("PROPOSAL ONLY"))
        self.assertTrue((self.tmp / "omri_clinical_recalibration_proposal.json").exists())
        for f in files[1:]:
            self.assertNotIn("recalibration_proposal", f.read_text())

    def test_rao_wu_rescaling(self):
        strata = np.array([1] * 4 + [2] * 6)
        psu = np.array([1, 1, 2, 2, 1, 1, 2, 2, 3, 3])
        for idx, mult in p3.rao_wu_replicates(strata, psu, B=50, seed=0):
            s1, s2 = strata[idx] == 1, strata[idx] == 2
            self.assertEqual(s1.sum(), 2)  # m_h = 1 PSU of 2 rows
            self.assertEqual(s2.sum(), 4)  # m_h = 2 PSUs of 2 rows
            np.testing.assert_allclose(mult[s1], 2.0)
            np.testing.assert_allclose(mult[s2], 1.5)


if __name__ == "__main__":
    unittest.main()
