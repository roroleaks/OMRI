"""Tests for survey-design handling (audit Part 6).

Software tests only; no result is reported. They check that SAS-zero decoding artefacts are refused,
that the design degrees of freedom are PSUs minus strata, that bootstrap Wald p-values are referred to
t(design df), and that the Rao-Wu bootstrap reproduces the Taylor variance of a weighted total exactly
when every stratum has two PSUs.
"""
from __future__ import annotations

import itertools
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_nested_cv import HAVE_DEPS  # noqa: E402

if HAVE_DEPS:
    import numpy as np
    import pandas as pd
    import pyreadstat
    from scipy import stats
    from test_nested_cv import p3


@unittest.skipUnless(HAVE_DEPS, "analysis dependencies not installed")
class TestSurveyDesign(unittest.TestCase):
    def test_design_df(self):
        st = np.repeat(np.arange(15), 20)
        ps = np.tile(np.repeat([1, 2], 10), 15)
        self.assertEqual(p3.design_df(st, ps), 15)
        # PSU codes repeat across strata: pairs, not PSU codes alone, must be counted
        st2 = np.concatenate([st, np.full(9, 99)])
        ps2 = np.concatenate([ps, [1, 1, 1, 2, 2, 2, 3, 3, 3]])
        self.assertEqual(p3.design_df(st2, ps2), 15 + 2)

    def test_boot_wald_p_uses_t_design_df(self):
        boot = np.random.default_rng(0).normal(0, 0.01, 500)
        se = boot.std(ddof=1)
        p = p3.boot_wald_p_t(0.025, boot, 15)
        self.assertAlmostEqual(p, 2 * stats.t.sf(0.025 / se, 15), places=12)
        self.assertGreater(p, 2 * stats.norm.sf(0.025 / se))  # t reference is more conservative

    def test_read_xpt_refuses_sas_zero_artefacts(self):
        tmp = Path(tempfile.mkdtemp())
        good = pd.DataFrame({"SEQN": [1.0, 2.0, 3.0], "WTSAF2YR": [0.0, 1500.5, 2200.0]})
        pyreadstat.write_xport(good, str(tmp / "good.xpt"))
        back = p3._read_xpt(tmp / "good.xpt")
        self.assertEqual(int((back["WTSAF2YR"] == 0).sum()), 1)  # exact zero survives the round trip
        bad = good.assign(WTSAF2YR=[5.397605346934028e-79, 1500.5, 2200.0])
        pyreadstat.write_xport(bad, str(tmp / "bad.xpt"))
        with self.assertRaises(RuntimeError):
            p3._read_xpt(tmp / "bad.xpt")
        dup = good.assign(SEQN=[1.0, 1.0, 3.0])
        pyreadstat.write_xport(dup, str(tmp / "dup.xpt"))
        with self.assertRaises(ValueError):
            p3._read_xpt(tmp / "dup.xpt")

    def test_rao_wu_matches_taylor_for_a_total_with_two_psus(self):
        rng = np.random.default_rng(3)
        H = 8
        st = np.repeat(np.arange(H), 30)
        ps = np.tile(np.repeat([1, 2], 15), H)
        w = rng.uniform(1, 5, len(st))
        y = rng.normal(size=len(st)) + st * 0.1 + ps * 0.3
        # Taylor variance of the weighted total: sum_h n_h/(n_h-1) sum_i (z_hi - zbar_h)^2 with n_h = 2
        z = pd.DataFrame({"h": st, "p": ps, "z": w * y}).groupby(["h", "p"]).z.sum().unstack().to_numpy()
        v_taylor = float((2.0 * ((z - z.mean(1, keepdims=True)) ** 2).sum(1)).sum())
        # exact Rao-Wu bootstrap variance: all 2^H equally likely replicates, each chosen PSU weighted x2
        reps = np.array([sum(2 * z[h, c[h]] for h in range(H)) for c in itertools.product([0, 1], repeat=H)])
        self.assertAlmostEqual(reps.var() / v_taylor, 1.0, places=10)
        # and the generator reproduces that construction: whole PSUs, multiplier 2
        for idx, mult in p3.rao_wu_replicates(st, ps, 20, 1):
            self.assertTrue(np.all(mult == 2.0))
            self.assertEqual(len(idx), len(st) // 2)


if __name__ == "__main__":
    unittest.main()
