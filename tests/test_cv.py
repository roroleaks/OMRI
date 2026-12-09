"""Tests for omri_cv: PSU-grouped, stratum-aware cross-validation (standard library only).

The designs below are synthetic *survey designs* (stratum/PSU labels and row counts only) used
to test fold-assignment software. They carry no outcomes and produce no validation results.
"""
from __future__ import annotations

import random
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from omri_cv import check_psu_grouping, make_psu_grouped_folds, training_weight_factors  # noqa: E402


def _design(psus_per_stratum, rows_per_psu=(20, 80), seed=0):
    """Rows labelled (stratum, psu), shuffled so rows of a PSU are not contiguous."""
    rng = random.Random(seed)
    rows = []
    for s, m in enumerate(psus_per_stratum, start=173):
        for p in range(1, m + 1):
            rows += [(s, p)] * rng.randint(*rows_per_psu)
    rng.shuffle(rows)
    return [r[0] for r in rows], [r[1] for r in rows]


DESIGNS = {
    "NHANES 2021-2023 (15 x 2)": [2] * 15,
    "NHANES 2017-2020 (24 strata, 2-3 PSUs)": [2] * 18 + [3] * 6,
    "more PSUs than folds in a stratum": [2] * 10 + [7, 6],
}


class TestPsuGroupedFolds(unittest.TestCase):
    def test_no_psu_in_both_train_and_test(self):
        for name, design in DESIGNS.items():
            strata, psu = _design(design)
            for seed in range(25):
                folds = make_psu_grouped_folds(strata, psu, k=5, seed=seed)
                summary = check_psu_grouping(strata, psu, folds)  # raises on any split PSU
                for f, s in summary.items():
                    self.assertEqual(s["shared_psus"], 0, f"{name} seed {seed} fold {f}")
                # explicit row-level proof, independent of check_psu_grouping
                for f in range(5):
                    test_units = {(a, b) for a, b, g in zip(strata, psu, folds) if g == f}
                    train_units = {(a, b) for a, b, g in zip(strata, psu, folds) if g != f}
                    self.assertFalse(test_units & train_units, f"{name} seed {seed} fold {f}")

    def test_every_stratum_keeps_a_training_psu(self):
        for name, design in DESIGNS.items():
            strata, psu = _design(design)
            for seed in range(25):
                summary = check_psu_grouping(strata, psu, make_psu_grouped_folds(strata, psu, 5, seed))
                for f, s in summary.items():
                    self.assertEqual(s["strata_absent_from_training"], [], f"{name} seed {seed} fold {f}")

    def test_psus_of_a_stratum_go_to_distinct_folds(self):
        strata, psu = _design([2] * 15)
        folds = make_psu_grouped_folds(strata, psu, 5, seed=2026)
        per_stratum = {}
        for s, p, f in zip(strata, psu, folds):
            per_stratum.setdefault(s, {})[p] = f
        for s, m in per_stratum.items():
            self.assertEqual(len(set(m.values())), len(m), f"stratum {s}")

    def test_balanced_in_psus(self):
        for design in DESIGNS.values():
            strata, psu = _design(design)
            counts = [s["test_psus"] for s in check_psu_grouping(strata, psu, make_psu_grouped_folds(strata, psu, 5, 1)).values()]
            self.assertLessEqual(max(counts) - min(counts), 1, counts)

    def test_nhanes_2021_layout(self):
        strata, psu = _design([2] * 15)
        summary = check_psu_grouping(strata, psu, make_psu_grouped_folds(strata, psu, 5, 2026))
        self.assertEqual([s["test_psus"] for s in summary.values()], [6] * 5)
        self.assertEqual([s["train_psus"] for s in summary.values()], [24] * 5)

    def test_deterministic_and_seed_sensitive(self):
        strata, psu = _design([2] * 15)
        self.assertEqual(make_psu_grouped_folds(strata, psu, 5, 7), make_psu_grouped_folds(strata, psu, 5, 7))
        self.assertNotEqual(make_psu_grouped_folds(strata, psu, 5, 7), make_psu_grouped_folds(strata, psu, 5, 8))

    def test_check_detects_row_level_split(self):
        """The pre-audit Stage 1 split rows of every PSU across folds; that must be rejected."""
        strata, psu = _design([2] * 15)
        row_level = [i % 5 for i in range(len(strata))]
        with self.assertRaises(AssertionError):
            check_psu_grouping(strata, psu, row_level)

    def test_training_weight_factors(self):
        strata, psu = _design([2] * 12 + [3] * 3)
        folds = make_psu_grouped_folds(strata, psu, 5, 3)
        for f in range(5):
            fac = training_weight_factors(strata, psu, folds, f)
            for s, g, x in zip(strata, folds, fac):
                if g == f:
                    self.assertEqual(x, 0.0)
                else:
                    self.assertIn(x, (1.0, 1.5, 2.0, 3.0))
            # each stratum's summed PSU-share is restored: sum over training PSUs of factor == n_h
            shares = {}
            for s, p, g, x in zip(strata, psu, folds, fac):
                if g != f:
                    shares.setdefault(s, {})[p] = x
            for s, d in shares.items():
                n_h = len({p for ss, p in zip(strata, psu) if ss == s})
                self.assertAlmostEqual(sum(d.values()), n_h)

    def test_rejects_degenerate_inputs(self):
        with self.assertRaises(ValueError):
            make_psu_grouped_folds([1, 1], [1, 2], k=5)
        with self.assertRaises(ValueError):
            make_psu_grouped_folds([1, 2], [1], k=5)


if __name__ == "__main__":
    unittest.main()
