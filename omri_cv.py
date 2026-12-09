"""Survey-design-aware, PSU-grouped K-fold cross-validation for NHANES-style data.

Standard library only, so the guarantees below can be tested without numpy or NHANES data.

Guarantees of make_psu_grouped_folds()
--------------------------------------
1. PSU-grouped: every row of a primary sampling unit (stratum, PSU) gets the same fold, so no
   PSU is ever in both the training and the test partition.
2. Stratum-aware: within a stratum, PSUs go to *different* folds whenever the stratum has
   no more PSUs than there are folds. A stratum with >= 2 PSUs therefore always keeps at
   least one PSU in every training set.
3. Balanced: PSUs are spread so fold sizes (in PSUs) differ by at most one.
4. Deterministic for a given seed.

Compromise imposed by the design (NHANES 2021-2023: 15 strata x 2 PSUs = 30 PSUs)
---------------------------------------------------------------------------------
With 2 PSUs per stratum, each 5-fold test set holds one PSU from 6 different strata, and the
corresponding training set keeps only ONE PSU for those 6 strata. That stratum is then
under-represented in the training weights. training_weight_factors() restores each stratum's
population share by multiplying the remaining PSUs' weights by n_h / n_h,train (2 here), the same
rescaling used by the Rao-Wu bootstrap and jackknife replicate weights. Single-PSU strata in a
training set also contribute nothing to Taylor-linearized variance; this affects only standard
errors of training-fold fits, never the out-of-fold predictions being evaluated.
"""
from __future__ import annotations

import random
from collections import defaultdict
from typing import Hashable, Sequence


def _units(strata: Sequence[Hashable], psu: Sequence[Hashable]) -> dict:
    if len(strata) != len(psu):
        raise ValueError("strata and psu must have the same length")
    by_stratum: dict = defaultdict(set)
    for s, p in zip(strata, psu):
        by_stratum[s].add(p)
    return by_stratum


def make_psu_grouped_folds(strata: Sequence[Hashable], psu: Sequence[Hashable], k: int = 5, seed: int = 2026) -> list[int]:
    """Return a fold id (0..k-1) for every row; see module docstring for guarantees."""
    if k < 2:
        raise ValueError("k must be >= 2")
    by_stratum = _units(strata, psu)
    n_units = sum(len(v) for v in by_stratum.values())
    if n_units < k:
        raise ValueError(f"Only {n_units} PSUs for {k} folds")
    rng = random.Random(seed)
    strata_order = sorted(by_stratum, key=str)
    rng.shuffle(strata_order)
    load = [0] * k
    unit_fold: dict = {}
    for s in strata_order:
        psus = sorted(by_stratum[s], key=str)
        rng.shuffle(psus)
        used: set[int] = set()
        for p in psus:
            # least-loaded fold not yet used by this stratum (all folds reusable once exhausted)
            candidates = [f for f in range(k) if f not in used] or list(range(k))
            low = min(load[f] for f in candidates)
            f = rng.choice([c for c in candidates if load[c] == low])
            unit_fold[(s, p)] = f
            load[f] += 1
            used.add(f)
            if len(used) == k:
                used = set()
    return [unit_fold[(s, p)] for s, p in zip(strata, psu)]


def check_psu_grouping(strata: Sequence[Hashable], psu: Sequence[Hashable], folds: Sequence[int]) -> dict:
    """Raise if any PSU is split across folds; return a per-fold summary."""
    unit_folds: dict = defaultdict(set)
    for s, p, f in zip(strata, psu, folds):
        unit_folds[(s, p)].add(f)
    split = [u for u, fs in unit_folds.items() if len(fs) > 1]
    if split:
        raise AssertionError(f"{len(split)} PSU(s) appear in more than one fold, e.g. {split[0]}")
    summary = {}
    for f in sorted(set(folds)):
        test_units = {u for u, fs in unit_folds.items() if f in fs}
        train_units = set(unit_folds) - test_units
        strata_all = {u[0] for u in unit_folds}
        strata_train = {u[0] for u in train_units}
        summary[f] = {
            "test_psus": len(test_units),
            "train_psus": len(train_units),
            "shared_psus": len(test_units & train_units),
            "strata_absent_from_training": sorted(strata_all - strata_train, key=str),
        }
    return summary


def training_weight_factors(strata: Sequence[Hashable], psu: Sequence[Hashable], folds: Sequence[int], test_fold: int) -> list[float]:
    """Weight multipliers for the training rows of `test_fold` (0.0 for its test rows).

    Factor = (PSUs in the stratum) / (PSUs of that stratum left in training).
    """
    total = {s: len(v) for s, v in _units(strata, psu).items()}
    train: dict = defaultdict(set)
    for s, p, f in zip(strata, psu, folds):
        if f != test_fold:
            train[s].add(p)
    out = []
    for s, f in zip(strata, folds):
        if f == test_fold:
            out.append(0.0)
        elif len(train[s]) == 0:
            raise AssertionError(f"Stratum {s} has no PSU in the training set of fold {test_fold}")
        else:
            out.append(total[s] / len(train[s]))
    return out
