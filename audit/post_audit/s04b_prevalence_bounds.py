"""S-04 supplement: how much could the anthropometric exclusions shift endpoint prevalence?

For the five endpoints that do not use anthropometry, compares the weighted prevalence among
included adults with (a) the prevalence among all eligible adults with endpoint data
(included + excluded) and (b) worst-case bounds that assign 0 % or 100 % to excluded adults
whose endpoint itself is missing. Survey design (weights, strata, PSUs, design df) as in the
pipeline. Nothing is imputed; OMRI scores are not computed for excluded adults.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import s04_missingness as s04  # noqa: E402
from common import svy_prop_ci  # noqa: E402

OUT = s04.OUT


def main() -> int:
    rows = []
    for cyc in ("2021_2023", "2017_2020"):
        d = s04.load_all_eligible(cyc)
        s04.check_reproduces_pipeline(d, cyc)
        st, ps = d["SDMVSTRA"].to_numpy(), d["SDMVPSU"].to_numpy()
        for ep, label, wcol in s04.ENDPOINTS:
            if ep not in s04.NO_ANTHRO_ENDPOINTS:
                continue
            w_all = d[wcol].fillna(0).to_numpy()
            inc, y = d["included"].to_numpy(), d[ep].to_numpy(float)
            has = ~np.isnan(y) & (w_all > 0)

            def est(mask, yy, name):
                w = np.where(mask, w_all, 0.0)
                p, lo, hi, ddf = svy_prop_ci(np.nan_to_num(yy), w, st, ps)
                rows.append({"cycle": cyc, "endpoint": label, "weight": wcol, "population": name,
                             "n": int(mask.sum()), "weighted_prevalence_pct": 100 * p,
                             "ci_low": 100 * lo, "ci_high": 100 * hi, "design_df": ddf})

            est(inc & has, y, "included adults (analysis cohort)")
            est(has, y, "all eligible adults with endpoint data (included + excluded)")
            miss_exc = ~inc & ~has & (w_all > 0)
            est(has | miss_exc, np.where(miss_exc, 0.0, y), "bound: excluded with missing endpoint all = 0")
            est(has | miss_exc, np.where(miss_exc, 1.0, y), "bound: excluded with missing endpoint all = 1")
    out = pd.DataFrame(rows)
    out.to_csv(OUT / "prevalence_bounds.csv", index=False)
    print(out.round(2).to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
