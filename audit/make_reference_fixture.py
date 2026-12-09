#!/usr/bin/env python3
"""Build tests/fixtures/pipeline_reference_profiles.json from the analysis pipeline itself.

The profiles are HYPOTHETICAL inputs on a grid (no participant data are stored). Their expected
Z-OMRI, OMRI-Anthro and OMRI-Clinical values are computed with the pipeline's own patsy designs
fitted on NHANES 2021-2023, i.e. the reference the calculators must reproduce. Requires the raw
NHANES files (see README, "Reproducing the analysis").

Run from the directory that holds the NHANES xpt folders:
    python <repo>/audit/make_reference_fixture.py --code-dir <repo>
"""
from __future__ import annotations

import argparse
import importlib.util
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--code-dir", type=Path, required=True)
    args = ap.parse_args()
    sys.path.insert(0, str(args.code_dir.resolve()))  # phase 3 imports omri_cv from the code folder
    spec = importlib.util.spec_from_file_location("p3", args.code_dir / "phase3_clinical_and_composite.py")
    p3 = importlib.util.module_from_spec(spec)
    sys.modules["p3"] = p3
    spec.loader.exec_module(p3)

    raw21 = p3.load_nhanes_cycle("2021_2023")
    frozen = p3.fit_and_freeze_allometry(raw21)
    df21 = p3.add_omri_score(p3.apply_frozen_allometry(raw21, frozen), cal := p3.derive_and_calibrate_omri(p3.apply_frozen_allometry(raw21, frozen)))
    beta, di = p3._fit_age_sex_logit(df21.loc[df21["ep_MetS_NonWaist"].notna()], "ep_MetS_NonWaist", "WT_FAST", "Z_OMRI")

    rows = []
    for age, sex, (w, h, wc, hc) in itertools.product(
        [18, 24, 33.5, 41, 49, 56.5, 64.5, 72, 80],
        [1, 2],
        [(55, 165, 70, 92), (72, 174, 97, 94), (88, 164, 90, 120), (110, 178, 120, 115), (64, 158, 88, 98)],
    ):
        rows.append({"age": float(age), "RIAGENDR": sex, "BMXWT": float(w), "BMXHT": float(h), "BMXWAIST": float(wc), "BMXHIP": float(hc)})
    f = pd.DataFrame(rows)
    f["female"] = (f["RIAGENDR"] == 2).astype(float)
    f["ln_W"], f["ln_H"], f["ln_WC"], f["ln_HC"] = (np.log(f[c]) for c in ["BMXWT", "BMXHT", "BMXWAIST", "BMXHIP"])
    hm, wcm = f["BMXHT"] / 100, f["BMXWAIST"] / 100
    f["BMI"] = f["BMXWT"] / hm**2
    f["WHtR"] = f["BMXWAIST"] / f["BMXHT"]
    f["WHR"] = f["BMXWAIST"] / f["BMXHIP"]
    f["ABSI"] = wcm / (f["BMI"] ** (2 / 3) * hm**0.5)
    f["HI"] = f["BMXHIP"] * (f["BMXHT"] / 166) ** 0.310 * (f["BMXWT"] / 73) ** -0.482
    f = p3.add_omri_score(p3.apply_frozen_allometry(f, frozen), cal)
    f["OMRI_Clinical"] = 100 * p3._predict_logit(di, beta, f)

    out = {
        "description": "Hypothetical profiles scored by phase3_clinical_and_composite.py (patsy designs fitted on NHANES 2021-2023). Not participant data.",
        "profiles": [
            {"age": r.age, "sex": "F" if r.RIAGENDR == 2 else "M", "weight_kg": r.BMXWT, "height_cm": r.BMXHT,
             "waist_cm": r.BMXWAIST, "hip_cm": r.BMXHIP, "Z_OMRI": r.Z_OMRI,
             "OMRI_Anthro_0_100": float(100 * stats.norm.cdf(r.Z_OMRI)), "OMRI_Clinical_0_100": r.OMRI_Clinical}
            for r in f.itertuples()
        ],
    }
    dest = args.code_dir / "tests" / "fixtures" / "pipeline_reference_profiles.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(json.dumps(out, indent=1))
    print(f"Wrote {len(rows)} profiles to {dest}")


if __name__ == "__main__":
    main()
