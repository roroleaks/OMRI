#!/usr/bin/env python3
"""Build tests/fixtures/calculator_reference_cases.json (audit Part 7).

Valid cases are HYPOTHETICAL inputs (no participant data). Their expected outputs are computed by the
analysis pipeline itself (phase3_clinical_and_composite.py: patsy designs fitted on NHANES 2021-2023),
an implementation independent of both calculators. Ages above 80 are scored by the pipeline at 80,
the documented calculator convention (NHANES top-codes age at 80).

Invalid cases list inputs that must be refused, with the error code both calculators must raise.

Run from the directory that holds the NHANES xpt folders:
    python <repo>/audit/make_calculator_reference_cases.py --code-dir <repo>
"""
from __future__ import annotations

import argparse
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


def valid_cases() -> list[dict]:
    """Deterministic grid of profiles built from height, BMI, WHtR and WHR targets."""
    rows = []

    def add(category, age, sex, h, bmi, whtr, whr, note=""):
        w = round(bmi * (h / 100) ** 2, 1)
        wc = round(whtr * h, 1)
        hc = round(wc / whr, 1)
        rows.append({"category": category, "note": note, "age": float(age), "sex": sex,
                     "weight_kg": w, "height_cm": float(h), "waist_cm": wc, "hip_cm": hc})

    body = {
        "underweight": [(17.5, 0.41, 0.78), (18.0, 0.42, 0.82)],
        "normal_bmi": [(20.0, 0.43, 0.80), (22.0, 0.46, 0.86), (23.5, 0.53, 0.95), (24.5, 0.50, 0.88)],
        "overweight": [(26.0, 0.52, 0.90), (27.5, 0.56, 0.95), (29.0, 0.58, 0.98)],
        "obesity_class_1": [(31.0, 0.60, 0.94), (33.5, 0.63, 1.00)],
        "obesity_class_2": [(36.0, 0.66, 0.97), (38.5, 0.70, 1.03)],
        "obesity_class_3": [(42.0, 0.72, 0.95), (48.0, 0.78, 1.02), (55.0, 0.85, 0.98)],
    }
    heights = {"M": (165.0, 178.0, 190.0), "F": (152.0, 163.0, 175.0)}
    ages = (18, 27, 41, 56, 69, 78)
    for cat, profiles in body.items():
        for i, (bmi, whtr, whr) in enumerate(profiles):
            for sex in ("M", "F"):
                for j, age in enumerate(ages):
                    h = heights[sex][(i + j) % 3]
                    adj = -0.06 if sex == "F" else 0.0  # women: lower WHR at the same WHtR
                    add(cat, age, sex, h, bmi, whtr, whr + adj)
    # age boundaries, including every interior knot and the top-code
    for age in (18.0, 18.01, 25.0, 33.49, 33.5, 33.51, 48.99, 49.0, 49.01, 64.49, 64.5, 64.51, 79.99, 80.0):
        for sex in ("M", "F"):
            add("age_boundary", age, sex, 172 if sex == "M" else 160, 26.0, 0.55, 0.93 if sex == "M" else 0.84)
    for age in (80.01, 81, 85, 90, 100, 110, 120):
        for sex in ("M", "F"):
            add("age_above_80", age, sex, 170 if sex == "M" else 157, 25.0, 0.57, 0.97 if sex == "M" else 0.88,
                note="scored at age 80")
    # extreme but physiologically possible (outside the derivation range, inside the hard limits)
    extremes = [
        (30, "M", 210.0, 22.0, 0.40, 0.85, "very tall"),
        (45, "F", 128.0, 24.0, 0.55, 0.85, "very short"),
        (35, "M", 185.0, 75.0, 1.00, 1.05, "BMI 75"),
        (52, "F", 160.0, 10.8, 0.38, 0.75, "BMI 10.8"),
        (60, "M", 175.0, 30.0, 1.10, 1.30, "waist-dominant, WHR 1.30"),
        (28, "F", 165.0, 27.0, 0.40, 0.60, "very large hip, WHR 0.60"),
        (19, "M", 200.0, 62.0, 0.95, 1.00, "weight 248 kg range"),
        (66, "F", 150.0, 15.0, 0.62, 1.25, "low weight, central, WHR 1.25"),
    ]
    for age, sex, h, bmi, whtr, whr, note in extremes:
        add("extreme_valid", age, sex, h, bmi, whtr, whr, note)
    # the three presets shown on the web page and the README example
    for age, sex, w, h, wc, hc, note in [
        (45, "M", 72, 174, 97, 94, "web preset: normal-BMI, central fat (README example)"),
        (38, "F", 88, 164, 90, 120, "web preset: high-BMI, gluteofemoral"),
        (48, "F", 75, 162, 95, 106, "web preset: US adult reference"),
    ]:
        rows.append({"category": "preset", "note": note, "age": float(age), "sex": sex, "weight_kg": float(w),
                     "height_cm": float(h), "waist_cm": float(wc), "hip_cm": float(hc)})
    return rows


NAN, INF = {"$float": "nan"}, {"$float": "inf"}
BASE = {"age": 45.0, "sex": "M", "weight_kg": 72.0, "height_cm": 174.0, "waist_cm": 97.0, "hip_cm": 94.0}


def invalid_cases() -> list[dict]:
    out = []

    def bad(code, note, **kw):
        out.append({"expected_error": code, "note": note, **{**BASE, **kw}})

    for f in ("weight_kg", "height_cm", "waist_cm", "hip_cm"):
        bad("not_positive", f"zero {f}", **{f: 0.0})
        bad("not_positive", f"negative {f}", **{f: -50.0})
        bad("missing", f"{f} missing (None)", **{f: None})
        bad("missing", f"{f} empty string", **{f: ""})
        bad("not_a_number", f"{f} non-numeric text", **{f: "abc"})
        bad("not_a_number", f"{f} numeric text is not accepted as a number", **{f: "72"})
        bad("not_a_number", f"{f} boolean", **{f: True})
        bad("not_finite", f"{f} NaN", **{f: NAN})
        bad("not_finite", f"{f} infinity", **{f: INF})
    bad("missing", "age missing", age=None)
    bad("missing", "age empty", age="")
    bad("not_a_number", "age text", age="forty")
    bad("not_finite", "age NaN", age=NAN)
    bad("age_below_18", "age 17.99", age=17.99)
    bad("age_below_18", "age 0", age=0.0)
    bad("age_below_18", "negative age", age=-5.0)
    bad("age_above_120", "age 121", age=121.0)
    bad("missing", "sex missing", sex=None)
    bad("missing", "sex empty", sex="")
    bad("sex_unrecognized", "sex X", sex="X")
    bad("sex_unrecognized", "sex code 3", sex=3)
    bad("sex_unrecognized", "sex boolean", sex=True)
    # unit errors and out-of-range single measurements
    bad("height_cm_out_of_range", "height entered in metres", height_cm=1.74)
    bad("height_cm_out_of_range", "height 260 cm", height_cm=260.0)
    bad("weight_kg_out_of_range", "weight entered in grams/10 (720)", weight_kg=720.0)
    bad("weight_kg_out_of_range", "weight 15 kg", weight_kg=15.0)
    bad("waist_cm_out_of_range", "waist entered in metres", waist_cm=0.97)
    bad("waist_cm_out_of_range", "waist 260 cm", waist_cm=260.0)
    bad("hip_cm_out_of_range", "hip 30 cm", hip_cm=30.0)
    bad("hip_cm_out_of_range", "hip entered in inches x 10", hip_cm=370.0)
    # implausible combinations (each measurement individually possible)
    bad("BMI_implausible", "BMI 7.5 (30 kg at 200 cm)", weight_kg=30.0, height_cm=200.0, waist_cm=60.0, hip_cm=80.0)
    bad("BMI_implausible", "BMI 151 (340 kg at 150 cm)", weight_kg=340.0, height_cm=150.0, waist_cm=200.0, hip_cm=200.0)
    bad("WHtR_implausible", "WHtR 1.67", height_cm=150.0, waist_cm=250.0, hip_cm=200.0, weight_kg=150.0)
    bad("WHtR_implausible", "WHtR 0.21", height_cm=200.0, waist_cm=42.0, hip_cm=60.0, weight_kg=60.0)
    bad("WHR_implausible", "WHR 0.46 (waist 60, hip 130)", waist_cm=60.0, hip_cm=130.0)
    bad("WHR_implausible", "WHR 2.2 (waist 200, hip 90)", waist_cm=200.0, hip_cm=90.0, weight_kg=150.0, height_cm=180.0)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--code-dir", type=Path, required=True)
    args = ap.parse_args()
    sys.path.insert(0, str(args.code_dir.resolve()))
    spec = importlib.util.spec_from_file_location("p3", args.code_dir / "phase3_clinical_and_composite.py")
    p3 = importlib.util.module_from_spec(spec)
    sys.modules["p3"] = p3
    spec.loader.exec_module(p3)

    raw21 = p3.load_nhanes_cycle("2021_2023")
    frozen = p3.fit_and_freeze_allometry(raw21)
    df21 = p3.apply_frozen_allometry(raw21, frozen)
    cal = p3.derive_and_calibrate_omri(df21, write_audit=False)
    df21 = p3.add_omri_score(df21, cal)
    beta, di = p3._fit_age_sex_logit(df21.loc[df21["ep_MetS_NonWaist"].notna()], "ep_MetS_NonWaist", "WT_FAST", "Z_OMRI")

    cases = valid_cases()
    f = pd.DataFrame(cases)
    f["age_evaluated"] = np.minimum(f["age"], 80.0)
    g = pd.DataFrame({"age": f["age_evaluated"], "female": (f["sex"] == "F").astype(float),
                      "BMXWT": f["weight_kg"], "BMXHT": f["height_cm"], "BMXWAIST": f["waist_cm"], "BMXHIP": f["hip_cm"]})
    g["ln_W"], g["ln_H"], g["ln_WC"], g["ln_HC"] = (np.log(g[c]) for c in ["BMXWT", "BMXHT", "BMXWAIST", "BMXHIP"])
    hm, wcm = g["BMXHT"] / 100, g["BMXWAIST"] / 100
    g["BMI"] = g["BMXWT"] / hm**2
    g["WHtR"] = g["BMXWAIST"] / g["BMXHT"]
    g["WHR"] = g["BMXWAIST"] / g["BMXHIP"]
    g["ABSI"] = wcm / (g["BMI"] ** (2 / 3) * hm**0.5)
    g["HI"] = g["BMXHIP"] * (g["BMXHT"] / 166) ** 0.310 * (g["BMXWT"] / 73) ** -0.482
    g = p3.add_omri_score(p3.apply_frozen_allometry(g, frozen), cal)
    clin = 100 * p3._predict_logit(di, beta, g)
    for i, c in enumerate(cases):
        r = g.iloc[i]
        c["age_evaluated"] = float(f["age_evaluated"].iloc[i])
        c["expected"] = {
            "z_eps_W": float(r["z_eps_W"]), "z_eps_WC_W": float(r["z_eps_WC_W"]), "z_eps_HC_W": float(r["z_eps_HC_W"]),
            "Z_OMRI": float(r["Z_OMRI"]), "OMRI_Anthro_0_100": float(100 * stats.norm.cdf(r["Z_OMRI"])),
            "OMRI_Clinical_0_100": float(clin[i]),
            "expected_weight_kg": float(np.exp(r["ln_W"] - r["eps_W"])),
            "expected_waist_cm": float(np.exp(r["ln_WC"] - r["eps_WC_W"])),
            "expected_hip_cm": float(np.exp(r["ln_HC"] - r["eps_HC_W"])),
            "BMI": float(r["BMI"]), "WHtR": float(r["WHtR"]), "WHR": float(r["WHR"]),
            "ABSI": float(r["ABSI"]), "Hip_Index": float(r["HI"]),
        }
    out = {
        "description": ("Audit Part 7 calculator reference cases. 'valid': hypothetical inputs scored by the analysis "
                        "pipeline (phase3_clinical_and_composite.py, patsy designs fitted on NHANES 2021-2023); ages "
                        "above 80 scored at 80. 'invalid': inputs that must be refused, with the shared error code. "
                        "{'$float': 'nan'|'inf'} encodes non-finite numbers. Not participant data."),
        "tolerances": {"z_eps_W": 1e-9, "z_eps_WC_W": 1e-9, "z_eps_HC_W": 1e-9, "Z_OMRI": 1e-9,
                       "OMRI_Anthro_0_100": 1e-7, "OMRI_Clinical_0_100": 1e-7, "expected_weight_kg": 1e-7,
                       "expected_waist_cm": 1e-7, "expected_hip_cm": 1e-7, "BMI": 1e-9, "WHtR": 1e-12,
                       "WHR": 1e-12, "ABSI": 1e-12, "Hip_Index": 1e-9},
        "valid": cases,
        "invalid": invalid_cases(),
    }
    dest = args.code_dir / "tests" / "fixtures" / "calculator_reference_cases.json"
    dest.write_text(json.dumps(out, indent=1))
    print(f"Wrote {len(cases)} valid and {len(out['invalid'])} invalid cases to {dest}")


if __name__ == "__main__":
    main()
