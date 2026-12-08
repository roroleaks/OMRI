"""Consistency tests for the OMRI calculators (stdlib unittest; also runs under pytest).

Checks that:
  1. omri_calculator.py constants match omri_frozen_spec.json exactly;
  2. the spline is continuous at every interior knot;
  3. reference cases and input validation behave as documented;
  4. the browser engine (assets/omri.js) matches the Python calculator (needs `node`).

Run:  python -m unittest discover -s tests -v
"""
from __future__ import annotations

import json
import math
import shutil
import subprocess
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import omri_calculator as oc  # noqa: E402

SPEC = json.loads((ROOT / "omri_frozen_spec.json").read_text())

CASES = [
    # age, sex, weight, height, waist, hip
    (45, "M", 72, 174, 97, 94),
    (38, "F", 88, 164, 90, 120),
    (48, "F", 75, 162, 95, 106),
    (18, "M", 60, 180, 70, 88),
    (25.5, "F", 52, 158, 68, 92),
    (33.5, "M", 95, 178, 104, 105),
    (49, "F", 110, 166, 118, 128),
    (64.5, "M", 82, 170, 100, 99),
    (72, "F", 68, 155, 92, 101),
    (80, "M", 70, 168, 98, 96),
    (91, "F", 58, 150, 88, 97),
]


def _eq_tuple(eq: dict, tail: list[str]) -> tuple:
    spl = [eq[f"cr(age, df=4, constraints='center')[{j}]"] for j in range(4)]
    inter = [eq[f"cr(age, df=4, constraints='center')[{j}]:female"] for j in range(4)]
    return (eq["Intercept"], tuple(spl), eq["female"], tuple(inter), *[eq[t] for t in tail])


class TestFrozenSpec(unittest.TestCase):
    def test_knots_and_segments(self):
        self.assertEqual(tuple(SPEC["knots"]), oc.KNOTS)
        for seg_json, (a, b, coefs) in zip(SPEC["spline_segments"], oc.SPLINE_SEGMENTS):
            self.assertEqual((seg_json["a"], seg_json["b"]), (a, b))
            self.assertEqual([list(r) for r in coefs], seg_json["coefs"])

    def test_equations(self):
        self.assertEqual(_eq_tuple(SPEC["eq_ln_W"], ["ln_H"]), oc.EQ_LN_W)
        self.assertEqual(_eq_tuple(SPEC["eq_ln_WC"], ["ln_H", "ln_W"]), oc.EQ_LN_WC)
        self.assertEqual(_eq_tuple(SPEC["eq_ln_HC"], ["ln_H", "ln_W"]), oc.EQ_LN_HC)
        self.assertEqual(_eq_tuple(SPEC["omri_clinical_logit"], ["Z_OMRI"]), oc.OMRI_CLINICAL_LOGIT)

    def test_standardization_and_weights(self):
        std = SPEC["standardization"]
        for k, (mu, sd) in oc.STD_MEANS_SDS.items():
            self.assertEqual((std[f"{k}_mean"], std[f"{k}_sd"]), (mu, sd))
        w = SPEC["omri_weights"]
        self.assertEqual((w["w_eps_W"], w["w_eps_WC_W"], w["w_eps_HC_W"]), oc.OMRI_WEIGHTS)
        self.assertEqual(SPEC["omri_calibration"]["raw_mu"], oc.OMRI_RAW_MU)
        self.assertEqual(SPEC["omri_calibration"]["raw_sd"], oc.OMRI_RAW_SD)
        self.assertAlmostEqual(math.hypot(*oc.OMRI_WEIGHTS), 1.0, places=12)


class TestSpline(unittest.TestCase):
    def test_continuity_at_knots(self):
        for knot in oc.KNOTS[1:-1]:
            lo = oc._eval_age_spline(knot - 1e-9)
            hi = oc._eval_age_spline(knot + 1e-9)
            for a, b in zip(lo, hi):
                self.assertAlmostEqual(a, b, places=6)


class TestCalculator(unittest.TestCase):
    def test_reference_case(self):
        r = oc.compute_omri(45, "M", 72, 174, 97, 94)
        self.assertAlmostEqual(r["OMRI_Anthro_0_100"], 47.0664, places=3)
        self.assertAlmostEqual(r["OMRI_Clinical_0_100"], 54.7682, places=3)
        self.assertEqual(r["OMRI_Tier"], "Moderate (25-50)")

    def test_sex_codes_equivalent(self):
        a = oc.compute_omri(50, "F", 70, 165, 88, 102)
        b = oc.compute_omri(50, 2, 70, 165, 88, 102)
        c = oc.compute_omri(50, "female", 70, 165, 88, 102)
        self.assertEqual(a, b)
        self.assertEqual(a, c)

    def test_age_top_coded_at_80(self):
        self.assertEqual(oc.compute_omri(80, "M", 70, 170, 95, 98), oc.compute_omri(95, "M", 70, 170, 95, 98))

    def test_monotone_in_waist(self):
        lo = oc.compute_omri(45, "M", 80, 175, 85, 100)["OMRI_Anthro_0_100"]
        hi = oc.compute_omri(45, "M", 80, 175, 105, 100)["OMRI_Anthro_0_100"]
        self.assertGreater(hi, lo)

    def test_invalid_inputs(self):
        for args in [
            (17, "M", 70, 170, 90, 95),
            (40, "M", 0, 170, 90, 95),
            (40, "M", float("nan"), 170, 90, 95),
            (40, "X", 70, 170, 90, 95),
            (40, True, 70, 170, 90, 95),
        ]:
            with self.assertRaises(ValueError, msg=str(args)):
                oc.compute_omri(*args)


@unittest.skipUnless(shutil.which("node"), "node not installed")
class TestBrowserParity(unittest.TestCase):
    def test_js_matches_python(self):
        payload = [
            {"age": a, "female": 1 if s == "F" else 0, "weightKg": w, "heightCm": h, "waistCm": wc, "hipCm": hc}
            for a, s, w, h, wc, hc in CASES
        ]
        script = (
            "const O=require(process.argv[1]);"
            "const cases=JSON.parse(process.argv[2]);"
            "console.log(JSON.stringify(cases.map(c=>O.compute(c))));"
        )
        out = subprocess.run(
            ["node", "-e", script, str(ROOT / "assets" / "omri.js"), json.dumps(payload)],
            check=True, capture_output=True, text=True,
        )
        js = json.loads(out.stdout)
        keymap = {
            "zW": "z_eps_W", "zWC": "z_eps_WC_W", "zHC": "z_eps_HC_W", "zOmri": "Z_OMRI",
            "clinical": "OMRI_Clinical_0_100", "bmi": "BMI", "whtr": "WHtR", "whr": "WHR",
            "absi": "ABSI", "hipIndex": "Hip_Index", "expectedWeightKg": "expected_weight_kg",
            "expectedWaistCm": "expected_waist_cm", "expectedHipCm": "expected_hip_cm",
        }
        for case, r_js in zip(CASES, js):
            r_py = oc.compute_omri(*case)
            for k_js, k_py in keymap.items():
                self.assertAlmostEqual(r_js[k_js], r_py[k_py], places=9, msg=f"{case} {k_js}")
            # JS uses a 1.5e-7 erf approximation; display precision is 0.1 points
            self.assertAlmostEqual(r_js["anthro"], r_py["OMRI_Anthro_0_100"], delta=1e-4, msg=str(case))
            self.assertEqual(r_js["tier"]["key"], {"Low": "low", "Moderate": "mod", "Elevated": "elev", "High": "high"}[r_py["OMRI_Tier"].split()[0]])


if __name__ == "__main__":
    unittest.main()
