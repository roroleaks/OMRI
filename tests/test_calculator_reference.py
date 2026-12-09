"""Audit Part 7: calculator reference, validation, parity and regression tests (stdlib unittest).

Fixture: tests/fixtures/calculator_reference_cases.json, built by audit/make_calculator_reference_cases.py.
  * 245 valid hypothetical profiles (normal BMI, overweight, obesity classes 1-3, underweight, both sexes,
    ages 18-78, every age-knot boundary, ages above 80, extreme-but-possible measurements, web presets),
    with expected outputs computed by the analysis pipeline (patsy designs fitted on NHANES 2021-2023).
  * 63 invalid inputs (zero/negative/missing/empty/non-numeric/boolean/NaN/inf measurements, missing or
    unrecognized sex, unsupported ages, unit errors, implausible BMI/WHtR/WHR) with the error code that
    BOTH calculators must raise. No score may be produced for any of them.

The browser-engine tests need `node`; they are skipped without it.
"""
from __future__ import annotations

import hashlib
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
FIX = json.loads((ROOT / "tests" / "fixtures" / "calculator_reference_cases.json").read_text())
VALID, INVALID, TOL = FIX["valid"], FIX["invalid"], FIX["tolerances"]
JS = ROOT / "assets" / "omri.js"
HAVE_NODE = shutil.which("node") is not None

# SHA-256 of the canonical JSON of the frozen parameter blocks. The first equals the pre-audit commit
# e171b52 (the scientific equation is frozen); the second is the OMRI-Clinical age basis added by audit D1.
# Changing either is a change to the published model and must be a deliberate, versioned decision.
FROZEN_KEYS = ["knots", "spline_segments", "eq_ln_W", "eq_ln_WC", "eq_ln_HC", "standardization",
               "omri_weights", "omri_calibration", "omri_clinical_logit"]
FROZEN_SHA256 = "5ef12924091686c787a6de75558e44d65dc29a420aa469b681301d429e2f906f"
CLINICAL_SPLINE_SHA256 = "96bdb1d080cdf4835ea07ba50d47be95cd33c61348a207aae17d3bce2aec77de"

# Explicit snapshot of the frozen headline constants (independent of the JSON file).
SNAPSHOT = {
    "OMRI_WEIGHTS": (0.8498601845878264, 0.43975113689015527, -0.2904420841685332),
    "OMRI_RAW_SD": 1.002439473743563,
    "eps_W_sd": 0.22477801919449514,
    "eps_WC_W_sd": 0.05153027666284761,
    "eps_HC_W_sd": 0.03643570613705612,
    "clinical_intercept": 0.4320410853671007,
    "clinical_Z_OMRI": 0.9784220438193053,
    "lnW_on_lnH": 1.912181339745075,
    "lnWC_on_lnW": 0.664794164798252,
    "lnHC_on_lnW": 0.5032120169950076,
}


def _dec(x):
    """Decode the fixture's non-finite marker."""
    if isinstance(x, dict) and "$float" in x:
        return float(x["$float"])
    return x


def _js(script: str, payload) -> object:
    out = subprocess.run(["node", "-e", script, str(JS), json.dumps(payload)], check=True, capture_output=True, text=True)
    return json.loads(out.stdout)


def _js_input(c: dict) -> dict:
    """Map a fixture case to the browser engine's input object (sex M/F -> female 0/1; else passed through)."""
    sex = c["sex"]
    female = {"M": 0, "F": 1}.get(sex, sex) if isinstance(sex, str) else sex
    return {"age": c["age"], "female": female, "weightKg": c["weight_kg"], "heightCm": c["height_cm"],
            "waistCm": c["waist_cm"], "hipCm": c["hip_cm"]}


JS_KEYS = {"zW": "z_eps_W", "zWC": "z_eps_WC_W", "zHC": "z_eps_HC_W", "zOmri": "Z_OMRI", "anthro": "OMRI_Anthro_0_100",
           "clinical": "OMRI_Clinical_0_100", "expectedWeightKg": "expected_weight_kg", "expectedWaistCm": "expected_waist_cm",
           "expectedHipCm": "expected_hip_cm", "bmi": "BMI", "whtr": "WHtR", "whr": "WHR", "absi": "ABSI", "hipIndex": "Hip_Index"}


def _py(c):
    return oc.compute_omri(_dec(c["age"]), c["sex"], _dec(c["weight_kg"]), _dec(c["height_cm"]), _dec(c["waist_cm"]), _dec(c["hip_cm"]))


class TestFixture(unittest.TestCase):
    def test_coverage(self):
        cats = {c["category"] for c in VALID}
        for need in ("normal_bmi", "overweight", "obesity_class_1", "obesity_class_2", "obesity_class_3", "underweight",
                     "age_boundary", "age_above_80", "extreme_valid", "preset"):
            self.assertIn(need, cats)
        self.assertEqual({c["sex"] for c in VALID}, {"M", "F"})
        ages = {c["age"] for c in VALID}
        for a in (18.0, 33.5, 49.0, 64.5, 80.0, 80.01, 120.0):
            self.assertIn(a, ages)
        codes = {c["expected_error"] for c in INVALID}
        for need in ("not_positive", "missing", "not_a_number", "not_finite", "age_below_18", "age_above_120",
                     "sex_unrecognized", "BMI_implausible", "WHtR_implausible", "WHR_implausible"):
            self.assertIn(need, codes)
        self.assertGreaterEqual(len(VALID), 200)
        self.assertGreaterEqual(len(INVALID), 50)


class TestRegressionFrozenParameters(unittest.TestCase):
    def test_frozen_blocks_unchanged(self):
        h = lambda d: hashlib.sha256(json.dumps(d, sort_keys=True, separators=(",", ":")).encode()).hexdigest()  # noqa: E731
        self.assertEqual(h({k: SPEC[k] for k in FROZEN_KEYS}), FROZEN_SHA256)
        self.assertEqual(h(SPEC["clinical_spline"]["spline_segments"]), CLINICAL_SPLINE_SHA256)

    def test_snapshot_constants(self):
        self.assertEqual(oc.OMRI_WEIGHTS, SNAPSHOT["OMRI_WEIGHTS"])
        self.assertEqual(oc.OMRI_RAW_SD, SNAPSHOT["OMRI_RAW_SD"])
        self.assertEqual(oc.STD_MEANS_SDS["eps_W"][1], SNAPSHOT["eps_W_sd"])
        self.assertEqual(oc.STD_MEANS_SDS["eps_WC_W"][1], SNAPSHOT["eps_WC_W_sd"])
        self.assertEqual(oc.STD_MEANS_SDS["eps_HC_W"][1], SNAPSHOT["eps_HC_W_sd"])
        self.assertEqual(oc.OMRI_CLINICAL_LOGIT[0], SNAPSHOT["clinical_intercept"])
        self.assertEqual(oc.OMRI_CLINICAL_LOGIT[4], SNAPSHOT["clinical_Z_OMRI"])
        self.assertEqual(oc.EQ_LN_W[4], SNAPSHOT["lnW_on_lnH"])
        self.assertEqual(oc.EQ_LN_WC[5], SNAPSHOT["lnWC_on_lnW"])
        self.assertEqual(oc.EQ_LN_HC[5], SNAPSHOT["lnHC_on_lnW"])
        # residual means are zero up to fitting error; the composite is a unit vector
        for mu, _ in oc.STD_MEANS_SDS.values():
            self.assertLess(abs(mu), 1e-9)
        self.assertAlmostEqual(math.hypot(*oc.OMRI_WEIGHTS), 1.0, places=12)


class TestPythonAgainstPipeline(unittest.TestCase):
    def test_all_valid_cases(self):
        for c in VALID:
            r = _py(c)
            for k, v in c["expected"].items():
                self.assertLessEqual(abs(r[k] - v), TOL[k], msg=f"{c['category']} {c['note']} {k}")
            self.assertEqual(r["age_evaluated"], c["age_evaluated"])

    def test_residual_composite_and_probability_chain(self):
        """Recompute the chain from the stored residual z-scores: guards the composite and clinical steps."""
        for c in VALID:
            e = c["expected"]
            raw = sum(w * e[k] for w, k in zip(oc.OMRI_WEIGHTS, ("z_eps_W", "z_eps_WC_W", "z_eps_HC_W")))
            z = (raw - oc.OMRI_RAW_MU) / oc.OMRI_RAW_SD
            self.assertAlmostEqual(z, e["Z_OMRI"], delta=1e-9)
            self.assertAlmostEqual(100 * 0.5 * (1 + math.erf(z / math.sqrt(2))), e["OMRI_Anthro_0_100"], delta=1e-7)
            sp = oc._eval_age_spline(c["age_evaluated"], oc.CLINICAL_SPLINE_SEGMENTS)
            eta = oc._eval_age_sex_block(*oc.OMRI_CLINICAL_LOGIT[:4], sp, 1.0 if c["sex"] == "F" else 0.0) + oc.OMRI_CLINICAL_LOGIT[4] * z
            self.assertAlmostEqual(100 / (1 + math.exp(-eta)), e["OMRI_Clinical_0_100"], delta=1e-7)

    def test_age_above_80_equals_80(self):
        for c in [c for c in VALID if c["category"] == "age_above_80"]:
            r80 = oc.compute_omri(80.0, c["sex"], c["weight_kg"], c["height_cm"], c["waist_cm"], c["hip_cm"])
            r = _py(c)
            self.assertEqual(r["OMRI_Anthro_0_100"], r80["OMRI_Anthro_0_100"])
            self.assertEqual(r["OMRI_Clinical_0_100"], r80["OMRI_Clinical_0_100"])
            self.assertIn("age_above_80", r["warnings"])

    def test_warnings(self):
        for c in VALID:
            r = _py(c)
            if c["category"] == "extreme_valid":
                self.assertTrue(any(w.startswith("outside_derivation_range") for w in r["warnings"]), msg=c["note"])
            if c["category"] in ("normal_bmi", "preset") and c["age"] <= 80:
                self.assertNotIn("age_above_80", r["warnings"])

    def test_tier_follows_unrounded_score(self):
        for c in VALID:
            r = _py(c)
            a = r["OMRI_Anthro_0_100"]
            want = "Lowest" if a < 25 else "Second" if a < 50 else "Third" if a < 75 else "Highest"
            self.assertTrue(r["OMRI_Tier"].startswith(want))


class TestPythonInvalid(unittest.TestCase):
    def test_every_invalid_case_is_refused_with_its_code(self):
        for c in INVALID:
            with self.assertRaises(oc.OMRIInputError, msg=c["note"]) as cm:
                _py(c)
            self.assertEqual(cm.exception.code, c["expected_error"], msg=c["note"])

    def test_input_error_is_a_value_error(self):
        self.assertTrue(issubclass(oc.OMRIInputError, ValueError))

    def test_cli_refuses_invalid_input(self):
        out = subprocess.run([sys.executable, str(ROOT / "omri_calculator.py"), "--age", "45", "--sex", "M", "--weight", "72",
                              "--height", "1.74", "--waist", "97", "--hip", "94"], capture_output=True, text=True)
        self.assertNotEqual(out.returncode, 0)
        self.assertNotIn("OMRI_Anthro", out.stdout)


@unittest.skipUnless(HAVE_NODE, "node not installed")
class TestBrowserEngine(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        script = ("const O=require(process.argv[1]);"
                  "console.log(JSON.stringify(JSON.parse(process.argv[2]).map(c=>{const r=O.compute(c);"
                  "return Object.assign({}, r, {tierKey:r.tier.key, tierLabel:r.tier.label, shown:O.formatAnthro(r.anthro)});})));")
        cls.js = _js(script, [_js_input(c) for c in VALID])

    def test_js_against_pipeline(self):
        for c, r in zip(VALID, self.js):
            for kj, kp in JS_KEYS.items():
                self.assertLessEqual(abs(r[kj] - c["expected"][kp]), TOL[kp], msg=f"{c['note']} {kj}")
            self.assertEqual(r["ageEvaluated"], c["age_evaluated"])

    def test_js_equals_python(self):
        for c, r in zip(VALID, self.js):
            p = _py(c)
            for kj, kp in JS_KEYS.items():
                self.assertAlmostEqual(r[kj], p[kp], delta=1e-9 * max(1.0, abs(p[kp])), msg=f"{c['note']} {kj}")
            self.assertEqual(r["tierKey"], {"Lowest": "low", "Second": "mod", "Third": "elev", "Highest": "high"}[p["OMRI_Tier"].split()[0]])
            self.assertEqual(r["tierLabel"].replace("–", "-").replace("≥", ">="), p["OMRI_Tier"])
            self.assertEqual(r["warnings"], p["warnings"], msg=c["note"])

    def test_js_invalid(self):
        script = ("const O=require(process.argv[1]);"
                  "console.log(JSON.stringify(JSON.parse(process.argv[2]).map(c=>{"
                  "for (const k of Object.keys(c)) if (c[k] && typeof c[k]==='object' && '$float' in c[k]) c[k]=c[k]['$float']==='nan'?NaN:Infinity;"
                  "try { const r=O.compute(c); return {score:r.anthro}; } catch(e) { return {code:e.code||null, name:e.name}; }})));")
        res = _js(script, [_js_input(c) for c in INVALID])
        for c, r in zip(INVALID, res):
            self.assertNotIn("score", r, msg=c["note"])
            self.assertEqual(r["code"], c["expected_error"], msg=c["note"])

    def test_js_constants_equal_spec_and_python(self):
        script = "const O=require(process.argv[1]);console.log(JSON.stringify({P:O.PARAMS,L:O.LIMITS}));"
        d = _js(script, None)
        P, L = d["P"], d["L"]
        self.assertEqual(P["KNOTS"], SPEC["knots"])
        for js_seg, sp in ((P["SPLINE_SEGMENTS"], SPEC["spline_segments"]), (P["CLINICAL_SPLINE_SEGMENTS"], SPEC["clinical_spline"]["spline_segments"])):
            self.assertEqual([[s["a"], s["b"], s["c"]] for s in js_seg], [[s["a"], s["b"], s["coefs"]] for s in sp])
        spl = lambda eq: [eq[f"cr(age, df=4, constraints='center')[{j}]"] for j in range(4)]  # noqa: E731
        spli = lambda eq: [eq[f"cr(age, df=4, constraints='center')[{j}]:female"] for j in range(4)]  # noqa: E731
        for js_eq, key, tail in (("EQ_W", "eq_ln_W", {"bh": "ln_H"}), ("EQ_WC", "eq_ln_WC", {"bh": "ln_H", "bw": "ln_W"}),
                                 ("EQ_HC", "eq_ln_HC", {"bh": "ln_H", "bw": "ln_W"}), ("CLIN", "omri_clinical_logit", {"bz": "Z_OMRI"})):
            eq, j = SPEC[key], P[js_eq]
            self.assertEqual([j["b0"], j["ba"], j["bf"], j["bi"]], [eq["Intercept"], spl(eq), eq["female"], spli(eq)], msg=key)
            for jk, sk in tail.items():
                self.assertEqual(j[jk], eq[sk], msg=f"{key} {sk}")
        std = SPEC["standardization"]
        self.assertEqual([P["STD"][k] for k in ("wMu", "wSd", "wcMu", "wcSd", "hcMu", "hcSd")],
                         [std[k] for k in ("eps_W_mean", "eps_W_sd", "eps_WC_W_mean", "eps_WC_W_sd", "eps_HC_W_mean", "eps_HC_W_sd")])
        w = SPEC["omri_weights"]
        self.assertEqual(P["WEIGHTS"], [w["w_eps_W"], w["w_eps_WC_W"], w["w_eps_HC_W"]])
        self.assertEqual([P["RAW_MU"], P["RAW_SD"]], [SPEC["omri_calibration"]["raw_mu"], SPEC["omri_calibration"]["raw_sd"]])
        # input domain identical to Python
        self.assertEqual(L["AGE_CAP"], oc.AGE_CAP)
        self.assertEqual({k: tuple(v) for k, v in L["HARD_LIMITS"].items()}, {k: tuple(v) for k, v in oc.HARD_LIMITS.items()})
        self.assertEqual({k: tuple(v) for k, v in L["DERIVATION_RANGE"].items()}, {k: tuple(v) for k, v in oc.DERIVATION_RANGE.items()})
        self.assertEqual(L["COMPONENT_Z_WARN"], oc.COMPONENT_Z_WARN)

    def test_erf_matches_python(self):
        xs = [i / 64 for i in range(-480, 481)] + [1e-12, -1e-12, 0.84374, 0.84376, 1.2499, 1.2501, 2.857, 2.858, 5.99, 6.01]
        ys = _js("const O=require(process.argv[1]);console.log(JSON.stringify(JSON.parse(process.argv[2]).map(O.erf)));", xs)
        for x, y in zip(xs, ys):
            self.assertAlmostEqual(y, math.erf(x), delta=2e-16, msg=x)

    def test_band_edges_agree(self):
        """Probe waist values that put OMRI-Anthro next to 25/50/75 and check both engines band them alike.

        The engines agree to ~1e-12 points (floating-point rounding in exp/log), so exactly at an edge
        (|anthro - edge| < 1e-12) they may legitimately differ; probes are therefore taken 1e-6 cm either
        side of the edge, i.e. within ~1e-6 points of it, far closer than any entry to 0.1 cm can reach.
        """
        probes = []
        for edge in (25.0, 50.0, 75.0):
            lo, hi = 60.0, 140.0
            for _ in range(200):
                mid = (lo + hi) / 2
                if oc.compute_omri(50, "F", 70, 165, mid, 100)["OMRI_Anthro_0_100"] < edge:
                    lo = mid
                else:
                    hi = mid
            probes += [lo - 1e-6, hi + 1e-6]
        res = _js("const O=require(process.argv[1]);console.log(JSON.stringify(JSON.parse(process.argv[2]).map(wc=>{"
                  "const r=O.compute({age:50,female:1,weightKg:70,heightCm:165,waistCm:wc,hipCm:100});"
                  "return [r.anthro, r.tier.key, O.formatAnthro(r.anthro)];})));", probes)
        keymap = {"Lowest": "low", "Second": "mod", "Third": "elev", "Highest": "high"}
        for wc, (a_js, key_js, shown) in zip(probes, res):
            p = oc.compute_omri(50, "F", 70, 165, wc, 100)
            self.assertLess(abs(a_js - p["OMRI_Anthro_0_100"]), 1e-10)
            self.assertLess(min(abs(a_js - e) for e in (25, 50, 75)), 1e-5)
            self.assertEqual(key_js, keymap[p["OMRI_Tier"].split()[0]], msg=f"waist {wc}: {a_js} vs {p['OMRI_Anthro_0_100']}")
            for edge in (25, 50, 75):  # the one-decimal display never contradicts the band
                if a_js < edge:
                    self.assertLess(float(shown), edge, msg=f"{a_js} shown as {shown}")

    def test_format_anthro(self):
        vals = [24.94, 24.95, 24.96, 24.9999, 25.0, 49.97, 74.99, 75.04, 0.04, 99.99]
        out = _js("const O=require(process.argv[1]);console.log(JSON.stringify(JSON.parse(process.argv[2]).map(O.formatAnthro)));", vals)
        self.assertEqual(out, ["24.9", "24.9", "24.9", "24.9", "25.0", "49.9", "74.9", "75.0", "0.0", "100.0"])


class TestWebForm(unittest.TestCase):
    """The HTML input attributes must state the same hard limits as the engines."""

    def test_html_limits_match_engine(self):
        import re
        html = (ROOT / "index.html").read_text()
        for field, key in (("age", "age"), ("weight", "weight_kg"), ("height", "height_cm"), ("waist", "waist_cm"), ("hip", "hip_cm")):
            m = re.search(rf'<input id="{field}"[^>]*\bmin="([\d.]+)"[^>]*\bmax="([\d.]+)"', html)
            self.assertIsNotNone(m, field)
            self.assertEqual((float(m.group(1)), float(m.group(2))), oc.HARD_LIMITS[key], msg=field)


if __name__ == "__main__":
    unittest.main()
