#!/usr/bin/env python3
"""Part 8: verify the content of omri_frozen_spec.json (standard library only).

Checks that the frozen specification is internally coherent, not merely parseable:
  * every number is finite;
  * the knots are the patsy cr() knots on ages 18-80 and the spline segments tile them;
  * both age bases are natural cubic splines: C0, C1 and C2 continuous at the inner knots and
    with zero second derivative at the boundary knots;
  * the equations carry exactly the expected terms;
  * residual means are ~0 and SDs positive; composite weights have unit length;
  * the Python calculator's constants equal the JSON;
  * optionally (--generated PATH), every value equals a spec regenerated from the raw data.

Usage (from the repository root):
  python3 audit/part8_verify_spec.py [--generated NHANES_2021_2023_phase3/omri_frozen_spec_generated.json]
Writes audit/part8_outputs/spec_checks.csv and exits non-zero if any check fails.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

SPL = "cr(age, df=4, constraints='center')"
SPLINE_TERMS = [f"{SPL}[{j}]" for j in range(4)] + [f"{SPL}[{j}]:female" for j in range(4)]
EXPECTED_TERMS = {
    "eq_ln_W": {"Intercept", "female", "ln_H", *SPLINE_TERMS},
    "eq_ln_WC": {"Intercept", "female", "ln_H", "ln_W", *SPLINE_TERMS},
    "eq_ln_HC": {"Intercept", "female", "ln_H", "ln_W", *SPLINE_TERMS},
    "omri_clinical_logit": {"Intercept", "female", "Z_OMRI", *SPLINE_TERMS},
}

rows: list[dict] = []


def check(name: str, ok: bool, detail: str = "") -> None:
    rows.append({"check": name, "result": "pass" if ok else "FAIL", "detail": detail})


def numbers(o, path=""):
    if isinstance(o, dict):
        for k, v in o.items():
            yield from numbers(v, f"{path}.{k}" if path else k)
    elif isinstance(o, list):
        for i, v in enumerate(o):
            yield from numbers(v, f"{path}[{i}]")
    elif isinstance(o, (int, float)) and not isinstance(o, bool):
        yield path, float(o)


def poly(c, j, dx, d=0):
    """Value (d=0), first (d=1) or second (d=2) derivative of basis column j at offset dx."""
    if d == 0:
        return c[0][j] + c[1][j] * dx + c[2][j] * dx**2 + c[3][j] * dx**3
    if d == 1:
        return c[1][j] + 2 * c[2][j] * dx + 3 * c[3][j] * dx**2
    return 2 * c[2][j] + 6 * c[3][j] * dx


def check_spline(label: str, knots, segments) -> None:
    check(f"{label}: 5 knots, strictly increasing, 18 to 80",
          len(knots) == 5 and all(a < b for a, b in zip(knots, knots[1:])) and knots[0] == 18 and knots[-1] == 80,
          str(knots))
    tiles = [(s["a"], s["b"]) for s in segments]
    check(f"{label}: 4 segments tile the knots", tiles == list(zip(knots, knots[1:])), str(tiles))
    check(f"{label}: coefficient arrays are 4 powers x 4 columns",
          all(len(s["coefs"]) == 4 and all(len(r) == 4 for r in s["coefs"]) for s in segments))
    worst = [0.0, 0.0, 0.0]
    for left, right in zip(segments, segments[1:]):
        h = left["b"] - left["a"]
        for j in range(4):
            for d in range(3):
                gap = abs(poly(left["coefs"], j, h, d) - poly(right["coefs"], j, 0.0, d))
                scale = max(1.0, abs(poly(right["coefs"], j, 0.0, d)))
                worst[d] = max(worst[d], gap / scale)
    for d, name in enumerate(["value (C0)", "slope (C1)", "curvature (C2)"]):
        check(f"{label}: continuous {name} at inner knots", worst[d] < 1e-9, f"max relative gap {worst[d]:.2e}")
    first, last = segments[0], segments[-1]
    end2 = max(max(abs(poly(first["coefs"], j, 0.0, 2)) for j in range(4)),
               max(abs(poly(last["coefs"], j, last["b"] - last["a"], 2)) for j in range(4)))
    check(f"{label}: natural spline (zero curvature at 18 and 80)", end2 < 1e-9, f"max |f''| {end2:.2e}")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--generated", help="spec regenerated from raw data by phase 3")
    args = ap.parse_args()
    spec = json.loads((ROOT / "omri_frozen_spec.json").read_text())

    bad = [p for p, v in numbers(spec) if not math.isfinite(v)]
    check("all numeric values finite", not bad, f"{sum(1 for _ in numbers(spec))} numbers; non-finite: {bad[:5]}")

    check_spline("allometry age basis", spec["knots"], spec["spline_segments"])
    check_spline("clinical age basis", spec["clinical_spline"]["knots"], spec["clinical_spline"]["spline_segments"])
    check("the two age bases share knots but differ (D1)",
          spec["knots"] == spec["clinical_spline"]["knots"]
          and spec["spline_segments"] != spec["clinical_spline"]["spline_segments"])

    for block, terms in EXPECTED_TERMS.items():
        got = set(spec[block])
        check(f"{block}: exactly the expected terms", got == terms,
              f"missing {sorted(terms - got)}; extra {sorted(got - terms)}")

    st = spec["standardization"]
    for r in ("eps_W", "eps_WC_W", "eps_HC_W"):
        check(f"standardization: {r} mean ~ 0 and SD > 0",
              abs(st[f"{r}_mean"]) < 1e-8 and st[f"{r}_sd"] > 0, f"mean {st[f'{r}_mean']:.2e}, sd {st[f'{r}_sd']:.5f}")
    w = spec["omri_weights"]
    norm = math.sqrt(sum(v * v for v in w.values()))
    check("composite weights: unit length", abs(norm - 1) < 1e-12, f"|w| = {norm:.15f}")
    check("composite weights: rounded values (0.850, 0.440, -0.290)",
          [round(w[k], 2) for k in ("w_eps_W", "w_eps_WC_W", "w_eps_HC_W")] == [0.85, 0.44, -0.29])
    cal = spec["omri_calibration"]
    check("composite calibration: raw mean ~ 0, SD > 0", abs(cal["raw_mu"]) < 1e-9 and cal["raw_sd"] > 0,
          f"mu {cal['raw_mu']:.2e}, sd {cal['raw_sd']:.6f}")

    import omri_calculator as oc
    seg_py = [[a, b, [list(r) for r in c]] for a, b, c in oc.SPLINE_SEGMENTS]
    seg_js = [[s["a"], s["b"], s["coefs"]] for s in spec["spline_segments"]]
    check("Python calculator: allometry spline segments equal the JSON", seg_py == seg_js)
    seg_py = [[a, b, [list(r) for r in c]] for a, b, c in oc.CLINICAL_SPLINE_SEGMENTS]
    seg_js = [[s["a"], s["b"], s["coefs"]] for s in spec["clinical_spline"]["spline_segments"]]
    check("Python calculator: clinical spline segments equal the JSON", seg_py == seg_js)
    check("Python calculator: knots equal the JSON", list(oc.KNOTS) == spec["knots"])

    if args.generated:
        gen = json.loads(Path(args.generated).read_text())
        ref = dict(numbers({k: v for k, v in spec.items()}))
        new = dict(numbers(gen))
        common = sorted(set(ref) & set(new))
        missing = sorted(set(ref) - set(new))
        worst = max((abs(ref[k] - new[k]), k) for k in common)
        check("regenerated from raw data: every committed value present", not missing, f"missing {missing[:5]}")
        check("regenerated from raw data: max |difference| < 1e-8", worst[0] < 1e-8,
              f"{len(common)} values compared; max |diff| {worst[0]:.2e} at {worst[1]}")

    out = ROOT / "audit" / "part8_outputs" / "spec_checks.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=["check", "result", "detail"])
        wr.writeheader()
        wr.writerows(rows)
    for r in rows:
        print(f"{r['result']:4}  {r['check']}" + (f"  [{r['detail']}]" if r["detail"] else ""))
    fails = sum(r["result"] != "pass" for r in rows)
    print(f"\n{len(rows) - fails} of {len(rows)} checks passed")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
