#!/usr/bin/env python3
"""Standalone, zero-dependency Obesity-Metabolic Risk Composite Index (OMRI) calculator.

Frozen parameters derived from NHANES Aug 2021-Aug 2023 (n = 5,898 US adults >= 18 y)
and temporally validated in an earlier NHANES cycle, 2017-March 2020 (n = 8,338).
Research tool, not a diagnostic device.

Requires Python standard library only (no numpy, pandas, scipy, or patsy).
"""
from __future__ import annotations

import argparse
import json
import math
import numbers
from typing import Literal

CALCULATOR_VERSION = "1.2.0"

# ---------------------------------------------------------------------------
# Input domain (audit Part 7). These are input checks, not model parameters: they never change a score,
# they only decide whether one is produced. Mirrored exactly in assets/omri.js (enforced by tests).
# HARD_LIMITS: physiologically possible adult values; outside them no score is returned.
# DERIVATION_RANGE: observed min-max in the NHANES 2021-2023 derivation cohort (n = 5,898);
#   outside it a score is returned with an "outside derivation range" warning (extrapolation).
# ---------------------------------------------------------------------------
AGE_CAP = 80.0  # NHANES RIDAGEYR is top-coded at 80
HARD_LIMITS = {
    "age": (18.0, 120.0),
    "weight_kg": (20.0, 350.0),
    "height_cm": (100.0, 250.0),
    "waist_cm": (40.0, 250.0),
    "hip_cm": (50.0, 250.0),
    "BMI": (10.0, 100.0),
    "WHtR": (0.25, 1.5),
    "WHR": (0.5, 2.0),
}
DERIVATION_RANGE = {
    "weight_kg": (27.9, 248.2),
    "height_cm": (133.0, 200.7),
    "waist_cm": (59.6, 187.0),
    "hip_cm": (74.5, 187.1),
    "BMI": (11.1, 70.0),
    "WHtR": (0.366, 1.055),
    "WHR": (0.667, 1.212),
}
COMPONENT_Z_WARN = 4.0  # |z| of a residual component beyond which the profile is far from the reference


class OMRIInputError(ValueError):
    """Invalid input: no score is produced. `code` is shared with the browser engine (assets/omri.js)."""

    def __init__(self, code: str, message: str):
        super().__init__(message)
        self.code = code

KNOTS = (18.0, 33.5, 49.0, 64.5, 80.0)

# Piecewise cubic polynomial coefficients (t = age - a) for centered 4-df natural cubic spline
SPLINE_SEGMENTS = (
    (
        18.0,
        33.5,
        (
            (-0.45885707601875014, -0.40071270752942584, -0.7319900690492045, -0.24879049550869764),
            (0.12512424953826706, -0.008928636938502089, 0.04111071692387787, 0.010471315743461707),
            (1.457167719820518e-16, -1.8973538018496328e-17, 2.6020852139652106e-17, 5.421010862427522e-18),
            (-0.00017710652916953784, 0.00010280394457115767, -5.121047623835723e-05, -2.831172940344351e-06),
        ),
    ),
    (
        33.5,
        49.0,
        (
            (0.821046215513136, -0.1562775409862903, -0.2854753689312262, -0.09702803561827275),
            (-0.0025252813606843044, 0.06516730611116046, 0.004200766175079728, 0.008430747846707595),
            (-0.008235453606383876, 0.004780383422558911, -0.0023812871450837377, -0.00013164954172606642),
            (0.0002793825876338243, -0.0003058044518737951, 0.00014586057674879742, -2.32963833376211e-05),
        ),
    ),
    (
        49.0,
        64.5,
        (
            (-0.15627754098628735, 0.8635252677849132, -0.24930117458343312, -0.08473306589538306),
            (-0.05645934312150573, -0.0070493664775560655, 0.03550987536917969, -0.01244125623739209),
            (0.0047558367185889325, -0.009439523589572679, 0.004401229673735354, -0.0012149313669255334),
            (-0.00010652016547349485, 0.0003395077118401157, -0.00021856288380364686, 0.0001113560955229298),
        ),
    ),
    (
        64.5,
        80.0,
        (
            (-0.28547536893122155, -0.24930117458344866, 0.5445964638294587, -0.15478361826335146),
            (0.014197185889732178, -0.05497441444554682, 0.014418796753496192, 0.030155777236070172),
            (-0.00019735097592857602, 0.006347585010992786, -0.005761944423134248, 0.003963127074890711),
            (4.244107009216194e-06, -0.00013650720453747822, 0.00012391278329321187, -8.522853924496088e-05),
        ),
    ),
)

# Frozen regression parameters: [Intercept, b0..b3, female, b0*f..b3*f, ln_H, (ln_W)]
EQ_LN_W = (
    -5.403837528647273,
    (0.05501369669691769, 0.08424950072986093, 0.08442036571806, 0.005771068259889489),
    0.0006435188565774297,
    (0.02281806860295177, -0.0043115459481768426, 0.02380407911304161, -0.03594159109214701),
    1.912181339745075,
)

EQ_LN_WC = (
    5.735496514083934,
    (-0.003464454732750255, 0.01864644363181256, 0.07146693255465664, 0.06998016152277842),
    -0.017755110461393997,
    (0.0005116127195705644, -0.005486989486438887, -0.0069463095872634995, -0.008925284931358135),
    -0.790150422761144,
    0.664794164798252,
)

EQ_LN_HC = (
    4.25300828726904,
    (-0.007362352186078169, -0.014354547014459484, -0.02192648207177683, 0.0062334935673789005),
    0.0860602033469604,
    (0.007391868553995096, 0.012067383333786097, 0.02682383548923184, 0.008083187920462365),
    -0.3586720798721217,
    0.5032120169950076,
)

STD_MEANS_SDS = {
    "eps_W": (2.0281149739793182e-11, 0.22477801919449514),
    "eps_WC_W": (1.1430287746600277e-11, 0.05153027666284761),
    "eps_HC_W": (-1.1953348846736944e-11, 0.03643570613705612),
}

OMRI_WEIGHTS = (0.8498601845878264, 0.43975113689015527, -0.2904420841685332)
OMRI_RAW_MU = -1.2657841387285929e-16
OMRI_RAW_SD = 1.002439473743563

OMRI_CLINICAL_LOGIT = (
    0.4320410853671007,
    (-0.3138389819332594, 0.8929208353170849, 2.1671679487001714, 1.733916652366827),
    -0.4999862728470963,
    (-0.03928922385254362, -0.11491325987870353, 0.4422972316961059, 0.6547199142337606),
    0.9784220438193053,
)


# Age basis on which the OMRI-Clinical logit was estimated (fasting subsample). Same knots as
# SPLINE_SEGMENTS but a different patsy centring constraint: the two must not be interchanged.
# Before the 2026-12 audit the clinical logit was evaluated on SPLINE_SEGMENTS, which shifted
# OMRI-Clinical by up to 3.8 percentage points from the fitted model (audit defect D1).
CLINICAL_SPLINE_SEGMENTS = (
    (
        18.0,
        33.5,
        (
            (-0.4268945619836838, -0.4045142933352057, -0.7554105363835729, -0.2497574535981592),
            (0.12443650612147633, -0.007987726966691018, 0.043630339404162326, 0.01098777343179476),
            (-3.7190162577261285e-18, 9.485430942336219e-18, 2.6390274421106115e-17, 5.4873464450135835e-18),
            (-0.00017750152256253832, 0.00010138470354930478, -5.4361152867109924e-05, -3.665138429336873e-06),
        ),
    ),
    (
        33.5,
        49.0,
        (
            (0.8408778005666266, -0.15078009838924733, -0.2815744137520595, -0.093095482773886),
            (-0.003497716265472869, 0.06508529811647056, 0.0044495384751937, 0.008346124908850434),
            (-0.008253820799158075, 0.0047143887150427, -0.0025277936083205554, -0.00017042893696415234),
            (0.0002807659092092731, -0.0003044004563726802, 0.00014852709034489736, -2.243329414739687e-05),
        ),
    ),
    (
        49.0,
        64.5,
        (
            (-0.15078009838924752, 0.8571246617302409, -0.26681266322746605, -0.08821488203547935),
            (-0.057004131976789676, -0.008165280647814561, 0.03313883698334125, -0.013105968893774592),
            (0.004801793979073097, -0.009440232506286964, 0.004378716092717198, -0.0012135771148181053),
            (-0.00010764627523611385, 0.0003412145640546102, -0.00021404729477671953, 0.00011229763368435858),
        ),
    ),
    (
        64.5,
        80.0,
        (
            (-0.28157441375205955, -0.266812663227466, 0.5017404814529741, -0.1647369510876945),
            (0.014265428498047227, -0.054882091300350454, 0.014604448147254026, 0.030211660024865503),
            (-0.00020375781940619063, 0.006426244722252357, -0.005574483114400248, 0.004008262851504577),
            (4.38188858938041e-06, -0.00013819881123123347, 0.00011988135729893011, -8.61992011076256e-05),
        ),
    ),
)


def _eval_age_spline(age: float, segments=SPLINE_SEGMENTS) -> tuple[float, float, float, float]:
    """Evaluate a centered 4-df natural cubic spline basis for age (piecewise-cubic form)."""
    if age <= KNOTS[0]:
        a, _, c = segments[0]
        dx = age - a
        return tuple(c[0][j] + c[1][j] * dx for j in range(4))  # type: ignore[return-value]
    if age >= KNOTS[-1]:
        a, b, c = segments[-1]
        dx_end = b - a
        dx_ext = age - b
        out = []
        for j in range(4):
            val_end = c[0][j] + c[1][j] * dx_end + c[2][j] * dx_end**2 + c[3][j] * dx_end**3
            slope_end = c[1][j] + 2.0 * c[2][j] * dx_end + 3.0 * c[3][j] * dx_end**2
            out.append(val_end + slope_end * dx_ext)
        return tuple(out)  # type: ignore[return-value]
    for a, b, c in segments:
        if a <= age <= b:
            dx = age - a
            return tuple(
                c[0][j] + c[1][j] * dx + c[2][j] * dx**2 + c[3][j] * dx**3 for j in range(4)
            )  # type: ignore[return-value]
    raise RuntimeError(f"Age {age} fell outside spline segments")


def _norm_cdf(z: float) -> float:
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


def _sigmoid(eta: float) -> float:
    if eta >= 0:
        z = math.exp(-eta)
        return 1.0 / (1.0 + z)
    z = math.exp(eta)
    return z / (1.0 + z)


def _eval_age_sex_block(
    intercept: float,
    b_age: tuple[float, float, float, float],
    b_female: float,
    b_int: tuple[float, float, float, float],
    spline_vals: tuple[float, float, float, float],
    female: float,
) -> float:
    return (
        intercept
        + sum(b_age[j] * spline_vals[j] for j in range(4))
        + b_female * female
        + female * sum(b_int[j] * spline_vals[j] for j in range(4))
    )


def compute_omri(
    age: float,
    sex: Literal["M", "F", "male", "female", 1, 2],
    weight_kg: float,
    height_cm: float,
    waist_cm: float,
    hip_cm: float,
) -> dict[str, float | str]:
    """Compute OMRI-Anthro (0-100), OMRI-Clinical (0-100), residual z-scores, and comparators.

    Sex accepts "M"/"F"/"male"/"female" or NHANES RIAGENDR codes 1 (male) / 2 (female).

    NHANES RIDAGEYR is top-coded at 80 (everyone aged >= 80 is recorded as 80), so the age terms at 80
    describe the pooled 80+ group and ages above 80 are evaluated at 80.

    Invalid input raises OMRIInputError (a ValueError) and produces no score: missing or non-numeric
    values, booleans, non-finite numbers, unrecognized sex, ages < 18 or > 120, and measurements or
    measurement combinations (BMI, WHtR, WHR) outside HARD_LIMITS. Valid but unusual input returns a
    score plus warning codes in result["warnings"].
    """
    values = {"age": age, "weight_kg": weight_kg, "height_cm": height_cm, "waist_cm": waist_cm, "hip_cm": hip_cm}
    for name, x in values.items():
        if x is None or (isinstance(x, str) and not x.strip()):
            raise OMRIInputError("missing", f"{name} is missing.")
        if isinstance(x, bool) or not isinstance(x, numbers.Real):
            raise OMRIInputError("not_a_number", f"{name} must be a number, got {x!r}.")
        if not math.isfinite(float(x)):
            raise OMRIInputError("not_finite", f"{name} must be a finite number.")
    age, weight_kg, height_cm, waist_cm, hip_cm = (float(values[k]) for k in values)
    for name in ("weight_kg", "height_cm", "waist_cm", "hip_cm"):
        if values[name] <= 0:
            raise OMRIInputError("not_positive", f"{name} must be greater than zero.")
    if age < HARD_LIMITS["age"][0]:
        raise OMRIInputError("age_below_18", "OMRI is calibrated for adults aged 18 years or older.")
    if age > HARD_LIMITS["age"][1]:
        raise OMRIInputError("age_above_120", "Age above 120 years is not plausible.")
    for name in ("weight_kg", "height_cm", "waist_cm", "hip_cm"):
        lo, hi = HARD_LIMITS[name]
        if not lo <= float(values[name]) <= hi:
            raise OMRIInputError(f"{name}_out_of_range", f"{name} must be between {lo:g} and {hi:g}.")

    if sex is None or (isinstance(sex, str) and not sex.strip()):
        raise OMRIInputError("missing", "sex is missing.")
    if isinstance(sex, str):
        s_norm = sex.strip().lower()
        if s_norm in ("f", "female", "2"):
            female = 1.0
        elif s_norm in ("m", "male", "1"):
            female = 0.0
        else:
            raise OMRIInputError("sex_unrecognized", f"Unrecognized sex: {sex}")
    elif not isinstance(sex, bool) and sex in (1, 2):
        female = 1.0 if sex == 2 else 0.0
    else:
        raise OMRIInputError("sex_unrecognized", f"Unrecognized sex code: {sex}")

    ratios = {"BMI": weight_kg / (height_cm / 100.0) ** 2, "WHtR": waist_cm / height_cm, "WHR": waist_cm / hip_cm}
    for name, val in ratios.items():
        lo, hi = HARD_LIMITS[name]
        if not lo <= val <= hi:
            raise OMRIInputError(f"{name}_implausible",
                                 f"{name} {val:.3g} is implausible (allowed {lo:g}-{hi:g}); check the units and entries.")

    age_eval = min(age, AGE_CAP)
    sp = _eval_age_spline(age_eval)

    ln_w = math.log(weight_kg)
    ln_h = math.log(height_cm)
    ln_wc = math.log(waist_cm)
    ln_hc = math.log(hip_cm)

    # 1. Expected log anthropometrics & residuals
    pred_ln_w = _eval_age_sex_block(*EQ_LN_W[:4], sp, female) + EQ_LN_W[4] * ln_h
    pred_ln_wc = _eval_age_sex_block(*EQ_LN_WC[:4], sp, female) + EQ_LN_WC[4] * ln_h + EQ_LN_WC[5] * ln_w
    pred_ln_hc = _eval_age_sex_block(*EQ_LN_HC[:4], sp, female) + EQ_LN_HC[4] * ln_h + EQ_LN_HC[5] * ln_w

    eps_w = ln_w - pred_ln_w
    eps_wc = ln_wc - pred_ln_wc
    eps_hc = ln_hc - pred_ln_hc

    z_eps_w = (eps_w - STD_MEANS_SDS["eps_W"][0]) / STD_MEANS_SDS["eps_W"][1]
    z_eps_wc = (eps_wc - STD_MEANS_SDS["eps_WC_W"][0]) / STD_MEANS_SDS["eps_WC_W"][1]
    z_eps_hc = (eps_hc - STD_MEANS_SDS["eps_HC_W"][0]) / STD_MEANS_SDS["eps_HC_W"][1]

    # 2. Composite OMRI-Anthro
    raw_lin = OMRI_WEIGHTS[0] * z_eps_w + OMRI_WEIGHTS[1] * z_eps_wc + OMRI_WEIGHTS[2] * z_eps_hc
    z_omri = (raw_lin - OMRI_RAW_MU) / OMRI_RAW_SD
    omri_anthro = 100.0 * _norm_cdf(z_omri)

    # 3. Composite OMRI-Clinical: cross-sectional probability (%) that >=2 non-waist MetS traits are
    #    present NOW. Not a prediction of future diabetes, CVD or mortality. In temporal validation
    #    (2017-2020) it under-predicted by ~3 points on average (O/E 1.07); see audit section 12.
    sp_clin = _eval_age_spline(age_eval, CLINICAL_SPLINE_SEGMENTS)
    eta_clin = _eval_age_sex_block(*OMRI_CLINICAL_LOGIT[:4], sp_clin, female) + OMRI_CLINICAL_LOGIT[4] * z_omri
    omri_clinical = 100.0 * _sigmoid(eta_clin)

    # Reference-population quarter bands of a percentile-like score; descriptive, NOT clinical thresholds.
    if omri_anthro < 25.0:
        tier = "Lowest quarter (<25)"
    elif omri_anthro < 50.0:
        tier = "Second quarter (25-50)"
    elif omri_anthro < 75.0:
        tier = "Third quarter (50-75)"
    else:
        tier = "Highest quarter (>=75)"

    warnings = []
    if age > AGE_CAP:
        warnings.append("age_above_80")
    for name, val in {"weight_kg": weight_kg, "height_cm": height_cm, "waist_cm": waist_cm, "hip_cm": hip_cm, **ratios}.items():
        lo, hi = DERIVATION_RANGE[name]
        if not lo <= val <= hi:
            warnings.append(f"outside_derivation_range:{name}")
    if max(abs(z_eps_w), abs(z_eps_wc), abs(z_eps_hc)) > COMPONENT_Z_WARN:
        warnings.append("component_beyond_4sd")

    # 4. Traditional comparators
    h_m = height_cm / 100.0
    wc_m = waist_cm / 100.0
    bmi = weight_kg / (h_m**2)
    whtr = waist_cm / height_cm
    whr = waist_cm / hip_cm
    absi = wc_m / ((bmi ** (2.0 / 3.0)) * (h_m**0.5))
    hi = hip_cm * ((height_cm / 166.0) ** 0.310) * ((weight_kg / 73.0) ** -0.482)

    return {
        "z_eps_W": z_eps_w,
        "z_eps_WC_W": z_eps_wc,
        "z_eps_HC_W": z_eps_hc,
        "Z_OMRI": z_omri,
        "OMRI_Anthro_0_100": omri_anthro,
        "OMRI_Clinical_0_100": omri_clinical,
        "OMRI_Tier": tier,
        "expected_weight_kg": math.exp(pred_ln_w),
        "expected_waist_cm": math.exp(pred_ln_wc),
        "expected_hip_cm": math.exp(pred_ln_hc),
        "BMI": bmi,
        "WHtR": whtr,
        "WHR": whr,
        "ABSI": absi,
        "Hip_Index": hi,
        "age_evaluated": age_eval,
        "warnings": warnings,
    }


def main() -> None:
    p = argparse.ArgumentParser(description="Compute OMRI-Anthro & OMRI-Clinical scores. OMRI-Clinical is the "
                                "cross-sectional probability (%) of current non-waist MetS clustering, not a forecast.")
    p.add_argument("--age", type=float, required=True, help="Age in years (18-120; ages above 80 are evaluated at 80)")
    p.add_argument("--sex", type=str, required=True, help="Sex: M/F (or male/female)")
    p.add_argument("--weight", type=float, required=True, help="Weight in kg")
    p.add_argument("--height", type=float, required=True, help="Height in cm")
    p.add_argument("--waist", type=float, required=True, help="Waist circumference in cm")
    p.add_argument("--hip", type=float, required=True, help="Hip circumference in cm")
    p.add_argument("--json", action="store_true", help="Print results as JSON")
    args = p.parse_args()
    try:
        res = compute_omri(args.age, args.sex, args.weight, args.height, args.waist, args.hip)
    except ValueError as exc:
        p.error(str(exc))
    if args.json:
        print(json.dumps(res, indent=2))
        return
    for k, v in res.items():
        if k == "warnings":
            print(f"warnings: {', '.join(v) if v else 'none'}")
        else:
            print(f"{k}: {v:.4f}" if isinstance(v, float) else f"{k}: {v}")


if __name__ == "__main__":
    main()
