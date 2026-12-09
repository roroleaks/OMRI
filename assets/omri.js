/*!
 * OMRI calculation engine (browser + Node).
 * Frozen parameters: NHANES Aug 2021–Aug 2023 derivation (see omri_frozen_spec.json).
 * Must stay numerically identical to omri_calculator.py — enforced by tests/test_omri.py.
 */
(function (root, factory) {
  const api = factory();
  if (typeof module === "object" && module.exports) module.exports = api;
  else root.OMRI = api;
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";

  const KNOTS = [18.0, 33.5, 49.0, 64.5, 80.0];
  const AGE_CAP = 80.0; // NHANES RIDAGEYR is top-coded at 80

  const SPLINE_SEGMENTS = [
    { a: 18.0, b: 33.5, c: [
      [-0.45885707601875014, -0.40071270752942584, -0.7319900690492045, -0.24879049550869764],
      [0.12512424953826706, -0.008928636938502089, 0.04111071692387787, 0.010471315743461707],
      [1.457167719820518e-16, -1.8973538018496328e-17, 2.6020852139652106e-17, 5.421010862427522e-18],
      [-0.00017710652916953784, 0.00010280394457115767, -5.121047623835723e-05, -2.831172940344351e-06]
    ] },
    { a: 33.5, b: 49.0, c: [
      [0.821046215513136, -0.1562775409862903, -0.2854753689312262, -0.09702803561827275],
      [-0.0025252813606843044, 0.06516730611116046, 0.004200766175079728, 0.008430747846707595],
      [-0.008235453606383876, 0.004780383422558911, -0.0023812871450837377, -0.00013164954172606642],
      [0.0002793825876338243, -0.0003058044518737951, 0.00014586057674879742, -2.32963833376211e-05]
    ] },
    { a: 49.0, b: 64.5, c: [
      [-0.15627754098628735, 0.8635252677849132, -0.24930117458343312, -0.08473306589538306],
      [-0.05645934312150573, -0.0070493664775560655, 0.03550987536917969, -0.01244125623739209],
      [0.0047558367185889325, -0.009439523589572679, 0.004401229673735354, -0.0012149313669255334],
      [-0.00010652016547349485, 0.0003395077118401157, -0.00021856288380364686, 0.0001113560955229298]
    ] },
    { a: 64.5, b: 80.0, c: [
      [-0.28547536893122155, -0.24930117458344866, 0.5445964638294587, -0.15478361826335146],
      [0.014197185889732178, -0.05497441444554682, 0.014418796753496192, 0.030155777236070172],
      [-0.00019735097592857602, 0.006347585010992786, -0.005761944423134248, 0.003963127074890711],
      [4.244107009216194e-06, -0.00013650720453747822, 0.00012391278329321187, -8.522853924496088e-05]
    ] }
  ];

  // Age basis on which the OMRI-Clinical logit was estimated (fasting subsample): same knots as
  // SPLINE_SEGMENTS, different patsy centring. Audit defect D1 (2026-12): the clinical logit was
  // previously evaluated on SPLINE_SEGMENTS, shifting OMRI-Clinical by up to 3.8 points.
  const CLINICAL_SPLINE_SEGMENTS = [
    { a: 18.0, b: 33.5, c: [
      [-0.4268945619836838, -0.4045142933352057, -0.7554105363835729, -0.2497574535981592],
      [0.12443650612147633, -0.007987726966691018, 0.043630339404162326, 0.01098777343179476],
      [-3.7190162577261285e-18, 9.485430942336219e-18, 2.6390274421106115e-17, 5.4873464450135835e-18],
      [-0.00017750152256253832, 0.00010138470354930478, -5.4361152867109924e-05, -3.665138429336873e-06]
    ] },
    { a: 33.5, b: 49.0, c: [
      [0.8408778005666266, -0.15078009838924733, -0.2815744137520595, -0.093095482773886],
      [-0.003497716265472869, 0.06508529811647056, 0.0044495384751937, 0.008346124908850434],
      [-0.008253820799158075, 0.0047143887150427, -0.0025277936083205554, -0.00017042893696415234],
      [0.0002807659092092731, -0.0003044004563726802, 0.00014852709034489736, -2.243329414739687e-05]
    ] },
    { a: 49.0, b: 64.5, c: [
      [-0.15078009838924752, 0.8571246617302409, -0.26681266322746605, -0.08821488203547935],
      [-0.057004131976789676, -0.008165280647814561, 0.03313883698334125, -0.013105968893774592],
      [0.004801793979073097, -0.009440232506286964, 0.004378716092717198, -0.0012135771148181053],
      [-0.00010764627523611385, 0.0003412145640546102, -0.00021404729477671953, 0.00011229763368435858]
    ] },
    { a: 64.5, b: 80.0, c: [
      [-0.28157441375205955, -0.266812663227466, 0.5017404814529741, -0.1647369510876945],
      [0.014265428498047227, -0.054882091300350454, 0.014604448147254026, 0.030211660024865503],
      [-0.00020375781940619063, 0.006426244722252357, -0.005574483114400248, 0.004008262851504577],
      [4.38188858938041e-06, -0.00013819881123123347, 0.00011988135729893011, -8.61992011076256e-05]
    ] }
  ];

  const EQ_W = {
    b0: -5.403837528647273,
    ba: [0.05501369669691769, 0.08424950072986093, 0.08442036571806, 0.005771068259889489],
    bf: 0.0006435188565774297,
    bi: [0.02281806860295177, -0.0043115459481768426, 0.02380407911304161, -0.03594159109214701],
    bh: 1.912181339745075
  };
  const EQ_WC = {
    b0: 5.735496514083934,
    ba: [-0.003464454732750255, 0.01864644363181256, 0.07146693255465664, 0.06998016152277842],
    bf: -0.017755110461393997,
    bi: [0.0005116127195705644, -0.005486989486438887, -0.0069463095872634995, -0.008925284931358135],
    bh: -0.790150422761144,
    bw: 0.664794164798252
  };
  const EQ_HC = {
    b0: 4.25300828726904,
    ba: [-0.007362352186078169, -0.014354547014459484, -0.02192648207177683, 0.0062334935673789005],
    bf: 0.0860602033469604,
    bi: [0.007391868553995096, 0.012067383333786097, 0.02682383548923184, 0.008083187920462365],
    bh: -0.3586720798721217,
    bw: 0.5032120169950076
  };
  const CLIN = {
    b0: 0.4320410853671007,
    ba: [-0.3138389819332594, 0.8929208353170849, 2.1671679487001714, 1.733916652366827],
    bf: -0.4999862728470963,
    bi: [-0.03928922385254362, -0.11491325987870353, 0.4422972316961059, 0.6547199142337606],
    bz: 0.9784220438193053
  };
  const STD = {
    wMu: 2.0281149739793182e-11, wSd: 0.22477801919449514,
    wcMu: 1.1430287746600277e-11, wcSd: 0.05153027666284761,
    hcMu: -1.1953348846736944e-11, hcSd: 0.03643570613705612
  };
  const WEIGHTS = [0.8498601845878264, 0.43975113689015527, -0.2904420841685332];
  const RAW_MU = -1.2657841387285929e-16;
  const RAW_SD = 1.002439473743563;

  function evalSpline(age, segments) {
    const SEG = segments || SPLINE_SEGMENTS;
    const poly = (seg, dx) => [0, 1, 2, 3].map(j =>
      seg.c[0][j] + seg.c[1][j] * dx + seg.c[2][j] * dx * dx + seg.c[3][j] * dx * dx * dx);
    if (age <= KNOTS[0]) {
      const seg = SEG[0], dx = age - seg.a;
      return [0, 1, 2, 3].map(j => seg.c[0][j] + seg.c[1][j] * dx);
    }
    if (age >= KNOTS[KNOTS.length - 1]) {
      const seg = SEG[SEG.length - 1];
      const dx = seg.b - seg.a, ext = age - seg.b;
      return [0, 1, 2, 3].map(j => {
        const v = seg.c[0][j] + seg.c[1][j] * dx + seg.c[2][j] * dx * dx + seg.c[3][j] * dx * dx * dx;
        const s = seg.c[1][j] + 2 * seg.c[2][j] * dx + 3 * seg.c[3][j] * dx * dx;
        return v + s * ext;
      });
    }
    for (const seg of SEG) {
      if (age >= seg.a && age <= seg.b) return poly(seg, age - seg.a);
    }
    throw new Error("Age fell outside spline segments: " + age);
  }

  // Double-precision erf: port of FDLIBM s_erf.c (Sun Microsystems), the algorithm behind glibc's erf
  // and therefore Python's math.erf. Replaces the Abramowitz-Stegun 7.1.26 approximation (abs error
  // 1.5e-7) used up to v1.1, which could flip a reference-quarter band within 1e-5 points of 25/50/75
  // relative to the Python calculator (audit Part 7).
  const ERF = {
    erx: 8.45062911510467529297e-01,
    pp: [1.28379167095512558561e-01, -3.25042107247001499370e-01, -2.84817495755985104766e-02,
      -5.77027029648944159157e-03, -2.37630166566501626084e-05],
    qq: [3.97917223959155352819e-01, 6.50222499887672944485e-02, 5.08130628187576562776e-03,
      1.32494738004321644526e-04, -3.96022827877536812320e-06],
    pa: [-2.36211856075265944077e-03, 4.14856118683748331666e-01, -3.72207876035701323847e-01,
      3.18346619901161753674e-01, -1.10894694282396677476e-01, 3.54783043256182359371e-02,
      -2.16637559486879084300e-03],
    qa: [1.06420880400844228286e-01, 5.40397917702171048937e-01, 7.18286544141962662868e-02,
      1.26171219808761642112e-01, 1.36370839120290507362e-02, 1.19844998467991074170e-02],
    ra: [-9.86494403484714822705e-03, -6.93858572707181764372e-01, -1.05586262253232909814e+01,
      -6.23753324503260060396e+01, -1.62396669462573470355e+02, -1.84605092906711035994e+02,
      -8.12874355063065934246e+01, -9.81432934416914548592e+00],
    sa: [1.96512716674392571292e+01, 1.37657754143519042600e+02, 4.34565877475229228821e+02,
      6.45387271733267880336e+02, 4.29008140027567833386e+02, 1.08635005541779435134e+02,
      6.57024977031928170135e+00, -6.04244152148580987438e-02],
    rb: [-9.86494292470009928597e-03, -7.99283237680523006574e-01, -1.77579549177547519889e+01,
      -1.60636384855821916062e+02, -6.37566443368389627722e+02, -1.02509513161107724954e+03,
      -4.83519191608651397019e+02],
    sb: [3.03380607434824582924e+01, 3.25792512996573918826e+02, 1.53672958608443695994e+03,
      3.19985821950859553908e+03, 2.55305040643316442583e+03, 4.74528541206955367215e+02,
      -2.24409524465858183362e+01]
  };
  const horner = (c, x) => { let r = 0; for (let i = c.length - 1; i >= 0; i--) r = r * x + c[i]; return r; };
  const _f64 = new Float64Array(1), _u32 = new Uint32Array(_f64.buffer);
  const _lowIdx = new Uint8Array(new Uint16Array([1]).buffer)[0] === 1 ? 0 : 1; // little-endian: low word first
  function erf(x) {
    if (Number.isNaN(x)) return NaN;
    const sign = x < 0 ? -1 : 1, ax = Math.abs(x);
    if (ax < 0.84375) {
      if (ax < 3.725290298461914e-9) return x + ERF.pp[0] * x; // |x| < 2^-28
      const z = x * x;
      const r = horner(ERF.pp, z), s = 1 + z * horner(ERF.qq, z);
      return x + x * (r / s);
    }
    if (ax < 1.25) {
      const s = ax - 1;
      const P = horner(ERF.pa, s), Q = 1 + s * horner(ERF.qa, s);
      return sign * (ERF.erx + P / Q);
    }
    if (ax >= 6) return sign * (1 - 1e-300);
    const s = 1 / (ax * ax);
    let R, S;
    if (ax < 1 / 0.35) { R = horner(ERF.ra, s); S = 1 + s * horner(ERF.sa, s); }
    else { R = horner(ERF.rb, s); S = 1 + s * horner(ERF.sb, s); }
    _f64[0] = ax; _u32[_lowIdx] = 0; const z = _f64[0]; // ax with the low 32 bits cleared
    const r = Math.exp(-z * z - 0.5625) * Math.exp((z - ax) * (z + ax) + R / S);
    return sign * (1 - r / ax);
  }
  const normCdf = z => 0.5 * (1 + erf(z / Math.SQRT2));
  const sigmoid = x => (x >= 0 ? 1 / (1 + Math.exp(-x)) : Math.exp(x) / (1 + Math.exp(x)));

  function evalBlock(eq, sp, female) {
    let s = eq.b0 + eq.bf * female;
    for (let j = 0; j < 4; j++) s += (eq.ba[j] + female * eq.bi[j]) * sp[j];
    return s;
  }

  // Input domain (audit Part 7) — must equal HARD_LIMITS / DERIVATION_RANGE in omri_calculator.py.
  const HARD_LIMITS = {
    age: [18, 120], weight_kg: [20, 350], height_cm: [100, 250], waist_cm: [40, 250], hip_cm: [50, 250],
    BMI: [10, 100], WHtR: [0.25, 1.5], WHR: [0.5, 2.0]
  };
  const DERIVATION_RANGE = {
    weight_kg: [27.9, 248.2], height_cm: [133.0, 200.7], waist_cm: [59.6, 187.0], hip_cm: [74.5, 187.1],
    BMI: [11.1, 70.0], WHtR: [0.366, 1.055], WHR: [0.667, 1.212]
  };
  const COMPONENT_Z_WARN = 4.0;

  class OMRIInputError extends RangeError {
    constructor(code, message, field) { super(message); this.name = "OMRIInputError"; this.code = code; this.field = field || null; }
  }

  /** Validate raw inputs. Throws OMRIInputError (with a .code shared with Python) or returns nothing. */
  function validate(p) {
    const fields = { age: p.age, weight_kg: p.weightKg, height_cm: p.heightCm, waist_cm: p.waistCm, hip_cm: p.hipCm };
    for (const [k, x] of Object.entries(fields)) {
      if (x === undefined || x === null || x === "") throw new OMRIInputError("missing", k + " is missing.", k);
      if (typeof x !== "number") throw new OMRIInputError("not_a_number", k + " must be a number.", k);
      if (!Number.isFinite(x)) throw new OMRIInputError("not_finite", k + " must be a finite number.", k);
    }
    for (const k of ["weight_kg", "height_cm", "waist_cm", "hip_cm"]) {
      if (fields[k] <= 0) throw new OMRIInputError("not_positive", k + " must be greater than zero.", k);
    }
    if (p.age < HARD_LIMITS.age[0]) throw new OMRIInputError("age_below_18", "OMRI is calibrated for adults aged 18 years or older.", "age");
    if (p.age > HARD_LIMITS.age[1]) throw new OMRIInputError("age_above_120", "Age above 120 years is not plausible.", "age");
    for (const k of ["weight_kg", "height_cm", "waist_cm", "hip_cm"]) {
      const [lo, hi] = HARD_LIMITS[k];
      if (!(fields[k] >= lo && fields[k] <= hi)) throw new OMRIInputError(k + "_out_of_range", `${k} must be between ${lo} and ${hi}.`, k);
    }
    if (p.female === undefined || p.female === null || p.female === "") throw new OMRIInputError("missing", "sex is missing.", "sex");
    if (p.female !== 0 && p.female !== 1) throw new OMRIInputError("sex_unrecognized", "Sex must be 0 (male) or 1 (female).", "sex");
    const hm = p.heightCm / 100;
    const ratios = { BMI: p.weightKg / (hm * hm), WHtR: p.waistCm / p.heightCm, WHR: p.waistCm / p.hipCm };
    const ratioFields = { BMI: ["weight", "height"], WHtR: ["waist", "height"], WHR: ["waist", "hip"] };
    for (const [k, v] of Object.entries(ratios)) {
      const [lo, hi] = HARD_LIMITS[k];
      if (!(v >= lo && v <= hi)) {
        const e = new OMRIInputError(k + "_implausible", `${k} ${v.toPrecision(3)} is implausible (allowed ${lo}–${hi}); check the units and entries.`, k);
        e.fields = ratioFields[k];
        throw e;
      }
    }
    return ratios;
  }

  function tierFor(anthro) {
    // Reference-population quarter bands of a percentile-like score (100 x Phi(Z_OMRI)).
    // Descriptive only: 25/50/75 are NOT clinically established thresholds.
    if (anthro < 25) return { key: "low", label: "Lowest quarter (<25)" };
    if (anthro < 50) return { key: "mod", label: "Second quarter (25–50)" };
    if (anthro < 75) return { key: "elev", label: "Third quarter (50–75)" };
    return { key: "high", label: "Highest quarter (≥75)" };
  }

  /**
   * One-decimal display of OMRI-Anthro that never contradicts its band: within 0.05 below a band edge
   * (25/50/75), toFixed(1) would print the edge itself (e.g. 24.96 -> "25.0" in the <25 band), so the
   * value is truncated instead ("24.9"). The band is always decided on the unrounded score.
   */
  function formatAnthro(anthro) {
    const s = anthro.toFixed(1);
    for (const b of [25, 50, 75]) {
      if (anthro < b && parseFloat(s) >= b) return (Math.floor(anthro * 10) / 10).toFixed(1);
    }
    return s;
  }

  /**
   * @param {{age:number, female:0|1, weightKg:number, heightCm:number, waistCm:number, hipCm:number}} p
   */
  function compute(p) {
    const ratios = validate(p);
    const { age, female, weightKg: w, heightCm: h, waistCm: wc, hipCm: hc } = p;

    const sp = evalSpline(Math.min(age, AGE_CAP));
    const lnW = Math.log(w), lnH = Math.log(h), lnWC = Math.log(wc), lnHC = Math.log(hc);
    const predW = evalBlock(EQ_W, sp, female) + EQ_W.bh * lnH;
    const predWC = evalBlock(EQ_WC, sp, female) + EQ_WC.bh * lnH + EQ_WC.bw * lnW;
    const predHC = evalBlock(EQ_HC, sp, female) + EQ_HC.bh * lnH + EQ_HC.bw * lnW;

    const zW = ((lnW - predW) - STD.wMu) / STD.wSd;
    const zWC = ((lnWC - predWC) - STD.wcMu) / STD.wcSd;
    const zHC = ((lnHC - predHC) - STD.hcMu) / STD.hcSd;

    const zOmri = (WEIGHTS[0] * zW + WEIGHTS[1] * zWC + WEIGHTS[2] * zHC - RAW_MU) / RAW_SD;
    const anthro = 100 * normCdf(zOmri);
    const spClin = evalSpline(Math.min(age, AGE_CAP), CLINICAL_SPLINE_SEGMENTS);
    const clinical = 100 * sigmoid(evalBlock(CLIN, spClin, female) + CLIN.bz * zOmri);

    const hm = h / 100, bmi = w / (hm * hm);
    const warnings = [];
    if (age > AGE_CAP) warnings.push("age_above_80");
    const vals = { weight_kg: w, height_cm: h, waist_cm: wc, hip_cm: hc, ...ratios };
    for (const [k, v] of Object.entries(vals)) {
      const [lo, hi] = DERIVATION_RANGE[k];
      if (!(v >= lo && v <= hi)) warnings.push("outside_derivation_range:" + k);
    }
    if (Math.max(Math.abs(zW), Math.abs(zWC), Math.abs(zHC)) > COMPONENT_Z_WARN) warnings.push("component_beyond_4sd");
    return {
      zW, zWC, zHC, zOmri, anthro, clinical,
      tier: tierFor(anthro),
      ageCapped: age > AGE_CAP,
      ageEvaluated: Math.min(age, AGE_CAP),
      warnings,
      expectedWeightKg: Math.exp(predW),
      expectedWaistCm: Math.exp(predWC),
      expectedHipCm: Math.exp(predHC),
      bmi,
      whtr: wc / h,
      whr: wc / hc,
      absi: (wc / 100) / (Math.pow(bmi, 2 / 3) * Math.sqrt(hm)),
      hipIndex: hc * Math.pow(h / 166, 0.310) * Math.pow(w / 73, -0.482)
    };
  }

  // Frozen parameters exposed read-only so tests can compare them with omri_frozen_spec.json.
  const deepFreeze = o => { Object.values(o).forEach(v => { if (v && typeof v === "object") deepFreeze(v); }); return Object.freeze(o); };
  const PARAMS = deepFreeze({
    KNOTS, SPLINE_SEGMENTS, CLINICAL_SPLINE_SEGMENTS, EQ_W, EQ_WC, EQ_HC, CLIN, STD, WEIGHTS, RAW_MU, RAW_SD
  });
  const LIMITS = deepFreeze({ AGE_CAP, HARD_LIMITS, DERIVATION_RANGE, COMPONENT_Z_WARN });

  return { compute, validate, evalSpline, tierFor, formatAnthro, erf, normCdf, OMRIInputError, PARAMS, LIMITS, AGE_CAP,
    CLINICAL_SPLINE_SEGMENTS, version: "1.2.0" };
});
