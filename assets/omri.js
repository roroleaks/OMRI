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

  function evalSpline(age) {
    const poly = (seg, dx) => [0, 1, 2, 3].map(j =>
      seg.c[0][j] + seg.c[1][j] * dx + seg.c[2][j] * dx * dx + seg.c[3][j] * dx * dx * dx);
    if (age <= KNOTS[0]) {
      const seg = SPLINE_SEGMENTS[0], dx = age - seg.a;
      return [0, 1, 2, 3].map(j => seg.c[0][j] + seg.c[1][j] * dx);
    }
    if (age >= KNOTS[KNOTS.length - 1]) {
      const seg = SPLINE_SEGMENTS[SPLINE_SEGMENTS.length - 1];
      const dx = seg.b - seg.a, ext = age - seg.b;
      return [0, 1, 2, 3].map(j => {
        const v = seg.c[0][j] + seg.c[1][j] * dx + seg.c[2][j] * dx * dx + seg.c[3][j] * dx * dx * dx;
        const s = seg.c[1][j] + 2 * seg.c[2][j] * dx + 3 * seg.c[3][j] * dx * dx;
        return v + s * ext;
      });
    }
    for (const seg of SPLINE_SEGMENTS) {
      if (age >= seg.a && age <= seg.b) return poly(seg, age - seg.a);
    }
    throw new Error("Age fell outside spline segments: " + age);
  }

  // Abramowitz & Stegun 7.1.26 (max abs error 1.5e-7) — ample for a 0.1-point display
  function erf(x) {
    const sign = x >= 0 ? 1 : -1, ax = Math.abs(x);
    const t = 1 / (1 + 0.3275911 * ax);
    const y = 1 - (((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t) * Math.exp(-ax * ax);
    return sign * y;
  }
  const normCdf = z => 0.5 * (1 + erf(z / Math.SQRT2));
  const sigmoid = x => (x >= 0 ? 1 / (1 + Math.exp(-x)) : Math.exp(x) / (1 + Math.exp(x)));

  function evalBlock(eq, sp, female) {
    let s = eq.b0 + eq.bf * female;
    for (let j = 0; j < 4; j++) s += (eq.ba[j] + female * eq.bi[j]) * sp[j];
    return s;
  }

  function tierFor(anthro) {
    if (anthro < 25) return { key: "low", label: "Low (<25)" };
    if (anthro < 50) return { key: "mod", label: "Moderate (25–50)" };
    if (anthro < 75) return { key: "elev", label: "Elevated (50–75)" };
    return { key: "high", label: "High (≥75)" };
  }

  /**
   * @param {{age:number, female:0|1, weightKg:number, heightCm:number, waistCm:number, hipCm:number}} p
   */
  function compute(p) {
    const { age, female, weightKg: w, heightCm: h, waistCm: wc, hipCm: hc } = p;
    if (![age, w, h, wc, hc].every(Number.isFinite)) throw new RangeError("All inputs must be numbers.");
    if (age < 18) throw new RangeError("OMRI is calibrated for adults aged 18 years or older.");
    if (Math.min(w, h, wc, hc) <= 0) throw new RangeError("All measurements must be positive.");
    if (female !== 0 && female !== 1) throw new RangeError("Sex must be 0 (male) or 1 (female).");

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
    const clinical = 100 * sigmoid(evalBlock(CLIN, sp, female) + CLIN.bz * zOmri);

    const hm = h / 100, bmi = w / (hm * hm);
    return {
      zW, zWC, zHC, zOmri, anthro, clinical,
      tier: tierFor(anthro),
      ageCapped: age > AGE_CAP,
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

  return { compute, evalSpline, tierFor, AGE_CAP, version: "1.0.0" };
});
