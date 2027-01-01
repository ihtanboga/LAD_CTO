// LAD-TOP score: penalised (ridge) logistic regression for technical failure of LAD CTO-PCI.
// Coefficients are the pooled estimates from R/03_final_model.R (tables/model_coefficients.csv).
const LADTOP = (() => {
  const B = {
    intercept: -4.664028387403,
    age: 0.00709422031393019,
    diam: -0.390228323473251,
    diam_s2: 0.147419291762335,
    cto_len: 0.0253203898790449,
    len_s2: -0.00845668950628706,
    ostial: 1.2544844308104,
    calc_sev: 1.00449273859951,
    stump_blunt: 0.430653453824334,
    stump_none: 0.717749200592003,
    bend45: 0.284185123972582,
    opac_poor: 1.04823424250398,
    tort_ms: -0.00979821962368703,
    prior_cabg: 0.592492355364549,
    cc2: -0.154318371765833,
    ic_abs: 1.62513766508461
  };
  const KNOTS_LEN = [12, 25, 40];
  const KNOTS_DIAM = [2.5, 3.0, 3.5];
  const cube = (v) => Math.max(v, 0) ** 3;

  // Same term as Hmisc::rcspline.eval(x, knots, inclx = FALSE, norm = 2) for three knots
  const rcs = (x, [k1, k2, k3]) =>
    (cube(x - k1) - cube(x - k2) * (k3 - k1) / (k3 - k2) + cube(x - k3) * (k2 - k1) / (k3 - k2)) /
    (k3 - k1) ** 2;

  // x: age (years), diam (mm), cto_len (mm), ostial 0/1, prior_cabg 0/1, bend45 0/1,
  // calc 0-3 (none, mild, moderate, severe), stump 0-2 (tapered, blunt, none),
  // tort 0-3 (straight, slight, moderate, severe), opac 0-2 (good, faint, not visible),
  // cc 0-2 (Werner CC0 to CC2), ic 0/1 (interventional collaterals: 0 favourable, CC score >=2; 1 unfavourable, CC score <2)
  const terms = (x) => ({
    age: x.age,
    diam: x.diam,
    diam_s2: rcs(x.diam, KNOTS_DIAM),
    cto_len: x.cto_len,
    len_s2: rcs(x.cto_len, KNOTS_LEN),
    ostial: x.ostial,
    calc_sev: +(x.calc === 3),
    stump_blunt: +(x.stump === 1),
    stump_none: +(x.stump === 2),
    bend45: x.bend45,
    opac_poor: +(x.opac >= 1),
    tort_ms: +(x.tort >= 2),
    prior_cabg: x.prior_cabg,
    cc2: +(x.cc === 2),
    ic_abs: x.ic
  });

  const linearPredictor = (x) => {
    const t = terms(x);
    return Object.keys(t).reduce((s, k) => s + B[k] * t[k], B.intercept);
  };
  const failureRisk = (x) => 1 / (1 + Math.exp(-linearPredictor(x)));

  return { B, KNOTS_LEN, KNOTS_DIAM, rcs, terms, linearPredictor, failureRisk };
})();

if (typeof module !== "undefined") module.exports = LADTOP;
