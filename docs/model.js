// LAD CTO model: penalised (ridge) logistic regression for technical failure of LAD CTO-PCI.
// Coefficients are the pooled estimates from R/03_final_model.R (tables/model_coefficients.csv).
const LADCTO = (() => {
  const B = {
    intercept: -4.04095847386636,
    age: 0.00630745545940077,
    diam: -0.229224563903547,
    diam_s2: 0.0188656448387309,
    cto_len: 0.0225693749680736,
    len_s2: -0.00419483016092265,
    ostial: 1.19009350955716,
    calc_sev: 1.0089894650643,
    stump_blunt: 0.398508830232435,
    stump_none: 0.587707349992598,
    bend45: 0.230618204715175,
    opac_poor: 0.973101929304444,
    tort_ms: -0.00402896426133025,
    prior_cabg: 0.455097098784761,
    cc2: -0.154693535856982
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
  // cc 0-3 (Werner CC0 to CC3)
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
    cc2: +(x.cc >= 2)
  });

  const linearPredictor = (x) => {
    const t = terms(x);
    return Object.keys(t).reduce((s, k) => s + B[k] * t[k], B.intercept);
  };
  const failureRisk = (x) => 1 / (1 + Math.exp(-linearPredictor(x)));

  return { B, KNOTS_LEN, KNOTS_DIAM, rcs, terms, linearPredictor, failureRisk };
})();

if (typeof module !== "undefined") module.exports = LADCTO;
