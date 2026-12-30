// The laboratory in the browser. Same definitions and formulas as src/trop2lab (Python);
// tests/test_web.py checks that both give the same numbers. All patients are simulated.

export const PUBLISHED = { cutoff: 0.56, quantile: 0.75 };
const Z75 = 0.6744897501960817;

export const logit = (p) => Math.log(p / (1 - p));
export const expit = (x) => 1 / (1 + Math.exp(-x));

/** Seeded random numbers, so that a trial can be shown again. */
export function random(seed) {
  let a = seed >>> 0;
  const uniform = () => {
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  let spare = null;
  const normal = () => {
    if (spare !== null) { const s = spare; spare = null; return s; }
    const r = Math.sqrt(-2 * Math.log(1 - uniform()));
    const angle = 2 * Math.PI * uniform();
    spare = r * Math.sin(angle);
    return r * Math.cos(angle);
  };
  const exponential = (rate) => -Math.log(1 - uniform()) / rate;
  return { uniform, normal, exponential };
}

/** Inverse of the normal distribution (Acklam), with one Newton-type refinement. */
export function normalQuantile(p) {
  const a = [-39.69683028665376, 220.9460984245205, -275.9285104469687, 138.357751867269,
    -30.66479806614716, 2.506628277459239];
  const b = [-54.47609879822406, 161.5858368580409, -155.6989798598866, 66.80131188771972,
    -13.28068155288572];
  const c = [-0.007784894002430293, -0.3223964580411365, -2.400758277161838, -2.549732539343734,
    4.374664141464968, 2.938163982698783];
  const d = [0.007784695709041462, 0.3224671290700398, 2.445134137142996, 3.754408661907416];
  const poly = (k, x) => k.reduce((s, v) => s * x + v, 0);
  let x;
  if (p < 0.02425 || p > 1 - 0.02425) {
    const q = Math.sqrt(-2 * Math.log(Math.min(p, 1 - p)));
    x = poly(c, q) / (poly(d, q) * q + 1);
    if (p > 0.5) x = -x;
  } else {
    const q = p - 0.5;
    x = (poly(a, q * q) * q) / (poly(b, q * q) * q * q + 1);
  }
  const e = normalCdf(x) - p;
  const u = e * Math.sqrt(2 * Math.PI) * Math.exp((x * x) / 2);
  return x - u / (1 + (x * u) / 2);
}

/** Complementary error function, relative error below 1.2e-7 (Numerical Recipes). */
function erfc(x) {
  const z = Math.abs(x);
  const t = 1 / (1 + 0.5 * z);
  const k = [0.17087277, -0.82215223, 1.48851587, -1.13520398, 0.27886807, -0.18628806,
    0.09678418, 0.37409196, 1.00002368, -1.26551223];
  const r = t * Math.exp(-z * z + k.reduce((s, v) => s * t + v, 0));
  return x >= 0 ? r : 2 - r;
}
export const normalCdf = (x) => 0.5 * erfc(-x / Math.SQRT2);
export const twoSidedP = (z) => erfc(Math.abs(z) / Math.SQRT2);

// --- Score -------------------------------------------------------------------------------

export const cellNmr = (membrane, cytoplasm) => {
  const total = membrane + cytoplasm;
  return total > 0 ? membrane / total : NaN;
};

/** Smallest ratio that at least `quantile` of the scored cells do not exceed. */
export function patientScore(cells, quantile = PUBLISHED.quantile) {
  const x = Float64Array.from(cells).filter((v) => !Number.isNaN(v))
    .map((v) => Math.round(v * 1000) / 1000).sort();
  if (!x.length) return NaN;
  return x[Math.max(Math.ceil(quantile * x.length - 1e-9) - 1, 0)];
}

// --- Simulated patients ------------------------------------------------------------------

export const TRUTH = {
  hrNegative: 1, hrPositive: 1, hrMarkerControl: 1, boundary: 0.56, prevalence: 0.66, width: 0,
  controlMedian: 4.2, scoreSpread: 0.35, cellSpread: 0.3,
};
export const ASSAY = { cells: 150, gain: 1, offset: 0, bleed: 0, cellNoise: 0, sectionSd: 0 };
export const DESIGN = { n: 221, accrual: 12, followUp: 12, dropout: 0.01 };

/** One simulated two-arm trial. With `keepCells`, optical densities are kept for drawing. */
export function simulateTrial(seed, truthIn = {}, designIn = {}, assayIn = {}, keepCells = false) {
  const truth = { ...TRUTH, ...truthIn };
  const design = { ...DESIGN, ...designIn };
  const assay = { ...ASSAY, ...assayIn };
  const rng = random(seed);
  const { n } = design;
  const edge = logit(truth.boundary);
  const centre = edge - normalQuantile(truth.prevalence) * truth.scoreSpread;

  const arm = Array.from({ length: n }, (_, i) => i % 2);
  for (let i = n - 1; i > 0; i--) {
    const j = Math.floor(rng.uniform() * (i + 1));
    [arm[i], arm[j]] = [arm[j], arm[i]];
  }
  const trial = { n, treated: arm, score: [], trueScore: [], time: [], event: [], patients: [] };
  const base = Math.log(2) / truth.controlMedian;
  for (let i = 0; i < n; i++) {
    const s = centre + truth.scoreSpread * rng.normal();
    const middle = s - Z75 * truth.cellSpread + assay.sectionSd * rng.normal();
    const level = 0.35 * Math.exp(0.4 * rng.normal());
    const cells = new Float64Array(assay.cells);
    const drawn = [];
    for (let k = 0; k < assay.cells; k++) {
      const r = expit(middle + truth.cellSpread * rng.normal());
      const od = 2 * level * Math.exp(0.25 * rng.normal());
      let m = od * r;
      let c = od * (1 - r);
      [m, c] = [(1 - assay.bleed) * m + assay.bleed * c, (1 - assay.bleed) * c + assay.bleed * m];
      m = assay.gain * m + assay.offset;
      c = assay.gain * c + assay.offset;
      if (assay.cellNoise) {
        m += assay.cellNoise * rng.normal();
        c += assay.cellNoise * rng.normal();
      }
      m = Math.max(m, 0);
      c = Math.max(c, 0);
      cells[k] = cellNmr(m, c);
      if (keepCells && k < 24) drawn.push([m, c]);
    }
    const benefit = truth.width > 0 ? expit((edge - s) / (truth.width / 4)) : Number(s <= edge);
    const drug = (1 - benefit) * Math.log(truth.hrNegative) + benefit * Math.log(truth.hrPositive);
    const hazard = base * Math.exp(benefit * Math.log(truth.hrMarkerControl) + drug * arm[i]);
    const progression = rng.exponential(hazard);
    const analysis = design.accrual + design.followUp - design.accrual * rng.uniform();
    const censored = Math.min(analysis, rng.exponential(design.dropout));
    trial.trueScore.push(expit(s));
    trial.score.push(patientScore(cells));
    trial.time.push(Math.min(progression, censored));
    trial.event.push(progression <= censored);
    if (keepCells) trial.patients.push({ cells, drawn });
  }
  return trial;
}

// --- Survival statistics -----------------------------------------------------------------

/** Kaplan-Meier steps: [{ time, survival, atRisk }], starting at time 0. */
export function kaplanMeier(time, event) {
  const order = time.map((_, i) => i).sort((a, b) => time[a] - time[b]);
  const steps = [{ time: 0, survival: 1, atRisk: time.length }];
  let s = 1;
  for (let i = 0; i < order.length;) {
    const t = time[order[i]];
    const atRisk = order.length - i;
    let deaths = 0;
    for (; i < order.length && time[order[i]] === t; i++) deaths += event[order[i]] ? 1 : 0;
    if (deaths) {
      s *= 1 - deaths / atRisk;
      steps.push({ time: t, survival: s, atRisk });
    }
  }
  return steps;
}

export function medianSurvival(time, event) {
  const hit = kaplanMeier(time, event).find((p) => p.survival <= 0.5 + 1e-12);
  return hit ? hit.time : Infinity;
}

function inverse3(m) {
  const [[a, b, c], [, d, e], [, , f]] = m; // symmetric
  const A = d * f - e * e;
  const B = c * e - b * f;
  const C = b * e - c * d;
  const det = a * A + b * B + c * C;
  return [[A / det, B / det, C / det],
    [B / det, (a * f - c * c) / det, (b * c - a * e) / det],
    [C / det, (b * c - a * e) / det, (a * d - b * b) / det]];
}

/**
 * Cox model with treatment, marker and their interaction for one definition of positive.
 * Breslow ties; simulated times are never tied. Returns null when no finite estimate exists, for
 * example when a group has no events.
 */
export function interactionFit(trial, positive) {
  const order = trial.order ??= trial.time.map((_, i) => i)
    .sort((a, b) => trial.time[b] - trial.time[a]);
  const count = [0, 0, 0, 0];
  const deaths = [0, 0, 0, 0];
  const risk = [];
  for (let i = 0; i < order.length;) {
    const t = trial.time[order[i]];
    let d = 0;
    for (; i < order.length && trial.time[order[i]] === t; i++) {
      const g = (trial.treated[order[i]] ? 1 : 0) + (positive[order[i]] ? 2 : 0);
      count[g]++;
      if (trial.event[order[i]]) { deaths[g]++; d++; }
    }
    if (d) risk.push([d, ...count]);
  }
  if (deaths.some((d) => d === 0)) return null;
  const seen = [deaths[1] + deaths[3], deaths[2] + deaths[3], deaths[3]];
  let b = [0, 0, 0];
  let cov;
  for (let iter = 0; iter < 40; iter++) {
    const w = [1, Math.exp(b[0]), Math.exp(b[1]), Math.exp(b[0] + b[1] + b[2])];
    const grad = [...seen];
    const info = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
    for (const [d, r0, r1, r2, r3] of risk) {
      const total = r0 + r1 * w[1] + r2 * w[2] + r3 * w[3];
      const both = (r3 * w[3]) / total;
      const t = (r1 * w[1]) / total + both;
      const m = (r2 * w[2]) / total + both;
      grad[0] -= d * t; grad[1] -= d * m; grad[2] -= d * both;
      info[0][0] += d * t * (1 - t); info[1][1] += d * m * (1 - m);
      info[2][2] += d * both * (1 - both); info[0][1] += d * (both - t * m);
      info[0][2] += d * both * (1 - t); info[1][2] += d * both * (1 - m);
    }
    cov = inverse3(info);
    const step = cov.map((row) => row.reduce((s, v, j) => s + v * grad[j], 0));
    b = b.map((v, j) => v + Math.max(-2, Math.min(2, step[j])));
    if (Math.max(...step.map(Math.abs)) < 1e-10) break;
  }
  const usable = b.every((v) => Math.abs(v) < 8) && [0, 1, 2].every((j) => cov[j][j] > 0
    && Number.isFinite(cov[j][j]));
  return usable ? { beta: b, cov } : null;
}

/** All that is reported about one cut-off on one trial. */
export function evaluate(trial, cutoff) {
  const positive = trial.score.map((s) => s <= cutoff);
  const nPositive = positive.filter(Boolean).length;
  const out = { cutoff, positive, nPositive, prevalence: nPositive / trial.n, fit: null };
  const fit = interactionFit(trial, positive);
  if (!fit) return out;
  const { beta: b, cov: c } = fit;
  const range = (mid, variance) => {
    const h = 1.959964 * Math.sqrt(variance);
    return [Math.exp(mid), Math.exp(mid - h), Math.exp(mid + h)];
  };
  const z = b[2] / Math.sqrt(c[2][2]);
  return { ...out, fit, z, p: twoSidedP(z), ratio: range(b[2], c[2][2]),
    hrNegative: range(b[0], c[0][0]), hrMarkerControl: range(b[1], c[1][1]),
    hrPositive: range(b[0] + b[2], c[0][0] + c[2][2] + 2 * c[0][2]) };
}

/** Interaction z at every cut-off that calls 20% to 80% of patients positive. */
export function scanCutoffs(trial, low = 0.2, high = 0.8) {
  const sorted = [...trial.score].sort((a, b) => a - b);
  return [...new Set(sorted)].flatMap((cutoff) => {
    const share = sorted.filter((s) => s <= cutoff).length / trial.n;
    if (share < low - 1e-12 || share > high + 1e-12) return [];
    const fit = interactionFit(trial, trial.score.map((s) => s <= cutoff));
    if (!fit) return [];
    const z = fit.beta[2] / Math.sqrt(fit.cov[2][2]);
    return [{ cutoff, share, z, p: twoSidedP(z) }];
  });
}

/** The published search rule: the smallest interaction p-value wins. */
export const bestCutoff = (scan) =>
  scan.reduce((best, c) => (!best || Math.abs(c.z) > Math.abs(best.z) ? c : best), null);

// --- Sample size -------------------------------------------------------------------------

const zSum = (alpha, power) => normalQuantile(1 - alpha / 2) + normalQuantile(power);

export const eventsForEffect = (hr, power = 0.8, alpha = 0.05) =>
  Math.ceil((4 * zSum(alpha, power) ** 2) / Math.log(hr) ** 2);

export const eventsForInteraction = (ratio, share, power = 0.8, alpha = 0.05) =>
  Math.ceil((4 * zSum(alpha, power) ** 2) / (share * (1 - share) * Math.log(ratio) ** 2));
