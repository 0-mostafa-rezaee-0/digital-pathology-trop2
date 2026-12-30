// Reads the fixture written by tests/test_web.py and prints what the browser code computes.
import { readFileSync } from "node:fs";
import * as lab from "../web/lab.mjs";

const f = JSON.parse(readFileSync(0, "utf8"));
const score = f.nmr.map((cells) => lab.patientScore(cells.map((v) => v ?? NaN)));
const trial = { n: score.length, score, treated: f.treated, time: f.time, event: f.event };
const scan = lab.scanCutoffs(trial);
const best = lab.bestCutoff(scan);
const e = lab.evaluate(trial, best.cutoff);

const big = lab.simulateTrial(7, f.truth, { n: 40000 }, { cells: 60 });
const bigE = lab.evaluate(big, 0.56);
const arm = (a, s) => {
  const keep = big.time.map((_, i) => i).filter((i) => big.treated[i] === a
    && bigE.positive[i] === s);
  return lab.medianSurvival(keep.map((i) => big.time[i]), keep.map((i) => big.event[i]));
};
console.log(JSON.stringify({
  score, scan, best,
  evaluated: [e.prevalence, ...e.hrPositive, e.hrNegative[0], e.hrMarkerControl[0], e.ratio[0],
    e.z, e.p],
  median: lab.medianSurvival(trial.time, trial.event),
  quantiles: [0.001, 0.2, 0.5, 0.8, 0.975].map(lab.normalQuantile),
  events: [lab.eventsForEffect(0.55), lab.eventsForEffect(0.75, 0.9),
    lab.eventsForInteraction(0.55, 0.64)],
  big: { positive: bigE.prevalence, hrPositive: bigE.hrPositive[0], hrNegative: bigE.hrNegative[0],
    marker: bigE.hrMarkerControl[0], events: big.event.filter(Boolean).length / big.n,
    medianDrugPositive: arm(1, true), medianControlNegative: arm(0, false) },
}));
