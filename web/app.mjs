import * as lab from "./lab.mjs";
import { cellSheet, formatP, scanChart, splitHistogram, survivalChart } from "./charts.mjs";

const $ = (id) => document.getElementById(id);
const pct = (x) => `${Math.round(x * 100)}%`;
const [LOW, HIGH] = [0.35, 0.75]; // of the score axis; it grows when a trial needs more
/** Charts are drawn at the width they get, so that their text stays readable on a phone. */
const room = (id) => Math.max(290, Math.min(720, $(id).clientWidth || 640));

const WORLDS = {
  useless: { name: "The score means nothing",
    text: "The drug helps everyone equally. The score is unrelated to anything.",
    set: { hrPositive: 0.75, hrNegative: 0.75, hrMarkerControl: 1, width: 0 } },
  prognostic: { name: "Prognostic only",
    text: "Low-ratio patients do better on any treatment. The drug helps everyone equally.",
    set: { hrPositive: 0.75, hrNegative: 0.75, hrMarkerControl: 0.5, width: 0 } },
  predictive: { name: "Predictive",
    text: "The drug helps only patients whose true score is at or below 0.56.",
    set: { hrPositive: 0.55, hrNegative: 1, hrMarkerControl: 1, width: 0 } },
  gradual: { name: "Predictive, no sharp edge",
    text: "The lower the true score, the more the drug helps. There is no single right cut-off.",
    set: { hrPositive: 0.55, hrNegative: 1, hrMarkerControl: 1, width: 1.5 } },
};
const TRUTH_SLIDERS = [
  ["hrPositive", "Drug effect in true positives (hazard ratio)", 0.3, 1.3, 0.05],
  ["hrNegative", "Drug effect in true negatives (hazard ratio)", 0.3, 1.3, 0.05],
  ["hrMarkerControl", "Positives versus negatives without the drug (hazard ratio)", 0.3, 1.3, 0.05],
  ["prevalence", "Share of patients who are truly positive", 0.2, 0.8, 0.01],
  ["n", "Patients per trial", 60, 1000, 1],
];
const ASSAY_SLIDERS = [
  ["gain", "Stain strength (1 is normal)", 0.5, 2, 0.05],
  ["offset", "Background stain added everywhere (OD)", 0, 0.2, 0.01],
  ["bleed", "Membrane and cytoplasm mixed up", 0, 0.3, 0.01],
  ["cellNoise", "Random error per cell (OD)", 0, 0.1, 0.01],
  ["sectionSd", "Difference between two cuts of one tumor", 0, 0.4, 0.05],
];
const SHARES = new Set(["prevalence", "bleed"]);

const state = {
  world: "predictive", hidden: false, truth: { ...lab.TRUTH, ...WORLDS.predictive.set },
  design: { n: 221 }, assay: { ...lab.ASSAY }, seed: 11, cutoff: 0.56, patient: 0, searched: false,
  locked: false, run: 0,
};

// --- Computing ---------------------------------------------------------------------------

const draw = (seed, keepCells = false) =>
  lab.simulateTrial(seed, state.truth, state.design, state.assay, keepCells);

function newTrialA() {
  state.locked = false;
  state.searched = false;
  state.run++; // stops a running batch
  state.trial = draw(state.seed, true);
  state.scan = lab.scanCutoffs(state.trial);
  const edges = state.scan.map((c) => c.cutoff);
  state.low = Math.min(LOW, Math.floor(Math.min(1, ...edges) * 20) / 20);
  state.high = Math.max(HIGH, Math.ceil(Math.max(0, ...edges) * 20) / 20);
  state.cutoff = Math.max(state.low, Math.min(state.high, state.cutoff));
  state.patient = 0;
  render();
}

function verdict(a, b) {
  if (!a.fit || !b.fit) return "One of the groups has too few events to judge. Try another cut-off.";
  const claimed = a.p < 0.05;
  const held = b.p < 0.05 && Math.sign(a.z) === Math.sign(b.z);
  if (claimed && held) return "It held. Trial B found the same pattern in new patients.";
  if (claimed && Math.sign(a.z) === Math.sign(b.z)) {
    return "Not confirmed. Trial B leans the same way, but the difference could be chance.";
  }
  if (claimed) return "It failed. The pattern from trial A is gone in new patients.";
  if (b.p < 0.05) return "Trial A was not convincing, yet trial B found a difference.";
  return "Neither trial shows a convincing difference between positives and negatives.";
}

// --- Drawing -----------------------------------------------------------------------------

const hr = (r) => `${r[0].toFixed(2)}<small>95% interval ${r[1].toFixed(2)} to ${r[2].toFixed(2)}</small>`;
const tile = (name, value) => `<div><dt>${name}</dt><dd>${value}</dd></div>`;

function trialBlock(trial, cutoff, name) {
  const e = lab.evaluate(trial, cutoff);
  const panel = (status) => {
    const curve = (arm) => { // an arm without patients gets no curve
      const keep = trial.time.map((_, i) => i)
        .filter((i) => trial.treated[i] === arm && e.positive[i] === status);
      const time = keep.map((i) => trial.time[i]);
      const event = keep.map((i) => trial.event[i]);
      return { n: keep.length, steps: keep.length ? lab.kaplanMeier(time, event) : [],
        median: lab.medianSurvival(time, event) };
    };
    const [control, drug] = [curve(0), curve(1)];
    const word = status ? "positive" : "negative";
    const months = (c) => (Number.isFinite(c.median) ? `${c.median.toFixed(1)}` : "not reached");
    const rows = [["Drug", drug], ["Control", control]].map(([arm, c]) =>
      `<tr><td>${arm}</td><td>${c.n}</td><td>${months(c)}</td></tr>`).join("");
    return `<figure><figcaption>${name}: called ${word} (${drug.n + control.n} simulated
      patients)</figcaption>${survivalChart({ drug: drug.steps, control: control.steps,
    label: `Kaplan-Meier curves, ${name}, called ${word}, simulated patients` })}
      <p class="legend"><span><i class="s1"></i>Drug</span><span><i class="s2"></i>Control</span></p>
      <table><tr><th>Arm</th><th>Patients</th><th>Median months</th></tr>${rows}</table></figure>`;
  };
  const numbers = e.fit
    ? tile("Hazard ratio in positives", hr(e.hrPositive))
      + tile("Hazard ratio in negatives", hr(e.hrNegative))
      + tile("Interaction p-value", `${formatP(e.p)}<small>is the drug effect different?</small>`)
    : tile("Hazard ratios", "–<small>too few events in one group</small>");
  return { e, html: `<div class="pair">${panel(true)}${panel(false)}</div>
    <dl class="tiles">${numbers}</dl>` };
}

function renderPatient() {
  const p = state.trial.patients[state.patient];
  const score = state.trial.score[state.patient];
  const scored = [...p.cells].filter((v) => !Number.isNaN(v))
    .map((v) => Math.round(v * 1000) / 1000);
  const below = scored.filter((v) => v <= state.cutoff).length;
  $("patientText").textContent = `Patient ${state.patient + 1}: score ${score.toFixed(3)}, `
    + `${pct(below / scored.length)} of cells at or below ${state.cutoff.toFixed(3)}, so `
    + `${score <= state.cutoff ? "positive" : "negative"}`;
  $("cells").innerHTML = cellSheet(p.drawn, state.cutoff, "24 simulated cells with their ratios",
    room("cells"));
  $("patientChart").innerHTML = splitHistogram({ values: scored, low: 0.2, high: 0.8, bins: 30,
    width: room("patientChart"),
    cutoff: state.cutoff, ticks: 4, unit: "cells", axis: "Ratio of one cell",
    marks: [{ at: state.cutoff, label: `cut-off ${state.cutoff.toFixed(3)}` },
      { at: score, label: `score ${score.toFixed(3)} (75% of cells)` }],
    label: "Histogram of cell ratios for one simulated patient" });
}

function renderTrialA() {
  $("cutoff").min = state.low;
  $("cutoff").max = state.high;
  $("cutoff").value = state.cutoff;
  $("cutoff").disabled = state.locked;
  $("cutoffValue").textContent = state.cutoff.toFixed(3);
  const best = state.searched ? lab.bestCutoff(state.scan) : null;
  $("scoreChart").innerHTML = splitHistogram({ values: state.trial.score, low: state.low,
    high: state.high,
    bins: 40, cutoff: state.cutoff, ticks: 4, width: room("scoreChart"), unit: "patients", axis: "Patient score",
    marks: [{ at: state.cutoff, label: `cut-off ${state.cutoff.toFixed(3)}` }],
    label: "Histogram of scores in trial A, simulated patients" });
  $("scanChart").innerHTML = scanChart({ scan: state.scan, cutoff: state.cutoff, best, low: state.low,
    high: state.high, width: room("scanChart"), label: "Interaction z-score at each cut-off, trial A, simulated patients" });
  $("trialA").innerHTML = trialBlock(state.trial, state.cutoff, "Trial A").html;
}

function renderTruth() {
  document.querySelectorAll("#worlds button").forEach((b) => {
    b.setAttribute("aria-pressed", String(b.dataset.world === state.world));
  });
  $("worldText").textContent = state.hidden
    ? "The computer picked a world and will not say which. Work it out, then reveal it."
    : WORLDS[state.world]?.text ?? "Your own world.";
  $("truthControls").hidden = state.hidden;
  for (const [key] of [...TRUTH_SLIDERS, ...ASSAY_SLIDERS]) {
    const value = state.truth[key] ?? state.design[key] ?? state.assay[key];
    $(key).value = value;
    $(`${key}Value`).textContent = SHARES.has(key) ? pct(value) : String(value);
  }
}

function render() {
  renderTruth();
  renderPatient();
  renderTrialA();
  for (const id of ["search", "published", "newTrial", "lock"]) $(id).disabled = state.locked;
  $("many").disabled = $("unlock").disabled = !state.locked;
  $("manyFigure").hidden = true;
  $("reveal").hidden = !(state.hidden && state.locked);
  $("trialB").innerHTML = "";
  $("verdict").textContent = "";
  if (state.locked) {
    const a = lab.evaluate(state.trial, state.cutoff);
    const b = trialBlock(state.trialB, state.cutoff, "Trial B");
    $("trialB").innerHTML = b.html;
    $("verdict").textContent = verdict(a, b.e);
  }
}

// --- 200 more trials ---------------------------------------------------------------------

async function runMany(total = 200) {
  const mine = ++state.run;
  $("many").disabled = true;
  $("manyFigure").hidden = false;
  const results = [];
  for (let k = 0; k < total; k++) {
    results.push(lab.evaluate(draw(state.seed * 1000 + 500 + k), state.cutoff));
    if (k % 5 === 4) {
      $("manyText").textContent = `${k + 1} of ${total} trials…`;
      await new Promise((done) => { setTimeout(done, 0); });
      if (mine !== state.run) return;
    }
  }
  $("many").disabled = false;
  const usable = results.filter((e) => e.fit);
  if (usable.length < total / 2) {
    $("manyChart").innerHTML = "";
    $("manyText").textContent = `Only ${usable.length} of ${total} trials had enough events in every `
      + "group to be judged. Use more patients or a less extreme cut-off.";
    return;
  }
  const ratios = usable.map((e) => e.ratio[0]).sort((a, b) => a - b);
  const a = lab.evaluate(state.trial, state.cutoff);
  const middle = ratios[Math.floor(ratios.length / 2)];
  const [low, high] = [Math.log(0.2), Math.log(5)];
  const clamp = (v) => Math.max(low, Math.min(high, Math.log(v)));
  const marks = [{ at: clamp(middle), label: `typical new trial ${middle.toFixed(2)}` }];
  if (a.fit) marks.push({ at: clamp(a.ratio[0]), label: `trial A said ${a.ratio[0].toFixed(2)}` });
  $("manyChart").innerHTML = splitHistogram({ values: ratios.map(clamp), low, high, bins: 32,
    width: room("manyChart"),
    cutoff: Infinity, ticks: 4, tick: (v) => Math.exp(v).toFixed(2), unit: "trials", marks,
    axis: "Ratio of hazard ratios, log scale",
    label: "Histogram of the ratio of hazard ratios in 200 new simulated trials" });
  const found = usable.filter((e) => e.p < 0.05 && e.z < 0).length;
  $("manyText").textContent = `${pct(found / total)} of the new trials found a significant `
    + "extra benefit in positives. If the score meant nothing, about 2 or 3% would do so by chance.";
}

// --- Wiring ------------------------------------------------------------------------------

function slider([key, name, min, max, step], onInput) {
  const label = document.createElement("label");
  label.innerHTML = `${name} <output id="${key}Value" for="${key}"></output>
    <input id="${key}" type="range" min="${min}" max="${max}" step="${step}">`;
  label.querySelector("input").addEventListener("input", (e) => onInput(key, Number(e.target.value)));
  return label;
}

function chooseWorld(key, hidden = false) {
  state.hidden = hidden;
  state.world = hidden ? "hidden" : key;
  state.secret = key;
  Object.assign(state.truth, WORLDS[key].set);
  state.seed = Math.floor(Math.random() * 1e6);
  newTrialA();
}

function renderSizes() {
  const ratio = Number($("sizeHr").value);
  const positive = Number($("sizeShare").value);
  $("sizeHrValue").textContent = ratio.toFixed(2);
  $("sizeShareValue").textContent = pct(positive);
  const everyone = Math.exp(positive * Math.log(ratio));
  $("sizes").innerHTML = tile("Drug works in positives, only positives enrolled",
    `${lab.eventsForEffect(ratio).toLocaleString("en")}<small>events</small>`)
    + tile("Drug works overall, everyone enrolled",
      `${lab.eventsForEffect(everyone).toLocaleString("en")}<small>events, average effect about `
      + `${everyone.toFixed(2)}</small>`)
    + tile("Positives benefit more than negatives",
      `${lab.eventsForInteraction(ratio, positive).toLocaleString("en")}<small>events</small>`);
}

function start() {
  for (const [key, w] of [...Object.entries(WORLDS), ["hidden", { name: "Hide one from me" }]]) {
    const b = document.createElement("button");
    b.type = "button";
    b.dataset.world = key;
    b.textContent = w.name;
    b.addEventListener("click", () => {
      const keys = Object.keys(WORLDS);
      if (key === "hidden") chooseWorld(keys[Math.floor(Math.random() * keys.length)], true);
      else chooseWorld(key);
    });
    $("worlds").append(b);
  }
  for (const s of TRUTH_SLIDERS) {
    $("truthControls").append(slider(s, (key, v) => {
      if (key === "n") state.design.n = v;
      else {
        state.truth[key] = v;
        if (key !== "prevalence") state.world = "own";
      }
      newTrialA();
    }));
  }
  for (const s of ASSAY_SLIDERS) {
    $("assayControls").append(slider(s, (key, v) => { state.assay[key] = v; newTrialA(); }));
  }
  const step = (by) => () => {
    state.patient = (state.patient + by + state.trial.n) % state.trial.n;
    renderPatient();
  };
  $("previous").addEventListener("click", step(-1));
  $("next").addEventListener("click", step(1));
  const setCutoff = (v) => { state.cutoff = v; renderPatient(); renderTrialA(); };
  $("cutoff").addEventListener("input", (e) => setCutoff(Number(e.target.value)));
  $("published").addEventListener("click", () => setCutoff(lab.PUBLISHED.cutoff));
  $("search").addEventListener("click", () => {
    const best = lab.bestCutoff(state.scan);
    if (!best) return;
    state.searched = true;
    setCutoff(best.cutoff);
  });
  $("newTrial").addEventListener("click", () => { state.seed++; newTrialA(); });
  $("lock").addEventListener("click", () => {
    state.locked = true;
    state.trialB = draw(state.seed * 1000 + 1);
    render();
  });
  $("unlock").addEventListener("click", () => { state.seed++; newTrialA(); });
  $("many").addEventListener("click", () => runMany());
  $("reveal").addEventListener("click", () => {
    state.hidden = false;
    state.world = state.secret;
    renderTruth();
    $("reveal").hidden = true;
    $("verdict").textContent += ` The hidden world was \u201c${WORLDS[state.secret].name}\u201d: `
      + WORLDS[state.secret].text;
  });
  for (const id of ["sizeHr", "sizeShare"]) $(id).addEventListener("input", renderSizes);

  const tip = $("tip");
  const show = (e) => {
    const target = e.target.closest?.("[data-tip]");
    tip.hidden = !target;
    if (!target) return;
    tip.textContent = target.dataset.tip;
    const x = Math.min(e.clientX + 12, window.innerWidth - tip.offsetWidth - 8);
    tip.style.left = `${Math.max(8, x)}px`;
    tip.style.top = `${Math.max(8, e.clientY - tip.offsetHeight - 12)}px`;
  };
  document.addEventListener("pointermove", show);
  document.addEventListener("pointerdown", show);

  let resizing;
  window.addEventListener("resize", () => {
    clearTimeout(resizing);
    resizing = setTimeout(() => { renderPatient(); renderTrialA(); }, 150);
  });

  renderSizes();
  newTrialA();
}

start();
