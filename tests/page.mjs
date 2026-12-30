// Opens web/index.html in jsdom (a simulated browser), uses it like a visitor and prints what the
// page shows. Usage: node page.mjs path/to/node_modules/jsdom [snapshot.html]
import { readFileSync, writeFileSync } from "node:fs";
import { createRequire } from "node:module";
import { fileURLToPath, pathToFileURL } from "node:url";
import { resolve } from "node:path";

const { JSDOM } = createRequire(import.meta.url)(resolve(process.argv[2]));
const web = fileURLToPath(new URL("../web/", import.meta.url));
const dom = new JSDOM(readFileSync(`${web}index.html`, "utf8"), { pretendToBeVisual: true });
if (process.env.WIDTH) Object.defineProperty(dom.window.HTMLElement.prototype, "clientWidth",
  { get: () => Number(process.env.WIDTH) }); // jsdom has no layout; pretend, to test phone size
const css = dom.window.document.createElement("style");
css.textContent = readFileSync(`${web}style.css`, "utf8");
dom.window.document.head.append(css);
globalThis.window = dom.window;
globalThis.document = dom.window.document;
let seed = 4;
Math.random = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
await import(pathToFileURL(`${web}app.mjs`));

const $ = (id) => document.getElementById(id);
const click = (id) => $(id).click();
const move = (id, value) => {
  $(id).value = value;
  $(id).dispatchEvent(new dom.window.Event("input"));
};
const world = (key) => document.querySelector(`[data-world="${key}"]`).click();
const p = (box) => $(box).querySelectorAll(".tiles dd")[2]?.firstChild.textContent;
const shown = (id) => dom.window.getComputedStyle($(id)).display !== "none";
const clean = () => !/NaN|undefined|Infinity/.test(document.body.innerHTML);
const out = {};

out.charts = document.querySelectorAll("svg").length;
out.noBadNumbers = clean();
move("cutoff", 0.5);
out.cutoffText = $("cutoffValue").textContent;
out.patient = $("patientText").textContent;
world("useless");
click("search");
out.foundCutoff = Number($("cutoff").value);
out.pTrialA = p("trialA");
click("lock");
out.lockedSlider = $("cutoff").disabled && $("search").disabled;
out.verdict = $("verdict").textContent;
out.pTrialB = p("trialB");
click("many");
while ($("many").disabled) await new Promise((r) => { setTimeout(r, 20); });
out.many = $("manyText").textContent;
if (process.argv[3]) writeFileSync(process.argv[3], dom.serialize());
click("unlock");
out.unlocked = !$("cutoff").disabled && $("trialB").innerHTML === "";
world("hidden");
out.hidden = !shown("truthControls") && !shown("reveal");
click("lock");
out.canReveal = shown("reveal");
click("reveal");
out.revealed = $("verdict").textContent.includes("hidden world was");
world("predictive");
move("bleed", 0.3);
move("n", 60);
move("prevalence", 0.8);
move("sizeHr", 0.6);
out.sizes = [...document.querySelectorAll("#sizes dd")].map((d) => d.firstChild.textContent);
out.stillNoBadNumbers = clean();
// The hardest settings: few patients, few positives, a poor lab and an extreme cut-off.
move("prevalence", 0.2);
move("cellNoise", 0.1);
move("sectionSd", 0.4);
out.extremeClean = clean();
for (let i = 0; i < 60; i++) { click("next"); out.extremeClean &&= clean(); }
for (let i = 0; i < 25; i++) {
  click("newTrial");
  click("search");
  const top = Number($("cutoff").max);
  out.extremeClean &&= clean() && Number($("cutoffValue").textContent) <= top;
}
move("cutoff", 0.35);
click("lock");
click("many");
while ($("many").disabled) await new Promise((r) => { setTimeout(r, 20); });
out.extremeMany = $("manyText").textContent;
out.extremeClean &&= clean();
console.log(JSON.stringify(out, null, 1));
process.exit(0);
