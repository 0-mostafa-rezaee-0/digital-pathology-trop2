// Charts as SVG text. No DOM here, so they can be drawn and inspected without a browser.
// Colors come from CSS classes in style.css. `data-tip` holds the text shown on hover or touch.

const esc = (s) => String(s).replace(/[&<>"]/g, (c) => `&#${c.charCodeAt(0)};`);
const f = (x) => Number(x.toFixed(2));
const text = (x, y, s, cls = "", anchor = "start") =>
  `<text x="${f(x)}" y="${f(y)}" class="${cls}" text-anchor="${anchor}">${esc(s)}</text>`;
const line = (x1, y1, x2, y2, cls) =>
  `<line x1="${f(x1)}" y1="${f(y1)}" x2="${f(x2)}" y2="${f(y2)}" class="${cls}"/>`;
const strip = (x, y, w, h, tip) =>
  `<rect x="${f(x)}" y="${f(y)}" width="${f(w)}" height="${f(h)}" class="hit" data-tip="${esc(tip)}"/>`;

function frame(width, h, label, body) {
  return `<svg viewBox="0 0 ${width} ${h}" role="img" aria-label="${esc(label)}" `
    + `xmlns="http://www.w3.org/2000/svg">${body}</svg>`;
}

/** Column with a rounded top and a square foot. */
function column(x, y, w, h, cls) {
  if (h <= 0) return "";
  const r = Math.min(4, h, w / 2);
  return `<path class="${cls}" d="M${f(x)} ${f(y + h)}V${f(y + r)}Q${f(x)} ${f(y)} ${f(x + r)} ${f(y)}`
    + `H${f(x + w - r)}Q${f(x + w)} ${f(y)} ${f(x + w)} ${f(y + r)}V${f(y + h)}Z"/>`;
}

/** Which bar a value falls in. Values outside the axis go to the first or last bar. */
const binner = (low, high, bins) => (v) =>
  Math.max(0, Math.min(bins - 1, Math.floor(((v - low) / (high - low)) * bins + 1e-9)));

/**
 * Histogram split by a cut-off: bars at or below it take one color, bars above it another.
 * marks: [{ at, label }] vertical dashed reference lines.
 */
export function splitHistogram({ values, low, high, bins, cutoff, marks = [], axis, unit, label,
  tick = (v) => v.toFixed(2), ticks = 5, lowClass = "s1", highClass = "s0", width: W = 640 }) {
  const h = 230;
  const [left, right, top, bottom] = [14, 14, 44, 184];
  const binOf = binner(low, high, bins);
  const step = (high - low) / bins;
  const data = Array.from({ length: bins }, (_, bin) =>
    ({ bin, from: low + bin * step, to: low + (bin + 1) * step, n: 0 }));
  for (const v of values) if (!Number.isNaN(v)) data[binOf(v)].n++;
  const most = Math.max(...data.map((d) => d.n), 1);
  const x = (v) => left + ((v - low) / (high - low)) * (W - left - right);
  const w = x(data[0].to) - x(data[0].from);
  let out = line(left, bottom, W - right, bottom, "axis");
  for (const d of data) {
    const height = (d.n / most) * (bottom - top);
    // The bar that holds the cut-off is split there, so no patient gets the wrong color.
    const low = d.n ? values.filter((v) => v <= cutoff && binOf(v) === d.bin).length / d.n : 0;
    if (low > 0) out += column(x(d.from) + 1, bottom - height, (w - 2) * low, height, lowClass);
    if (low < 1) {
      out += column(x(d.from) + 1 + (w - 2) * low, bottom - height, (w - 2) * (1 - low), height,
        highClass);
    }
  }
  for (let i = 0; i <= ticks; i++) {
    const v = low + (i * (high - low)) / ticks;
    out += text(x(v), bottom + 18, tick(v), "tick", i === 0 ? "start" : i === ticks ? "end" : "middle");
  }
  out += text(W / 2, bottom + 38, axis, "tick", "middle");
  // Two marks: the left one is labeled to its left and the right one to its right, if it fits.
  marks.forEach((m, i) => {
    const px = Math.max(left, Math.min(W - right, x(m.at)));
    const y = 14 + (i % 2) * 16;
    const room = m.label.length * 7 + 8;
    const other = marks[1 - i];
    let toLeft = other ? m.at < other.at : false;
    if (px + room > W) toLeft = true;
    if (px - room < 0) toLeft = false;
    out += line(px, y - 8, px, bottom, "reference")
      + text(px + (toLeft ? -6 : 6), y, m.label, "note halo", toLeft ? "end" : "start");
  });
  for (const d of data) {
    out += strip(x(d.from), top, w, bottom - top,
      `${tick(d.from)} to ${tick(d.to)}: ${d.n} ${unit}`);
  }
  return frame(W, h, label, out);
}

/** How strong the interaction looks at every possible cut-off. */
export function scanChart({ scan, cutoff, best, low, high, label, width: W = 640 }) {
  const h = 230;
  const [left, right, top, bottom] = [40, 14, 40, 184];
  const most = Math.max(3.5, ...scan.map((d) => Math.abs(d.z))) + 0.3;
  const x = (v) => left + ((v - low) / (high - low)) * (W - left - right);
  const y = (z) => bottom - (Math.abs(z) / most) * (bottom - top);
  let out = "";
  for (let z = 0; z <= most; z++) {
    out += line(left, y(z), W - right, y(z), z ? "grid" : "axis")
      + text(left - 8, y(z) + 4, z, "tick", "end");
  }
  out += line(left, y(1.96), W - right, y(1.96), "reference")
    + text(W - right, y(1.96) - 6, "p = 0.05, if fixed in advance", "note halo", "end");
  const inside = scan.filter((d) => d.cutoff >= low && d.cutoff <= high);
  if (inside.length) {
    out += `<path class="line s1-line" d="${inside.map((d, i) =>
      `${i ? "L" : "M"}${f(x(d.cutoff))} ${f(y(d.z))}`).join("")}"/>`;
  }
  if (best) {
    out += `<circle class="dot s2" cx="${f(x(best.cutoff))}" cy="${f(y(best.z))}" r="5"/>`;
  }
  const isBest = best && Math.abs(best.cutoff - cutoff) < 5e-4;
  const name = `${isBest ? "best-looking" : "your cut-off"} ${cutoff.toFixed(3)}`;
  const flip = x(cutoff) + name.length * 7 > W;
  out += line(x(cutoff), top - 14, x(cutoff), bottom, "reference")
    + text(x(cutoff) + (flip ? -6 : 6), top - 18, name, "note halo", flip ? "end" : "start");
  for (let i = 0; i <= 4; i++) {
    const v = low + (i * (high - low)) / 4;
    out += text(x(v), bottom + 18, v.toFixed(2), "tick", i === 4 ? "end" : "middle");
  }
  out += text(W / 2, bottom + 38, "Cut-off on the patient score", "tick", "middle");
  inside.forEach((d, i) => {
    const from = i ? (x(inside[i - 1].cutoff) + x(d.cutoff)) / 2 : x(d.cutoff) - 3;
    const to = i + 1 < inside.length ? (x(d.cutoff) + x(inside[i + 1].cutoff)) / 2 : x(d.cutoff) + 3;
    out += strip(from, top, Math.max(to - from, 0.5), bottom - top,
      `Cut-off ${d.cutoff.toFixed(3)}: ${Math.round(d.share * 100)}% positive, `
      + `|z| ${Math.abs(d.z).toFixed(2)}, p ${formatP(d.p)}`);
  });
  return frame(W, h, label, out);
}

const at = (steps, t) => steps.reduce((s, p) => (p.time <= t ? p.survival : s), 1);

/** Two Kaplan-Meier curves, drug and control. */
export function survivalChart({ drug, control, months = 18, label }) {
  const width = 340;
  const h = 260;
  const [left, right, top, bottom] = [40, 14, 14, 212];
  const x = (t) => left + (t / months) * (width - left - right);
  const y = (s) => bottom - s * (bottom - top);
  let out = "";
  for (const s of [0, 0.25, 0.5, 0.75, 1]) {
    out += line(left, y(s), width - right, y(s), s ? "grid" : "axis")
      + text(left - 8, y(s) + 4, `${s * 100}%`, "tick", "end");
  }
  for (let t = 0; t <= months; t += 6) out += text(x(t), bottom + 18, t, "tick", "middle");
  out += text((left + width - right) / 2, bottom + 38, "Months since joining", "tick", "middle");
  for (const [steps, cls] of [[control, "s2-line"], [drug, "s1-line"]]) {
    if (!steps.length) continue;
    let d = `M${f(x(0))} ${f(y(1))}`;
    for (const p of steps) if (p.time > 0 && p.time <= months) d += `H${f(x(p.time))}V${f(y(p.survival))}`;
    out += `<path class="line ${cls}" d="${d}H${f(x(months))}"/>`;
  }
  for (let t = 0; t < months; t++) {
    const share = (steps) => (steps.length ? `${Math.round(at(steps, t) * 100)}%` : "no patients");
    out += strip(x(t), top, x(1) - x(0), bottom - top,
      `Month ${t}: without progression, drug ${share(drug)}, control ${share(control)}`);
  }
  return frame(width, h, label, out);
}

/** 24 cells drawn from their optical densities: ring = membrane, disc = cytoplasm. */
export function cellSheet(cells, cutoff, label, width = 640) {
  const across = width < 480 ? 6 : 12;
  const gap = width / across;
  let out = "";
  cells.forEach(([m, c], i) => {
    const cx = gap * ((i % across) + 0.5);
    const cy = 30 + Math.floor(i / across) * 62;
    const stained = m + c > 0;
    const ratio = m / (m + c);
    const shade = (od) => (1 - 10 ** -od).toFixed(3); // share of light the stain absorbs
    const tip = stained
      ? `Membrane OD ${m.toFixed(2)}, cytoplasm OD ${c.toFixed(2)}, ratio ${ratio.toFixed(3)}: `
        + `${ratio <= cutoff ? "at or below" : "above"} the cut-off`
      : "No stain in this cell, so it has no ratio and is not counted";
    out += `<g data-tip="${esc(tip)}">`
      + `<circle class="paper" cx="${cx}" cy="${cy}" r="22"/>`
      + `<circle class="cytoplasm" cx="${cx}" cy="${cy}" r="18" fill-opacity="${shade(c)}"/>`
      + `<circle class="membrane" cx="${cx}" cy="${cy}" r="20" stroke-opacity="${shade(m)}"/>`
      + `<circle class="nucleus" cx="${cx}" cy="${cy}" r="8"/>`
      + text(cx, cy + 36, stained ? ratio.toFixed(2) : "none", "tick", "middle") + "</g>";
  });
  return frame(width, 10 + (cells.length / across) * 62, label, out);
}

export const formatP = (p) => (p < 0.001 ? "< 0.001" : p < 0.1 ? p.toFixed(3) : p.toFixed(2));
