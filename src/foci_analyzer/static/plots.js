// Graphs over time for the Results page, drawn on a canvas: thousands of lines (every track of a time-lapse) in a
// few milliseconds, with the selected track and the line under the mouse on layers of their own, so hovering and
// clicking never redraw the graph itself. The same drawing makes the pictures that are saved (PNG, and SVG through
// a small stand-in for the canvas). After the dashboards of FAST-HIPPOS.

// ---- the geometry of a graph: data <-> pixels
export class Geom {
  constructor(w, h, m) { this.w = w; this.h = h; this.m = m; this.pw = Math.max(1, w - m.l - m.r); this.ph = Math.max(1, h - m.t - m.b); this.log = false; }
  setX(a, b) { this.x0 = a; this.x1 = b === a ? a + 1 : b; }
  setY(a, b, log) { this.log = !!log; this.y0 = a; this.y1 = b === a ? a + 1 : b; }
  ty(v) { return this.log ? Math.log10(v) : v; }
  X(v) { return this.m.l + (v - this.x0) / (this.x1 - this.x0) * this.pw; }
  Y(v) { const a = this.ty(this.y0), b = this.ty(this.y1); return this.m.t + (1 - (this.ty(v) - a) / (b - a)) * this.ph; }
  iX(px) { return this.x0 + (px - this.m.l) / this.pw * (this.x1 - this.x0); }
  inside(px, py) { return px >= this.m.l - 4 && px <= this.m.l + this.pw + 4 && py >= this.m.t - 4 && py <= this.m.t + this.ph + 4; }
}
export function niceTicks(a, b, n) {
  if (a > b) [a, b] = [b, a];
  if (!(b > a)) return [a];
  const span = b - a, mag = 10 ** Math.floor(Math.log10(span / n));
  const step = [1, 2, 2.5, 5, 10].map((k) => k * mag).find((s) => span / s <= n) || 10 * mag;
  const out = []; for (let v = Math.ceil(a / step) * step; v <= b + step * 1e-9; v += step) out.push(+v.toPrecision(12)); return out;
}
function logTicks(a, b) {
  const out = [], e0 = Math.floor(Math.log10(a)), e1 = Math.ceil(Math.log10(b));
  for (let e = e0; e <= e1; e++) for (const k of e1 - e0 <= 2 ? [1, 2, 5] : [1]) { const v = k * 10 ** e; if (v >= a && v <= b) out.push(v); }
  return out;
}
export function tickFmt(v) {
  const a = Math.abs(v);
  if (a >= 1e5) return `${+(v / 1000).toPrecision(3)}k`;
  return a >= 1e-3 || v === 0 ? String(+v.toPrecision(4)) : v.toExponential(1);
}
const finite = Number.isFinite;

// ---- what a graph shows (made in results.js):
// { mode: "mean" | "lines" | "bands", xLabel, yLabel, zeroX, groups: [{ name, color, lines: [{ xs, ys, color, key, text }],
//   mean: { xs, ys, se, n } | null, band: { xs, q: [q10, q25, q50, q75, q90] } | null, imgs: [{ xs, ys, name }] }],
//   showMean, showSem, showLines }
// the lines of a group: thin and see-through for many, thicker for a few (many wide lines are also slow to draw)
function lineLook(n) { return n <= 30 ? [1.6, 0.9] : n <= 150 ? [1.1, 0.7] : n <= 600 ? [1, 0.45] : [1, 0.3]; }
function path(ctx, xs, ys, g) {
  let pen = false;
  for (let j = 0; j < xs.length; j++) {
    const v = ys[j];
    if (!finite(v) || (g.log && v <= 0)) { pen = false; continue; }
    const x = g.X(xs[j]), y = g.Y(v);
    if (pen) ctx.lineTo(x, y); else ctx.moveTo(x, y);
    pen = true;
  }
}
function polyline(ctx, xs, ys, g) { ctx.beginPath(); path(ctx, xs, ys, g); ctx.stroke(); }
function area(ctx, xs, lo, hi, g) {
  // one filled shape per stretch without gaps
  let j = 0;
  while (j < xs.length) {
    while (j < xs.length && !(finite(lo[j]) && finite(hi[j]))) j++;
    const a = j;
    while (j < xs.length && finite(lo[j]) && finite(hi[j])) j++;
    if (j - a < 1) continue;
    ctx.beginPath();
    for (let k = a; k < j; k++) { const y = g.Y(g.log ? Math.max(hi[k], 1e-12) : hi[k]); k === a ? ctx.moveTo(g.X(xs[k]), y) : ctx.lineTo(g.X(xs[k]), y); }
    for (let k = j - 1; k >= a; k--) ctx.lineTo(g.X(xs[k]), g.Y(g.log ? Math.max(lo[k], 1e-12) : lo[k]));
    ctx.closePath(); ctx.fill();
  }
}
export function rgba(color, a) {
  if (color.startsWith("#")) { const n = parseInt(color.slice(1), 16); return `rgba(${n >> 16},${(n >> 8) & 255},${n & 255},${a})`; }
  const m = /rgba?\(([^)]+)\)/.exec(color);
  if (!m) return color;
  const [r, g, b] = m[1].split(",").map((s) => s.trim());
  return `rgba(${r},${g},${b},${a})`;
}

export function drawAxes(ctx, g, model, st) {
  ctx.save();
  ctx.font = `${st.small ? 11 : 12}px system-ui, "Segoe UI", sans-serif`; ctx.fillStyle = st.muted; ctx.strokeStyle = st.grid; ctx.lineWidth = 1;
  const xt = niceTicks(g.x0, g.x1, Math.max(2, Math.floor(g.pw / 70)));
  const yt = g.log ? logTicks(g.y0, g.y1) : niceTicks(g.y0, g.y1, Math.max(2, Math.floor(g.ph / 42)));
  ctx.textAlign = "center"; ctx.textBaseline = "top";
  for (const v of xt) {
    const x = Math.round(g.X(v)) + 0.5;
    ctx.beginPath(); ctx.moveTo(x, g.m.t); ctx.lineTo(x, g.m.t + g.ph); ctx.stroke();
    ctx.fillText(tickFmt(v), x, g.m.t + g.ph + 5);
  }
  ctx.textAlign = "right"; ctx.textBaseline = "middle";
  for (const v of yt) {
    const y = Math.round(g.Y(v)) + 0.5;
    ctx.beginPath(); ctx.moveTo(g.m.l, y); ctx.lineTo(g.m.l + g.pw, y); ctx.stroke();
    ctx.fillText(tickFmt(v), g.m.l - 6, y);
  }
  if (model.zeroX && g.x0 < 0 && g.x1 > 0) {
    ctx.strokeStyle = st.muted; ctx.setLineDash([4, 4]);
    const x = Math.round(g.X(0)) + 0.5; ctx.beginPath(); ctx.moveTo(x, g.m.t); ctx.lineTo(x, g.m.t + g.ph); ctx.stroke(); ctx.setLineDash([]);
  }
  if (!st.small) {
    ctx.fillStyle = st.ink; ctx.font = "13px system-ui, \"Segoe UI\", sans-serif";
    ctx.textAlign = "center"; ctx.textBaseline = "bottom"; ctx.fillText(model.xLabel || "", g.m.l + g.pw / 2, g.h - 2);
    ctx.save(); ctx.translate(14, g.m.t + g.ph / 2); ctx.rotate(-Math.PI / 2); ctx.textBaseline = "middle"; ctx.fillText(model.yLabel || "", 0, 0); ctx.restore();
  }
  ctx.restore();
}
// the legend above the graph: a short line in each color, and what the lines are
function drawLegend(ctx, g, model, st) {
  const items = [];
  const own = model.trackColors && model.mode === "lines";
  for (const gr of model.groups) items.push([own ? st.ink : gr.color, own && model.showMean ? `${gr.name}: mean` : gr.name, 3]);
  if (model.mode === "lines" && model.trackColors) items.push(["track", "each track in its own color, as in the viewer", 1.5]);
  if (model.mode === "bands") items.push(["band", "median, 50 % and 80 % of the cells", 6]);
  ctx.save(); ctx.font = "12px system-ui, \"Segoe UI\", sans-serif"; ctx.textBaseline = "middle";
  let x = g.m.l, y = 11;
  for (const [color, text, w] of items) {
    const tw = ctx.measureText(text).width;
    if (x + 26 + tw > g.w - 8 && x > g.m.l) { x = g.m.l; y += 17; }
    if (color === "track") {
      ["#e0574f", "#4fa3e0", "#9fd05a"].forEach((c, k) => { ctx.strokeStyle = c; ctx.lineWidth = 1.5; ctx.beginPath(); ctx.moveTo(x, y - 3 + 3 * k); ctx.lineTo(x + 20, y - 3 + 3 * k); ctx.stroke(); });
    } else if (color === "band") {
      ctx.fillStyle = rgba(st.muted, 0.25); ctx.fillRect(x, y - 5, 20, 10); ctx.fillStyle = rgba(st.muted, 0.35); ctx.fillRect(x, y - 3, 20, 6);
      ctx.strokeStyle = st.muted; ctx.lineWidth = 1.5; ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(x + 20, y); ctx.stroke();
    } else { ctx.strokeStyle = color; ctx.lineWidth = w; ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(x + 20, y); ctx.stroke(); }
    ctx.fillStyle = st.ink; ctx.fillText(text, x + 25, y);
    x += 25 + tw + 16;
  }
  ctx.restore();
  return y + 10;
}
export function legendHeight(model, w) {  // rows of the legend at this width (measured roughly)
  let rows = 1, x = 0;
  const n = model.groups.map((g) => g.name.length).concat(model.mode === "lines" && model.trackColors ? [44] : model.mode === "bands" ? [34] : []);
  for (const len of n) { const tw = 25 + len * 6.6 + 16; if (x + tw > w - 70 && x > 0) { rows++; x = 0; } x += tw; }
  return 8 + rows * 17;
}

// the mean over lines in their own track colors: the color of the text (a condition color would be one of them)
const meanColor = (model, gr, st) => (model.trackColors && model.mode === "lines" ? st.ink : gr.color);
// everything but the selection and the hover
export function drawBase(ctx, g, model, st) {
  if (st.bg !== "transparent") { ctx.save(); ctx.fillStyle = st.bg; ctx.fillRect(0, 0, g.w, g.h); ctx.restore(); }  // (a new canvas is empty)
  drawAxes(ctx, g, model, st);
  if (st.legend) drawLegend(ctx, g, model, st);
  ctx.save();
  ctx.beginPath(); ctx.rect(g.m.l, g.m.t, g.pw, g.ph); ctx.clip();
  const mode = model.mode;
  for (const gr of model.groups) {
    if (mode === "lines" && model.showLines) {  // every track, in one stroke per color where they share one
      const [w, a] = lineLook(gr.lines.length);
      ctx.lineWidth = w; ctx.globalAlpha = a; ctx.lineJoin = "round";
      if (model.trackColors) for (const ln of gr.lines) { ctx.strokeStyle = ln.color; polyline(ctx, ln.xs, ln.ys, g); }
      else { ctx.strokeStyle = gr.color; ctx.beginPath(); for (const ln of gr.lines) path(ctx, ln.xs, ln.ys, g); ctx.stroke(); }
      ctx.globalAlpha = 1;
    }
    if (mode === "bands" && gr.band) {
      const q = gr.band.q;
      ctx.fillStyle = rgba(gr.color, 0.14); area(ctx, gr.band.xs, q[0], q[4], g);
      ctx.fillStyle = rgba(gr.color, 0.3); area(ctx, gr.band.xs, q[1], q[3], g);
      ctx.strokeStyle = gr.color; ctx.lineWidth = 2.2; polyline(ctx, gr.band.xs, q[2], g);
    }
    if (mode === "mean") for (const im of gr.imgs || []) { ctx.strokeStyle = gr.color; ctx.lineWidth = 1; ctx.setLineDash([2, 3]); polyline(ctx, im.xs, im.ys, g); ctx.setLineDash([]); }
    if (mode !== "bands" && gr.mean && model.showSem && gr.mean.se) {
      const lo = gr.mean.ys.map((v, j) => v - (gr.mean.se[j] || 0)), hi = gr.mean.ys.map((v, j) => v + (gr.mean.se[j] || 0));
      ctx.fillStyle = rgba(meanColor(model, gr, st), mode === "mean" ? 0.2 : 0.3); area(ctx, gr.mean.xs, lo, hi, g);
    }
  }
  // the means on top of all lines and bands: thick, with an edge in the background color so they show over the tracks
  for (const gr of model.groups) {
    if (!gr.mean || !(mode === "mean" || model.showMean) || mode === "bands") continue;
    const color = meanColor(model, gr, st), w = mode === "mean" ? 2.5 : 3.2;
    // the edge: the background around a mean in the text color, the text color around a mean in a condition color
    if (mode !== "mean") { ctx.strokeStyle = model.trackColors ? st.edge : st.ink; ctx.lineWidth = w + 3; polyline(ctx, gr.mean.xs, gr.mean.ys, g); }
    ctx.strokeStyle = color; ctx.lineWidth = w; polyline(ctx, gr.mean.xs, gr.mean.ys, g);
    if (mode === "mean" && model.markers !== false) {
      ctx.fillStyle = color;
      for (let j = 0; j < gr.mean.xs.length; j++) if (finite(gr.mean.ys[j]) && !(g.log && gr.mean.ys[j] <= 0)) { ctx.beginPath(); ctx.arc(g.X(gr.mean.xs[j]), g.Y(gr.mean.ys[j]), 2.6, 0, 2 * Math.PI); ctx.fill(); }
    }
  }
  ctx.restore();
}

// the selected track (and the time shown in the cell card); the line under the mouse
export function drawSelection(ctx, g, model, st, sel) {
  ctx.clearRect(0, 0, g.w, g.h);
  if (!sel) return;
  ctx.save(); ctx.beginPath(); ctx.rect(g.m.l, g.m.t, g.pw, g.ph); ctx.clip();
  for (const ln of model.byKey.get(sel.key) || []) {
    ctx.strokeStyle = st.edge; ctx.lineWidth = 5; polyline(ctx, ln.xs, ln.ys, g);
    ctx.strokeStyle = ln.color; ctx.lineWidth = 2.6; polyline(ctx, ln.xs, ln.ys, g);
    const j = ln.frames ? ln.frames.indexOf(sel.frame) : -1;
    if (j >= 0 && finite(ln.ys[j])) {
      ctx.fillStyle = ln.color; ctx.strokeStyle = st.edge; ctx.lineWidth = 2;
      ctx.beginPath(); ctx.arc(g.X(ln.xs[j]), g.Y(ln.ys[j]), 5, 0, 2 * Math.PI); ctx.fill(); ctx.stroke();
    }
  }
  if (finite(sel.x)) {  // the frame shown in the cell card
    const x = Math.round(g.X(sel.x)) + 0.5;
    ctx.strokeStyle = st.accent; ctx.lineWidth = 1.2; ctx.setLineDash([3, 3]);
    ctx.beginPath(); ctx.moveTo(x, g.m.t); ctx.lineTo(x, g.m.t + g.ph); ctx.stroke(); ctx.setLineDash([]);
  }
  ctx.restore();
}
export function drawHover(ctx, g, model, st, hit) {
  ctx.clearRect(0, 0, g.w, g.h);
  if (!hit) return;
  ctx.save(); ctx.beginPath(); ctx.rect(g.m.l, g.m.t, g.pw, g.ph); ctx.clip();
  if (hit.line) {
    ctx.strokeStyle = st.edge; ctx.lineWidth = 4.5; polyline(ctx, hit.line.xs, hit.line.ys, g);
    ctx.strokeStyle = hit.line.color; ctx.lineWidth = 2.2; polyline(ctx, hit.line.xs, hit.line.ys, g);
  }
  if (hit.point) {
    ctx.fillStyle = hit.point.color; ctx.strokeStyle = st.edge; ctx.lineWidth = 2;
    ctx.beginPath(); ctx.arc(g.X(hit.point.x), g.Y(hit.point.y), 4.5, 0, 2 * Math.PI); ctx.fill(); ctx.stroke();
  }
  ctx.restore();
}

// what is under the mouse: the nearest line (within a few pixels; lines mode and the selected one), else the mean or
// median of a group at that time
export function pick(g, model, px, py) {
  if (!g.inside(px, py)) return null;
  const xv = g.iX(px);
  let best = null, bd = 7;
  const near = (ln) => {
    const xs = ln.xs;
    if (!xs.length || xv < xs[0] - 1e-9 || xv > xs[xs.length - 1] + 1e-9) return;
    let lo = 0, hi = xs.length - 1;
    while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (xs[mid] <= xv) lo = mid; else hi = mid; }
    const a = ln.ys[lo], b = ln.ys[hi];
    if (!finite(a) || !finite(b) || (g.log && (a <= 0 || b <= 0))) return;
    const f = xs[hi] > xs[lo] ? (xv - xs[lo]) / (xs[hi] - xs[lo]) : 0;
    const y = g.Y(a + (b - a) * f), d = Math.abs(y - py);
    if (d < bd) { bd = d; best = ln; }
  };
  if (model.mode === "lines" && model.showLines) for (const gr of model.groups) for (const ln of gr.lines) near(ln);
  if (model.selKey) for (const ln of model.byKey.get(model.selKey) || []) near(ln);
  if (best) {
    const j = nearestIndex(best.xs, xv);
    return { line: best, j, point: { x: best.xs[j], y: best.ys[j], color: best.color } };
  }
  // a mean or a median
  let out = null, od = 14;
  for (const gr of model.groups) {
    const s = model.mode === "bands" ? (gr.band && { xs: gr.band.xs, ys: gr.band.q[2] }) : gr.mean;
    if (!s || !s.xs.length) continue;
    const j = nearestIndex(s.xs, xv), v = s.ys[j];
    if (!finite(v)) continue;
    const d = Math.hypot(g.X(s.xs[j]) - px, g.Y(v) - py);
    if (d < od) { od = d; out = { group: gr, j, point: { x: s.xs[j], y: v, color: gr.color } }; }
  }
  return out;
}
export function nearestIndex(xs, v) {
  let best = 0, bd = Infinity;
  for (let j = 0; j < xs.length; j++) { const d = Math.abs(xs[j] - v); if (d < bd) { bd = d; best = j; } }
  return best;
}

// the 10, 25, 50, 75 and 90 % points of each list of values
export function quantiles(lists) {
  const q = [0.1, 0.25, 0.5, 0.75, 0.9], out = q.map(() => new Float64Array(lists.length));
  lists.forEach((vals, t) => {
    const a = Float64Array.from(vals.filter(finite)).sort(), n = a.length;
    q.forEach((p, m) => {
      if (!n) { out[m][t] = NaN; return; }
      const r = (n - 1) * p, i = Math.floor(r), f = r - i;
      out[m][t] = i + 1 < n ? a[i] * (1 - f) + a[i + 1] * f : a[i];
    });
  });
  return out;
}

// ---- a stand-in for the canvas that writes SVG: the drawing above, saved as a drawing that can be edited
export class SvgCtx {
  constructor(w, h) {
    this.w = w; this.h = h; this.out = []; this.defs = []; this.clipN = 0; this.d = ""; this.rects = [];
    this.st = { fillStyle: "#000", strokeStyle: "#000", lineWidth: 1, globalAlpha: 1, font: "12px sans-serif", textAlign: "start", textBaseline: "alphabetic", dash: [], clip: null, tf: [] };
    this.stack = [];
  }
  get fillStyle() { return this.st.fillStyle; } set fillStyle(v) { this.st.fillStyle = v; }
  get strokeStyle() { return this.st.strokeStyle; } set strokeStyle(v) { this.st.strokeStyle = v; }
  get lineWidth() { return this.st.lineWidth; } set lineWidth(v) { this.st.lineWidth = v; }
  get globalAlpha() { return this.st.globalAlpha; } set globalAlpha(v) { this.st.globalAlpha = v; }
  get font() { return this.st.font; } set font(v) { this.st.font = v; }
  get textAlign() { return this.st.textAlign; } set textAlign(v) { this.st.textAlign = v; }
  get textBaseline() { return this.st.textBaseline; } set textBaseline(v) { this.st.textBaseline = v; }
  set lineJoin(v) { /* round everywhere */ }
  save() { this.stack.push({ ...this.st, dash: [...this.st.dash], tf: [...this.st.tf] }); }
  restore() { if (this.stack.length) this.st = this.stack.pop(); }
  setLineDash(d) { this.st.dash = [...d]; }
  translate(x, y) { this.st.tf.push(`translate(${f2(x)} ${f2(y)})`); }
  rotate(a) { this.st.tf.push(`rotate(${f2(a * 180 / Math.PI)})`); }
  beginPath() { this.d = ""; this.rects = []; }
  moveTo(x, y) { this.d += `M${f2(x)} ${f2(y)}`; }
  lineTo(x, y) { this.d += `L${f2(x)} ${f2(y)}`; }
  closePath() { this.d += "Z"; }
  rect(x, y, w, h) { this.d += `M${f2(x)} ${f2(y)}h${f2(w)}v${f2(h)}h${f2(-w)}Z`; this.rects.push([x, y, w, h]); }
  arc(x, y, r) { this.d += `M${f2(x - r)} ${f2(y)}a${f2(r)} ${f2(r)} 0 1 0 ${f2(2 * r)} 0a${f2(r)} ${f2(r)} 0 1 0 ${f2(-2 * r)} 0`; }
  clip() {
    const id = `c${++this.clipN}`;
    this.defs.push(`<clipPath id="${id}"><path d="${this.d}"/></clipPath>`);
    this.st.clip = id;
  }
  clearRect() { /* a new picture starts empty */ }
  measureText(t) { const size = parseFloat(this.st.font) || 12; return { width: String(t).length * size * 0.55 }; }
  attrs() {
    const s = this.st, out = [];
    if (s.tf.length) out.push(`transform="${s.tf.join(" ")}"`);
    if (s.clip) out.push(`clip-path="url(#${s.clip})"`);
    return out.join(" ");
  }
  paint(kind, color) {
    const [c, a] = svgColor(color), alpha = a * this.st.globalAlpha;
    return kind === "fill" ? `fill="${c}"${alpha < 1 ? ` fill-opacity="${f2(alpha)}"` : ""}`
      : `fill="none" stroke="${c}" stroke-width="${f2(this.st.lineWidth)}" stroke-linejoin="round" stroke-linecap="round"${alpha < 1 ? ` stroke-opacity="${f2(alpha)}"` : ""}${this.st.dash.length ? ` stroke-dasharray="${this.st.dash.join(" ")}"` : ""}`;
  }
  stroke() { if (this.d) this.out.push(`<path d="${this.d}" ${this.paint("stroke", this.st.strokeStyle)} ${this.attrs()}/>`); }
  fill() { if (this.d) this.out.push(`<path d="${this.d}" ${this.paint("fill", this.st.fillStyle)} ${this.attrs()}/>`); }
  fillRect(x, y, w, h) { this.out.push(`<rect x="${f2(x)}" y="${f2(y)}" width="${f2(w)}" height="${f2(h)}" ${this.paint("fill", this.st.fillStyle)} ${this.attrs()}/>`); }
  fillText(t, x, y) {
    const s = this.st, anchor = { center: "middle", right: "end", end: "end" }[s.textAlign] || "start";
    const base = { top: "hanging", middle: "central", bottom: "text-after-edge" }[s.textBaseline] || "alphabetic";
    const size = parseFloat(s.font) || 12, weight = /\b(bold|[6-9]00)\b/.test(s.font) ? ' font-weight="bold"' : "";
    this.out.push(`<text x="${f2(x)}" y="${f2(y)}" font-family="Segoe UI, Arial, sans-serif" font-size="${size}"${weight} text-anchor="${anchor}" dominant-baseline="${base}" ${this.paint("fill", s.fillStyle)} ${this.attrs()}>${esc(t)}</text>`);
  }
  toString() {
    return `<svg xmlns="http://www.w3.org/2000/svg" width="${this.w}" height="${this.h}" viewBox="0 0 ${this.w} ${this.h}"><defs>${this.defs.join("")}</defs>${this.out.join("\n")}</svg>`;
  }
}
const f2 = (v) => String(Math.round(v * 100) / 100);
const esc = (t) => String(t).replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
function svgColor(c) {
  if (!c || c === "transparent") return ["none", 0];
  const m = /rgba?\(([^)]+)\)/.exec(c);
  if (!m) return [c, 1];
  const p = m[1].split(",").map((s) => parseFloat(s));
  return [`rgb(${p[0]},${p[1]},${p[2]})`, p.length > 3 ? p[3] : 1];
}
