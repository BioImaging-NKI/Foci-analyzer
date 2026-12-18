// The Results page: an overview of small graphs of the key measures of an analysis and, always at the same place
// above them, the one chosen there, large and with its settings; graphs added by the user, tests between conditions,
// the results as a table (conditions, images, cells, foci, tracks: table.js) and the tracking of a time-lapse. Everything is linked: a click on a track, a point or a row selects that cell, which the
// Cell card shows (its picture over time, its values, its track) and every graph marks; the card opens it in the
// viewer. The tables come as columns of numbers (columnar.py) and are read again only when they change; graphs
// over time are drawn on a canvas (plots.js), the others with Plotly, and a graph is drawn again only when it changed.

import { $, el, api, apiChoosing, status, fmt, pvalue, helpIcon, isDark, store, condColor, ask, askText } from "./util.js";
import { trackColor } from "./viewer.js";
import { initTable, drawTable, markTable } from "./table.js";
import { Geom, drawBase, drawSelection, drawHover, pick, quantiles, legendHeight, SvgCtx, nearestIndex } from "./plots.js";

const SKIP = new Set(["cell", "frame", "focus", "channel", "x", "y", "z", "track", "parent", "voxels"]);
const HELP = {
  run: "The analyses of the results folder, one card each; the one shown on this page and in the viewer has a yellow border. An analysis has a name (✎ renames it) and grows: analyzing more images with its settings adds them to it, and its tables always hold all its images. Per condition a card shows how many of its images (without those left out on the Experiment page) the analysis holds. Each card says how its settings differ from those of the analysis shown. Show: show that analysis here and in the viewer. Compare: show it next to the one shown: its conditions get its name (Control · Analysis 2) and a paler color, in the graphs and the tests; the p-value between a condition and the same condition of the other analysis treats them as independent, while they are the same images analyzed twice. Use its settings: its settings become the current ones, so the viewer shows its outlines and foci again. Analyze the other n: analyze the images of the experiment that it does not hold yet, with its settings, and add them to it. When the settings differ from those of the latest analysis, Analyze asks whether to update it or to start a new one; the one that is not the latest any more goes to the folder 'previous analyses' in the results folder. Show… and Compare with…: an analysis in another results folder. Images left out on the Experiment page, or no longer in the experiment, are not used on this page (the banner names them; Use them too uses them anyway).",
  graphs: "The overview shows small graphs of the main measures. Click one to show it large, at the same place below the small ones, with its settings: what it shows, its axis and its layers, and to save it or its data. In the large graph, point at a track or a point to see what it is, and click it to select that cell: the Cell card shows it, and the other graphs mark it. + Add graph adds a graph of your own. The page remembers the graphs, also for the next analysis. Reset graphs brings back the overview.",
  measure: "Per cell: one value per nucleus or cell. Number of foci = how many foci of that channel the cell has. Total and mean foci intensity = the summed and mean intensity of its foci, above the local background. Total and mean foci size = the summed and mean size of its foci. Mean intensity of the cell = the mean gray value of that channel in the whole cell, background not subtracted. Background outside the cells = the median gray value there, one value per image (and frame). Intensity fraction in foci = the intensity of its foci divided by the intensity of the whole cell above the background: how much of the protein is in foci. Share of ch A foci on a ch B focus = the fraction of the A foci that colocalize with a B focus; by chance = the same with the B foci at random places. Pearson and Manders = colocalization from the intensities inside the cell.\n\nPer focus: one value per focus of the chosen channel: its size, its mean and peak intensity, the integrated focus intensity (its summed intensity above the local background), and its height (the peak in the filtered image, in units of the threshold).\n\nPer track (time-lapse with tracking): one value per tracked cell, see the help at Tracking.\n\nPer image: cells per image (in a time-lapse: per frame).",
  plot: "Points and box: every cell is a point, the box shows median and quartiles, the large dots are the means per image. Violin and Histogram: the distribution per condition. Scatter: two measures against each other. Over time: a time-lapse frame by frame, shown as the mean with its SEM, as every track (in the color of its track, as in the viewer; with more conditions in the color of the condition) with the mean as a thick line, or as bands: the median with the middle 50 % and 80 % of the cells. Around division: the value of the mother cell before and of the daughters after each division, with time 0 at the frame where the daughters appear. Colocalization: per pair of foci channels, the share of the foci that lie on a focus of the other channel.",
  axis: "log: a logarithmic axis, for values that span orders of magnitude (zeros cannot be shown on it). Min and max: set the axis by hand; empty = automatic, Auto empties both. Same range: graphs of the same measure (in any channel) and of the same kind get one range, so they compare at a glance; every graph with this box on takes part.",
  layers: "What the graph shows. Points: one per cell (or focus, track, image). Box: median and quartiles. Image means: the mean per image (large dots). Mean ± SEM: the mean per condition with its standard error, over the unit chosen at Test per (cells, images or folders). Over time: the SEM band is over the cells of each frame; relative to the first frame divides by the mean of the first frame of the condition, which shows repair kinetics. Around division: after the division the line is the mean of the daughters, or both daughters together (their sum, to compare with the mother); the mean ± SEM is drawn where at least 3 divisions take part.",
  save: "Data (CSV): the values behind this graph as a table (comma-separated). PNG and SVG: the picture, on a white background (SVG can be edited in Illustrator or Inkscape). They are written to the folder 'exported graphs and tables' in the results folder.",
  coloc: "Per pair of foci channels: the share of the foci of one channel that colocalize with a focus of the other, per cell (boxes) with the mean per image (dots). Gray: the share expected when the foci of the other channel lay at random places in the same cell (the chance control). A share clearly above the gray box means real colocalization.",
  unit: "What counts as one independent value in the test, and in the SEM of the condition means in the graphs. Cells of one image are not independent of each other, so a test per cell easily gives very small p-values. Per image or per folder (one folder = one experiment) tests the means, which is the careful choice. Per cell uses Mann-Whitney, means use the Welch t-test; all pairwise p-values are Holm-corrected.",
  tracking: "A track is one cell followed over the frames. In all frames: tracks from the first to the last frame of their image. Divisions: a new track that splits off from a track (its parent); with overlap tracking a cell that the segmentation splits in two counts as a division too. Appear: tracks that start later without a parent (a cell moving in, or a track that broke). Disappear: tracks that end early without dividing (a cell moving out, dying, or a track that broke).\n\nPer track measures (the measure list, Per track): the number of foci at the start and the end of the track, its mean and its peak, the frame of the peak, the time from the start of the track to the peak, the time from the peak until the count is at most half the peak (empty when it does not drop that far), and the count just before the cell divides. Which of these make sense depends on the experiment: a peak and a half-time fit foci that come and go after damage, not foci that stay. Times are in minutes when the time between frames is known, otherwise in frames.\n\nSave track table writes tracks.tsv (one row per track, with all these values) to the results folder.",
  cell: "The cell selected in a graph (a click on a track, a point, or in a row of the table): its picture as the analysis found it, with its outline (white), its neighbors (gray) and its foci, in the frame shown; below, its values and, in a time-lapse, its track over time against the cells of its condition (the median and the middle 50 %). Step through the frames of the track with the arrows or the slider (or ← and → on the keyboard), or play them. Open in viewer shows the cell on the Analyze page. The picture is shown as the viewer shows it: its colors and overlays, and its contrast when the viewer shows the same image. Of a stack, Max shows the max projection and Slice one slice: step through the slices with the slider, ↑ and ↓, or the mouse wheel over the picture (P switches). A focus clicked in the table (Foci) gets a yellow ring, and Slice shows its slice. Esc clears the selection.",
};
const PLOTS = { points: "Points and box", violin: "Violin", histogram: "Histogram", scatter: "Scatter", time: "Over time", division: "Around division", coloc: "Colocalization" };
const SHOWS = { mean: "Mean ± SEM", lines: "Each track and the mean", bands: "Median and spread (bands)" };
const UNIT = { cells: "cell", foci: "focus", tracks: "track", images: "image" };
const UNITS = { cells: "cells", foci: "foci", tracks: "tracks", images: "images" };
// the layers of each kind of graph: [key, label, on by default, (over time) the ways of showing it has them]
const LAYERS = {
  points: [["pts", "points", true], ["box", "box", true], ["img", "image means", true], ["mean", "mean ± SEM", false]],
  violin: [["img", "image means", true], ["mean", "mean ± SEM", false]],
  time: [["sem", "± SEM", true, ["mean"]], ["img", "per image", false, ["mean"]], ["mean", "mean", true, ["lines"]], ["rel", "relative to the first frame", false]],
  division: [["lines", "each division", true], ["mean", "mean ± SEM", true], ["together", "daughters together", false]],
  coloc: [["box", "cells (box)", true], ["chance", "by chance", true], ["img", "image means", true]],
};
const R = { cells: null, foci: null, tracks: null, images: null, summary: null, meta: {}, loaded: false, runs: [], key: null, version: "", idx: null, sel: null };
const C = {};  // the choices on this page: the graphs, what they show
function readChoices() {
  for (const k of Object.keys(C)) delete C[k];
  Object.assign(C, { unit: "image", off: [], removed: [], edits: {}, added: [], big: null }, store("fa.results") || {});
  for (const k of ["removed", "added", "off"]) if (!Array.isArray(C[k])) C[k] = [];
  for (const k of ["table", "measure", "plot", "x", "channel", "log"]) delete C[k];  // the page before the overview
  if (!C.edits || typeof C.edits !== "object") C.edits = {};
}
readChoices();
// made in the Results window, which has closed: this page goes on with them
export function reloadChoices() { readChoices(); FIGS.clear(); CARDS.clear(); if (R.loaded && !$("page-results").hidden) render(); }
// the viewer (in the other window) shows something else: the picture of the Cell card follows it
export function lookChanged() { if (R.loaded && R.sel) drawCell(); }
let hooks = {}, statsRun = 0;
const put = (node, ...kids) => node.replaceChildren(...kids.flat().filter((k) => k !== null && k !== undefined));
const cap = (s) => s.charAt(0).toUpperCase() + s.slice(1);
const num = Number.isFinite;
function maxOf(a) { let m = -Infinity; for (let i = 0; i < a.length; i++) if (a[i] > m) m = a[i]; return m; }

// ---- the tables: columns of numbers (Float64Array, Int32Array) or texts, as columnar.py writes them
function unpack(buf) {
  const head = JSON.parse(new TextDecoder().decode(new Uint8Array(buf, 4, new DataView(buf).getUint32(0, true))));
  const start = Math.ceil((4 + new DataView(buf).getUint32(0, true)) / 8) * 8, out = {};
  for (const [name, t] of Object.entries(head.tables)) {
    const o = { n: t.n };
    for (const c of t.columns) {
      if (c.type === "f8") o[c.name] = new Float64Array(buf, start + c.offset, t.n);
      else if (c.type === "i4") o[c.name] = new Int32Array(buf, start + c.offset, t.n);
      else {
        const codes = new Int32Array(buf, start + c.offset, t.n), v = c.values, a = new Array(t.n);
        for (let i = 0; i < t.n; i++) a[i] = codes[i] < 0 ? null : v[codes[i]];
        o[c.name] = a;
      }
    }
    out[name] = o;
  }
  return out;
}

// ---- what a column is, in words
function lengthUnit() { return R.meta.unit || "µm"; }
function sizeUnit() {  // foci sizes: µm³ when found in 3D in stacks, else µm²
  const imgs = Object.values(R.meta.images || {}), stack = imgs.some((i) => i && i.slices > 1);
  const three = ((R.meta.settings || {}).foci_general || {}).dimension === "3D" && stack;
  return `${lengthUnit()}${three ? "³" : "²"}`;
}
function label(table, col, ch) {
  const u = lengthUnit(), su = sizeUnit();
  let m;
  if (table === "images") return col === "cells" ? (R.timelapse ? "cells per image (per frame)" : "cells per image") : col.replaceAll("_", " ");
  if (table === "foci") {
    const c = ch ? ` (ch ${ch})` : "";
    if (col === "size") return `focus size${c} (${su})`;
    if (col === "detected_size") return `detected focus size${c} (${u})`;
    if (col === "mean") return `mean intensity of the focus${c}`;
    if (col === "peak") return `peak intensity of the focus${c}`;
    if (col === "integrated") return `integrated focus intensity${c}`;
    if (col === "height") return `focus height${c} (× threshold)`;
    if ((m = /^with_ch(\d+)$/.exec(col))) return `on a ch ${m[1]} focus${c} (1 = yes)`;
    return `${col.replaceAll("_", " ")}${c}`;
  }
  if (table === "tracks") {
    if (col === "frames") return "track length (frames)";
    if (col === "minutes") return "track duration (min)";
    if (col === "first_frame") return "first frame of the track";
    if (col === "last_frame") return "last frame of the track";
    if (col === "daughters") return "number of daughter tracks";
    if (col === "division_frame") return "frame of the division";
    if (col === "area_mean") return `mean cell area over the track (${u}²)`;
    if ((m = /^foci_ch(\d+)_(.+)$/.exec(col))) {
      const c = `(ch ${m[1]})`, k = m[2];
      const words = {
        first: `number of foci at the start of the track ${c}`, last: `number of foci at the end of the track ${c}`,
        mean: `mean number of foci over the track ${c}`, peak: `peak number of foci ${c}`, peak_frame: `frame of the peak number of foci ${c}`,
        frames_to_peak: `frames from the start to the peak ${c}`, frames_to_half: `frames from the peak to half the peak ${c}`,
        minutes_to_peak: `time from the start to the peak ${c} (min)`, minutes_to_half: `time from the peak to half the peak ${c} (min)`,
        before_division: `number of foci just before division ${c}`,
      };
      if (words[k]) return words[k];
    }
  }
  if (col === "area") return `cell area (${u}²)`;
  if (col === "volume") return `cell volume (${u}³)`;
  if ((m = /^mean_ch(\d+)$/.exec(col))) return `mean intensity of the cell (ch ${m[1]})`;
  if ((m = /^background_ch(\d+)$/.exec(col))) return `background outside the cells (ch ${m[1]})`;
  if ((m = /^foci_ch(\d+)$/.exec(col))) return `number of foci (ch ${m[1]})`;
  if ((m = /^foci_ch(\d+)_(total|mean)_intensity$/.exec(col))) return `${m[2]} foci intensity (ch ${m[1]})`;
  if ((m = /^foci_ch(\d+)_intensity_fraction$/.exec(col))) return `intensity fraction in foci (ch ${m[1]})`;
  if ((m = /^foci_ch(\d+)_(total|mean)_size$/.exec(col))) return `${m[2]} foci size (ch ${m[1]}, ${su})`;
  if ((m = /^pearson_ch(\d+)_ch(\d+)$/.exec(col))) return `Pearson correlation of ch ${m[1]} and ch ${m[2]}`;
  if ((m = /^coloc_ch(\d+)_ch(\d+)$/.exec(col))) return `number of ch ${m[1]} foci on a ch ${m[2]} focus`;
  if ((m = /^fraction_ch(\d+)_with_ch(\d+)$/.exec(col))) return `share of ch ${m[1]} foci on a ch ${m[2]} focus`;
  if ((m = /^chance_ch(\d+)_with_ch(\d+)$/.exec(col))) return `share of ch ${m[1]} foci on a ch ${m[2]} focus by chance`;
  if ((m = /^manders_ch(\d+)_in_ch(\d+)$/.exec(col))) return `Manders: share of the ch ${m[1]} foci intensity in ch ${m[2]} foci`;
  return col.replaceAll("_", " ").replace(/\bch(\d)/g, "ch $1");
}

// ---- the tables
function tableOf(name) { return { foci: R.foci, tracks: R.tracks, images: R.images }[name] || R.cells; }
function measures(t) { return t ? Object.keys(t).filter((k) => k !== "n" && !SKIP.has(k) && t[k].some(num)) : []; }
function conditions() { const seen = new Set(R.cells.condition); return (R.meta.conditions || []).filter((c) => seen.has(c)).concat([...seen].filter((c) => !(R.meta.conditions || []).includes(c))); }
const shownConditions = () => conditions().filter((c) => !C.off.includes(c));
let chanCache = { key: null, list: [] };
function fociChannels() {
  if (chanCache.key !== R.version) chanCache = { key: R.version, list: R.foci ? [...new Set(R.foci.channel)].filter(num).sort((a, b) => a - b) : [] };
  return chanCache.list;
}
// comparing with another analysis: its conditions are named "<condition><suffix>" and drawn in a paler color of the same
const other = () => R.meta.other || null;
const isOther = (c) => !!other() && String(c).endsWith(other().suffix);
const baseOf = (c) => (isOther(c) ? String(c).slice(0, -other().suffix.length) : c);
function paler(hex, to = isDark() ? 0x1c : 0xff) {
  const n = parseInt(hex.slice(1), 16), f = 0.5;
  const ch = (v) => Math.round(v + (to - v) * f).toString(16).padStart(2, "0");
  return `#${ch(n >> 16)}${ch((n >> 8) & 255)}${ch(n & 255)}`;
}
let lightColors = false;  // while making a picture to save (on white)
function colorOf(c) {
  const bases = [...new Set(conditions().map(baseOf))], col = condColor(bases.indexOf(baseOf(c)));
  return isOther(c) ? paler(col, lightColors ? 0xff : undefined) : col;
}
const dotOf = (c) => el("span", { class: "cond-dot", style: `--g: ${colorOf(c)}` });
// one row per image (and condition, as a compared analysis repeats the images): its number of cells per frame
function imagesTable(c) {
  const per = new Map();
  for (let i = 0; i < c.n; i++) {
    const key = `${c.condition[i]}|${c.path[i]}`, m = per.get(key) || { i, n: 0, frames: new Set() };
    m.n++; m.frames.add(c.frame[i]); per.set(key, m);
  }
  const ms = [...per.values()], out = { n: ms.length };
  for (const k of ["condition", "folder", "image", "path"]) out[k] = ms.map((m) => c[k][m.i]);
  out.frame = ms.map(() => 1);
  out.cells = ms.map((m) => m.n / m.frames.size);
  return out;
}
// minutes from the first frame when the time between frames of every time-lapse image is known
function minutesPerFrame() {
  const imgs = Object.values(R.meta.images || {}).filter((i) => i && i.frames > 1);
  if (!imgs.length || !imgs.every((i) => i.frame_interval > 0)) return null;
  const by = {};
  for (const [p, i] of Object.entries(R.meta.images || {})) if (i && i.frame_interval > 0) by[p] = i.frame_interval / 60;
  return by;
}
const timeOf = (path, frame) => (R.minutes && R.minutes[path] ? (frame - 1) * R.minutes[path] : frame);
const relTime = (path, frames) => (R.minutes && R.minutes[path] ? frames * R.minutes[path] : frames);
const round = (v) => Math.round(v * 1e6) / 1e6;

export function initResults(h) {
  hooks = h;
  document.addEventListener("themechange", () => { if (R.loaded && !$("page-results").hidden) { FIGS.clear(); CARDS.clear(); render(); } });
  document.addEventListener("keydown", onKey);
  new ResizeObserver(() => { for (const v of LIVE.values()) if (v.canvas) paintCanvas(v); }).observe($("results-main"));
  initTable({ R, C, label, measures, shownConditions, dotOf, isOther, fociChannels, selectRow, openRow, openImage: (path) => hooks.openCell(path),
    csvText, changed: () => store("fa.results", C), remark: (path) => ((R.meta.images || {})[path] || {}).remark || "", maxOf });
}

export async function loadResults() {
  try {
    const [info, runs] = await Promise.all([(await api("/api/results/info")).json(), api("/api/runs").then((x) => x.json()).catch(() => ({ runs: [] }))]);
    if (info.key !== R.key) {  // other tables: read them (else the page keeps what it has)
      status("Reading the results…", false, -1);
      const t = unpack(await (await api("/api/results/tables")).arrayBuffer());
      R.cells = t.cells && t.cells.n ? t.cells : null; R.foci = t.foci && t.foci.n ? t.foci : null; R.tracks = t.tracks && t.tracks.n ? t.tracks : null;
      R.key = info.key; R.idx = null; R.sel = null; R.bands = new Map();
      FIGS.clear(); CARDS.clear();
      status("");
    }
    R.summary = info.track_summary || [];
    CZ.mode = null;  // the Z of the Cell card: as the viewer shows it now
    R.meta = info.meta || {}; R.loaded = true; R.runs = runs.runs || [];
    R.version = JSON.stringify([R.key, R.meta.when, R.meta.conditions, R.meta.other && R.meta.other.suffix]);
    R.images = R.cells ? imagesTable(R.cells) : null;
    R.timelapse = !!R.cells && maxOf(R.cells.frame) > 1;
    R.tracked = R.timelapse && !!R.tracks && R.tracks.n > 0 && !!R.cells.track;
    R.divisions = R.tracked && R.tracks.parent.some((p) => p > 0);
    R.minutes = R.timelapse ? minutesPerFrame() : null;
    render();
  } catch (e) { status(e.message, true); }
}

// the analyses of the results folder: the latest one and the previous ones (moved to "previous analyses" by an
// analysis with other settings)
const MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
function shortWhen(when) {  // "2026-12-09 14:30" → "9 Dec 14:30" (with the year when it is not this year)
  const m = /^(\d{4})-(\d{2})-(\d{2}) (\d{2}:\d{2})/.exec(when || "");
  if (!m) return when || "?";
  return `${+m[3]} ${MONTHS[+m[2] - 1]}${+m[1] !== new Date().getFullYear() ? ` ${m[1]}` : ""} ${m[4]}`;
}
const imgsText = (n) => `${n} ${n === 1 ? "image" : "images"}`;
// the analyses as cards above the graphs: each with its name, what differs from the one shown, how many images of
// each condition it holds, and what can be done with it
function dayTime(r) {
  const a = shortWhen(r.created || r.when), b = shortWhen(r.when);
  return a === b ? b : `${a} – ${b}`;
}
// "foci 1 · sensitivity: 8.0 → 12.0" (its value → that of the analysis shown) as "foci 1 · sensitivity 8.0"
function diffText(x) {
  return x.replace(/^(segmentation|foci general|image|timelapse|colocalization) · /, "").replace(/: (.*) → .*$/, " $1");
}
function analysisCard(r) {
  const tags = [r.shown ? el("span", { class: "pill shown", textContent: "shown" }) : "", r.compared ? el("span", { class: "pill compared", textContent: "compared" }) : "",
    r.last ? el("span", { class: "pill", textContent: "latest", title: "The latest analysis in the results folder: Analyze adds images to it" }) : ""];
  const d = r.differences || [];
  const what = r.shown ? el("div", { class: "muted", textContent: r.summary || "" })
    : d.length ? el("div", {}, el("span", { class: "muted", textContent: "its own: " }),
      ...d.slice(0, 4).map((x) => el("span", { class: "diff", textContent: diffText(x), title: `${x.replace(/: (.*) → (.*)$/, ": $1 here, $2 in the analysis shown")}` })),
      d.length > 4 ? el("span", { class: "muted", textContent: ` and ${d.length - 4} more`, title: d.slice(4).map((x) => x.replace(/: (.*) → (.*)$/, ": $1 here, $2 in the analysis shown")).join("\n") }) : "")
    : el("div", { class: "muted", textContent: "the same settings as the analysis shown" });
  const conds = r.conditions.map((c, i) => [c, i]).filter(([c]) => c.of || c.images).map(([c, i]) => el("div", { class: "an-cond", style: `--g: ${condColor(i)}` },
    el("span", { textContent: c.name, title: c.name }), el("div", { class: "meter" }, el("span", { style: `width:${c.of ? Math.round((100 * c.images) / c.of) : 0}%` })),
    el("span", { textContent: `${c.images}/${c.of}`, title: `${c.images} of the ${imgsText(c.of)} of ${c.name} (without those left out) are in this analysis` })));
  const n = r.missing.length;
  return el("div", { class: "an-card" + (r.shown ? " shown" : "") + (r.compared ? " compared" : "") },
    el("div", { class: "an-head" }, el("b", { textContent: r.name, title: r.path }), ...tags,
      el("button", { class: "icon-btn", textContent: "✎", title: "Rename this analysis", "aria-label": "Rename this analysis", onclick: () => renameRun(r) })),
    what,
    ...conds,
    r.outside ? el("div", { class: "muted", textContent: `and ${imgsText(r.outside)} no longer in the experiment` }) : "",
    el("div", { class: "muted small", textContent: `${dayTime(r)} · ${imgsText(r.images)}${r.errors ? ` · ${r.errors} failed` : ""}${r.version ? ` · ${r.version}` : ""}` }),
    el("div", { class: "row" },
      r.shown ? "" : el("button", { textContent: "Show", title: "Show this analysis on this page and in the viewer", onclick: () => openRun({ path: r.path }) }),
      r.shown ? "" : r.compared ? el("button", { textContent: "Stop comparing", onclick: () => compareWith({ clear: true }) })
        : el("button", { textContent: "Compare", title: "Show this analysis next to the one shown: its conditions get its name and a paler color", onclick: () => compareWith({ path: r.path }) }),
      r.current ? "" : el("button", { textContent: "Use its settings", title: "Make the settings of this analysis the current settings (save yours first if you want to keep them)", onclick: () => useRunSettings(r) }),
      n ? el("button", { class: "primary", textContent: `Analyze the other ${n}`, title: `Analyze the ${imgsText(n)} that are not in this analysis yet, with its settings${r.last ? "" : "; it becomes the latest analysis"}`,
        onclick: () => hooks.analyzeInto && hooks.analyzeInto(r) }) : "",
      r.last ? "" : el("button", { textContent: "Delete…", title: "Delete this previous analysis from the disk", onclick: () => deleteRun(r) })));
}
async function deleteRun(r) {
  if (!await ask(`“${r.name}” (${imgsText(r.images)}) is deleted from the disk: its tables (cells, foci, tracks), settings and outlines, in the folder:\n\n${r.path}\n\nThis cannot be undone. The images themselves are not deleted.`,
    { title: "Delete the analysis permanently?", ok: "Delete permanently", danger: true })) return;
  try {
    const x = await (await api("/api/results/delete", { path: r.path })).json();
    await loadResults(); hooks.runChanged && hooks.runChanged();
    status(`The analysis “${x.name}” is deleted${x.left.length ? `; other files stay in its folder: ${x.left.join(", ")}` : ""}`);
  } catch (e) { status(e.message, true); }
}
function drawAnalyses() {
  const box = $("analyses");
  box.hidden = !R.runs.length && !R.cells;
  if (box.hidden) { box.replaceChildren(); return; }
  const open = store("fa.analysesOpen") !== false;
  box.replaceChildren(
    el("div", { class: "an-top" },
      el("h2", { textContent: `Analyses (${R.runs.length})` }), helpIcon(HELP.run),
      el("button", { class: "link", textContent: open ? "Fold" : "Unfold", title: open ? "Show only the names of the analyses" : "Show the cards of the analyses", onclick: () => { store("fa.analysesOpen", !open); drawAnalyses(); } }),
      open ? "" : el("span", { class: "muted", textContent: R.runs.map((r) => `${r.name}${r.shown ? " (shown)" : r.compared ? " (compared)" : ""}`).join(" · ") })),
    open ? el("div", { class: "an-row" }, R.runs.map(analysisCard),
      el("div", { class: "an-card other-folder" },
        el("span", { class: "muted", textContent: "An analysis of another results folder:" }),
        el("button", { textContent: "Show…", title: "Choose the folder of an analysis (with cells.tsv and run.json) and show it here", onclick: () => openRun({ browse: true }) }),
        el("button", { textContent: "Compare with…", title: "Choose the folder of an analysis (with cells.tsv and run.json) and show it next to the one shown", onclick: () => compareWith({}) }))) : "");
}
async function openRun(body) {
  try {
    const r = await apiChoosing("/api/results/run", body);
    if (r.canceled) { render(); return; }
    await loadResults(); hooks.runChanged && hooks.runChanged();
    status(`Shown: the ${r.name}${r.when ? ` (last analyzed ${shortWhen(r.when)})` : ""}`);
  } catch (e) { status(e.message, true); render(); }
}
async function renameRun(run) {
  const shown = run || R.runs.find((x) => x.shown), now = shown ? shown.name : (R.meta.name || "");
  const name = await askText("A name for this analysis, for example what is special about it (“wider border”, “3D deconvolved”).", { title: "Rename the analysis", value: now, ok: "Rename" });
  if (name === null || !name.trim() || name.trim() === now) return;
  try {
    const r = await (await api("/api/results/rename", { path: shown ? shown.path : "", name })).json();
    await loadResults(); hooks.runChanged && hooks.runChanged();
    status(`The analysis is called “${r.name}” now`);
  } catch (e) { status(e.message, true); }
}
async function useAll(on) {
  try { await api("/api/results/use-all", { on }); await loadResults(); hooks.runChanged && hooks.runChanged(); } catch (e) { status(e.message, true); }
}
async function useRunImages() {
  if (!await ask("Open the images of this analysis? They replace the conditions on the Experiment page, and its settings replace the current settings.", { ok: "Open them" })) return;
  try {
    const r = await (await api("/api/results/use-images", {})).json();
    hooks.useImages && hooks.useImages(r);
    await loadResults();
    status(`The images of this analysis are the experiment now${r.missing ? ` (${r.missing} not found)` : ""}: the viewer shows its outlines and foci`);
  } catch (e) { status(e.message, true); }
}
async function useRunSettings(run) {
  try {
    const s = await (await api("/api/results/use-settings", run ? { path: run.path } : {})).json();
    hooks.useSettings && hooks.useSettings(s);
    await loadResults();
    status(run && !run.shown ? `The settings of “${run.name}” are now the current settings`
      : "The settings of this analysis are now the current settings: the viewer shows its outlines and foci for the images it analyzed");
  } catch (e) { status(e.message, true); }
}

// ---- the graphs: the overview (made from the tables), changed or removed by the user, and the graphs added
function measureKey(table, col, ch) { return ch ? `${table}:${col}:${ch}` : `${table}:${col}`; }
function parseKey(m) { const [table, col, ch] = String(m || "").split(":"); return { table, col, ch: ch ? +ch : 0 }; }
// every measure that can be shown: [group, [[key, text], …]]
function measureGroups() {
  const out = [["Per cell", measures(R.cells).map((c) => [measureKey("cells", c), label("cells", c)])]];
  if (R.foci) {
    const cols = measures(R.foci), opts = [], chan = R.foci.channel;
    for (const ch of fociChannels()) {
      for (const c of cols) {
        if (c === `with_ch${ch}`) continue;
        const v = R.foci[c];
        let any = false;
        for (let i = 0; i < R.foci.n && !any; i++) any = chan[i] === ch && num(v[i]);
        if (any) opts.push([measureKey("foci", c, ch), label("foci", c, ch)]);
      }
    }
    out.push(["Per focus", opts]);
  }
  if (R.tracked) out.push(["Per track", measures(R.tracks).map((c) => [measureKey("tracks", c), label("tracks", c)])]);
  out.push(["Per image", [["images:cells", label("images", "cells")]]]);
  return out.filter(([, o]) => o.length);
}
let measureCache = { key: null, groups: null };
function groupsCached() {
  if (measureCache.key !== R.version) measureCache = { key: R.version, groups: measureGroups() };
  return measureCache.groups;
}
const allMeasures = () => new Set(groupsCached().flatMap(([, o]) => o.map(([k]) => k)));
function plotsFor(table) {
  const out = ["points", "violin", "histogram", "scatter"];
  if (table === "cells" && R.timelapse) out.push("time");
  if (table === "cells" && R.divisions) out.push("division");
  if (table === "cells" && pairs().length) out.push("coloc");
  return out;
}
function defaultLayers(plot) { return Object.fromEntries((LAYERS[plot] || []).map(([k, , on]) => [k, on])); }
function overview() {
  const out = [], chs = Object.keys(R.cells).map((k) => /^foci_ch(\d+)$/.exec(k)).filter(Boolean).map((m) => +m[1]);
  const add = (id, m, plot, extra = {}) => out.push({ id, m, plot, same: true, log: false, min: null, max: null, x: "", ...extra });
  if (R.timelapse) {
    for (const ch of chs) add(`d:time:${ch}`, `cells:foci_ch${ch}`, "time");
    if (R.tracked) add("d:tracklen", "tracks:frames", "histogram");
    if (R.divisions) for (const ch of chs) add(`d:division:${ch}`, `cells:foci_ch${ch}`, "division");
  }
  for (const ch of chs) add(`d:count:${ch}`, `cells:foci_ch${ch}`, "points");
  if (R.foci) {
    for (const ch of fociChannels()) add(`d:size:${ch}`, `foci:size:${ch}`, "points");
    for (const ch of fociChannels()) add(`d:intensity:${ch}`, `foci:integrated:${ch}`, "points");
  }
  if (pairs().length) add("d:coloc", "cells:" + pairs()[0][0], "coloc");
  add("d:cells", "images:cells", "points", { layers: { pts: true, box: true, img: false, mean: true } });
  return out;
}
// how a graph over time shows the cells: as chosen, else every track for one condition and the means for more
function showOf(p) {
  if (p.show && SHOWS[p.show] && (p.show !== "lines" || R.tracked)) return p.show;
  return R.tracked && shownConditions().filter((c) => !isOther(c)).length <= 1 && !other() ? "lines" : "mean";
}
function panels() {
  const ok = allMeasures(), out = [];
  for (const p of [...overview().filter((d) => !C.removed.includes(d.id)).map((d) => ({ ...d, ...(C.edits[d.id] || {}) })), ...C.added]) {
    if (!ok.has(p.m)) continue;  // a measure of another analysis (another channel, no tracks): kept, but not shown
    const q = { ...p };
    if (q.plot === "tracks") { q.plot = "time"; q.show = q.show || "lines"; }  // "Tracks" is a way of showing a graph over time now
    q.layers = { ...defaultLayers(q.plot), ...(q.layers || {}) };
    if (!plotsFor(parseKey(q.m).table).includes(q.plot)) q.plot = "points";
    if (q.plot === "time") q.show = showOf(q);
    out.push(q);
  }
  return out;
}
function editPanel(id, patch) {
  const a = C.added.find((p) => p.id === id);
  if (a) Object.assign(a, patch); else C.edits[id] = { ...(C.edits[id] || {}), ...patch };
  changed();
}
function removePanel(id) {
  const k = C.added.findIndex((p) => p.id === id);
  if (k >= 0) C.added.splice(k, 1); else if (!C.removed.includes(id)) C.removed.push(id);
  if (C.big === id) C.big = null;
  changed();
}
function addPanel() {
  const first = [...allMeasures()].find((m) => /^cells:foci_ch\d+$/.test(m)) || [...allMeasures()][0];
  const id = `u${Date.now().toString(36)}`;
  C.added.push({ id, m: first, plot: "points", same: true, log: false, min: null, max: null, x: "" });
  C.big = id; changed(); showBig();
}
// the enlarged graph in view, when less than half of it is (a low window); else the page stays as it is
function showBig() {
  requestAnimationFrame(() => {
    const r = $("big-graph").getBoundingClientRect();
    if (r.top + r.height / 2 > innerHeight || r.bottom < 60 + r.height / 2) $("big-graph").scrollIntoView({ behavior: "smooth", block: "nearest" });
  });
}
function resetPanels() { C.removed = []; C.edits = {}; C.added = []; C.big = null; changed(); }

function render() {
  const side = $("results-side"), banner = $("results-banner");
  if (!R.cells) {
    const unused = R.meta.unused || [];
    side.replaceChildren(el("h2", { textContent: "Results" }),
      unused.length ? el("p", { class: "hint" }, `All ${imgsText(unused.length)} of this analysis are left out on the Experiment page or no longer in the experiment, so there is nothing to show. `,
        el("button", { textContent: "Use them anyway", onclick: () => useAll(true) }))
        : el("p", { class: "hint", textContent: "There are no results yet. Choose 'Analyze all images' on the Analyze page." }));
    drawAnalyses();
    for (const id of ["graphs", "big-graph", "stats-card", "tracking-card", "table-card"]) $(id).replaceChildren();
    LIVE.clear(); CARDS.clear();
    $("tracking-card").hidden = true; $("table-card").hidden = true; $("cell-card").hidden = true;
    banner.hidden = true; return;
  }
  const notes = [];
  if (R.meta.run && !R.meta.run.last) notes.push(`This is the ${R.meta.run.name}, not the latest analysis in the results folder: Analyze adds images to it only with its settings (it then becomes the latest again).`);
  if (!R.meta.current) notes.push(R.meta.run && !R.meta.run.last ? "The current settings are not those of this analysis."
    : "The settings have changed since this analysis: the results below belong to the earlier settings.");
  if (other()) {
    const d = other().differences || [];
    notes.push(`Compared with the ${other().name || other().label} (${other().folder}${other().when ? `, ${other().when}` : ""}): its conditions end in "${other().suffix.trim()}" and are paler. `
      + (d.length ? `Its settings → those of the analysis shown: ${d.slice(0, 8).join("; ")}${d.length > 8 ? `; and ${d.length - 8} more` : ""}.` : "Its settings are the same."));
  }
  for (const e of R.meta.errors || []) notes.push(e);
  const unused = R.meta.unused || [];
  if (unused.length) {
    const left = unused.filter((u) => u.why === "left out"), gone = unused.filter((u) => u.why !== "left out");
    const names = (list) => list.slice(0, 4).map((u) => u.image).join(", ") + (list.length > 4 ? ` and ${list.length - 4} more` : "");
    notes.push(`Not used here (their results stay in the analysis): ${[left.length ? `${imgsText(left.length)} left out on the Experiment page (${names(left)})` : "",
      gone.length ? `${imgsText(gone.length)} no longer in the experiment (${names(gone)})` : ""].filter(Boolean).join("; ")}.`);
  } else if (R.meta.use_all && R.meta.could_leave) notes.push(`All images of the analysis are used, also the ${imgsText(R.meta.could_leave)} left out or no longer in the experiment.`);
  const outside = unused.length ? 0 : R.meta.outside || 0;
  if (outside) notes.push(`${outside === 1 ? "An image" : `${outside} images`} of this analysis ${outside === 1 ? "is" : "are"} not in the experiment (Experiment page), so the viewer cannot show ${outside === 1 ? "it" : "them"}.`);
  banner.hidden = !notes.length; banner.style.whiteSpace = "pre-line";
  banner.replaceChildren(notes.join("\n"), (!R.meta.current && R.meta.settings) || outside || unused.length || R.meta.use_all
    ? el("div", { class: "row", style: "margin-top:6px" },
      unused.length ? el("button", { textContent: "Use them too", title: "Use all images of the analysis on this page, also those left out or no longer in the experiment", onclick: () => useAll(true) }) : "",
      R.meta.use_all && R.meta.could_leave ? el("button", { textContent: "Leave them out again", onclick: () => useAll(false) }) : "",
      outside ? el("button", { textContent: "Open the images of this analysis", title: "Make its images the experiment and its settings the current settings", onclick: useRunImages }) : "",
      !R.meta.current && R.meta.settings ? el("button", { textContent: "Use the settings of this analysis", title: "Make the settings of this analysis the current settings (save yours first if you want to keep them)", onclick: () => useRunSettings() }) : "") : "");

  const field = (lbl, input, help) => el("div", { class: "field" }, el("label", { textContent: lbl }), helpIcon(help), el("div", { class: "control" }, input));
  const unit = el("select", { "aria-label": "Test per", onchange: (e) => { C.unit = e.target.value; changed(); } },
    [["cell", "cell (focus, track)"], ["image", "image"], ["folder", "folder"]].map(([v, t]) => el("option", { value: v, textContent: t })));
  unit.value = C.unit;
  const frames = R.timelapse ? maxOf(R.cells.frame) : 1;
  put(side,
    el("h2", { textContent: "Results" }),
    el("p", { class: "hint small", textContent: `${R.meta.when || ""} · ${R.cells.n} cells${R.foci ? ` · ${R.foci.n} foci` : ""}${R.timelapse ? ` · ${frames} frames` : ""}${R.tracked ? ` · ${R.tracks.n} tracks` : ""}` }),
    R.meta.run ? el("p", { class: "small" }, "Analysis “", el("b", { textContent: R.runs.find((r) => r.shown)?.name || R.meta.name || "" }), "”", other() ? ` · compared with “${other().label}”` : "") : "",
    field("Test per", unit, HELP.unit),
    el("h2", { textContent: "Conditions", style: "margin-top:12px" }),
    el("div", { class: "cond-list" }, conditions().map((c) => el("label", {},
      el("input", { type: "checkbox", checked: !C.off.includes(c), onchange: (e) => { C.off = e.target.checked ? C.off.filter((x) => x !== c) : [...C.off, c]; changed(); } }),
      " ", dotOf(c), c))),
    el("h2", { style: "margin-top:12px" }, "Graphs ", helpIcon(HELP.graphs)),
    el("div", { class: "row" },
      el("button", { class: "primary", textContent: "+ Add graph", title: "A new graph, with its own measure and kind: it opens large, with its settings", onclick: addPanel }),
      el("button", { textContent: "Reset graphs", title: "Back to the overview: the graphs made from this analysis, without your changes and added graphs", onclick: resetPanels })),
    el("div", { class: "row", style: "margin-top:12px" },
      el("button", { textContent: "Open results folder", title: R.meta.folder || "", onclick: async () => { try { await api("/api/results/open", {}); } catch (e) { status(e.message, true); } } }),
      helpIcon("The folder holds cells.tsv (one row per cell), foci.tsv (one row per focus), settings.toml (the settings of this analysis) and run.json; a saved track table is tracks.tsv, saved graphs and their data are in the folder 'exported graphs and tables'. The tables open in Excel, R and Python.")));
  drawAnalyses(); drawGraphs(); drawStats(); drawTable(); drawTracking(); drawCell();
}
function changed() { store("fa.results", C); render(); }
async function compareWith(body) {
  try {
    const r = await apiChoosing("/api/results/other", body);
    if (r.canceled) return;
    C.off = []; store("fa.results", C);
    await loadResults();
    status(r.other ? `Compared with the ${r.other}` : "No other analysis is compared");
  } catch (e) { status(e.message, true); render(); }
}

// the pairs of foci channels with a colocalization share per cell: [column, column of the chance control or null, name]
function pairs() {
  return Object.keys(R.cells).filter((k) => /^fraction_ch\d+_with_ch\d+$/.test(k)).map((k) => {
    const [, a, b] = k.match(/^fraction_ch(\d+)_with_ch(\d+)$/), chance = `chance_ch${a}_with_ch${b}`;
    return [k, chance in R.cells ? chance : null, `ch ${a} on ch ${b}`];
  });
}

// ---- one graph: its traces (Plotly) or its drawing (plots.js), its layout, data table and title
function rowsFor(t, table, ch) {  // indices of the rows that are shown
  const out = [], off = new Set(C.off);
  for (let i = 0; i < t.n; i++) if (!off.has(t.condition[i]) && (table !== "foci" || !ch || t.channel[i] === ch)) out.push(i);
  return out;
}
const mean = (v) => v.reduce((a, b) => a + b, 0) / v.length;
const sem = (v) => { if (v.length < 2) return null; const m = mean(v); return Math.sqrt(v.reduce((a, b) => a + (b - m) ** 2, 0) / (v.length - 1) / v.length); };
function hoverOf(t, table, i) {
  if (table === "images") return t.image[i];
  if (table === "tracks") return `${t.image[i]} · track ${t.track[i]} (frames ${t.first_frame[i]}–${t.last_frame[i]})`;
  return `${t.image[i]}${t.frame && t.frame[i] > 1 ? ` · frame ${t.frame[i]}` : ""} · cell ${t.cell[i]}${table === "foci" ? ` · focus ${t.focus[i]}` : ""}`;
}
// the values per unit of Test per (cells, images or folders) of the rows ii, for the mean ± SEM of a condition
function unitValues(t, table, ii, y) {
  if (C.unit === "cell" || table === "images" && C.unit === "image") return ii.map((i) => y[i]);
  const m = new Map();
  for (const i of ii) { const key = C.unit === "folder" ? t.folder[i] : `${t.folder[i]}|${t.image[i]}`, a = m.get(key) || []; a.push(y[i]); m.set(key, a); }
  return [...m.values()].map(mean);
}
// the measure on the horizontal axis of a scatter graph: the one chosen, or else the cell area (or the first other)
function xColumn(p) {
  const { table, col } = parseKey(p.m), t = tableOf(table), x = parseKey(p.x || "");
  if (x.table === table && x.col && t[x.col]) return x.col;
  const ms = measures(t).filter((m) => m !== col);
  return ms.includes("area") ? "area" : ms[0] || col;
}
function titleOf(p) {
  const { table, col, ch } = parseKey(p.m), what = label(table, col, ch);
  if (p.plot === "coloc") return ["Colocalization of the foci", "per cell"];
  if (p.plot === "time") return [`${cap(what)} over time`, { mean: `mean per ${UNIT[table]}`, lines: "each track, and the mean", bands: "median, 50 % and 80 % of the cells" }[p.show] + (p.layers.rel ? ", relative to the first frame" : "")];
  if (p.plot === "division") return [`${cap(what)} around division`, p.layers.together ? "mother, then both daughters together" : "mother, then the mean of the daughters"];
  if (p.plot === "scatter") return [`${cap(what)} against ${label(table, xColumn(p), ch)}`, `per ${UNIT[table]}`];
  return [cap(what), `per ${UNIT[table]} · ${PLOTS[p.plot].toLowerCase()}`];
}
// median, quartiles and whiskers (1.5 × the box beyond it) of a list of numbers, for a box drawn without all values
function boxStats(vals) {
  const a = Float64Array.from(vals).sort(), n = a.length;
  if (!n) return null;
  const q = (p) => { const r = (n - 1) * p, i = Math.floor(r), f = r - i; return i + 1 < n ? a[i] * (1 - f) + a[i + 1] * f : a[i]; };
  const q1 = q(0.25), q3 = q(0.75), iqr = q3 - q1;
  let lo = q1, hi = q3;
  for (let i = 0; i < n; i++) if (a[i] >= q1 - 1.5 * iqr) { lo = a[i]; break; }
  for (let i = n - 1; i >= 0; i--) if (a[i] <= q3 + 1.5 * iqr) { hi = a[i]; break; }
  return { q1, median: q(0.5), q3, lo, hi };
}
const thin = (list, most) => { const step = Math.max(1, Math.ceil(list.length / most)); return step === 1 ? list : list.filter((_, j) => j % step === 0); };

function figure(p, big) {
  const { table, col, ch } = parseKey(p.m), t = tableOf(table), idx = rowsFor(t, table, ch), conds = shownConditions(), L = p.layers;
  const y = t[col] || [], color = colorOf;
  const dark = isDark() && !lightColors, ink = dark ? "#e6e8ee" : "#1d2330", grid = dark ? "#2c323d" : "#e3e6ec";
  const by = new Map(conds.map((c) => [c, []]));
  for (const i of idx) if (num(y[i]) && by.has(t.condition[i])) by.get(t.condition[i]).push(i);
  const traces = [], csv = { head: [], rows: [] }, out = { traces, csv, axis: "y", table, t };
  const layout = out.layout = {
    paper_bgcolor: lightColors ? "#ffffff" : "rgba(0,0,0,0)", plot_bgcolor: lightColors ? "#ffffff" : "rgba(0,0,0,0)",
    font: { color: ink, family: "system-ui, Segoe UI, sans-serif", size: 13 },
    margin: { l: 62, r: 16, t: 12, b: 46 }, showlegend: false, hovermode: "closest",
    xaxis: { gridcolor: grid, zeroline: false, automargin: true }, yaxis: { gridcolor: grid, zeroline: false, automargin: true, title: { text: label(table, col, ch) } },
  };
  const ids = (i) => [t.condition[i], t.folder[i], t.image[i], ...(table === "tracks" ? [t.track[i]] : table === "images" ? [] : [t.frame[i], t.cell[i]]), ...(table === "foci" ? [t.channel[i], t.focus[i]] : []),
    ...(table === "cells" && t.track ? [t.track[i]] : [])];
  const idHead = ["condition", "folder", "image", ...(table === "tracks" ? ["track"] : table === "images" ? [] : ["frame", "cell"]), ...(table === "foci" ? ["channel", "focus"] : []),
    ...(table === "cells" && t.track ? ["track"] : [])];
  // the rows of the data table are made when the data is saved: for all foci that takes a while
  const raw = (cols) => { csv.head = [...idHead, ...cols]; csv.make = () => { for (const c of conds) for (const i of by.get(c)) csv.rows.push([...ids(i), ...cols.map((k) => t[k][i])]); }; };
  // the selected cell (or track) as a ring, in the graphs of cells and tracks: [x, y] of its row (selPoint)
  const ring = () => { out.selTrace = traces.length; traces.push({ type: "scatter", mode: "markers", x: [], y: [], hoverinfo: "skip", showlegend: false,
    marker: { size: 15, color: "rgba(0,0,0,0)", line: { color: ink, width: 2.5 } } }); };

  if (p.plot === "coloc") {
    drawColoc(t, idx, conds, color, ink, grid, layout, traces, L);
    const cols = pairs().flatMap(([a, b]) => (b ? [a, b] : [a]));
    csv.head = [...idHead, ...cols];
    csv.make = () => { for (const i of idx) if (conds.includes(t.condition[i])) csv.rows.push([...ids(i), ...cols.map((k) => t[k][i])]); };
  } else if (p.plot === "points" || p.plot === "violin") {
    const unitName = UNITS[table], xOf = new Map();
    conds.forEach((c, k) => {
      const ii = by.get(c), vals = ii.map((i) => y[i]);
      if (p.plot === "violin") traces.push({ type: "violin", x0: k, y: thin(vals, 30000), name: c, width: 0.75, line: { color: color(c) }, box: { visible: true }, meanline: { visible: true }, points: false, hoverinfo: "y" });
      else {
        if (L.pts) {
          const step = Math.max(1, Math.ceil(ii.length / (big ? 4000 : 1500))), shown = ii.filter((_, j) => j % step === 0);
          const xs = shown.map((_, j) => k + ((j * 0.6180339) % 1 - 0.5) * 0.5);
          shown.forEach((i, j) => xOf.set(i, xs[j]));
          traces.push({ type: "scatter", mode: "markers", x: xs, y: shown.map((i) => y[i]), customdata: shown,
            text: shown.map((i) => hoverOf(t, table, i)), hovertemplate: "%{text}<br>%{y:.4g}<extra></extra>", marker: { color: color(c), size: table === "images" ? 8 : 4, opacity: table === "images" ? 0.9 : 0.45 } });
        }
        const b = L.box ? boxStats(vals) : null;  // the box from its numbers: Plotly need not see every value
        if (b) traces.push({ type: "box", x: [k], q1: [b.q1], median: [b.median], q3: [b.q3], lowerfence: [b.lo], upperfence: [b.hi], boxpoints: false, width: 0.55,
          line: { color: ink, width: 1.2 }, fillcolor: "rgba(0,0,0,0)", hoverinfo: "y" });
      }
      if (L.img && table !== "images") {
        const means = new Map();  // the mean per image (by image, then folder: no text made per row), the large dots
        for (const i of ii) {
          let f = means.get(t.image[i]); if (!f) means.set(t.image[i], (f = new Map()));
          let m = f.get(t.folder[i]); if (!m) f.set(t.folder[i], (m = [0, 0, t.image[i]]));
          m[0] += y[i]; m[1]++;
        }
        const mm = [...means.values()].flatMap((f) => [...f.values()]);
        traces.push({ type: "scatter", mode: "markers", x: mm.map((_, j) => k + (mm.length > 1 ? (j / (mm.length - 1) - 0.5) * 0.3 : 0)), y: mm.map((m) => m[0] / m[1]),
          text: mm.map((m) => `${m[2]} (mean of ${m[1]} ${unitName})`), hovertemplate: "%{text}<br>%{y:.4g}<extra></extra>",
          marker: { color: color(c), size: 10, line: { color: ink, width: 1.5 } } });
      }
      if (L.mean && ii.length) {
        const v = unitValues(t, table, ii, y), s = sem(v);
        traces.push({ type: "scatter", mode: "markers", x: [k + 0.38], y: [mean(v)], error_y: { type: "data", array: [s || 0], visible: s !== null, color: ink, thickness: 1.5, width: 5 },
          text: [`${c}: mean ± SEM over ${v.length} ${C.unit === "cell" ? unitName : `${C.unit}s`}`], hovertemplate: "%{text}<br>%{y:.4g}<extra></extra>",
          marker: { color: ink, size: 9, symbol: "diamond" } });
      }
    });
    if (p.plot === "points" && (table === "cells" || table === "tracks")) {
      ring();
      out.selPoint = (i) => (num(y[i]) && conds.includes(t.condition[i]) ? [xOf.has(i) ? xOf.get(i) : conds.indexOf(t.condition[i]), y[i]] : null);
    }
    Object.assign(layout.xaxis, { tickvals: conds.map((_, k) => k), ticktext: conds, range: [-0.6, conds.length - (L.mean ? 0.1 : 0.4)] });
    raw([col]);
  } else if (p.plot === "histogram") {
    conds.forEach((c) => traces.push({ type: "histogram", x: by.get(c).map((i) => y[i]), name: c, opacity: 0.6, histnorm: "probability", marker: { color: color(c) } }));
    Object.assign(layout, { barmode: "overlay", showlegend: true, legend: { orientation: "h", y: 1.02, yanchor: "bottom", x: 0 } });
    layout.margin.t = 30;
    layout.xaxis.title = { text: label(table, col, ch) }; layout.yaxis = { gridcolor: grid, zeroline: false, automargin: true, title: { text: `fraction of the ${UNITS[table]}` } };
    out.axis = "x";
    raw([col]);
  } else if (p.plot === "scatter") {
    const xc = xColumn(p), x = t[xc];
    conds.forEach((c) => { const ii = by.get(c).filter((i) => num(x[i]));
      traces.push({ type: "scattergl", mode: "markers", x: ii.map((i) => x[i]), y: ii.map((i) => y[i]), customdata: ii, name: c, text: ii.map((i) => hoverOf(t, table, i)),
        hovertemplate: "%{text}<br>%{x:.4g}, %{y:.4g}<extra></extra>", marker: { color: color(c), size: 5, opacity: 0.55 } }); });
    Object.assign(layout, { showlegend: true, legend: { orientation: "h", y: 1.02, yanchor: "bottom", x: 0 } });
    layout.margin.t = 30;
    layout.xaxis.title = { text: label(table, xc, ch) };
    if (table === "cells" || table === "tracks") { ring(); out.selPoint = (i) => (num(x[i]) && num(y[i]) && conds.includes(t.condition[i]) ? [x[i], y[i]] : null); }
    raw([xc, col]);
  } else if (p.plot === "division") {
    out.model = divisionModel(t, by, conds, y, col, L, csv, color);
    out.model.yLabel = label(table, col, ch);
  } else {  // over time
    out.model = timeModel(t, by, conds, y, col, L, p.show, csv, color);
    out.model.yLabel = `${label(table, col, ch)}${L.rel ? ", relative to the first frame" : ""}`;
  }
  if (out.model) {  // drawn by plots.js: the axis that applyRanges sets, as for Plotly
    out.layout = { yaxis: {} };
    out.model.byKey = new Map();
    for (const g of out.model.groups) for (const ln of g.lines) { const a = out.model.byKey.get(ln.key) || []; a.push(ln); out.model.byKey.set(ln.key, a); }
  }
  return out;
}

// One condition with tracks: every track in its own color (the colors of the viewer), else the color of its condition
const oneCondition = (conds) => conds.length === 1 && !other();
function trackLines(t, ii, y, base, c, conds) {
  const tracks = new Map(), own = oneCondition(conds);
  for (const i of ii) {
    if (!(t.track[i] > 0)) continue;
    const key = `${c}|${t.path[i]}|${t.track[i]}`, a = tracks.get(key) || []; a.push(i); tracks.set(key, a);
  }
  const out = [];
  for (const [key, rows] of tracks) {
    rows.sort((a, b) => t.frame[a] - t.frame[b]);
    const i0 = rows[0];
    out.push({ key, cond: c, rows, path: t.path[i0], track: t.track[i0], color: own ? trackColor(t.track[i0]) : colorOf(c), text: `${t.image[i0]} · track ${t.track[i0]}`,
      xs: Float64Array.from(rows, (i) => timeOf(t.path[i], t.frame[i])), ys: Float64Array.from(rows, (i) => y[i] / base), frames: Array.from(rows, (i) => t.frame[i]) });
  }
  return out;
}
function timeModel(t, by, conds, y, col, L, show, csv, color) {
  const groups = [];
  const head = { mean: ["condition", R.minutes ? "minutes" : "frame", "n", "mean", "sem"], bands: ["condition", R.minutes ? "minutes" : "frame", "n", "p10", "p25", "median", "p75", "p90"],
    lines: ["condition", "folder", "image", "track", "frame", ...(R.minutes ? ["minutes"] : []), col] }[show];
  csv.head = head;
  for (const c of conds) {
    const per = new Map(), imgs = new Map();
    for (const i of by.get(c)) {
      const tm = round(timeOf(t.path[i], t.frame[i])), a = per.get(tm) || []; a.push(y[i]); per.set(tm, a);
      if (L.img && show === "mean") { const m = imgs.get(t.path[i]) || new Map(), b = m.get(tm) || []; b.push(y[i]); m.set(tm, b); imgs.set(t.path[i], m); }
    }
    const tm = [...per.keys()].sort((a, b) => a - b);
    const mu = tm.map((f) => mean(per.get(f))), se = tm.map((f) => sem(per.get(f)));
    const base = L.rel && mu.length && mu[0] ? mu[0] : 1;
    const g = { name: c, color: color(c), lines: R.tracked ? trackLines(t, by.get(c), y, base, c, conds) : [], imgs: [],
      mean: { xs: Float64Array.from(tm), ys: Float64Array.from(mu, (v) => v / base), se: se.map((v) => (v === null ? 0 : v / base)), n: tm.map((f) => per.get(f).length) }, band: null };
    if (show === "bands") {
      const q = quantiles(tm.map((f) => per.get(f).map((v) => v / base)));
      g.band = { xs: Float64Array.from(tm), q };
      tm.forEach((f, j) => csv.rows.push([c, f, per.get(f).length, ...q.map((a) => a[j])]));
    } else if (show === "lines") {
      const before = csv.make;
      csv.make = () => { if (before) before(); for (const ln of g.lines) ln.rows.forEach((i, j) => csv.rows.push([c, t.folder[i], t.image[i], ln.track, t.frame[i], ...(R.minutes ? [round(ln.xs[j])] : []), ln.ys[j]])); };
    } else tm.forEach((f, j) => csv.rows.push([c, f, per.get(f).length, g.mean.ys[j], se[j] === null ? null : se[j] / base]));
    if (L.img && show === "mean") for (const [path, m] of imgs) {
      const ft = [...m.keys()].sort((a, b) => a - b), name = t.image[t.path.indexOf(path)] || path;
      g.imgs.push({ xs: Float64Array.from(ft), ys: Float64Array.from(ft, (f) => mean(m.get(f)) / base), name });
    }
    groups.push(g);
  }
  return { mode: show, groups, xLabel: R.minutes ? "time (min)" : "frame", trackColors: oneCondition(conds) && R.tracked,
    showLines: show === "lines", showMean: show === "mean" || !!L.mean, showSem: show === "mean" && !!L.sem, markers: true, xOfSel: (s) => timeOf(s.path, s.frame) };
}
// Around division: per division (a new track with a parent) the mother before it and the daughters from the frame
// where they appear (time 0). Trackastra ends the mother at a division; overlap tracking lets it go on as one
// daughter, so the mother's own rows from that frame on count as a daughter.
function divisionModel(t, by, conds, y, col, L, csv, color) {
  csv.head = ["row", "condition", "folder", "image", "mother_track", "division_frame", R.minutes ? "minutes_from_division" : "frames_from_division", "n", col, "sem"];
  const groups = [], own = oneCondition(conds);
  for (const c of conds) {
    const tracks = new Map();
    for (const i of by.get(c)) if (t.track[i] > 0) { const key = `${t.path[i]}|${t.track[i]}`, a = tracks.get(key) || []; a.push(i); tracks.set(key, a); }
    const events = new Map();  // path|mother|frame → daughters
    for (const [, ii] of tracks) {
      ii.sort((a, b) => t.frame[a] - t.frame[b]);
      const first = ii[0];
      if (!(t.parent[first] > 0)) continue;
      const key = `${t.path[first]}|${t.parent[first]}|${t.frame[first]}`, e = events.get(key) || { path: t.path[first], mother: t.parent[first], f0: t.frame[first], first, kids: [] };
      e.kids.push(ii); events.set(key, e);
    }
    const per = new Map(), lines = [];  // time from division → values (one per division)
    for (const e of events.values()) {
      const mum = tracks.get(`${e.path}|${e.mother}`) || [], pts = new Map();
      for (const i of mum) { const r = t.frame[i] - e.f0, a = pts.get(r) || []; a.push(y[i]); pts.set(r, a); }
      for (const ii of e.kids) for (const i of ii) { const r = t.frame[i] - e.f0; if (r < 0) continue; const a = pts.get(r) || []; a.push(y[i]); pts.set(r, a); }
      const rel = [...pts.keys()].sort((a, b) => a - b);
      const val = rel.map((r) => (r < 0 ? mean(pts.get(r)) : L.together ? pts.get(r).reduce((a, b) => a + b, 0) : mean(pts.get(r))));
      const x = rel.map((r) => round(relTime(e.path, r)));
      x.forEach((tm, j) => { const a = per.get(tm) || []; a.push(val[j]); per.set(tm, a);
        csv.rows.push(["division", c, t.folder[e.first], t.image[e.first], e.mother, e.f0, tm, rel[j] < 0 ? 1 : pts.get(rel[j]).length, val[j], ""]); });
      lines.push({ key: `${c}|${e.path}|${e.mother}`, cond: c, path: e.path, track: e.mother, color: own ? trackColor(e.mother) : color(c),
        text: `${t.image[e.first]} · track ${e.mother} divides at frame ${e.f0}`, xs: Float64Array.from(x), ys: Float64Array.from(val), frames: rel.map((r) => e.f0 + r) });
    }
    // the mean only where at least 3 divisions (or all, when there are fewer) take part: the ends rest on a few cells
    const need = Math.min(3, events.size), tm = [...per.keys()].filter((f) => per.get(f).length >= need).sort((a, b) => a - b);
    const mu = tm.map((f) => mean(per.get(f))), se = tm.map((f) => sem(per.get(f)));
    tm.forEach((f, j) => csv.rows.push(["mean", c, "", "", "", "", f, per.get(f).length, mu[j], se[j]]));
    groups.push({ name: `${c} (${events.size} divisions)`, color: color(c), lines, imgs: [], band: null,
      mean: tm.length ? { xs: Float64Array.from(tm), ys: Float64Array.from(mu), se: se.map((v) => v || 0), n: tm.map((f) => per.get(f).length) } : null });
  }
  return { mode: "lines", groups, zeroX: true, xLabel: R.minutes ? "time from the division (min)" : "frames from the division", trackColors: own,
    showLines: !!L.lines, showMean: !!L.mean, showSem: !!L.mean, markers: false, xOfSel: () => NaN };
}

function drawColoc(t, idx, conds, color, ink, grid, layout, traces, L) {
  const names = pairs();
  const perImage = (col, c) => {  // mean per image of the cells of condition c
    const m = new Map();
    for (const i of idx) if (t.condition[i] === c && num(t[col][i])) { const key = `${t.folder[i]}|${t.image[i]}`, a = m.get(key) || [0, 0, t.image[i]]; a[0] += t[col][i]; a[1]++; m.set(key, a); }
    return [...m.values()];
  };
  conds.forEach((c) => {
    const x = [], y = [], cx = [], cy = [], mx = [], my = [], mt = [];
    for (const [col, chance, name] of names) {
      for (const i of idx) if (t.condition[i] === c) {
        if (num(t[col][i])) { x.push(name); y.push(t[col][i]); }
        if (chance && num(t[chance][i])) { cx.push(name); cy.push(t[chance][i]); }
      }
      for (const m of perImage(col, c)) { mx.push(name); my.push(m[0] / m[1]); mt.push(`${m[2]} (mean of ${m[1]} cells)`); }
    }
    traces.push({ type: "box", x, y, name: c, legendgroup: c, offsetgroup: c, boxpoints: false, line: { color: L.box ? color(c) : "rgba(0,0,0,0)" }, fillcolor: L.box ? undefined : "rgba(0,0,0,0)", hoverinfo: L.box ? "y" : "skip" });
    if (cx.length && L.chance) traces.push({ type: "box", x: cx, y: cy, name: `${c}: by chance`, legendgroup: c, offsetgroup: `${c} chance`, boxpoints: false,
      line: { color: "#9aa0ad", width: 1.2 }, fillcolor: "rgba(154,160,173,.25)", hoverinfo: "y" });
    if (L.img) traces.push({ type: "box", x: mx, y: my, text: mt, name: `${c}: images`, legendgroup: c, offsetgroup: c, showlegend: false, boxpoints: "all", pointpos: 0, jitter: 0.5,
      line: { color: "rgba(0,0,0,0)" }, fillcolor: "rgba(0,0,0,0)", marker: { color: color(c), size: 9, line: { color: ink, width: 1.2 } }, hovertemplate: "%{text}<br>%{y:.3g}<extra></extra>" });
  });
  Object.assign(layout, { boxmode: "group", showlegend: true, legend: { orientation: "h", y: 1.02, yanchor: "bottom", x: 0 } });
  layout.margin.t = 30;
  layout.yaxis = { gridcolor: grid, zeroline: false, automargin: true, range: [-0.02, 1.02], title: { text: "share of the foci that colocalize" } };
}

// ---- axis ranges: by hand (min, max), shared between graphs of the same measure in other channels, or automatic
function family(p) {  // graphs with the same family get one range when "same range" is on
  if (p.plot === "coloc") return null;
  const k = parseKey(p.m), col = k.col.replace(/ch\d+/g, "chN"), x = p.plot === "scatter" ? xColumn(p).replace(/ch\d+/g, "chN") : "";
  return [k.table, col, p.plot, p.plot === "time" ? p.show : "", x, p.log, !!p.layers.rel, !!p.layers.together].join("|");
}
function dataRange(f, log) {
  let lo = Infinity, hi = -Infinity;
  const take = (v, e = 0) => { if (!num(v)) return; const a = v - (e || 0), b = v + (e || 0);
    if (log) { if (b > 0) { lo = Math.min(lo, a > 0 ? a : b); hi = Math.max(hi, b); } } else { lo = Math.min(lo, a); hi = Math.max(hi, b); } };
  if (f.model) {
    const m = f.model;
    for (const g of m.groups) {
      if (m.showLines) for (const ln of g.lines) for (const v of ln.ys) take(v);
      if (g.band) for (const k of [0, 4]) for (const v of g.band.q[k]) take(v);
      if (g.mean && m.mode !== "bands" && m.showMean) g.mean.ys.forEach((v, j) => take(v, m.showSem ? g.mean.se[j] : 0));
      for (const im of g.imgs) for (const v of im.ys) take(v);
    }
  } else for (const tr of f.traces) {
    if (tr.hoverinfo === "skip" && tr.fill !== "toself") continue;
    if (tr.type === "box" && tr.q1) { take(tr.lowerfence[0]); take(tr.upperfence[0]); continue; }
    const vals = f.axis === "x" ? tr.x : tr.y;
    if (!vals || tr.type === "histogram" && f.axis !== "x") continue;
    const err = f.axis === "y" && tr.error_y && tr.error_y.array;
    vals.forEach((v, j) => take(v, err ? err[j] : 0));
  }
  if (!(hi >= lo)) return null;
  if (log) { const a = Math.log10(lo), b = Math.log10(hi), pad = (b - a || 1) * 0.05; return [a - pad, b + pad]; }
  const pad = (hi - lo || Math.abs(hi) || 1) * 0.05;
  return [lo - pad, hi + pad];
}
function applyRanges(list) {
  const shared = new Map();
  for (const { p, f } of list) {
    const fam = p.same && family(p);
    if (!fam) continue;
    const r = dataRange(f, p.log), s = shared.get(fam);
    if (r) shared.set(fam, s ? [Math.min(s[0], r[0]), Math.max(s[1], r[1])] : r);
  }
  for (const { p, f } of list) {
    const ax = f.layout[f.axis === "x" ? "xaxis" : "yaxis"];
    if (p.plot === "coloc") continue;
    ax.type = p.log ? "log" : "linear"; delete ax.range; ax.autorange = true;
    const fam = p.same && family(p), auto = (fam && shared.get(fam)) || null;
    const hand = [p.min, p.max].map((v, j) => (typeof v === "number" && num(v) ? (p.log ? (v > 0 ? Math.log10(v) : null) : v) : null));
    if (hand[0] === null && hand[1] === null && !auto) continue;
    const base = auto || dataRange(f, p.log) || [0, 1];
    ax.range = [hand[0] ?? base[0], hand[1] ?? base[1]];
    ax.autorange = false;
  }
}

// ---- the grid of graphs. A graph is made again only when what it shows changed (FIGS: by what it depends on), and
// drawn again only when that or its axis changed (CARDS): a click on a condition or on a small graph redraws one or
// two. LIVE: what is drawn, by the name of the graph, and the enlarged one as "big".
const FIGS = new Map(), CARDS = new Map(), LIVE = new Map();
function figKey(p, big) { return JSON.stringify([R.version, p.m, p.plot, p.show, p.x, p.layers, C.off, C.unit, isDark(), conditions().length, p.plot === "points" && big]); }
// A Plotly graph that is replaced gives its WebGL contexts back at once: a browser allows a page only about 16, and
// takes the oldest away when there are more (that was the viewer's: it went blank)
function purgeCard(card) {
  const gd = card && card.querySelector(".gp-plot");
  if (gd && gd._fullLayout && window.Plotly) { try { window.Plotly.purge(gd); } catch { /* gone already */ } }
}
function drawGraphs() {
  const box = $("graphs"), place = $("big-graph"), used = new Set();
  const made = (p, big) => {
    const k = figKey(p, big); used.add(k);
    if (!FIGS.has(k)) { try { FIGS.set(k, figure(p, big)); } catch (e) { console.error(e); FIGS.set(k, { error: e.message }); } }
    return FIGS.get(k);
  };
  const list = panels().map((p) => ({ id: p.id, p, f: made(p, false), isBig: false }));
  // always one graph enlarged, the first when none was chosen: the page keeps its shape
  const chosen = list.find(({ p }) => p.id === C.big) || list[0];
  C.big = chosen ? chosen.id : null;
  if (chosen) list.push({ id: "big", p: chosen.p, f: made(chosen.p, true), isBig: true });
  for (const k of [...FIGS.keys()]) if (!used.has(k)) FIGS.delete(k);
  applyRanges(list.filter(({ f }) => !f.error));
  if (!list.length) {
    for (const e of CARDS.values()) purgeCard(e.card);
    box.replaceChildren(el("div", { class: "card hint" }, "No graphs. Choose + Add graph or Reset graphs."));
    place.replaceChildren();
    LIVE.clear(); CARDS.clear();
    return;
  }
  const cards = [], fresh = [];
  LIVE.clear();
  for (const { id, p, f, isBig } of list) {
    const ax = f.layout ? f.layout[f.axis === "x" ? "xaxis" : "yaxis"] : null;
    const key = JSON.stringify([figKey(p, isBig), p.id, p.log, p.min, p.max, p.same, ax && ax.range, ax && ax.type]);
    let entry = CARDS.get(id);
    if (!entry || entry.key !== key) {
      if (entry) purgeCard(entry.card);
      entry = { key, card: panelCard(p, f, isBig) }; CARDS.set(id, entry); fresh.push({ id, p, f, isBig, card: entry.card });
    }
    if (isBig) { if (place.firstChild !== entry.card) place.replaceChildren(entry.card); } else {
      cards.push(entry.card);
      entry.card.classList.toggle("on", id === C.big);
    }
    LIVE.set(id, { p, f, big: isBig, card: entry.card, ...(entry.canvas ? { canvas: entry.canvas } : {}) });
  }
  for (const id of [...CARDS.keys()]) if (!list.some((x) => x.id === id)) { purgeCard(CARDS.get(id).card); CARDS.delete(id); }
  // only move what moved: replacing all children would make every Plotly graph lay itself out again
  cards.forEach((c, k) => { if (box.children[k] !== c) box.insertBefore(c, box.children[k] || null); });
  while (box.children.length > cards.length) box.lastChild.remove();
  for (const { id, p, f, isBig, card } of fresh) {
    if (f.error) continue;
    const gd = card.querySelector(".gp-plot");
    if (f.model) {
      const v = LIVE.get(id);
      v.canvas = setupCanvas(gd, v);
      CARDS.get(id).canvas = v.canvas;
      paintCanvas(v);
      continue;
    }
    window.Plotly.react(gd, f.traces, isBig ? f.layout : smallLayout(f.layout),
      isBig ? { displaylogo: false, responsive: true, modeBarButtonsToRemove: ["lasso2d", "select2d", "toImage"] } : { staticPlot: true, responsive: true });
    if (isBig) {
      gd.removeAllListeners && gd.removeAllListeners("plotly_click");
      gd.on("plotly_click", (ev) => {
        const q = ev.points.find((pt) => Number.isInteger(pt.customdata));
        if (!q) return;
        if (f.table === "images") hooks.openCell(f.t.path[q.customdata]);
        else selectRow(f.table, f.t, q.customdata);
      });
    }
    markPlotly(LIVE.get(id));
  }
}
// a small graph: no axis titles and no legend (the title above says what it shows, the conditions have their colors)
function smallLayout(l) {
  const ax = (a) => ({ ...a, title: { text: "" }, tickfont: { size: 11 } });
  return { ...l, showlegend: false, font: { ...l.font, size: 12 }, margin: { l: 44, r: 8, t: 6, b: 30 }, xaxis: ax(l.xaxis), yaxis: ax(l.yaxis) };
}
function panelCard(p, f, big) {
  const [title, sub] = titleOf(p);
  const btn = (text, tip, on, cls = "") => el("button", { class: `gp-btn ${cls}`, textContent: text, title: tip, onclick: (e) => { e.stopPropagation(); on(); } });
  const head = el("div", { class: "gp-head" },
    el("div", { class: "gp-title" }, el("b", { textContent: title }), el("span", { class: "muted small", textContent: ` ${sub}` })),
    p.plot === "coloc" ? null : btn("log", p.log ? "Logarithmic axis: on (click for linear)" : "Logarithmic axis: off (click for log)", () => editPanel(p.id, { log: !p.log }), p.log ? "on" : ""),
    btn("×", "Remove this graph (Reset graphs brings the overview back)", () => removePanel(p.id), "gp-x"));
  const plot = el("div", { class: `gp-plot${f.model ? " gp-canvas" : ""}` });
  if (f.error) plot.append(el("p", { class: "hint small", textContent: `This graph cannot be drawn: ${f.error}. Choose another measure or kind, or remove it.` }));
  if (big) return el("div", { class: "card gp big" }, head, el("div", { class: "gp-body" }, plot, controls(p, f)));
  const open = () => { if (C.big !== p.id) { C.big = p.id; changed(); } showBig(); };
  return el("div", { class: "card gp", "data-panel": p.id, tabindex: 0, title: "Click to show it large below, with its settings", onclick: open,
    onkeydown: (e) => { if (e.key === "Enter" && e.target === e.currentTarget) open(); } }, head, plot);
}
function controls(p, f) {
  const { table } = parseKey(p.m);
  const sel = (value, groups, on, aria) => {
    const s = el("select", { "aria-label": aria, onchange: (e) => on(e.target.value) },
      groups.flatMap(([g, opts]) => (g ? [el("optgroup", { label: g }, opts.map(([v, t]) => el("option", { value: v, textContent: t })))] : opts.map(([v, t]) => el("option", { value: v, textContent: t })))));
    s.value = value; return s;
  };
  const measure = sel(p.m, groupsCached(), (v) => editPanel(p.id, { m: v, min: null, max: null, ...(parseKey(v).table !== table ? { x: "" } : {}) }), "Measure");
  const plot = sel(p.plot, [["", plotsFor(table).map((k) => [k, PLOTS[k]])]], (v) => editPanel(p.id, { plot: v, min: null, max: null }), "Graph");
  const t = tableOf(table), k = parseKey(p.m);
  const xs = p.plot === "scatter" ? sel(measureKey(table, xColumn(p), k.ch), [["", measures(t).filter((c) => c !== k.col).map((c) => [measureKey(table, c, k.ch), label(table, c, k.ch)])]], (v) => editPanel(p.id, { x: v }), "Against") : null;
  const show = p.plot === "time" ? sel(p.show, [["", Object.entries(SHOWS).filter(([v]) => v !== "lines" || R.tracked)]], (v) => editPanel(p.id, { show: v, min: null, max: null }), "Show") : null;
  const num2 = (key) => el("input", { type: "number", step: "any", class: "gp-num", value: p[key] ?? "", placeholder: "auto", "aria-label": key === "min" ? "Axis minimum" : "Axis maximum",
    onchange: (e) => editPanel(p.id, { [key]: e.target.value === "" ? null : +e.target.value }) });
  const axisName = f.axis === "x" ? "X axis" : "Y axis";
  const layers = (LAYERS[p.plot] || []).filter(([key, , , modes]) => !(key === "img" && table === "images") && (!modes || modes.includes(p.show)));
  return el("div", { class: "gp-controls" },
    el("div", { class: "gp-row" },
      el("label", {}, "Measure ", measure), helpIcon(HELP.measure),
      el("label", {}, "Graph ", plot), helpIcon(p.plot === "coloc" ? HELP.coloc : HELP.plot),
      show ? el("label", {}, "Show ", show) : null,
      xs ? el("label", {}, "Against ", xs) : null),
    p.plot === "coloc" ? null : el("div", { class: "gp-row" },
      el("span", { class: "muted" }, axisName),
      el("label", {}, el("input", { type: "checkbox", checked: p.log, onchange: (e) => editPanel(p.id, { log: e.target.checked }) }), " log"),
      el("label", {}, "min ", num2("min")), el("label", {}, "max ", num2("max")),
      el("button", { class: "gp-btn", textContent: "Auto", title: "Empty min and max: the axis follows the data", onclick: () => editPanel(p.id, { min: null, max: null }) }),
      el("label", { title: "One range for the graphs of the same measure (in any channel) and the same kind" }, el("input", { type: "checkbox", checked: p.same, onchange: (e) => editPanel(p.id, { same: e.target.checked }) }), " same range as similar graphs"),
      helpIcon(HELP.axis)),
    layers.length ? el("div", { class: "gp-row" }, el("span", { class: "muted" }, "Show"),
      layers.map(([key, text]) => el("label", {}, el("input", { type: "checkbox", checked: !!p.layers[key], onchange: (e) => editPanel(p.id, { layers: { ...p.layers, [key]: e.target.checked } }) }),
        ` ${key === "pts" ? UNITS[table] : text}`)), helpIcon(HELP.layers)) : null,
    el("div", { class: "gp-row" }, el("span", { class: "muted" }, "Save"),
      el("button", { class: "gp-btn", textContent: "Data (CSV)", title: "The values behind this graph as a table, in the folder 'exported graphs and tables' of the results folder", onclick: () => saveData(p, f) }),
      el("button", { class: "gp-btn", textContent: "PNG", title: "The graph as a picture (PNG), in the folder 'exported graphs and tables' of the results folder", onclick: () => savePicture(p, "png") }),
      el("button", { class: "gp-btn", textContent: "SVG", title: "The graph as a drawing that can be edited (SVG), in the folder 'exported graphs and tables' of the results folder", onclick: () => savePicture(p, "svg") }),
      helpIcon(HELP.save)),
    f.model ? el("p", { class: "hint small", style: "margin:0" }, f.model.showLines && f.model.groups.some((g) => g.lines.length)
      ? "Point at a line to see which track it is; click it to show that cell in the Cell card (left) and mark it in the other graphs."
      : `Point at the ${f.model.mode === "bands" ? "median" : "mean"} to read it per frame.${R.tracked ? " A track selected elsewhere is drawn on top, where the axis reaches it." : ""}`) : null);
}

// ---- graphs drawn on a canvas (plots.js): the graph, the selection and the hover each on a layer of their own
function styleOf(small, light = false) {
  const css = getComputedStyle(document.documentElement), v = (n) => css.getPropertyValue(n).trim();
  return light ? { ink: "#1d2330", muted: "#6b7385", grid: "#e3e6ec", bg: "#ffffff", edge: "#ffffff", accent: "#1f7a4d", small, legend: true }
    : { ink: v("--text"), muted: v("--muted"), grid: v("--line"), bg: "transparent", edge: v("--panel"), accent: v("--accent"), small, legend: !small };
}
function setupCanvas(holder, v) {
  holder.replaceChildren();
  const layers = (v.big ? ["base", "sel", "hov"] : ["base", "sel"]).map((n) => el("canvas", { class: `gp-layer gp-${n}` }));
  holder.append(...layers);
  const c = { layers, holder, geom: null };
  if (v.big) {
    const top = layers[layers.length - 1];
    top.addEventListener("pointermove", (e) => {
      const live = LIVE.get("big"); if (!live || !c.geom) return;
      const r = top.getBoundingClientRect(), hit = pick(c.geom, live.f.model, e.clientX - r.left, e.clientY - r.top);
      c.hit = hit;
      drawHover(ctxOf(layers[2], c), c.geom, live.f.model, styleOf(false), hit);
      top.style.cursor = hit && hit.line ? "pointer" : "";
      tip(hit, live.f.model, e);
    });
    top.addEventListener("pointerleave", () => { c.hit = null; if (c.geom) drawHover(ctxOf(layers[2], c), c.geom, null, null, null); tip(null); });
    top.addEventListener("click", () => {
      const hit = c.hit;
      if (hit && hit.line) { const ln = hit.line; selectTrack(ln.cond, ln.path, ln.track, ln.frames ? ln.frames[hit.j] : undefined); }
    });
  }
  return c;
}
function ctxOf(canvas, c) {
  const dpr = window.devicePixelRatio || 1, x = canvas.getContext("2d");
  x.setTransform(dpr, 0, 0, dpr, 0, 0);
  return x;
}
function geomFor(v, w, h, small) {
  const m = v.f.model, legend = small ? 0 : legendHeight(m, w);
  const g = new Geom(w, h, small ? { l: 44, r: 10, t: 8, b: 24 } : { l: 66, r: 18, t: legend + 6, b: 44 });
  let x0 = Infinity, x1 = -Infinity;
  for (const gr of m.groups) {
    for (const s of [gr.mean, gr.band, ...gr.lines]) if (s && s.xs.length) { x0 = Math.min(x0, s.xs[0]); x1 = Math.max(x1, s.xs[s.xs.length - 1]); }
  }
  if (!(x1 >= x0)) { x0 = 0; x1 = 1; }
  const pad = (x1 - x0 || 1) * 0.02;
  g.setX(x0 - pad, x1 + pad);
  const ax = v.f.layout.yaxis, log = ax.type === "log";
  let r = ax.range || dataRange(v.f, log) || (log ? [0, 1] : [0, 1]);
  if (log) r = r.map((e) => 10 ** e);
  g.setY(r[0], r[1], log);
  return g;
}
function paintCanvas(v) {
  const c = v.canvas, w = c.holder.clientWidth, h = c.holder.clientHeight;
  if (!w || !h) return;
  const dpr = window.devicePixelRatio || 1;
  for (const cv of c.layers) { cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); cv.style.width = `${w}px`; cv.style.height = `${h}px`; }
  c.geom = geomFor(v, w, h, !v.big);
  drawBase(ctxOf(c.layers[0], c), c.geom, v.f.model, styleOf(!v.big));
  paintSelection(v);
}
function paintSelection(v) {
  if (!v.canvas || !v.canvas.geom) return;
  const s = R.sel, m = v.f.model;
  m.selKey = s && s.key;
  const sel = s ? { key: s.key, frame: s.frame, x: s.key && m.xOfSel ? m.xOfSel(s) : NaN } : null;
  drawSelection(ctxOf(v.canvas.layers[1], v.canvas), v.canvas.geom, m, styleOf(!v.big), sel);
}
const tipBox = el("div", { class: "gp-tip", hidden: true });
document.body.append(tipBox);
function tip(hit, model, e) {
  if (!hit) { tipBox.hidden = true; return; }
  const xs = R.minutes ? "min" : "frame", x = hit.point.x, y = hit.point.y;
  const at = model.zeroX ? `${fmt(x)} ${R.minutes ? "min" : "frames"} from the division` : `${xs} ${fmt(x)}`;
  if (hit.line) tipBox.textContent = `${hit.line.text} · ${at}: ${fmt(y)}`;
  else {
    const gr = hit.group, n = gr.mean && gr.mean.n ? gr.mean.n[hit.j] : null;
    tipBox.textContent = `${gr.name} · ${at}: ${model.mode === "bands" ? "median" : "mean"} ${fmt(y)}${n ? ` (${n} ${model.zeroX ? "divisions" : "cells"})` : ""}`;
  }
  tipBox.hidden = false;
  const r = tipBox.getBoundingClientRect();
  tipBox.style.left = `${Math.min(e.clientX + 14, innerWidth - r.width - 8)}px`;
  tipBox.style.top = `${Math.min(e.clientY + 14, innerHeight - r.height - 8)}px`;
}
// the selected cell as a ring in the Plotly graphs of cells and tracks
function markPlotly(v) {
  if (!v || v.f.model || v.f.selTrace === undefined) return;
  const gd = v.card.querySelector(".gp-plot"), s = R.sel;
  let row = null;
  if (s) row = v.f.table === "tracks" ? (s.track ? index().trackRow.get(s.key) : undefined) : s.row;
  const pt = row !== null && row !== undefined ? v.f.selPoint(row) : null;
  try { window.Plotly.restyle(gd, { x: [pt ? [pt[0]] : []], y: [pt ? [pt[1]] : []] }, [v.f.selTrace]); } catch { /* not drawn yet */ }
}

function fileName(p) {
  const [title] = titleOf(p);
  return title.replace(/[^\w\- ]+/g, " ").trim().replace(/\s+/g, "_").toLowerCase().slice(0, 80) || "graph";
}
function csvText(head, rows) {
  const cell = (v) => { if (v === null || v === undefined || (typeof v === "number" && !Number.isFinite(v))) return ""; const s = String(v); return /[",\n]/.test(s) ? `"${s.replaceAll('"', '""')}"` : s; };
  return [head, ...rows].map((r) => r.map(cell).join(",")).join("\n") + "\n";
}
async function saveData(p, f) {
  try {
    if (f.csv.make) { f.csv.make(); f.csv.make = null; }
    const r = await (await api("/api/results/save-graph", { kind: "csv", name: fileName(p), data: csvText(f.csv.head, f.csv.rows) })).json();
    status(`Saved the data of the graph: ${r.path}`);
  } catch (e) { status(e.message, true); }
}
// a graph over time as a picture: drawn again on white, with its title, as PNG or (through SvgCtx) as SVG
function canvasPicture(p, f, kind) {
  const W = 1000, H = 600, [title, sub] = titleOf(p), top = 54;
  const g0 = geomFor({ p, f, big: true }, W, H - top, false);
  let ctx, canvas;
  if (kind === "svg") ctx = new SvgCtx(W, H);
  else { canvas = document.createElement("canvas"); canvas.width = W * 2; canvas.height = H * 2; ctx = canvas.getContext("2d"); ctx.setTransform(2, 0, 0, 2, 0, 0); }
  const st = styleOf(false, true);
  // the legend sits below the title: draw everything shifted down
  ctx.fillStyle = "#ffffff"; ctx.fillRect(0, 0, W, H);
  ctx.fillStyle = st.ink; ctx.font = "bold 16px system-ui, Segoe UI, sans-serif"; ctx.textAlign = "start"; ctx.textBaseline = "alphabetic";
  ctx.fillText(title, 16, 24);
  ctx.font = "12px system-ui, Segoe UI, sans-serif"; ctx.fillStyle = st.muted; ctx.fillText(sub, 16, 42);
  ctx.save(); ctx.translate(0, top);
  const gl = new Geom(W, H - top, g0.m); gl.setX(g0.x0, g0.x1); gl.setY(g0.y0, g0.y1, g0.log);
  drawBase(ctx, gl, f.model, { ...st, bg: "transparent" });
  ctx.restore();
  return kind === "svg" ? `data:image/svg+xml,${encodeURIComponent(ctx.toString())}` : canvas.toDataURL("image/png");
}
async function savePicture(p, kind) {
  try {
    lightColors = true;
    let f;
    try {
      f = figure(p);
      const list = panels().map((q) => { try { return { p: q, f: q.id === p.id ? f : figure(q) }; } catch { return null; } });
      applyRanges(list.filter(Boolean));  // the same axis ranges as on the page
    } finally { lightColors = false; }
    let data;
    if (f.model) data = canvasPicture(p, f, kind);
    else {
      const [title, sub] = titleOf(p);
      const traces = f.selTrace === undefined ? f.traces : f.traces.filter((_, k) => k !== f.selTrace);
      const layout = { ...f.layout, title: { text: `${title}<br><span style="font-size:12px">${sub}</span>`, x: 0.02, xanchor: "left" }, margin: { ...f.layout.margin, t: 80 } };
      if (layout.legend) layout.legend = { ...layout.legend, y: -0.2, yanchor: "top" };
      data = await window.Plotly.toImage({ data: traces, layout }, { format: kind, width: 1000, height: 600, scale: kind === "png" ? 2 : 1 });
    }
    const r = await (await api("/api/results/save-graph", { kind, name: fileName(p), data })).json();
    status(`Saved the graph: ${r.path}`);
  } catch (e) { status(e.message, true); }
}

// ---- the selection: one cell (in one frame), and its track when it has one
// the rows of the cells table by condition, image, frame and cell; the rows of each track; the row of each track
function index() {
  if (R.idx) return R.idx;
  const c = R.cells, rows = new Map(), tracks = new Map(), trackRow = new Map();
  for (let i = 0; i < c.n; i++) {
    rows.set(`${c.condition[i]}|${c.path[i]}|${c.frame[i]}|${c.cell[i]}`, i);
    if (c.track && c.track[i] > 0) { const k = `${c.condition[i]}|${c.path[i]}|${c.track[i]}`, a = tracks.get(k) || []; a.push(i); tracks.set(k, a); }
  }
  for (const a of tracks.values()) a.sort((x, y) => c.frame[x] - c.frame[y]);
  if (R.tracks) for (let i = 0; i < R.tracks.n; i++) trackRow.set(`${R.tracks.condition[i]}|${R.tracks.path[i]}|${R.tracks.track[i]}`, i);
  R.idx = { rows, tracks, trackRow };
  return R.idx;
}
// select the cell of row i of the cells table; focus: one of its foci ({ channel, focus, row in the foci table })
function selectCellRow(i, focus = null) {
  const c = R.cells;
  if (i === undefined || i < 0) return;
  const track = c.track && c.track[i] > 0 ? c.track[i] : 0;
  R.sel = { row: i, cond: c.condition[i], path: c.path[i], frame: c.frame[i], cell: c.cell[i], track, key: track ? `${c.condition[i]}|${c.path[i]}|${track}` : null, focus };
  if (focus) CZ.z = "focus";  // in a slice: that of the focus
  selectionChanged();
}
function selectTrack(cond, path, track, frame) {
  const rows = index().tracks.get(`${cond}|${path}|${track}`) || [];
  if (!rows.length) return;
  const i = rows.find((r) => R.cells.frame[r] === frame) ?? rows[0];
  selectCellRow(i);
}
function selectRow(table, t, i) {
  if (table === "cells") return selectCellRow(i);
  if (table === "tracks") return selectTrack(t.condition[i], t.path[i], t.track[i], t.first_frame[i]);
  if (table === "foci") {  // the cell of the focus
    const path = pathOf(t, i), j = index().rows.get(`${t.condition[i]}|${path}|${t.frame[i]}|${t.cell[i]}`);
    if (j !== undefined) selectCellRow(j, { channel: t.channel[i], focus: t.focus[i], row: i }); else openRow(t, i);
  }
}
function setFrame(frame) {
  const s = R.sel;
  if (!s || !s.key) return;
  const rows = index().tracks.get(s.key) || [], i = rows.find((r) => R.cells.frame[r] === frame);
  if (i !== undefined) selectCellRow(i);
}
function stepFrame(d) {
  const s = R.sel;
  if (!s || !s.key) return;
  const rows = index().tracks.get(s.key) || [], k = rows.findIndex((r) => r === s.row);
  if (k + d >= 0 && k + d < rows.length) selectCellRow(rows[k + d]);
}
function clearSelection() { R.sel = null; stopPlay(); selectionChanged(); }
function selectionChanged() {
  for (const v of LIVE.values()) { if (v.canvas) paintSelection(v); else markPlotly(v); }
  drawCell(); markTable();
}
function onKey(e) {
  if ($("page-results").hidden || e.ctrlKey || e.metaKey || e.altKey || !R.sel) return;
  const t = e.target, tag = t.tagName;
  if (tag === "SELECT" || tag === "TEXTAREA" || t.isContentEditable || (tag === "INPUT" && t.type !== "checkbox")) return;
  if (e.key === "Escape") { clearSelection(); return; }
  if (e.key === "ArrowLeft" || e.key === "ArrowRight") { e.preventDefault(); stepFrame(e.key === "ArrowLeft" ? -1 : 1); }
  if ((e.key === "ArrowUp" || e.key === "ArrowDown") && slicesOf(R.sel.path) > 1 && CZ.mode === "slice") {
    e.preventDefault(); stepZ(e.key === "ArrowUp" ? 1 : -1);  // as in the viewer: ↑ the next slice
  }
  if ((e.key === "p" || e.key === "P") && slicesOf(R.sel.path) > 1) {
    if (CZ.mode === "slice") setCardZ("mip"); else if (typeof CZ.z === "number") setCardZ(CZ.z); else { CZ.mode = "slice"; drawCell(); }
  }
}

// ---- the Cell card: the selected cell as the analysis found it, its values and its track
const PICS = new Map();  // picture url → {u: object URL, z: the slice shown, -1 the max projection} (a few dozen kept)
function picture(url) {
  if (PICS.has(url)) { const p = PICS.get(url); PICS.delete(url); PICS.set(url, p); return p; }
  const p = api(url).then(async (r) => ({ z: +(r.headers.get("X-Z") ?? -1), u: URL.createObjectURL(await r.blob()) }));
  p.catch(() => PICS.delete(url));
  PICS.set(url, p);
  while (PICS.size > 80) { const [k, old] = PICS.entries().next().value; PICS.delete(k); old.then((x) => URL.revokeObjectURL(x.u), () => {}); }
  return p;
}
// the Z of the card: the max projection or a slice ("cell": the middle of the cell); taken over from the
// viewer each time the page is shown, after that its own
const CZ = { mode: null, z: "cell", of: null };
const slicesOf = (path) => ((R.meta.images || {})[path] || {}).slices || 1;
const cardZ = (path) => (slicesOf(path) > 1 && CZ.mode === "slice" ? CZ.z : "mip");
function pictureUrl(path, frame, cell, z = cardZ(path)) {
  // the channels and overlays as the viewer shows them (of another image: as it would show it on opening)
  const d = hooks.display ? hooks.display(path) : null, look = !d && hooks.look ? hooks.look() : null;
  const o = hooks.overlays ? hooks.overlays() : null, enc = (v) => encodeURIComponent(JSON.stringify(v));
  const s = R.sel, f = s && s.focus && s.path === path && s.frame === frame && s.cell === cell ? `&focus=${s.focus.channel}:${s.focus.focus}` : "";
  return `/api/results/cell?path=${encodeURIComponent(path)}&frame=${frame}&cell=${cell}&size=264&z=${z}${f}`
    + `${d ? `&display=${enc(d)}` : ""}${look ? `&look=${enc(look)}` : ""}${o ? `&overlays=${enc(o)}` : ""}`;
}
function setCardZ(z) {  // a slice (clamped), or "mip"
  const s = R.sel;
  if (!s) return;
  const n = slicesOf(s.path);
  if (n < 2) return;
  if (z === "mip") CZ.mode = "mip";
  else { CZ.mode = "slice"; CZ.z = Math.max(0, Math.min(n - 1, z)); }
  drawCell();
}
function stepZ(d) {
  const s = R.sel;
  if (!s || slicesOf(s.path) < 2) return false;
  if (CZ.mode !== "slice" || typeof CZ.z !== "number") return false;
  const z = Math.max(0, Math.min(slicesOf(s.path) - 1, CZ.z + d));
  if (z === CZ.z) return false;
  setCardZ(z); return true;
}
let play = 0;
function stopPlay() { if (play) { clearInterval(play); play = 0; } }
function togglePlay() {
  if (play) { stopPlay(); drawCell(); return; }
  play = setInterval(async () => {
    const s = R.sel;
    if (!s || !s.key) return stopPlay();
    const rows = index().tracks.get(s.key) || [], k = rows.indexOf(s.row), next = rows[(k + 1) % rows.length];
    try { await picture(pictureUrl(s.path, R.cells.frame[next], R.cells.cell[next])); } catch { /* shown in the card */ }
    if (play && R.sel === s) selectCellRow(next);
  }, 450);
  drawCell();
}
// the measure of the small graph in the card: of the enlarged graph over time, else of the first one, else foci
function cardMeasure() {
  const list = panels(), big = list.find((p) => p.id === C.big), time = list.filter((p) => p.plot === "time" || p.plot === "division");
  for (const p of [big, ...time]) if (p && parseKey(p.m).table === "cells" && R.cells[parseKey(p.m).col]) return parseKey(p.m).col;
  return Object.keys(R.cells).find((k) => /^foci_ch\d+$/.test(k)) || "area";
}
function condBand(cond, col) {  // per frame of a condition: the 25, 50 and 75 % of a measure (kept)
  const key = `${cond}|${col}`;
  if (R.bands.has(key)) return R.bands.get(key);
  const c = R.cells, per = new Map();
  for (let i = 0; i < c.n; i++) if (c.condition[i] === cond && num(c[col][i])) { const a = per.get(c.frame[i]) || []; a.push(c[col][i]); per.set(c.frame[i], a); }
  const fr = [...per.keys()].sort((a, b) => a - b), q = quantiles(fr.map((f) => per.get(f)));
  const out = { frames: fr, q }; R.bands.set(key, out); return out;
}
function drawCell() {
  const card = $("cell-card");
  if (!R.cells) { card.hidden = true; return; }
  card.hidden = false;
  const s = R.sel, head = el("h2", {}, "Cell ", helpIcon(HELP.cell));
  if (!s) {
    stopPlay();
    put(card, head, el("p", { class: "hint small", style: "margin:0", textContent: `Click ${R.tracked ? "a track in the enlarged graph when it is one over time, " : ""}a point in the enlarged graph, or a row of the table: that cell is shown here, as the analysis found it.` }));
    return;
  }
  const c = R.cells, i = s.row, rows = s.key ? index().tracks.get(s.key) || [i] : [i], k = rows.indexOf(i);
  const frames = R.timelapse ? maxOf(c.frame) : 1, slices = slicesOf(s.path);
  const of = s.key || `${s.path}|${s.frame}|${s.cell}`;
  if (slices > 1 && CZ.mode === null) {  // as the viewer shows it: the projection, or its slice of this image
    const v = hooks.view ? hooks.view(s.path) : null;
    CZ.mode = v && v.mode === "slice" ? "slice" : "mip"; CZ.z = s.focus ? "focus" : v && typeof v.z === "number" ? v.z : "cell"; CZ.of = of;
  }
  if (CZ.of !== of) { CZ.of = of; if (!s.focus && (!s.key || typeof CZ.z !== "number")) CZ.z = "cell"; }  // another cell: its own slice
  head.append(el("span", { class: "muted small", textContent: s.track ? ` track ${s.track}` : ` ${c.cell[i]}` }),
    el("button", { class: "gp-btn gp-x cc-close", textContent: "×", title: "Clear the selection (Esc)", onclick: clearSelection }));
  const pic = el("div", { class: "cc-pic" }), img = el("img", { alt: `cell ${c.cell[i]}` });
  pic.append(img);
  const shown = card.querySelector(".cc-pic img");  // the picture of before stays until the new one is there
  if (shown && shown.src) { img.src = shown.src; img.style.opacity = "0.6"; }
  const zAsked = cardZ(s.path);
  picture(pictureUrl(s.path, s.frame, s.cell)).then((p) => {
    if (R.sel !== s) return;
    img.src = p.u; img.style.opacity = "";
    if (typeof zAsked === "string" && zAsked === CZ.z && CZ.mode === "slice" && p.z >= 0) { CZ.z = p.z; syncZ(); }
  }).catch((e) => { if (R.sel === s) pic.replaceChildren(el("p", { class: "hint small", textContent: `No picture: ${e.message}.` })); });
  for (const d of [1, 2, -1]) {  // the next frames of the track, ahead
    const j = rows[k + d];
    if (j !== undefined) picture(pictureUrl(c.path[j], c.frame[j], c.cell[j])).catch(() => {});
  }
  if (slices > 1 && CZ.mode === "slice" && typeof CZ.z === "number") {  // the slices next to it, ahead
    for (const d of [1, -1, 2, -2]) if (CZ.z + d >= 0 && CZ.z + d < slices) picture(pictureUrl(s.path, s.frame, s.cell, CZ.z + d)).catch(() => {});
  }
  pic.addEventListener("wheel", (e) => {  // the mouse wheel over the picture steps through the slices
    if (slices < 2 || CZ.mode !== "slice" || e.ctrlKey) return;
    if (stepZ(e.deltaY > 0 ? 1 : -1)) e.preventDefault();
  }, { passive: false });
  const zNum = typeof CZ.z === "number" ? CZ.z : 0, zLabel = el("span", { class: "muted small cc-zl" });
  // while a slider is dragged only the picture follows: a redraw of the card would replace the slider under the
  // mouse and end the drag; the card is drawn again when the slider is let go
  const show = (u) => picture(u).then((p) => { if (R.sel === s) { img.src = p.u; img.style.opacity = ""; } }).catch(() => {});
  const dragged = (input, light, full) => {
    input.addEventListener("pointerdown", () => { input.dataset.drag = "1"; });
    input.addEventListener("pointerup", () => setTimeout(() => delete input.dataset.drag, 0));  // after its change
    input.addEventListener("input", () => {
      if (input.dataset.drag) { input.dataset.light = "1"; light(+input.value); } else full(+input.value);
    });
    input.addEventListener("change", () => { if (input.dataset.light) { delete input.dataset.light; full(+input.value); } });
    return input;
  };
  const zRange = dragged(el("input", { type: "range", min: 0, max: slices - 1, value: zNum, disabled: CZ.mode !== "slice", "aria-label": "Slice" }),
    (z) => { CZ.z = z; zLabel.textContent = `z ${z + 1}/${slices}`; show(pictureUrl(s.path, s.frame, s.cell, z)); },
    (z) => setCardZ(z));
  const syncZ = () => {
    zRange.value = typeof CZ.z === "number" ? CZ.z : 0;
    zLabel.textContent = CZ.mode === "slice" ? (typeof CZ.z === "number" ? `z ${CZ.z + 1}/${slices}` : `z …/${slices}`) : "";
  };
  syncZ();
  const zrow = slices > 1 ? el("div", { class: "cc-frames cc-z" },
    el("button", { class: `gp-btn${CZ.mode === "mip" ? " on" : ""}`, textContent: "Max", title: "The max projection (P switches)", onclick: () => setCardZ("mip") }),
    el("button", { class: `gp-btn${CZ.mode === "slice" ? " on" : ""}`, textContent: "Slice", title: "One slice: ↑ ↓ or the mouse wheel over the picture step through them (P switches)",
      onclick: () => { if (typeof CZ.z === "number") setCardZ(CZ.z); else { CZ.mode = "slice"; drawCell(); } } }),
    zRange, zLabel) : null;
  const stepper = rows.length > 1 ? el("div", { class: "cc-frames" },
    el("button", { class: "gp-btn", textContent: "◀", title: "The frame before (←)", disabled: k <= 0, onclick: () => stepFrame(-1) }),
    el("button", { class: "gp-btn", textContent: play ? "❚❚" : "▶", title: play ? "Stop" : "Play the frames of the track", onclick: togglePlay }),
    el("button", { class: "gp-btn", textContent: "▶", title: "The next frame (→)", disabled: k >= rows.length - 1, onclick: () => stepFrame(1) }),
    dragged(el("input", { type: "range", min: 0, max: rows.length - 1, value: k, "aria-label": "Frame of the track" }),
      (j) => show(pictureUrl(c.path[rows[j]], c.frame[rows[j]], c.cell[rows[j]])),
      (j) => selectCellRow(rows[j])),
  ) : null;
  // its values
  const vals = [["Image", c.image[i]], ["Condition", el("span", {}, dotOf(s.cond), s.cond)]];
  if (frames > 1) vals.push(["Frame", `${s.frame} of ${frames}`]);
  vals.push(["Cell", String(c.cell[i])]);
  if (s.focus) {  // the one clicked, with the yellow ring
    const size = R.foci && R.foci.size ? R.foci.size[s.focus.row] : NaN;
    vals.push(["Focus", el("span", { class: "cc-focus", title: "The yellow ring in the picture" }, `${s.focus.focus} in channel ${s.focus.channel}${num(size) ? `, ${fmt(size)} ${sizeUnit()}` : ""}`)]);
  }
  if (s.track) {
    const tr = R.tracks ? index().trackRow.get(s.key) : undefined, T = R.tracks;
    let what = `${rows.length} frame${rows.length === 1 ? "" : "s"} (${c.frame[rows[0]]}–${c.frame[rows[rows.length - 1]]})`;
    if (tr !== undefined && T.parent[tr] > 0) what += `, from track ${T.parent[tr]}`;
    if (tr !== undefined && T.daughters && T.daughters[tr] > 0) what += `, divides${num(T.division_frame[tr]) ? ` at frame ${T.division_frame[tr]}` : ""}`;
    vals.push(["Track", `${s.track}: ${what}`]);
  }
  for (const col of Object.keys(c)) if (/^foci_ch\d+$/.test(col) || col === "area" || col === "volume") if (num(c[col][i])) vals.push([cap(label("cells", col)), fmt(c[col][i])]);
  if (c.check && c.check[i]) vals.push(["Check", c.check[i]]);
  const table = el("table", { class: "cc-vals" }, el("tbody", {}, vals.map(([a, b]) => el("tr", {}, el("th", { textContent: a }), el("td", {}, b)))));
  // its track over time against its condition
  let trace = null;
  if (s.key && rows.length > 1) {
    const col = cardMeasure(), band = condBand(s.cond, col);
    const cv = el("canvas", { class: "cc-trace", title: "Click to show that frame" });
    requestAnimationFrame(() => drawCardTrace(cv, rows, col, band, s));
    cv.addEventListener("click", (e) => {
      const g = cv._geom; if (!g) return;
      const r = cv.getBoundingClientRect(), fr = Math.round(g.iX(e.clientX - r.left));
      const near = rows.map((j) => c.frame[j]), j = nearestIndex(near, fr);
      selectCellRow(rows[j]);
    });
    trace = el("div", {}, el("div", { class: "muted small", style: "margin-top:6px", textContent: cap(label("cells", col)) }), cv);
  }
  put(card, head, pic, zrow, stepper, trace, table,
    el("div", { class: "row", style: "margin-top:8px" },
      el("button", { class: "primary", textContent: "Open in viewer", title: "Show this cell on the Analyze page, in this frame", onclick: () => openRow(c, i) })));
}
function drawCardTrace(cv, rows, col, band, s) {
  const c = R.cells, w = cv.clientWidth || 260, h = 96, dpr = window.devicePixelRatio || 1;
  cv.width = w * dpr; cv.height = h * dpr; cv.style.height = `${h}px`;
  const x = cv.getContext("2d"); x.setTransform(dpr, 0, 0, dpr, 0, 0);
  const st = styleOf(true), g = new Geom(w, h, { l: 34, r: 6, t: 6, b: 18 });
  const fr = rows.map((j) => c.frame[j]), ys = rows.map((j) => c[col][j]);
  let lo = Infinity, hi = -Infinity;
  for (const v of [...ys, ...band.q[1], ...band.q[3]]) if (num(v)) { lo = Math.min(lo, v); hi = Math.max(hi, v); }
  if (!(hi >= lo)) { lo = 0; hi = 1; }
  const pad = (hi - lo || 1) * 0.08;
  g.setX(Math.min(fr[0], band.frames[0] ?? fr[0]), Math.max(fr[fr.length - 1], band.frames[band.frames.length - 1] ?? 1)); g.setY(lo - pad, hi + pad, false);
  const model = { groups: [], xLabel: "", yLabel: "" };
  drawBase(x, g, model, st);
  x.save(); x.beginPath(); x.rect(g.m.l, g.m.t, g.pw, g.ph); x.clip();
  x.fillStyle = "rgba(128,128,128,.22)"; x.beginPath();
  band.frames.forEach((f, j) => (j ? x.lineTo(g.X(f), g.Y(band.q[3][j])) : x.moveTo(g.X(f), g.Y(band.q[3][j]))));
  for (let j = band.frames.length - 1; j >= 0; j--) x.lineTo(g.X(band.frames[j]), g.Y(band.q[1][j]));
  x.fill();
  x.strokeStyle = st.muted; x.lineWidth = 1; x.beginPath(); band.frames.forEach((f, j) => (j ? x.lineTo(g.X(f), g.Y(band.q[2][j])) : x.moveTo(g.X(f), g.Y(band.q[2][j])))); x.stroke();
  const color = trackColor(s.track);
  x.strokeStyle = color; x.lineWidth = 2.2; x.beginPath(); fr.forEach((f, j) => (j ? x.lineTo(g.X(f), g.Y(ys[j])) : x.moveTo(g.X(f), g.Y(ys[j])))); x.stroke();
  const j = fr.indexOf(s.frame);
  if (j >= 0) { x.fillStyle = color; x.strokeStyle = st.edge; x.lineWidth = 2; x.beginPath(); x.arc(g.X(fr[j]), g.Y(ys[j]), 4.5, 0, 2 * Math.PI); x.fill(); x.stroke(); }
  x.restore();
  cv._geom = g;
}

function pathOf(t, i) {
  if (t.path) return t.path[i];
  const c = R.cells, j = c.image.findIndex((im, k) => im === t.image[i] && c.folder[k] === t.folder[i]);
  return j >= 0 ? c.path[j] : null;
}
function openRow(t, i) {
  const path = pathOf(t, i), info = (R.meta.images || {})[path], img = (R.meta.settings || {}).image || {};
  if (!path) return;
  if (!info || !num(t.x[i])) return hooks.openCell(path, t.frame[i]);
  const k = (img.xy_binning || 1) / info.pixel_size, b = img.crop_border || 0;
  // a focus found in 3D: also its slice (z in µm from the first slice; 0 for foci found on a projection)
  const z = t.z && ((R.meta.settings || {}).foci_general || {}).dimension === "3D" ? t.z[i] : undefined;
  hooks.openCell(path, t.frame[i], t.x[i] * k + b, t.y[i] * k + b, t.area ? 4 * Math.sqrt(t.area[i] / Math.PI) * k : 150, z);
}

// ---- tests: for the enlarged graph, or else the first one
async function drawStats() {
  const card = $("stats-card"), run = ++statsRun, list = panels();
  const p = list.find((q) => q.id === C.big) || list.find((q) => !["time", "division"].includes(q.plot)) || list[0];
  if (!p) { card.replaceChildren(); return; }
  const { table, col, ch } = parseKey(p.m), [title] = titleOf(p);
  const head = el("h2", {}, `Tests: ${title} `, helpIcon(HELP.unit));
  const note = (text) => el("p", { class: "hint small", style: "margin:4px 0 0", textContent: text });
  if (["time", "division"].includes(p.plot)) {
    put(card, head, note("A graph over time is not tested here: the tests compare one value per cell, image or folder. To compare a time-lapse, choose a measure per track (for example the peak number of foci, or the number of foci at the end of the track) in a graph of its own, or test the number of foci per cell of all frames together in a Points and box graph."));
    return;
  }
  const cols = p.plot === "coloc" ? pairs().map(([a]) => a) : [col];
  const unit = table === "images" && C.unit === "cell" ? "image" : C.unit;
  const key = JSON.stringify([R.version, table, cols, unit, ch, shownConditions()]);
  if (card.dataset.key === key) return;  // the same tests as shown
  try {
    const all = await Promise.all(cols.map((m) => api("/api/stats", { table, measure: m, unit, channel: ch, conditions: shownConditions() }).then((r) => r.json())));
    if (run !== statsRun) return;
    card.dataset.key = key;
    const what = { cell: UNITS[table], image: "images", folder: "folders" }[unit];
    put(card, head, table === "images" && C.unit === "cell" ? note("Per image: every image is one value.") : null,
      all.map((s, j) => el("div", { class: "stats-block" },
        cols.length > 1 ? el("h3", { class: "small", textContent: cap(label(table, cols[j], ch)) }) : null,
        el("table", {}, el("thead", {}, el("tr", {}, ["Condition", `n (${what})`, "Mean", "SEM", "SD", "Median"].map((h, k) => el("th", { class: k ? "num" : "", textContent: h })))),
          el("tbody", {}, s.summary.map((r) => el("tr", {}, el("td", {}, dotOf(r.condition), r.condition), [r.n, r.mean, r.sem, r.sd, r.median].map((v) => el("td", { class: "num", textContent: fmt(v) })))))),
        s.pairs.length ? el("table", { style: "margin-top:12px" },
          el("thead", {}, el("tr", {}, [`${s.test}`, "p", "p (Holm)"].map((h, k) => el("th", { class: k ? "num" : "", textContent: h })))),
          el("tbody", {}, s.pairs.map((q) => el("tr", {}, el("td", { textContent: `${q.a}  vs  ${q.b}` }), el("td", { class: "num", textContent: pvalue(q.p) }),
            el("td", { class: "num", textContent: pvalue(q.p_holm), style: q.p_holm !== null && q.p_holm < 0.05 ? "font-weight:650" : "" }))))) : null,
        note([s.overall ? `${s.overall.test}: p = ${pvalue(s.overall.p)}.` : "", s.note].filter(Boolean).join(" ")))));
  } catch (e) { if (run === statsRun) { delete card.dataset.key; put(card, head, el("p", { class: "hint", textContent: e.message })); } }
}

// ---- the tracking of a time-lapse: per condition
function drawTracking() {
  const card = $("tracking-card");
  card.hidden = !R.tracked;
  if (!R.tracked) { card.replaceChildren(); return; }
  const rows = (R.summary || []).filter((r) => !C.off.includes(r.condition));
  const pct = (v) => (typeof v === "number" ? `${Math.round(100 * v)} %` : "–");
  put(card,
    el("h2", {}, "Tracking ", helpIcon(HELP.tracking)),
    el("table", {}, el("thead", {}, el("tr", {}, ["Condition", "Images", "Tracks", "In all frames", "Median length (frames)", "Divisions", "Appear", "Disappear"]
      .map((h, k) => el("th", { class: k > 0 ? "num" : "", textContent: h })))),
      el("tbody", {}, rows.map((r) => el("tr", {}, el("td", {}, dotOf(r.condition), r.condition),
        [r.images, r.tracks, `${r.whole} (${pct(r.whole_share)})`, r.median_frames, r.divisions, r.appear, r.disappear].map((v) => el("td", { class: "num", textContent: fmt(v) })))))),
    el("div", { class: "row", style: "margin-top:10px" },
      el("button", { textContent: "Save track table", title: "One row per track, as tracks.tsv in the results folder of this analysis", onclick: saveTracks }),
      el("span", { class: "hint small", style: "margin:0", textContent: R.minutes ? "Times in minutes from the time between frames in the images." : "The images do not say the time between frames: times are in frames." })));
}
async function saveTracks() {
  try {
    const r = await (await api("/api/results/save-tracks", { format: "tsv" })).json();
    status(`Saved the track table (${r.tracks} tracks): ${r.path}`);
  } catch (e) { status(e.message, true); }
}
