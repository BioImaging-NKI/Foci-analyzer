// The Results page: an overview of small graphs of the key measures of an analysis (click one to enlarge it and
// change it), graphs added by the user, tests between conditions, the tracking of a time-lapse, a list per image
// and the cells to check. A click on a point or a row of an enlarged graph opens that cell or image in the viewer.

import { $, el, api, status, fmt, pvalue, helpIcon, isDark, store, condColor, ask } from "./util.js";

const SKIP = new Set(["cell", "frame", "focus", "channel", "x", "y", "z", "track", "parent", "voxels"]);
const HELP = {
  run: "Which analysis the page shows: every Analyze all images (or This image only) is one, with its date and time. An analysis with other settings first moves the analysis before it to the folder 'previous analyses' in the results folder, with its tables, settings and outlines, so it can be shown again here. Other folder…: an analysis in another results folder. Use the settings of this analysis (in the banner, when the current settings differ) makes the viewer show its outlines and foci again. Open the images of this analysis (in the banner, when its images are not in the experiment): its images, results folder and settings are taken over, so the viewer shows what it found in them.",
  compare: "Another analysis next to the one shown: its conditions get its date (Control · 9 Dec 14:30) and a paler color, in the graphs and the tests. The banner lists the settings that differ. The p-value between a condition and the same condition of the other analysis treats them as independent, while they are the same images analyzed twice.",
  graphs: "The overview shows small graphs of the main measures. Click a graph to enlarge it: then you can change what it shows, its axis and its layers, and save it or its data. + Add graph adds a graph of your own. The page remembers the graphs, also for the next analysis. Reset graphs brings back the overview.",
  measure: "Per cell: one value per nucleus or cell. Number of foci = how many foci of that channel the cell has. Total and mean foci intensity = the summed and mean intensity of its foci, above the local background. Total and mean foci size = the summed and mean size of its foci. Mean intensity of the cell = the mean gray value of that channel in the whole cell. Share of ch A foci on a ch B focus = the fraction of the A foci that colocalize with a B focus; by chance = the same with the B foci at random places. Pearson and Manders = colocalization from the intensities inside the cell.\n\nPer focus: one value per focus of the chosen channel: its size, its mean and peak intensity, the integrated focus intensity (its summed intensity above the local background), and its height (the peak in the filtered image, in units of the threshold).\n\nPer track (time-lapse with tracking): one value per tracked cell, see the help at Tracking.\n\nPer image: cells per image (in a time-lapse: per frame).",
  plot: "Points and box: every cell is a point, the box shows median and quartiles, the large dots are the means per image. Violin and Histogram: the distribution per condition. Scatter: two measures against each other. Over time: the mean per frame of a time-lapse, with its SEM. Tracks: one line per tracked cell over time, with the mean per condition as a thick line. Around division: the value of the mother cell before and of the daughters after each division, with time 0 at the frame where the daughters appear. Colocalization: per pair of foci channels, the share of the foci that lie on a focus of the other channel.",
  axis: "log: a logarithmic axis, for values that span orders of magnitude (zeros cannot be shown on it). Min and max: set the axis by hand; empty = automatic, Auto empties both. Same range: graphs of the same measure (in any channel) and of the same kind get one range, so they compare at a glance; every graph with this box on takes part.",
  layers: "What the graph shows. Points: one per cell (or focus, track, image). Box: median and quartiles. Image means: the mean per image (large dots). Mean ± SEM: the mean per condition with its standard error, over the unit chosen at Test per (cells, images or folders). Over time: the SEM band is over the cells of each frame; relative to the first frame divides by the mean of the first frame of the condition, which shows repair kinetics. Around division: after the division the line is the mean of the daughters, or both daughters together (their sum, to compare with the mother); the mean ± SEM is drawn where at least 3 divisions take part.",
  save: "Data (CSV): the values behind this graph as a table (comma-separated). PNG and SVG: the picture, on a white background (SVG can be edited in Illustrator or Inkscape). They are written to the folder 'graphs' in the results folder.",
  coloc: "Per pair of foci channels: the share of the foci of one channel that colocalize with a focus of the other, per cell (boxes) with the mean per image (dots). Gray: the share expected when the foci of the other channel lay at random places in the same cell (the chance control). A share clearly above the gray box means real colocalization.",
  unit: "What counts as one independent value in the test, and in the SEM of the condition means in the graphs. Cells of one image are not independent of each other, so a test per cell easily gives very small p-values. Per image or per folder (one folder = one experiment) tests the means, which is the careful choice. Per cell uses Mann-Whitney, means use the Welch t-test; all pairwise p-values are Holm-corrected.",
  tracking: "A track is one cell followed over the frames. In all frames: tracks from the first to the last frame of their image. Divisions: a new track that splits off from a track (its parent); with overlap tracking a cell that the segmentation splits in two counts as a division too. Appear: tracks that start later without a parent (a cell moving in, or a track that broke). Disappear: tracks that end early without dividing (a cell moving out, dying, or a track that broke).\n\nPer track measures (the measure list, Per track): the number of foci at the start and the end of the track, its mean and its peak, the frame of the peak, the time from the start of the track to the peak, the time from the peak until the count is at most half the peak (empty when it does not drop that far), and the count just before the cell divides. Which of these make sense depends on the experiment: a peak and a half-time fit foci that come and go after damage, not foci that stay. Times are in minutes when the time between frames is known, otherwise in frames.\n\nSave track table writes tracks.tsv (one row per track, with all these values) to the results folder.",
};
const PLOTS = { points: "Points and box", violin: "Violin", histogram: "Histogram", scatter: "Scatter", time: "Over time", tracks: "Tracks", division: "Around division", coloc: "Colocalization" };
const UNIT = { cells: "cell", foci: "focus", tracks: "track", images: "image" };
const UNITS = { cells: "cells", foci: "foci", tracks: "tracks", images: "images" };
// the layers of each kind of graph: [key, label, on by default]
const LAYERS = {
  points: [["pts", "points", true], ["box", "box", true], ["img", "image means", true], ["mean", "mean ± SEM", false]],
  violin: [["img", "image means", true], ["mean", "mean ± SEM", false]],
  time: [["sem", "± SEM", true], ["img", "per image", false], ["rel", "relative to the first frame", false]],
  tracks: [["lines", "tracks", true], ["mean", "mean", true]],
  division: [["lines", "each division", true], ["mean", "mean ± SEM", true], ["together", "daughters together", false]],
  coloc: [["box", "cells (box)", true], ["chance", "by chance", true], ["img", "image means", true]],
};
const R = { cells: null, foci: null, tracks: null, images: null, summary: null, meta: {}, loaded: false, runs: [] };
const C = Object.assign({ unit: "image", off: [], removed: [], edits: {}, added: [], big: null }, store("fa.results") || {});
for (const k of ["removed", "added", "off"]) if (!Array.isArray(C[k])) C[k] = [];
for (const k of ["table", "measure", "plot", "x", "channel", "log"]) delete C[k];  // the page before the overview
if (!C.edits || typeof C.edits !== "object") C.edits = {};
let hooks = {}, statsRun = 0;
const put = (node, ...kids) => node.replaceChildren(...kids.flat().filter((k) => k !== null && k !== undefined));
const cap = (s) => s.charAt(0).toUpperCase() + s.slice(1);

function columns(t) {  // split-oriented JSON → { name: array }
  if (!t) return null;
  const out = { n: t.data.length };
  t.columns.forEach((name, j) => { out[name] = t.data.map((row) => row[j]); });
  return out;
}
function rowsOf(t) { return t ? t.data.map((row) => Object.fromEntries(t.columns.map((c, j) => [c, row[j]]))) : []; }

// ---- what a column is, in words
function lengthUnit() { return R.meta.unit || "µm"; }
function sizeUnit() {  // foci sizes: µm³ when found in 3D in stacks, else µm²
  const imgs = Object.values(R.meta.images || {}), stack = imgs.some((i) => i && i.slices > 1);
  const three = ((R.meta.settings || {}).foci_general || {}).dimension === "3D" && stack;
  return `${lengthUnit()}${three ? "³" : "²"}`;
}
const timeUnit = () => (R.minutes ? "min" : "frames");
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
  if ((m = /^foci_ch(\d+)$/.exec(col))) return `number of foci (ch ${m[1]})`;
  if ((m = /^foci_ch(\d+)_(total|mean)_intensity$/.exec(col))) return `${m[2]} foci intensity (ch ${m[1]})`;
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
function measures(t) { return t ? Object.keys(t).filter((k) => k !== "n" && !SKIP.has(k) && t[k].some((v) => typeof v === "number")) : []; }
function conditions() { return (R.meta.conditions || []).filter((c) => R.cells.condition.includes(c)).concat([...new Set(R.cells.condition)].filter((c) => !(R.meta.conditions || []).includes(c))); }
const shownConditions = () => conditions().filter((c) => !C.off.includes(c));
const fociChannels = () => (R.foci ? [...new Set(R.foci.channel)].filter((c) => typeof c === "number").sort((a, b) => a - b) : []);
// comparing with another analysis: its conditions are named "<condition><suffix>" and drawn in a paler color of the same
const other = () => R.meta.other || null;
const isOther = (c) => !!other() && String(c).endsWith(other().suffix);
const baseOf = (c) => (isOther(c) ? String(c).slice(0, -other().suffix.length) : c);
function paler(hex, to = isDark() ? 0x1c : 0xff) {
  const n = parseInt(hex.slice(1), 16), f = 0.5;
  const ch = (v) => Math.round(v + (to - v) * f).toString(16).padStart(2, "0");
  return `#${ch(n >> 16)}${ch((n >> 8) & 255)}${ch(n & 255)}`;
}
function rgba(hex, a) { const n = parseInt(hex.slice(1), 16); return `rgba(${n >> 16},${(n >> 8) & 255},${n & 255},${a})`; }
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

export function initResults(h) { hooks = h; document.addEventListener("themechange", () => { if (R.loaded && !$("page-results").hidden) drawGraphs(); }); }

export async function loadResults() {
  try {
    const [r, runs] = await Promise.all([(await api("/api/results")).json(), api("/api/runs").then((x) => x.json()).catch(() => ({ runs: [] }))]);
    R.cells = columns(r.cells); R.foci = columns(r.foci); R.tracks = columns(r.tracks); R.summary = rowsOf(r.track_summary);
    R.meta = r.meta || {}; R.loaded = true; R.runs = runs.runs || [];
    R.images = R.cells ? imagesTable(R.cells) : null;
    R.timelapse = !!R.cells && R.cells.frame.some((f) => f > 1);
    R.tracked = R.timelapse && !!R.tracks && R.tracks.n > 0;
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
const runText = (r) => `${shortWhen(r.when)}${r.last ? " · latest" : ""}`;
const runTitle = (r) => `${r.last ? "The latest analysis" : "A previous analysis"} in the results folder, ${r.when || ""}, ${r.images} image${r.images === 1 ? "" : "s"}`
  + (r.differences && r.differences.length ? `. Its settings → those of the latest: ${r.differences.join("; ")}` : r.last ? "" : ". The same settings as the latest analysis");
function runField() {
  const OTHER = "\u0001other";
  const s = el("select", { "aria-label": "Analysis", onchange: (e) => openRun(e.target.value === OTHER ? { browse: true } : { path: e.target.value }) },
    R.runs.map((r) => el("option", { value: r.path, textContent: runText(r), title: runTitle(r) })),
    el("option", { value: OTHER, textContent: "Other folder…" }));
  const shown = R.runs.find((r) => r.shown);
  if (shown) s.value = shown.path;
  else s.prepend(el("option", { value: "", textContent: R.meta.run ? R.meta.run.name : "—", selected: true, disabled: true }));
  return s;
}
function compareField() {
  const OTHER = "\u0001other";
  const s = el("select", { "aria-label": "Compare with", onchange: (e) => compareWith(!e.target.value ? { clear: true } : e.target.value === OTHER ? {} : { path: e.target.value }) },
    el("option", { value: "", textContent: "—" }),
    R.runs.filter((r) => !r.shown).map((r) => el("option", { value: r.path, textContent: runText(r), title: runTitle(r) })),
    el("option", { value: OTHER, textContent: "Other folder…" }));
  const cmp = R.runs.find((r) => r.compared);
  if (cmp) s.value = cmp.path;
  else if (other()) s.prepend(el("option", { value: "\u0002", textContent: other().label, selected: true }));
  return s;
}
async function openRun(body) {
  try {
    const r = await (await api("/api/results/run", body)).json();
    if (r.canceled) { render(); return; }
    await loadResults(); hooks.runChanged && hooks.runChanged();
    status(`Shown: the ${r.name}${r.name === "latest analysis" && r.when ? ` (${r.when})` : ""}`);
  } catch (e) { status(e.message, true); render(); }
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
async function useRunSettings() {
  try {
    const s = await (await api("/api/results/use-settings", {})).json();
    hooks.useSettings && hooks.useSettings(s);
    await loadResults();
    status("The settings of this analysis are now the current settings: the viewer shows its outlines and foci for the images it analyzed");
  } catch (e) { status(e.message, true); }
}

// ---- the graphs: the overview (made from the tables), changed or removed by the user, and the graphs added
function measureKey(table, col, ch) { return ch ? `${table}:${col}:${ch}` : `${table}:${col}`; }
function parseKey(m) { const [table, col, ch] = String(m || "").split(":"); return { table, col, ch: ch ? +ch : 0 }; }
// every measure that can be shown: [group, [[key, text], …]]
function measureGroups() {
  const out = [["Per cell", measures(R.cells).map((c) => [measureKey("cells", c), label("cells", c)])]];
  if (R.foci) {
    const cols = measures(R.foci), opts = [];
    for (const ch of fociChannels()) {
      for (const c of cols) {
        if (c === `with_ch${ch}`) continue;
        if (!R.foci[c].some((v, i) => typeof v === "number" && R.foci.channel[i] === ch)) continue;
        opts.push([measureKey("foci", c, ch), label("foci", c, ch)]);
      }
    }
    out.push(["Per focus", opts]);
  }
  if (R.tracked) out.push(["Per track", measures(R.tracks).map((c) => [measureKey("tracks", c), label("tracks", c)])]);
  out.push(["Per image", [["images:cells", label("images", "cells")]]]);
  return out.filter(([, o]) => o.length);
}
const allMeasures = () => new Set(measureGroups().flatMap(([, o]) => o.map(([k]) => k)));
function plotsFor(table) {
  const out = ["points", "violin", "histogram", "scatter"];
  if (table === "cells" && R.timelapse) out.push("time");
  if (table === "cells" && R.tracked) out.push("tracks");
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
function panels() {
  const ok = allMeasures(), out = [];
  for (const p of [...overview().filter((d) => !C.removed.includes(d.id)).map((d) => ({ ...d, ...(C.edits[d.id] || {}) })), ...C.added]) {
    if (!ok.has(p.m)) continue;  // a measure of another analysis (another channel, no tracks): kept, but not shown
    const q = { ...p, layers: { ...defaultLayers(p.plot), ...(p.layers || {}) } };
    if (!plotsFor(parseKey(q.m).table).includes(q.plot)) q.plot = "points";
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
  C.big = id; changed();
  requestAnimationFrame(() => { const n = document.querySelector(`[data-panel="${id}"]`); if (n) n.scrollIntoView({ behavior: "smooth", block: "nearest" }); });
}
function resetPanels() { C.removed = []; C.edits = {}; C.added = []; C.big = null; changed(); }

function render() {
  const side = $("results-side"), banner = $("results-banner");
  if (!R.cells) {
    side.replaceChildren(el("h2", { textContent: "Results" }), el("p", { class: "hint", textContent: "There are no results yet. Choose 'Analyze all images' on the Analyze page." }),
      R.runs.length ? el("div", { class: "field" }, el("label", { textContent: "Analysis" }), helpIcon(HELP.run), el("div", { class: "control" }, runField())) : null);
    for (const id of ["graphs", "stats-card", "tracking-card", "images-card", "check-card"]) $(id).replaceChildren();
    $("tracking-card").hidden = true;
    banner.hidden = true; return;
  }
  const notes = [];
  if (R.meta.run && !R.meta.run.last) notes.push(`This is the ${R.meta.run.name}, not the latest analysis in the results folder.`);
  if (!R.meta.current) notes.push(R.meta.run && !R.meta.run.last ? "The current settings are not those of this analysis."
    : "The settings have changed since this analysis: the results below belong to the earlier settings.");
  if (other()) {
    const d = other().differences || [];
    notes.push(`Compared with the ${other().name || other().label} (${other().folder}${other().when ? `, ${other().when}` : ""}): its conditions end in "${other().suffix.trim()}" and are paler. `
      + (d.length ? `Its settings → those of the analysis shown: ${d.slice(0, 8).join("; ")}${d.length > 8 ? `; and ${d.length - 8} more` : ""}.` : "Its settings are the same."));
  }
  for (const e of R.meta.errors || []) notes.push(e);
  const outside = R.meta.outside || 0;
  if (outside) notes.push(`${outside === 1 ? "An image" : `${outside} images`} of this analysis ${outside === 1 ? "is" : "are"} not in the experiment (Experiment page), so the viewer cannot show ${outside === 1 ? "it" : "them"}.`);
  banner.hidden = !notes.length; banner.style.whiteSpace = "pre-line";
  banner.replaceChildren(notes.join("\n"), (!R.meta.current && R.meta.settings) || outside
    ? el("div", { class: "row", style: "margin-top:6px" },
      outside ? el("button", { textContent: "Open the images of this analysis", title: "Its images become the experiment (per condition), its folder the results folder and its settings the current settings (save yours first with Save settings… if you want to keep them): the viewer shows its outlines and foci for every image, without analyzing again", onclick: useRunImages }) : "",
      !R.meta.current && R.meta.settings ? el("button", { textContent: "Use the settings of this analysis", title: "Make the settings of this analysis the current settings (save yours first with Save settings… if you want to keep them): the viewer then shows its outlines and foci for the images it analyzed", onclick: useRunSettings }) : "") : "");

  const field = (lbl, input, help) => el("div", { class: "field" }, el("label", { textContent: lbl }), helpIcon(help), el("div", { class: "control" }, input));
  const unit = el("select", { "aria-label": "Test per", onchange: (e) => { C.unit = e.target.value; changed(); } },
    [["cell", "cell (focus, track)"], ["image", "image"], ["folder", "folder"]].map(([v, t]) => el("option", { value: v, textContent: t })));
  unit.value = C.unit;
  const frames = R.timelapse ? Math.max(...R.cells.frame) : 1;
  put(side,
    el("h2", { textContent: "Results" }),
    el("p", { class: "hint small", textContent: `${R.meta.when || ""} · ${R.cells.n} cells${R.foci ? ` · ${R.foci.n} foci` : ""}${R.timelapse ? ` · ${frames} frames` : ""}${R.tracked ? ` · ${R.tracks.n} tracks` : ""}` }),
    field("Analysis", runField(), HELP.run),
    field("Compare with", compareField(), HELP.compare),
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
      helpIcon("The folder holds cells.tsv (one row per cell), foci.tsv (one row per focus), settings.toml (the settings of this analysis) and run.json; a saved track table is tracks.tsv, saved graphs and their data are in the folder 'graphs'. The tables open in Excel, R or Python.")));
  drawGraphs(); drawStats(); drawTracking(); drawImages(); drawCheck();
}
function changed() { store("fa.results", C); render(); }
async function compareWith(body) {
  try {
    const r = await (await api("/api/results/other", body)).json();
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

// ---- one graph: its traces, layout, data table and title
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
  if (p.plot === "time") return [`${cap(what)} over time`, `mean per ${UNIT[table]}${p.layers.rel ? ", relative to the first frame" : ""}`];
  if (p.plot === "tracks") return [`${cap(what)} per track`, "each tracked cell over time"];
  if (p.plot === "division") return [`${cap(what)} around division`, p.layers.together ? "mother, then both daughters together" : "mother, then the mean of the daughters"];
  if (p.plot === "scatter") return [`${cap(what)} against ${label(table, xColumn(p), ch)}`, `per ${UNIT[table]}`];
  return [cap(what), `per ${UNIT[table]} · ${PLOTS[p.plot].toLowerCase()}`];
}

function figure(p) {
  const { table, col, ch } = parseKey(p.m), t = tableOf(table), idx = rowsFor(t, table, ch), conds = shownConditions(), L = p.layers;
  const y = t[col] || [], color = colorOf;
  const dark = isDark() && !lightColors, ink = dark ? "#e6e8ee" : "#1d2330", grid = dark ? "#2c323d" : "#e3e6ec";
  const by = new Map(conds.map((c) => [c, []]));
  for (const i of idx) if (typeof y[i] === "number" && by.has(t.condition[i])) by.get(t.condition[i]).push(i);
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
  const raw = (cols) => { csv.head = [...idHead, ...cols]; for (const c of conds) for (const i of by.get(c)) csv.rows.push([...ids(i), ...cols.map((k) => t[k][i])]); };

  if (p.plot === "coloc") {
    drawColoc(t, idx, conds, color, ink, grid, layout, traces, L);
    const cols = pairs().flatMap(([a, b]) => (b ? [a, b] : [a]));
    csv.head = [...idHead, ...cols];
    for (const i of idx) if (conds.includes(t.condition[i])) csv.rows.push([...ids(i), ...cols.map((k) => t[k][i])]);
  } else if (p.plot === "points" || p.plot === "violin") {
    const unitName = UNITS[table];
    conds.forEach((c, k) => {
      const ii = by.get(c), vals = ii.map((i) => y[i]);
      if (p.plot === "violin") traces.push({ type: "violin", x0: k, y: vals, name: c, width: 0.75, line: { color: color(c) }, box: { visible: true }, meanline: { visible: true }, points: false, hoverinfo: "y" });
      else {
        if (L.pts) {
          const step = Math.max(1, Math.ceil(ii.length / 4000)), shown = ii.filter((_, j) => j % step === 0);
          traces.push({ type: "scatter", mode: "markers", x: shown.map((_, j) => k + ((j * 0.6180339) % 1 - 0.5) * 0.5), y: shown.map((i) => y[i]), customdata: shown,
            text: shown.map((i) => hoverOf(t, table, i)), hovertemplate: "%{text}<br>%{y:.4g}<extra></extra>", marker: { color: color(c), size: table === "images" ? 8 : 4, opacity: table === "images" ? 0.9 : 0.45 } });
        }
        if (L.box) traces.push({ type: "box", x0: k, y: vals, boxpoints: false, width: 0.55, line: { color: ink, width: 1.2 }, fillcolor: "rgba(0,0,0,0)", hoverinfo: "y" });
      }
      if (L.img && table !== "images") {
        const means = new Map();  // the mean per image, the large dots
        for (const i of ii) { const key = `${t.folder[i]}|${t.image[i]}`, m = means.get(key) || [0, 0, t.image[i]]; m[0] += y[i]; m[1]++; means.set(key, m); }
        const mm = [...means.values()];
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
    conds.forEach((c) => { const ii = by.get(c).filter((i) => typeof x[i] === "number");
      traces.push({ type: "scattergl", mode: "markers", x: ii.map((i) => x[i]), y: ii.map((i) => y[i]), customdata: ii, name: c, text: ii.map((i) => hoverOf(t, table, i)),
        hovertemplate: "%{text}<br>%{x:.4g}, %{y:.4g}<extra></extra>", marker: { color: color(c), size: 5, opacity: 0.55 } }); });
    Object.assign(layout, { showlegend: true, legend: { orientation: "h", y: 1.02, yanchor: "bottom", x: 0 } });
    layout.margin.t = 30;
    layout.xaxis.title = { text: label(table, xc, ch) };
    raw([xc, col]);
  } else if (p.plot === "tracks") {
    csv.head = ["condition", "folder", "image", "track", "frame", ...(R.minutes ? ["minutes"] : []), col];
    conds.forEach((c) => {
      const tracks = new Map(), per = new Map();
      for (const i of by.get(c)) {
        if (!(t.track[i] > 0)) continue;
        const key = `${t.path[i]}|${t.track[i]}`, a = tracks.get(key) || []; a.push(i); tracks.set(key, a);
        const tm = round(timeOf(t.path[i], t.frame[i])), f = per.get(tm) || []; f.push(y[i]); per.set(tm, f);
      }
      const all = [...tracks.values()];
      all.forEach((ii) => {
        ii.sort((a, b) => t.frame[a] - t.frame[b]);
        for (const i of ii) csv.rows.push([c, t.folder[i], t.image[i], t.track[i], t.frame[i], ...(R.minutes ? [round(timeOf(t.path[i], t.frame[i]))] : []), y[i]]);
      });
      if (L.lines) all.slice(0, 400).forEach((ii) => {
        traces.push({ type: "scatter", mode: "lines", x: ii.map((i) => timeOf(t.path[i], t.frame[i])), y: ii.map((i) => y[i]), customdata: ii, showlegend: false, opacity: 0.45,
          text: ii.map((i) => `${t.image[i]} · track ${t.track[i]} · frame ${t.frame[i]}`), hovertemplate: "%{text}<br>%{y:.4g}<extra></extra>", line: { color: color(c), width: 1 } });
      });
      if (L.mean) {
        const tm = [...per.keys()].sort((a, b) => a - b);
        traces.push({ type: "scatter", mode: "lines", x: tm, y: tm.map((f) => mean(per.get(f))), name: c, line: { color: color(c), width: 3.5 }, hovertemplate: `${c}<br>mean %{y:.4g}<extra></extra>` });
      }
    });
    Object.assign(layout, { showlegend: true, legend: { orientation: "h", y: 1.02, yanchor: "bottom", x: 0 } });
    layout.margin.t = 30; layout.xaxis.title = { text: R.minutes ? "time (min)" : "frame" };
  } else if (p.plot === "division") {
    divisionFigure(t, by, conds, y, col, L, traces, csv, color);
    Object.assign(layout, { showlegend: true, legend: { orientation: "h", y: 1.02, yanchor: "bottom", x: 0 } });
    layout.margin.t = 30;
    layout.xaxis.title = { text: R.minutes ? "time from the division (min)" : "frames from the division" };
    layout.xaxis.zeroline = true; layout.xaxis.zerolinecolor = dark ? "#5b6472" : "#9aa0ad";
  } else {  // over time: the mean per frame
    csv.head = ["condition", R.minutes ? "minutes" : "frame", "n", "mean", "sem", ...(L.rel ? ["relative_mean", "relative_sem"] : [])];
    conds.forEach((c) => {
      const per = new Map(), imgs = new Map();
      for (const i of by.get(c)) {
        const tm = round(timeOf(t.path[i], t.frame[i])), a = per.get(tm) || []; a.push(y[i]); per.set(tm, a);
        if (L.img) { const m = imgs.get(t.path[i]) || new Map(), b = m.get(tm) || []; b.push(y[i]); m.set(tm, b); imgs.set(t.path[i], m); }
      }
      const tm = [...per.keys()].sort((a, b) => a - b);
      const mu = tm.map((f) => mean(per.get(f))), se = tm.map((f) => sem(per.get(f)));
      const base = L.rel && mu.length && mu[0] ? mu[0] : 1, m2 = mu.map((v) => v / base), s2 = se.map((v) => (v === null ? null : v / base));
      tm.forEach((f, j) => csv.rows.push([c, f, per.get(f).length, mu[j], se[j], ...(L.rel ? [m2[j], s2[j]] : [])]));
      if (L.sem && tm.length > 1) {
        traces.push({ type: "scatter", mode: "lines", x: [...tm, ...[...tm].reverse()], y: [...m2.map((v, j) => v + (s2[j] || 0)), ...m2.map((v, j) => v - (s2[j] || 0)).reverse()],
          fill: "toself", fillcolor: rgba(color(c), 0.18), line: { width: 0 }, hoverinfo: "skip", showlegend: false });
      }
      if (L.img) for (const [path, m] of imgs) {
        const ft = [...m.keys()].sort((a, b) => a - b), mv = ft.map((f) => mean(m.get(f)) / base), name = t.image[t.path.indexOf(path)] || path;
        traces.push({ type: "scatter", mode: "lines", x: ft, y: mv, showlegend: false, line: { color: color(c), width: 1, dash: "dot" }, hovertemplate: `${name}<br>%{y:.4g}<extra></extra>` });
      }
      traces.push({ type: "scatter", mode: tm.length > 1 ? "lines+markers" : "markers", x: tm, y: m2, name: c, line: { color: color(c), width: 2.5 }, marker: { size: 5 },
        error_y: L.sem && tm.length === 1 ? { type: "data", array: s2.map((v) => v || 0) } : undefined,
        customdata: tm.map((f) => per.get(f).length), hovertemplate: `${c}<br>%{y:.4g} (%{customdata} ${UNITS[table]})<extra></extra>` });
    });
    Object.assign(layout, { showlegend: true, legend: { orientation: "h", y: 1.02, yanchor: "bottom", x: 0 } });
    layout.margin.t = 30; layout.xaxis.title = { text: R.minutes ? "time (min)" : "frame" };
    if (L.rel) layout.yaxis.title.text = `${label(table, col, ch)}, relative to the first frame`;
  }
  return out;
}

// Around division: per division (a new track with a parent) the mother before it and the daughters from the frame
// where they appear (time 0). Trackastra ends the mother at a division; overlap tracking lets it go on as one
// daughter, so the mother's own rows from that frame on count as a daughter.
function divisionFigure(t, by, conds, y, col, L, traces, csv, color) {
  csv.head = ["row", "condition", "folder", "image", "mother_track", "division_frame", R.minutes ? "minutes_from_division" : "frames_from_division", "n", col, "sem"];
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
    const per = new Map();  // time from division → values (one per division)
    let shown = 0;
    for (const e of events.values()) {
      const mum = tracks.get(`${e.path}|${e.mother}`) || [], pts = new Map();
      for (const i of mum) { const r = t.frame[i] - e.f0, a = pts.get(r) || []; a.push(y[i]); pts.set(r, a); }
      for (const ii of e.kids) for (const i of ii) { const r = t.frame[i] - e.f0; if (r < 0) continue; const a = pts.get(r) || []; a.push(y[i]); pts.set(r, a); }
      const rel = [...pts.keys()].sort((a, b) => a - b);
      const val = rel.map((r) => (r < 0 ? mean(pts.get(r)) : L.together ? pts.get(r).reduce((a, b) => a + b, 0) : mean(pts.get(r))));
      const x = rel.map((r) => round(relTime(e.path, r)));
      x.forEach((tm, j) => { const a = per.get(tm) || []; a.push(val[j]); per.set(tm, a);
        csv.rows.push(["division", c, t.folder[e.first], t.image[e.first], e.mother, e.f0, tm, rel[j] < 0 ? 1 : pts.get(rel[j]).length, val[j], ""]); });
      if (L.lines && shown++ < 300) traces.push({ type: "scatter", mode: "lines", x, y: val, showlegend: false, opacity: 0.45, line: { color: color(c), width: 1 },
        text: x.map(() => `${t.image[e.first]} · track ${e.mother} divides at frame ${e.f0}`), hovertemplate: "%{text}<br>%{y:.4g}<extra></extra>" });
    }
    // the mean only where at least 3 divisions (or all, when there are fewer) take part: the ends rest on a few cells
    const need = Math.min(3, events.size), tm = [...per.keys()].filter((f) => per.get(f).length >= need).sort((a, b) => a - b);
    const mu = tm.map((f) => mean(per.get(f))), se = tm.map((f) => sem(per.get(f)));
    tm.forEach((f, j) => csv.rows.push(["mean", c, "", "", "", "", f, per.get(f).length, mu[j], se[j]]));
    if (L.mean && tm.length) {
      traces.push({ type: "scatter", mode: "lines", x: [...tm, ...[...tm].reverse()], y: [...mu.map((v, j) => v + (se[j] || 0)), ...mu.map((v, j) => v - (se[j] || 0)).reverse()],
        fill: "toself", fillcolor: rgba(color(c), 0.2), line: { width: 0 }, hoverinfo: "skip", showlegend: false });
      traces.push({ type: "scatter", mode: "lines+markers", x: tm, y: mu, name: `${c} (${events.size} divisions)`, line: { color: color(c), width: 3 }, marker: { size: 5 },
        customdata: tm.map((f) => per.get(f).length), hovertemplate: `${c}<br>mean %{y:.4g} over %{customdata} divisions<extra></extra>` });
    }
  }
}

function drawColoc(t, idx, conds, color, ink, grid, layout, traces, L) {
  const names = pairs();
  const perImage = (col, c) => {  // mean per image of the cells of condition c
    const m = new Map();
    for (const i of idx) if (t.condition[i] === c && typeof t[col][i] === "number") { const key = `${t.folder[i]}|${t.image[i]}`, a = m.get(key) || [0, 0, t.image[i]]; a[0] += t[col][i]; a[1]++; m.set(key, a); }
    return [...m.values()];
  };
  conds.forEach((c) => {
    const x = [], y = [], cx = [], cy = [], mx = [], my = [], mt = [];
    for (const [col, chance, name] of names) {
      for (const i of idx) if (t.condition[i] === c) {
        if (typeof t[col][i] === "number") { x.push(name); y.push(t[col][i]); }
        if (chance && typeof t[chance][i] === "number") { cx.push(name); cy.push(t[chance][i]); }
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
  return [k.table, col, p.plot, x, p.log, !!p.layers.rel, !!p.layers.together].join("|");
}
function dataRange(f, log) {
  let lo = Infinity, hi = -Infinity;
  const take = (v, e = 0) => { if (typeof v !== "number" || !Number.isFinite(v)) return; const a = v - (e || 0), b = v + (e || 0);
    if (log) { if (b > 0) { lo = Math.min(lo, a > 0 ? a : b); hi = Math.max(hi, b); } } else { lo = Math.min(lo, a); hi = Math.max(hi, b); } };
  for (const tr of f.traces) {
    if (tr.hoverinfo === "skip" && tr.fill !== "toself") continue;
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
    ax.type = p.log ? "log" : "linear";
    const fam = p.same && family(p), auto = (fam && shared.get(fam)) || null;
    const hand = [p.min, p.max].map((v, j) => (typeof v === "number" && Number.isFinite(v) ? (p.log ? (v > 0 ? Math.log10(v) : null) : v) : null));
    if (hand[0] === null && hand[1] === null && !auto) continue;
    const base = auto || dataRange(f, p.log) || [0, 1];
    ax.range = [hand[0] ?? base[0], hand[1] ?? base[1]];
    ax.autorange = false;
  }
}

// ---- the grid of graphs
function drawGraphs() {
  const made = (p) => { try { return figure(p); } catch (e) { console.error(e); return { error: e.message }; } };  // one graph that fails leaves the others
  const box = $("graphs"), list = panels().map((p) => ({ p, f: made(p) }));
  applyRanges(list.filter(({ f }) => !f.error));
  if (!list.length) {
    box.replaceChildren(el("div", { class: "card hint" }, "No graphs. Choose + Add graph or Reset graphs."));
    return;
  }
  const big = list.find(({ p }) => p.id === C.big) ? C.big : null;
  if (big !== C.big) C.big = big;
  box.replaceChildren(...list.map(({ p, f }) => panelCard(p, f, p.id === big)));
  for (const { p, f } of list) {
    if (f.error) continue;
    const gd = box.querySelector(`[data-panel="${CSS.escape(p.id)}"] .gp-plot`), small = p.id !== big;
    window.Plotly.react(gd, f.traces, small ? smallLayout(f.layout) : f.layout,
      small ? { staticPlot: true, responsive: true } : { displaylogo: false, responsive: true, modeBarButtonsToRemove: ["lasso2d", "select2d", "toImage"] });
    if (!small) {
      gd.removeAllListeners && gd.removeAllListeners("plotly_click");
      gd.on("plotly_click", (ev) => { const q = ev.points[0]; if (q && Number.isInteger(q.customdata) && ["cells", "foci", "tracks", "images"].includes(f.table) && !["time", "division"].includes(p.plot)) openFrom(f.t, f.table, q.customdata); });
    }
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
    btn(big ? "Smaller" : "Enlarge", big ? "Back to the small graph" : "Enlarge this graph: then you can change it and save it", () => { C.big = big ? null : p.id; changed(); }),
    btn("×", "Remove this graph (Reset graphs brings the overview back)", () => removePanel(p.id), "gp-x"));
  const plot = el("div", { class: "gp-plot" });
  if (f.error) plot.append(el("p", { class: "hint small", textContent: `This graph cannot be drawn: ${f.error}. Choose another measure or kind, or remove it.` }));
  const card = el("div", { class: `card gp${big ? " big" : ""}`, "data-panel": p.id }, head, big ? controls(p, f) : null, plot);
  if (!big) {
    card.title = "Click to enlarge";
    card.addEventListener("click", () => { C.big = p.id; changed(); requestAnimationFrame(() => { const n = document.querySelector(`[data-panel="${CSS.escape(p.id)}"]`); if (n) n.scrollIntoView({ behavior: "smooth", block: "nearest" }); }); });
  }
  return card;
}
function controls(p, f) {
  const { table } = parseKey(p.m);
  const sel = (value, groups, on, aria) => {
    const s = el("select", { "aria-label": aria, onchange: (e) => on(e.target.value) },
      groups.flatMap(([g, opts]) => (g ? [el("optgroup", { label: g }, opts.map(([v, t]) => el("option", { value: v, textContent: t })))] : opts.map(([v, t]) => el("option", { value: v, textContent: t })))));
    s.value = value; return s;
  };
  const measure = sel(p.m, measureGroups(), (v) => editPanel(p.id, { m: v, min: null, max: null, ...(parseKey(v).table !== table ? { x: "" } : {}) }), "Measure");
  const plot = sel(p.plot, [["", plotsFor(table).map((k) => [k, PLOTS[k]])]], (v) => editPanel(p.id, { plot: v, min: null, max: null }), "Graph");
  const t = tableOf(table), k = parseKey(p.m);
  const xs = p.plot === "scatter" ? sel(measureKey(table, xColumn(p), k.ch), [["", measures(t).filter((c) => c !== k.col).map((c) => [measureKey(table, c, k.ch), label(table, c, k.ch)])]], (v) => editPanel(p.id, { x: v }), "Against") : null;
  const num = (key) => el("input", { type: "number", step: "any", class: "gp-num", value: p[key] ?? "", placeholder: "auto", "aria-label": key === "min" ? "Axis minimum" : "Axis maximum",
    onchange: (e) => editPanel(p.id, { [key]: e.target.value === "" ? null : +e.target.value }) });
  const axisName = f.axis === "x" ? "X axis" : "Y axis";
  const layers = (LAYERS[p.plot] || []).filter(([key]) => !(key === "img" && table === "images"));
  return el("div", { class: "gp-controls" },
    el("div", { class: "gp-row" },
      el("label", {}, "Measure ", measure), helpIcon(HELP.measure),
      el("label", {}, "Graph ", plot), helpIcon(p.plot === "coloc" ? HELP.coloc : HELP.plot),
      xs ? el("label", {}, "Against ", xs) : null),
    p.plot === "coloc" ? null : el("div", { class: "gp-row" },
      el("span", { class: "muted" }, axisName),
      el("label", {}, el("input", { type: "checkbox", checked: p.log, onchange: (e) => editPanel(p.id, { log: e.target.checked }) }), " log"),
      el("label", {}, "min ", num("min")), el("label", {}, "max ", num("max")),
      el("button", { class: "gp-btn", textContent: "Auto", title: "Empty min and max: the axis follows the data", onclick: () => editPanel(p.id, { min: null, max: null }) }),
      el("label", { title: "One range for the graphs of the same measure (in any channel) and the same kind" }, el("input", { type: "checkbox", checked: p.same, onchange: (e) => editPanel(p.id, { same: e.target.checked }) }), " same range as similar graphs"),
      helpIcon(HELP.axis)),
    layers.length ? el("div", { class: "gp-row" }, el("span", { class: "muted" }, "Show"),
      layers.map(([key, text]) => el("label", {}, el("input", { type: "checkbox", checked: !!p.layers[key], onchange: (e) => editPanel(p.id, { layers: { ...p.layers, [key]: e.target.checked } }) }),
        ` ${key === "pts" ? UNITS[table] : text}`)), helpIcon(HELP.layers)) : null,
    el("div", { class: "gp-row" }, el("span", { class: "muted" }, "Save"),
      el("button", { class: "gp-btn", textContent: "Data (CSV)", title: "The values behind this graph as a table, in the folder 'graphs' of the results folder", onclick: () => saveData(p, f) }),
      el("button", { class: "gp-btn", textContent: "PNG", title: "The graph as a picture (PNG), in the folder 'graphs' of the results folder", onclick: () => savePicture(p, "png") }),
      el("button", { class: "gp-btn", textContent: "SVG", title: "The graph as a drawing that can be edited (SVG), in the folder 'graphs' of the results folder", onclick: () => savePicture(p, "svg") }),
      helpIcon(HELP.save)));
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
    const r = await (await api("/api/results/save-graph", { kind: "csv", name: fileName(p), data: csvText(f.csv.head, f.csv.rows) })).json();
    status(`Saved the data of the graph: ${r.path}`);
  } catch (e) { status(e.message, true); }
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
    const [title, sub] = titleOf(p);
    const layout = { ...f.layout, title: { text: `${title}<br><span style="font-size:12px">${sub}</span>`, x: 0.02, xanchor: "left" }, margin: { ...f.layout.margin, t: 80 } };
    if (layout.legend) layout.legend = { ...layout.legend, y: -0.2, yanchor: "top" };
    const data = await window.Plotly.toImage({ data: f.traces, layout }, { format: kind, width: 1000, height: 600, scale: kind === "png" ? 2 : 1 });
    const r = await (await api("/api/results/save-graph", { kind, name: fileName(p), data })).json();
    status(`Saved the graph: ${r.path}`);
  } catch (e) { status(e.message, true); }
}
function pathOf(t, i) {
  if (t.path) return t.path[i];
  const c = R.cells, j = c.image.findIndex((im, k) => im === t.image[i] && c.folder[k] === t.folder[i]);
  return j >= 0 ? c.path[j] : null;
}
function openFrom(t, table, i) {
  if (table === "tracks") return hooks.openCell(t.path[i], t.first_frame[i]);
  if (table === "images") return hooks.openCell(t.path[i]);
  return openRow(t, i);
}
function openRow(t, i) {
  const path = pathOf(t, i), info = (R.meta.images || {})[path], img = (R.meta.settings || {}).image || {};
  if (!path) return;
  if (!info || typeof t.x[i] !== "number") return hooks.openCell(path, t.frame[i]);
  const k = (img.xy_binning || 1) / info.pixel_size, b = img.crop_border || 0;
  // a focus found in 3D: also its slice (z in µm from the first slice; 0 for foci found on a projection)
  const z = t.z && ((R.meta.settings || {}).foci_general || {}).dimension === "3D" ? t.z[i] : undefined;
  hooks.openCell(path, t.frame[i], t.x[i] * k + b, t.y[i] * k + b, t.area ? 4 * Math.sqrt(t.area[i] / Math.PI) * k : 150, z);
}

// ---- tests: for the enlarged graph, or else the first one
async function drawStats() {
  const card = $("stats-card"), run = ++statsRun, list = panels();
  const p = list.find((q) => q.id === C.big) || list.find((q) => !["time", "tracks", "division"].includes(q.plot)) || list[0];
  if (!p) { card.replaceChildren(); return; }
  const { table, col, ch } = parseKey(p.m), [title] = titleOf(p);
  const head = el("h2", {}, `Tests: ${title} `, helpIcon(HELP.unit));
  const note = (text) => el("p", { class: "hint small", style: "margin:4px 0 0", textContent: text });
  if (["time", "tracks", "division"].includes(p.plot)) {
    put(card, head, note("A graph over time is not tested here: the tests compare one value per cell, image or folder. To compare a time-lapse, choose a measure per track (for example the peak number of foci, or the number of foci at the end of the track) in a graph of its own, or test the number of foci per cell of all frames together in a Points and box graph."));
    return;
  }
  const cols = p.plot === "coloc" ? pairs().map(([a]) => a) : [col];
  const unit = table === "images" && C.unit === "cell" ? "image" : C.unit;
  try {
    const all = await Promise.all(cols.map((m) => api("/api/stats", { table, measure: m, unit, channel: ch, conditions: shownConditions() }).then((r) => r.json())));
    if (run !== statsRun) return;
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
  } catch (e) { if (run === statsRun) put(card, head, el("p", { class: "hint", textContent: e.message })); }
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
      el("button", { textContent: "Save track table", title: "One row per track (start, end, divisions, foci counts at the start and end, peak, time to peak and to half the peak) as tracks.tsv in the results folder of this analysis", onclick: saveTracks }),
      el("span", { class: "hint small", style: "margin:0", textContent: R.minutes ? "Times in minutes from the time between frames in the images." : "The images do not say the time between frames: times are in frames." })));
}
async function saveTracks() {
  try {
    const r = await (await api("/api/results/save-tracks", { format: "tsv" })).json();
    status(`Saved the track table (${r.tracks} tracks): ${r.path}`);
  } catch (e) { status(e.message, true); }
}

// ---- per image, and the cells to check
function drawImages() {
  const c = R.cells, counts = Object.keys(c).filter((k) => /^foci_ch\d+$/.test(k)), per = new Map();
  for (let i = 0; i < c.n; i++) {  // per image and condition (a compared analysis repeats the images)
    const key = `${c.condition[i]}|${c.path[i]}`, m = per.get(key) || { i, n: 0, sum: counts.map(() => 0) };
    m.n++; counts.forEach((k, j) => { m.sum[j] += c[k][i] || 0; }); per.set(key, m);
  }
  const remark = (path) => ((R.meta.images || {})[path] || {}).remark || "", any = [...per.values()].some((m) => remark(c.path[m.i]));
  $("images-card").replaceChildren(el("h2", {}, "Images ", helpIcon("One row per image: the number of cells and the mean number of foci per cell, and remarks on the whole image (for example many saturated foci, or tracking). Click a row to open the image in the viewer.")),
    el("table", {}, el("thead", {}, el("tr", {}, ["Condition", "Image", "Cells", ...counts.map((k) => `foci per cell (${k.replace("foci_", "").replace("ch", "ch ")})`), ...(any ? ["Remarks"] : [])].map((h, j) => el("th", { class: j > 1 && h !== "Remarks" ? "num" : "", textContent: h })))),
      el("tbody", {}, [...per.values()].map((m) => [c.path[m.i], m]).map(([path, m]) => el("tr", { class: "click", onclick: () => hooks.openCell(path) },
        el("td", {}, dotOf(c.condition[m.i]), c.condition[m.i]), el("td", { textContent: c.image[m.i] }), el("td", { class: "num", textContent: m.n }),
        m.sum.map((s) => el("td", { class: "num", textContent: fmt(s / m.n) })), any ? el("td", { class: "small", textContent: remark(path) }) : null)))));
}
function drawCheck() {
  const c = R.cells, list = [];
  for (let i = 0; i < c.n && list.length < 200; i++) if (c.check && c.check[i]) list.push(i);
  $("check-card").replaceChildren(el("h2", {}, `Cells to check (${list.length}${list.length === 200 ? "+" : ""}) `,
    helpIcon("Cells with something that may make their numbers less reliable, for example saturated foci or a position on the image edge. They are never left out automatically. Click a row to look at the cell.")),
    list.length ? el("table", {}, el("tbody", {}, list.map((i) => el("tr", { class: "click", onclick: () => openRow(c, i) },
      el("td", { textContent: c.image[i] }), el("td", { textContent: `cell ${c.cell[i]}` }), el("td", { textContent: c.check[i] })))))
      : el("p", { class: "hint", style: "margin:0", textContent: "None." }));
}
