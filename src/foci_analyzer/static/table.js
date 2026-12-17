// The table of the Results page: the conditions, images, cells, foci and tracks of an analysis, one kind at a time.
// A click on a column sorts by it. A click on a condition or an image shows what is in it, a click on a cell, focus
// or track selects that cell, in the Cell card and in the graphs, and a cell selected there is marked here. Only the
// rows in view are in the page, so a table of hundreds of thousands of foci scrolls as easily as a short one.

import { $, el, api, status, fmt, helpIcon } from "./util.js";

const HELP = "The numbers behind the graphs. Conditions and Images: the number of cells and, per measure, the mean per cell of an image; "
  + "a condition shows the mean of its images ± the standard error of the mean (SEM). Cells, Foci and Tracks: one row each. Click the name of a column to sort by "
  + "it, again for the other way around. Click a condition or an image to see its cells; click a cell, a focus or a track to select that cell: "
  + "the Cell card and the graphs show it (↑ and ↓ go on to the next row, Enter or a double click opens it in the viewer). Cells to check have "
  + "something that may make their numbers less reliable, for example saturated foci or a position on the image edge; they are never left out "
  + "automatically. Save and Copy take the rows and the order shown; the complete tables are in the results folder.";
const ROW = 26, LIMIT_COPY = 200000;
const NAMES = { conditions: "Conditions", images: "Images", cells: "Cells", foci: "Foci", tracks: "Tracks" };
let H = null;           // what the Results page gives: its tables (R), its choices (C) and functions
let view = null;        // the table shown: {tab, cols, rows (indices), data}
let made = { key: null, tabs: {} };  // the tables made from the results, until those change
let fromHere = false;
const num = Number.isFinite;
const cap = (s) => s.charAt(0).toUpperCase() + s.slice(1);

export function initTable(h) { H = h; }
const T = () => { const c = H.C; if (!c.table || typeof c.table !== "object") c.table = {}; return Object.assign(c.table, { tab: c.table.tab || "images", sort: c.table.sort || {}, check: !!c.table.check }); };

// ---- the tables: {n, cols: [{key, name, tip, text, v(i), show(i), width}], open(i), pick(i), same(i)}
const textCol = (key, name, v, more = {}) => ({ key, name, text: true, v, show: v, ...more });
const numCol = (key, name, v, more = {}) => ({ key, name, v, show: (i) => fmt(v(i)), ...more });
const condCol = (cond) => textCol("condition", "Condition", cond, { show: (i) => el("span", {}, H.dotOf(cond(i)), cond(i)) });

const FLAGS = ["complete", "whole", "appears", "disappears", "divides"];  // of a track: yes or no
function measureCols(t, table, skip = []) {
  return H.measures(t).filter((k) => !skip.includes(k)).map((k) => numCol(k, cap(H.label(table, k)), (i) => t[k][i],
    FLAGS.includes(k) && table === "tracks" ? { show: (i) => (t[k][i] ? "✓" : "–"), width: 84 } : {}));
}
function groups(keyOf) {  // the rows of the cells table per image or condition, in the order they come
  const c = H.R.cells, out = new Map();
  for (let i = 0; i < c.n; i++) { const k = keyOf(i), g = out.get(k); if (g) g.push(i); else out.set(k, [i]); }
  return [...out.values()];
}
function meanName(m) {  // of the mean per cell of a measure
  const text = H.label("cells", m), ch = /^foci_ch(\d+)$/.exec(m);
  return ch ? `Foci per cell (ch ${ch[1]})` : /^mean /.test(text) ? cap(text) : `Mean ${text}`;
}
function imageTable() {
  const { R } = H, c = R.cells, rows = groups((i) => `${c.condition[i]}|${c.path[i]}`), ms = H.measures(c), means = {};
  for (const m of ms) means[m] = rows.map((g) => { let s = 0, n = 0; for (const i of g) if (num(c[m][i])) { s += c[m][i]; n++; } return n ? s / n : NaN; });
  const first = (k) => (i) => c[k][rows[i][0]], checks = rows.map((g) => (c.check ? g.filter((i) => c.check[i]).length : 0));
  const total = ms.filter((m) => /^foci_ch\d+$/.test(m));
  const cols = [condCol(first("condition")), textCol("image", "Image", first("image")),
    numCol("cells", R.timelapse ? "Cells (all frames)" : "Cells", (i) => rows[i].length),
    ...total.map((m) => numCol(`total_${m}`, cap(H.label("cells", m)), (i) => rows[i].reduce((s, j) => s + (num(c[m][j]) ? c[m][j] : 0), 0))),
    ...ms.map((m) => numCol(m, meanName(m), (i) => means[m][i]))];
  if (checks.some((n) => n)) cols.push(numCol("check", "Cells to check", (i) => checks[i]));
  if (rows.some((g) => H.remark(c.path[g[0]]))) cols.push(textCol("remarks", "Remarks", (i) => H.remark(c.path[rows[i][0]]), { width: 320 }));
  return { n: rows.length, cols, means, ms, cond: first("condition"), path: first("path"), open: (i) => H.openImage(c.path[rows[i][0]]),
    pick: (i) => into({ cond: c.condition[rows[i][0]], path: c.path[rows[i][0]], name: c.image[rows[i][0]] }, "cells") };
}
function conditionTable() {
  const im = tableFor("images"), conds = [...new Set(Array.from({ length: im.n }, (_, i) => im.cond(i)))];
  const of = conds.map((c) => Array.from({ length: im.n }, (_, i) => i).filter((i) => im.cond(i) === c));
  const cells = im.cols.find((c) => c.key === "cells").v, stat = {};
  for (const m of im.ms) {
    stat[m] = of.map((ii) => {
      const v = ii.map((i) => im.means[m][i]).filter(num), mean = v.reduce((a, b) => a + b, 0) / v.length;
      return { mean: v.length ? mean : NaN, sem: v.length > 1 ? Math.sqrt(v.reduce((a, b) => a + (b - mean) ** 2, 0) / (v.length - 1) / v.length) : NaN };
    });
  }
  return { n: conds.length, cond: (i) => conds[i], pick: (i) => into({ cond: conds[i], name: conds[i] }, "images"),
    cols: [condCol((i) => conds[i]), numCol("images", "Images", (i) => of[i].length),
      numCol("cells", H.R.timelapse ? "Cells (all frames)" : "Cells", (i) => of[i].reduce((s, j) => s + cells(j), 0)),
      ...im.ms.flatMap((m) => [numCol(m, meanName(m), (i) => stat[m][i].mean,
        { width: 132, show: (i) => (num(stat[m][i].sem) ? `${fmt(stat[m][i].mean)} ± ${fmt(stat[m][i].sem)}` : fmt(stat[m][i].mean)) }),
      numCol(`${m}_sem`, `${meanName(m)}: SEM`, (i) => stat[m][i].sem, { saved: true })])] };
}
function rowTable(name) {
  const { R } = H, t = { cells: R.cells, foci: R.foci, tracks: R.tracks }[name];
  const cols = [condCol((i) => t.condition[i]), textCol("image", "Image", (i) => t.image[i])];
  const id = (key, title) => { if (t[key]) cols.push(numCol(key, title, (i) => t[key][i], { width: 74 })); };
  if (name !== "tracks" && R.timelapse) id("frame", "Frame");
  if (name !== "tracks") id("cell", "Cell");
  if (name === "foci") { id("focus", "Focus"); id("channel", "Channel"); }
  if ((name === "cells" && R.tracked) || name === "tracks") id("track", "Track");
  if (name === "cells" && t.check && t.check.some(Boolean)) cols.push(textCol("check", "To check", (i) => t.check[i] || "", { width: 170 }));
  cols.push(...measureCols(t, name));
  for (const k of ["x", "y", "z"]) if (t[k] && name !== "tracks" && (k !== "z" || t.z.some((v) => v > 0))) cols.push(numCol(k, `${k.toUpperCase()} (${R.meta.unit || "µm"})`, (i) => t[k][i], { width: 82 }));
  return { n: t.n, cols, t, cond: (i) => t.condition[i], path: (i) => (t.path ? t.path[i] : `${t.folder[i]}|${t.image[i]}`), open: (i) => (name === "tracks" ? null : H.openRow(t, i)),
    pick: (i) => { fromHere = true; try { H.selectRow(name, t, i); } finally { fromHere = false; } },
    same: (i, s) => (name === "tracks" ? s.track > 0 && t.track[i] === s.track : (name === "cells" && s.track > 0 && !R.timelapse ? t.track[i] === s.track : t.cell[i] === s.cell && t.frame[i] === s.frame))
      && t.condition[i] === s.cond && (t.path ? t.path[i] === s.path : t.image[i] === R.cells.image[s.row] && t.folder[i] === R.cells.folder[s.row]) };
}
function tableFor(tab) {
  if (made.key !== H.R.version) made = { key: H.R.version, tabs: {} };
  return made.tabs[tab] || (made.tabs[tab] = tab === "images" ? imageTable() : tab === "conditions" ? conditionTable() : rowTable(tab));
}
function tabs() {
  const { R } = H, out = ["images", "cells"];
  if (new Set(R.cells.condition).size > 1) out.unshift("conditions");
  if (R.foci) out.push("foci");
  if (R.tracked) out.push("tracks");
  return out;
}

// ---- which rows, in which order
let only = null;  // the condition or image chosen in the table: {cond, path, name}
function into(what, tab) { only = what; T().tab = tab; H.changed(); drawTable(); }
function rowsOf(tab, data) {
  const shown = new Set(H.shownConditions()), st = T(), out = [], c = H.R.cells;
  const inImage = only && only.path && tab !== "conditions" && tab !== "images" ? (data.t.path ? (i) => data.t.path[i] === only.path
    : ((j) => (i) => data.t.image[i] === c.image[j] && data.t.folder[i] === c.folder[j])(c.path.indexOf(only.path))) : null;
  const check = tab === "cells" && st.check && data.t.check ? data.t.check : null;
  for (let i = 0; i < data.n; i++) {
    const cond = data.cond(i);
    if (!shown.has(cond) || (only && tab !== "conditions" && cond !== only.cond) || (inImage && !inImage(i)) || (check && !check[i])) continue;
    out.push(i);
  }
  const s = st.sort[tab], col = s && data.cols.find((k) => k.key === s[0]);
  if (!col) return out;
  const dir = s[1], v = col.v;
  if (col.text) { const order = new Intl.Collator(undefined, { numeric: true }).compare; return out.sort((a, b) => order(v(a), v(b)) * dir || a - b); }
  return out.sort((a, b) => {  // no value: always at the end
    const x = v(a), y = v(b);
    if (!num(x) || !num(y)) return (num(y) ? 1 : 0) - (num(x) ? 1 : 0) || a - b;
    return (x - y) * dir || a - b;
  });
}
function widthOf(col, data) {
  if (col.width) return col.width;
  if (!col.text) return 108;
  let n = col.name.length;
  for (let i = 0, step = Math.max(1, Math.floor(data.n / 500)); i < data.n; i += step) n = Math.max(n, String(col.v(i) ?? "").length);
  return Math.min(300, Math.max(80, Math.round(n * 7.1) + (col.key === "condition" ? 34 : 20)));
}

// ---- the card
export function drawTable() {
  const card = $("table-card"), { R } = H;
  if (!R.cells) { card.hidden = true; return; }
  card.hidden = false;
  const st = T(), list = tabs();
  if (!list.includes(st.tab)) st.tab = list.includes("images") ? "images" : list[0];
  if (only && !(R.cells.condition.includes(only.cond) && (!only.path || R.cells.path.includes(only.path)))) only = null;
  const tab = st.tab, data = tableFor(tab), cols = data.cols.filter((c) => !c.saved), rows = rowsOf(tab, data);
  const before = card.querySelector(".rt-box"), keep = view && view.tab === tab && before ? [before.scrollTop, before.scrollLeft] : [0, 0];
  const checks = R.cells.check ? R.cells.check.reduce((n, v) => n + (v ? 1 : 0), 0) : 0;
  const s = st.sort[tab];
  const sortBy = (c) => { st.sort[tab] = s && s[0] === c.key ? [c.key, -s[1]] : [c.key, c.text ? 1 : -1]; H.changed(); drawTable(); };
  const head = cols.map((c) => el("th", { class: c.text ? "" : "num", "aria-sort": s && s[0] === c.key ? (s[1] > 0 ? "ascending" : "descending") : "none", title: `${c.name}. Click to sort` },
    el("button", { onclick: () => sortBy(c) }, c.name, el("span", { class: "rt-dir", textContent: s && s[0] === c.key ? (s[1] > 0 ? " ▲" : " ▼") : "" }))));
  const body = el("tbody");
  const widths = cols.map((c) => widthOf(c, data));
  const box = el("div", { class: "rt-box", tabIndex: 0, role: "region", "aria-label": `Table: ${NAMES[tab]}` },
    el("table", { class: "rt", style: `min-width:${widths.reduce((a, b) => a + b, 0)}px` }, el("colgroup", {}, widths.map((w) => el("col", { style: `width:${w}px` }))), el("thead", {}, el("tr", {}, head)), body));
  const chip = only && tab !== "conditions" ? el("button", { class: "chip on", title: "Show all again", textContent: `${only.name} ×`, onclick: () => { only = null; drawTable(); } }) : null;
  const count = (t) => ({ conditions: null, images: null }[t] === null ? tableFor(t).n : { cells: R.cells, foci: R.foci, tracks: R.tracks }[t].n);
  card.replaceChildren(
    el("h2", {}, "Table ", helpIcon(HELP)),
    el("div", { class: "row rt-bar" },
      el("span", { class: "seg view" }, list.map((t) => el("button", { class: t === tab ? "on" : "", textContent: `${NAMES[t]} (${count(t).toLocaleString("en")})`, onclick: () => { st.tab = t; H.changed(); drawTable(); } }))),
      chip,
      tab === "cells" && checks ? el("label", {}, el("input", { type: "checkbox", checked: st.check, onchange: (e) => { st.check = e.target.checked; H.changed(); drawTable(); } }), ` only cells to check (${checks})`) : null,
      el("span", { class: "muted small rt-count", textContent: rows.length === data.n ? "" : `${rows.length.toLocaleString("en")} shown` }),
      el("button", { class: "gp-btn", textContent: "Copy", title: "The rows shown, to paste in Excel", onclick: copy }),
      el("button", { class: "gp-btn", textContent: "Save (CSV)", title: "The rows shown, as a file in the folder 'exported graphs and tables' of the results folder", onclick: save })),
    rows.length ? box : el("p", { class: "hint", style: "margin:8px 0 0", textContent: st.check && tab === "cells" ? "No cells to check." : "Nothing to show." }));
  view = { tab, data, cols, rows, body, box };
  if (!rows.length) return;
  box.addEventListener("scroll", () => requestAnimationFrame(paint), { passive: true });
  box.addEventListener("click", (e) => {  // twice: opens it in the viewer (no dblclick event: the first click draws the rows again)
    const r = rowAt(e);
    if (r === null) return;
    view.at = r;
    if (e.detail === 2 && !["conditions", "images"].includes(view.tab)) view.data.open(view.rows[r]); else view.data.pick(view.rows[r]);
  });
  box.addEventListener("keydown", onKey);
  box.scrollTop = keep[0]; box.scrollLeft = keep[1];
  paint(true); markTable();
}
const rowAt = (e) => { const tr = e.target.closest("tr[data-r]"); return tr ? +tr.dataset.r : null; };
function onKey(e) {
  const { rows, data, tab } = view, step = { ArrowDown: 1, ArrowUp: -1, PageDown: 12, PageUp: -12 }[e.key];
  if (e.target !== view.box) return;
  if (e.key === "Enter" && view.at >= 0) { e.preventDefault(); e.stopPropagation(); if (data.open) data.open(rows[view.at]); return; }
  if (!step) return;
  e.preventDefault(); e.stopPropagation();  // not also a slice of the Cell card
  const r = Math.min(rows.length - 1, Math.max(0, (view.at ?? (step > 0 ? -1 : rows.length)) + step));
  view.at = r; see(r);
  if (tab === "conditions" || tab === "images") paint(true); else data.pick(rows[r]);
}
function see(r) {  // row r in view, inside the table only (the page itself does not move)
  const { box } = view, top = r * ROW, room = box.clientHeight - box.querySelector("thead").offsetHeight;
  if (top < box.scrollTop) box.scrollTop = top; else if (top + ROW > box.scrollTop + room) box.scrollTop = top + ROW - room;
}
// the rows in view
function paint(force = false) {
  const { box, body, rows, cols, data, tab } = view;
  if (!box.isConnected) return;
  const a = Math.max(0, Math.floor(box.scrollTop / ROW) - 8), b = Math.min(rows.length, a + Math.ceil((box.clientHeight || 400) / ROW) + 20);
  if (force !== true && view.a === a && view.b === b) return;
  view.a = a; view.b = b;
  const s = H.R.sel, gap = (n) => (n > 0 ? [el("tr", { "aria-hidden": "true", style: `height:${n * ROW}px` }, el("td", { colSpan: cols.length }))] : []);
  const lines = [];
  for (let r = a; r < b; r++) {
    const i = rows[r], on = data.same ? s && data.same(i, s) : r === view.at;
    lines.push(el("tr", { class: `click${on ? " on" : ""}${on && tab === "foci" && s.focus && s.focus.row === i ? " focus" : ""}`, "data-r": r }, cols.map((c) => {
      const what = c.show(i), td = el("td", { class: c.text ? "" : "num" }, what);
      if (c.text) td.title = String(c.v(i) ?? "");
      if (tab === "images" && c.key === "image") td.append(el("button", { class: "gp-btn rt-open", textContent: "Open", title: "Open this image in the viewer", onclick: (e) => { e.stopPropagation(); data.open(i); } }));
      return td;
    })));
  }
  body.replaceChildren(...gap(a), ...lines, ...gap(rows.length - b));
}
// the selected cell: its row marked, and in view when it was selected elsewhere
export function markTable() {
  if (!view || !view.rows.length || !view.box.isConnected || !view.data.same) return;
  const s = H.R.sel;
  if (s && !fromHere) {
    const own = view.tab === "foci" && s.focus ? view.rows.indexOf(s.focus.row) : -1;  // a focus clicked in a graph
    const r = own >= 0 ? own : view.rows.findIndex((i) => view.data.same(i, s));
    if (r >= 0) { view.at = r; see(r); }
  }
  paint(true);
}

// ---- saving: the rows and the order shown, every number in full
function full() {
  const { data, rows } = view;
  return [data.cols.map((c) => c.name), rows.map((i) => data.cols.map((c) => c.v(i)))];
}
async function copy() {
  if (view.rows.length > LIMIT_COPY) { status(`Too many rows to copy (${view.rows.length.toLocaleString("en")}): use Save (CSV)`, true); return; }
  const [head, rows] = full(), cell = (v) => (v === null || v === undefined || (typeof v === "number" && !num(v)) ? "" : String(v).replace(/[\t\r\n]+/g, " "));
  try {
    await navigator.clipboard.writeText([head, ...rows].map((r) => r.map(cell).join("\t")).join("\n"));
    status(`Copied ${rows.length.toLocaleString("en")} rows`);
  } catch (e) { status(`Not copied: ${e.message}`, true); }
}
async function save() {
  try {
    const r = await (await api("/api/results/save-graph", { kind: "csv", name: `table_${view.tab}`, data: H.csvText(...full()) })).json();
    status(`Saved the table: ${r.path}`);
  } catch (e) { status(e.message, true); }
}
