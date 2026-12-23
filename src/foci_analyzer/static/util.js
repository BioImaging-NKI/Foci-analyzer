// Small helpers shared by the pages: elements, requests, the status line, context help and the theme.

export const $ = (id) => document.getElementById(id);
export function el(tag, props = {}, ...kids) {
  const e = document.createElement(tag);
  for (const [k, v] of Object.entries(props)) {
    if (k === "class") e.className = v; else if (k.startsWith("on")) e.addEventListener(k.slice(2), v);
    else if (k === "help") { if (v) e.dataset.help = v; }
    else if (k in e) e[k] = v; else e.setAttribute(k, v);
  }
  for (const kid of kids.flat()) if (kid != null) e.append(kid);
  return e;
}
// a color per condition, the same everywhere: the condition cards, the image lists, the Results graphs
export const COND_COLORS = ["#2f7fd0", "#e08a1e", "#1f9d6b", "#c0569a", "#7a63d0", "#c9503a", "#3aa3b8", "#8b8f2a"];
export const condColor = (i) => COND_COLORS[Math.max(0, i) % COND_COLORS.length];
// a small dot in the color of condition i, before its name
export const condDot = (i) => el("span", { class: "cond-dot", style: `--g: ${condColor(i)}` });
export const clamp = (v, a, b) => Math.min(b, Math.max(a, v));

// The window (electron/preload.js): the dialogs of the system, the menu bar, the taskbar, a second window. Not there
// when the page is shown in a browser (/?browser: the tests and the tools of the manual), where those do nothing.
export const shell = window.fociShell || null;

export async function api(path, body) {
  const r = await fetch(path, {
    method: body ? "POST" : "GET",
    headers: { "X-Token": window.TOKEN, ...(body ? { "Content-Type": "application/json" } : {}) },
    body: body ? JSON.stringify(body) : undefined,
  });
  if (r.status === 403) reloadOnce();
  if (!r.ok) { let m = r.statusText; try { m = (await r.json()).error; } catch { /* not JSON */ } throw new Error(m); }
  if (body && CHANGES_RESULTS.test(path)) tellWindows({ type: "results" });
  return r;
}
// The main window and the Results window tell each other what changed (results-window.js; app.js: the Results window)
const CHANGES_RESULTS = /^\/api\/(cells\/|experiments\/(open|new)|experiment\/(leave-out|rename)|results\/(rename|use|other|run)|experiment$|settings)/;
const windows = new BroadcastChannel("foci-analyzer");
export function tellWindows(message) { windows.postMessage(message); }
export function onWindows(call) { windows.addEventListener("message", (e) => call(e.data)); }

// ---- the dialogs of the system: the paths chosen ([] when canceled)
const DIALOGS = {
  files: () => ({ title: "Choose images", many: true, filters: window.FILE_TYPES }),
  file: () => ({ title: "Choose a file" }),
  folder: () => ({ title: "Choose a folder", folder: true }),
  env: () => ({ title: "Choose the folder of a Python environment (or a folder with several)", folder: true }),
  "open-settings": () => ({ title: "Load analysis settings", filters: [{ name: "Settings", extensions: ["toml"] }, { name: "All files", extensions: ["*"] }] }),
  "save-settings": (start) => ({ title: "Save analysis settings", save: true, start: `${start ? `${start}/` : ""}foci_analyzer_settings.toml`, filters: [{ name: "Settings", extensions: ["toml"] }] }),
};
export async function pickPaths(kind, start = "") {
  if (!shell) throw new Error("A dialog needs the window of Foci Analyzer: type or paste the path instead");
  return shell.pick({ start, ...DIALOGS[kind](start) });
}
// A request that needs a folder or file the user still has to choose: the server answers which dialog (choose),
// and gets the request again with the path. { canceled: true } when nothing was chosen.
export async function apiChoosing(path, body) {
  const r = await (await api(path, body)).json();
  if (!r.choose) return r;
  const [chosen] = await pickPaths(r.choose.kind, r.choose.start);
  return chosen ? (await api(path, { ...body, chosen })).json() : { canceled: true };
}
// The program was started again (reinstalled, updated, restarted) while this window stayed open: its key no
// longer fits, so it loads the window again (at most once a minute, so a real problem cannot make it loop).
export function reloadOnce() {
  let last = 0;
  try { last = +sessionStorage.getItem("fa.reloaded") || 0; } catch { /* storage blocked */ }
  if (Date.now() - last < 60000) return;
  try { sessionStorage.setItem("fa.reloaded", String(Date.now())); } catch { /* storage blocked */ }
  location.reload();
}
// The status bar at the bottom. `progress`: undefined = not busy, -1 = busy for an unknown time, 0..1 = how far.
// The bar only grows while one task runs; when it ends it fills up and then empties at once (no sliding back).
let barRun = 0;
function barJump(bar, width) { bar.style.transition = "none"; bar.style.width = width; void bar.offsetWidth; bar.style.transition = ""; }
export function status(text, error = false, progress, cancellable = false) {
  const s = $("status"), busy = progress !== undefined, bar = $("busy-bar"), wasBusy = !$("busy").classList.contains("idle"), wasUnknown = $("busy").classList.contains("unknown");
  s.textContent = text || (busy ? "Working…" : "Ready"); s.title = s.textContent;
  s.classList.toggle("error", error); s.classList.toggle("busy", busy && !error);
  $("busy").classList.toggle("idle", !busy);  /* always there, so the text never moves */ $("cancel").hidden = !(busy && cancellable); $("busy").classList.toggle("unknown", progress === -1);
  const run = ++barRun, shown = parseFloat(bar.style.width) || 0;
  if (busy && (!wasBusy || (wasUnknown && progress >= 0))) barJump(bar, "0%");  // a new task, or the first known step: from empty
  if (busy && progress >= 0) bar.style.width = `${Math.round(100 * Math.min(1, Math.max(progress, wasBusy ? shown / 100 : 0)))}%`;
  else if (busy) bar.style.width = "";
  else if (wasBusy && shown > 0 && !error) {
    bar.style.width = "100%";
    setTimeout(() => { if (run === barRun) barJump(bar, ""); }, 400);
  } else barJump(bar, "");
}

// a number as people read it: 3 significant digits, no exponent for ordinary sizes
export function fmt(v) {
  if (v === null || v === undefined || Number.isNaN(v)) return "–";
  if (typeof v !== "number") return String(v);
  if (Number.isInteger(v)) return String(v);
  const a = Math.abs(v);
  if (a !== 0 && (a < 0.001 || a >= 1e6)) return v.toExponential(2);
  return String(+v.toPrecision(3));
}
export function pvalue(p) { return p === null || p === undefined ? "–" : p < 0.0001 ? "< 0.0001" : String(+p.toPrecision(2)); }

// ---- context help: any element with class "help" and a data-help text
export function helpIcon(text, link, linkText) {
  if (!text) return el("span");
  const h = el("span", { class: "help", tabIndex: 0, role: "button", "aria-label": "Help", help: text });
  if (link) h.dataset.link = link;
  if (linkText) h.dataset.linkText = linkText;
  return h;
}
const pop = $("help-pop");
function showHelp(target) {
  pop.textContent = target.dataset.help; pop.hidden = false;
  if (target.dataset.link) pop.append(" ", el("a", { href: target.dataset.link, target: "_blank", rel: "noopener", textContent: target.dataset.linkText || "More about these models ↗" }));
  const r = target.getBoundingClientRect(), w = pop.offsetWidth, h = pop.offsetHeight;
  pop.style.left = `${clamp(r.left, 8, window.innerWidth - w - 8)}px`;
  pop.style.top = `${r.bottom + h + 12 > window.innerHeight ? Math.max(8, r.top - h - 6) : r.bottom + 6}px`;
}
document.addEventListener("click", (e) => {
  const t = e.target.closest ? e.target.closest(".help") : null;
  if (t && t.dataset.help) { e.preventDefault(); e.stopPropagation(); showHelp(t); } else pop.hidden = true;
});
document.addEventListener("keydown", (e) => {
  if (e.key === "Escape") pop.hidden = true;
  if ((e.key === "Enter" || e.key === " ") && e.target.classList && e.target.classList.contains("help")) { e.preventDefault(); showHelp(e.target); }
});

// ---- theme: auto (as the computer), light or dark
const THEMES = ["auto", "light", "dark"];
export function theme() { try { return localStorage.getItem("fa.theme") || "dark"; } catch { return "dark"; } }  // dark unless chosen otherwise
export function isDark() { const t = theme(); return t === "dark" || (t === "auto" && window.matchMedia("(prefers-color-scheme: dark)").matches); }
function applyTheme(t) {
  if (t === "auto") delete document.documentElement.dataset.theme; else document.documentElement.dataset.theme = t;
  $("theme").textContent = `Theme: ${t}`;
  if (shell) shell.theme(t);  // the title bar, the menu and the dialogs
  document.dispatchEvent(new Event("themechange"));
}
export function setTheme(t) {
  try { localStorage.setItem("fa.theme", t); } catch { /* private window */ }
  applyTheme(t);
}
$("theme").onclick = () => setTheme(THEMES[(THEMES.indexOf(theme()) + 1) % 3]);
// in the window, the theme and full screen are in its menu (View)
if (shell) for (const id of ["theme", "fullscreen"]) $(id).hidden = true;
window.addEventListener("storage", (e) => { if (e.key === "fa.theme") applyTheme(theme()); });  // chosen in the other window
applyTheme(theme());

export function store(key, value) {
  try {
    if (value === undefined) return JSON.parse(localStorage.getItem(key) || "null");
    localStorage.setItem(key, JSON.stringify(value));
  } catch { /* private window: nothing is remembered */ }
  return null;
}

// A question in the window itself, instead of confirm() (which looks foreign and blocks the page).
// Resolves to true for the OK button, false for Cancel, Escape or a click beside the box. Paragraphs: an empty line.
export function ask(text, { ok = "OK", cancel = "Cancel", title = "", danger = false } = {}) {
  return new Promise((resolve) => {
    const yes = el("button", { class: danger ? "danger" : "primary", textContent: ok });
    const no = el("button", { textContent: cancel });
    const box = el("dialog", { class: "ask" },
      title ? el("h2", { textContent: title }) : null,
      ...text.split("\n\n").map((t) => el("p", { textContent: t })),
      el("div", { class: "ask-buttons" }, no, yes));
    const done = (v) => { box.close(); box.remove(); resolve(v); };
    yes.onclick = () => done(true); no.onclick = () => done(false);
    box.oncancel = (e) => { e.preventDefault(); done(false); };  // Escape
    box.onclick = (e) => { if (e.target === box) done(false); };  // the backdrop
    document.body.append(box); box.showModal(); yes.focus();
  });
}

// A question with a few ways to go, in the window: each way a card with what it does, one picked (the first
// with `on`, else the first); a way can have a text box (`input`: its label and value). Resolves to
// { value, text } for OK, or null for Cancel, Escape or a click beside the box.
export function choose(text, { title = "", options = [], ok = "OK", cancel = "Cancel", list = [] } = {}) {
  return new Promise((resolve) => {
    let picked = (options.find((o) => o.on) || options[0] || {}).value;
    const inputs = {};
    const cards = options.map((o) => {
      const radio = el("input", { type: "radio", name: "choose-way", value: o.value, checked: o.value === picked });
      const box = o.input ? (inputs[o.value] = el("input", { type: "text", value: o.input.value || "", "aria-label": o.input.label,
        onfocus: () => { radio.checked = true; pick(o.value); } })) : null;
      return el("label", { class: "way" + (o.value === picked ? " on" : ""), "data-value": o.value },
        radio, el("span", { class: "way-text" }, el("b", { textContent: o.label }), el("span", { class: "muted", textContent: o.detail || "" }),
          box ? el("span", { class: "way-input" }, `${o.input.label} `, box) : null));
    });
    const pick = (v) => { picked = v; for (const c of cards) c.classList.toggle("on", c.dataset.value === v); };
    for (const c of cards) c.querySelector("input[type=radio]").onchange = (e) => pick(e.target.value);
    const yes = el("button", { class: "primary", textContent: ok });
    const no = el("button", { textContent: cancel });
    const box = el("dialog", { class: "ask choose" },
      title ? el("h2", { textContent: title }) : null,
      ...text.split("\n\n").filter(Boolean).map((t) => el("p", { textContent: t })),
      list.length ? el("ul", { class: "ask-list" }, list.map((t) => el("li", { textContent: t }))) : null,
      el("div", { class: "ways" }, cards),
      el("div", { class: "ask-buttons" }, no, yes));
    const done = (v) => { box.close(); box.remove(); resolve(v); };
    yes.onclick = () => done({ value: picked, text: inputs[picked] ? inputs[picked].value.trim() : "" });
    no.onclick = () => done(null);
    box.oncancel = (e) => { e.preventDefault(); done(null); };
    box.onclick = (e) => { if (e.target === box) done(null); };
    box.onkeydown = (e) => { if (e.key === "Enter" && e.target.tagName === "INPUT" && e.target.type === "text") { e.preventDefault(); yes.click(); } };
    document.body.append(box); box.showModal(); yes.focus();
  });
}

// A question with a line of text to answer, in the window (instead of prompt()): resolves to the text for OK
// (or Enter), or null for Cancel, Escape or a click beside the box.
export function askText(text, { title = "", value = "", ok = "OK", cancel = "Cancel" } = {}) {
  return new Promise((resolve) => {
    const input = el("input", { type: "text", value, style: "width:100%" });
    const yes = el("button", { class: "primary", textContent: ok });
    const no = el("button", { textContent: cancel });
    const box = el("dialog", { class: "ask" }, title ? el("h2", { textContent: title }) : null,
      ...text.split("\n\n").map((t) => el("p", { textContent: t })), input, el("div", { class: "ask-buttons" }, no, yes));
    const done = (v) => { box.close(); box.remove(); resolve(v); };
    yes.onclick = () => done(input.value);
    no.onclick = () => done(null);
    input.onkeydown = (e) => { if (e.key === "Enter") { e.preventDefault(); done(input.value); } };
    box.oncancel = (e) => { e.preventDefault(); done(null); };
    box.onclick = (e) => { if (e.target === box) done(null); };
    document.body.append(box); box.showModal(); input.focus(); input.select();
  });
}
