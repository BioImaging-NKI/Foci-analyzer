// Foci Analyzer window: pages, the experiment, the settings form (drawn from the schema), the viewer with
// the live preview, and the batch run. The Results page is in results.js, the viewer in viewer.js.

import { $, el, api, apiChoosing, pickPaths, shell, tellWindows, onWindows, setTheme, status, fmt, helpIcon, store, reloadOnce, condColor, condDot, ask, askText, choose as chooseWay } from "./util.js";
import { Viewer, parsePolys, inside } from "./viewer.js";
import { initResults, loadResults, reloadChoices } from "./results.js";

const S = { schema: [], settings: {}, conditions: [], images: [], remarks: [], output: "", models: {}, batch: {},
  catalog: { models: {}, docs: {} }, installed: null, analyzed: { ids: [], current: false } };

// ---------------------------------------------------------------- pages
let resultsApart = false;  // the Results page is in a window of its own (see "the Results window")
function showPage(name) {
  if (name === "results" && resultsApart) { shell.openResults(); return; }  // to the front; this window keeps its page
  for (const b of $("tabs").children) b.classList.toggle("on", b.dataset.page === name);
  for (const p of document.querySelectorAll(".page")) p.hidden = p.id !== `page-${name}`;
  $("keys").hidden = name !== "analyze"; $("results-window").hidden = !shell || name !== "results";
  if (name === "analyze") viewer.requestDraw();
  if (name === "results") loadResults();
  if (name === "settings") loadProgram();
}
$("tabs").addEventListener("click", (e) => { if (e.target.dataset.page) showPage(e.target.dataset.page); });

const imgs = (n) => `${n} ${n === 1 ? "image" : "images"}`;

// ---------------------------------------------------------------- experiment
let lastCond = 0;  // the condition clicked last: where pasted paths go
function renderConditions() {
  const box = $("conditions"); box.replaceChildren();
  S.conditions.forEach((c, i) => {
    const folders = el("div");
    c.folders.forEach((f, j) => folders.append(folderRow(c, i, f, j,
      el("input", { type: "text", value: f, placeholder: "Folder or image file", "aria-label": "Folder", oninput: (e) => { c.folders[j] = e.target.value; } }),
      el("button", { class: "link", textContent: "Remove", onclick: () => { c.folders.splice(j, 1); renderConditions(); scan(); } }))));
    /* removed: images of its folders taken out of the experiment (those moved to another condition do not count) */
    const inExp = new Set(S.images.map((x) => x.id)), gone = (c.removed || []).filter((x) => !inExp.has(x));
    const card = el("div", { class: "condition", style: `--g: ${condColor(i)}`, title: "Drop image files or folders here, or paste paths (Explorer: Ctrl+Shift+C, Copy as path)",
      onpointerdown: () => { lastCond = i; },
      ondragover: (e) => { e.preventDefault(); e.dataTransfer.dropEffect = dragged || draggedFolder ? "move" : "copy"; card.classList.add("drop"); },
      ondragleave: (e) => { if (!card.contains(e.relatedTarget)) card.classList.remove("drop"); },
      ondrop: (e) => {
        e.preventDefault(); card.classList.remove("drop"); lastCond = i;
        if (dragged) placeImage(dragged.id, c.name, null);
        else if (draggedFolder) moveFolder(draggedFolder, c, c.folders.length);
        else dropOn(c, e.dataTransfer);
      } });
    box.append(card);
    card.append(
      el("div", { class: "row" },
        el("input", { type: "text", class: "name", value: c.name, placeholder: "Condition name", "aria-label": "Condition name", oninput: (e) => { c.name = e.target.value; }, onchange: () => scan() }),
        el("label", {}, "Files named ", el("input", { type: "text", class: "pattern", value: c.pattern, title: "Pattern for the file name, * = anything", oninput: (e) => { c.pattern = e.target.value; }, onchange: () => scan() })),
        el("label", {}, el("input", { type: "checkbox", checked: c.recursive, onchange: (e) => { c.recursive = e.target.checked; scan(); } }), " with sub-folders"),
        el("button", { class: "link", textContent: "Remove condition", onclick: () => { S.conditions.splice(i, 1); renderConditions(); scan(); } })),
      folders,
      gone.length ? el("div", { class: "row muted" }, `${imgs(gone.length)} in these folders removed from the experiment `,
        el("button", { class: "link", textContent: "Put back", title: "Take the removed images of this condition into the experiment again",
          onclick: () => { c.removed = c.removed.filter((x) => inExp.has(x)); renderConditions(); scan(); } })) : "",
      el("div", { class: "row" }, el("button", { textContent: "Add folder", onclick: () => addPaths(c, "folder") }),
        el("button", { textContent: "Add images", onclick: () => addPaths(c, "files") }),
        el("span", { class: "muted drop-hint", textContent: "or drop files or folders here" })));
  });
}
// A folder or file of a condition: it can be dragged to another place, also to another condition
function folderRow(c, ci, f, j, ...rest) {
  const grip = el("span", { class: "grip", textContent: "⠿", draggable: "true", title: "Drag to put it elsewhere, also in another condition",
    ondragstart: (e) => { draggedFolder = { c, j }; e.dataTransfer.effectAllowed = "move"; e.dataTransfer.setData("text/x-fa-folder", f); },
    ondragend: () => { draggedFolder = null; } });
  const row = el("div", { class: "folder",
    ondragover: (e) => {
      if (!draggedFolder) return;
      e.preventDefault(); e.stopPropagation(); e.dataTransfer.dropEffect = "move";
      const r = row.getBoundingClientRect(), after = e.clientY > r.top + r.height / 2;
      row.classList.toggle("drop-after", after); row.classList.toggle("drop-before", !after);
    },
    ondragleave: () => row.classList.remove("drop-before", "drop-after"),
    ondrop: (e) => {
      const after = row.classList.contains("drop-after"); row.classList.remove("drop-before", "drop-after");
      if (!draggedFolder) return;
      e.preventDefault(); e.stopPropagation(); moveFolder(draggedFolder, c, j + (after ? 1 : 0));
    } }, grip, ...rest);
  return row;
}
// A folder or file to another place: the images of it removed from its condition go along
function moveFolder({ c: from, j }, to, k) {
  const [f] = from.folders.splice(j, 1);
  if (from === to && k > j) k -= 1;
  to.folders.splice(k, 0, f);
  if (from !== to) {
    const under = (id) => normPath(id.split("::")[0]).startsWith(normPath(f));
    const going = (from.removed || []).filter(under);
    from.removed = (from.removed || []).filter((x) => !under(x));
    to.removed = [...new Set([...(to.removed || []), ...going])];
  }
  /* the images follow the folders: in the order of the folders, and within one as they were */
  const of = (entry) => S.images.filter((im) => normPath(im.path) === normPath(entry) || normPath(im.path).startsWith(normPath(entry) + "\\")).map((im) => im.id);
  const ids = [...new Set(to.folders.flatMap(of))];
  to.order = ids;
  if (from !== to) from.order = (from.order || []).filter((x) => !ids.includes(x));
  draggedFolder = null; renderConditions(); scan();
}
// Paths added to a condition: those not in it yet
function addTo(c, paths) {
  const have = new Set(c.folders.map((f) => f.toLowerCase()));
  const add = paths.filter((p) => !have.has(p.toLowerCase()));
  c.folders = c.folders.filter((f) => f.trim()).concat(add);
  return add.length;
}
// Paths in text (Explorer's Copy as path gives "C:\…" lines; a file:/// link works too)
function pathsIn(text) {
  return (text || "").split(/\r?\n/).map((s) => s.trim().replace(/^"(.*)"$/, "$1").trim())
    .map((s) => s.startsWith("file:///") ? decodeURIComponent(s.slice(8)) : s)
    .filter((s) => /^([A-Za-z]:[\\/]|\\\\|\/)/.test(s));
}
// What was dropped: where the files and folders are (the window knows), or the paths in dropped text
async function droppedPaths(dt) {
  const files = [...dt.files], at = files.map((f) => (shell ? shell.pathOf(f) : ""));
  const paths = files.length ? at.filter(Boolean) : pathsIn(dt.getData("text/uri-list") || dt.getData("text/plain"));
  if (!paths.length && !files.length) return null;
  const r = paths.length ? await (await api("/api/experiment/find", { paths })).json() : { found: [], missing: [], folders: [] };
  r.missing.push(...files.filter((_f, i) => !at[i]).map((f) => f.name));  // of an e-mail, a zip file, a web page
  return r;
}
const notOnDisk = ({ missing: m }) => (m.length ? `; not a file on a disk: ${m.slice(0, 3).join(", ")}${m.length > 3 ? ` and ${m.length - 3} more` : ""} (save it in a folder first)` : "");
async function dropOn(c, dt) {
  try {
    const got = await droppedPaths(dt);
    if (!got) return;
    const n = addTo(c, got.found);
    if (n) { renderConditions(); await scan(); }
    status(`${n} added to ${c.name}${notOnDisk(got)}`, !n && got.missing.length > 0);
  } catch (e) { status(e.message, true); }
}
// Ctrl+V of paths (Explorer: Ctrl+Shift+C, Copy as path) on the Experiment page: into the condition clicked last
document.addEventListener("paste", async (e) => {
  if ($("page-experiment")?.hidden) return;
  const a = document.activeElement, inInput = a && (a.tagName === "INPUT" || a.tagName === "TEXTAREA");
  const text = e.clipboardData?.getData("text/plain") || "";
  const paths = pathsIn(text);
  if (!paths.length || (inInput && paths.length < 2)) return;  // one path into a box: the box takes it
  e.preventDefault();
  if (!S.conditions.length) S.conditions.push({ name: "Condition 1", folders: [], pattern: "*", recursive: false });
  const c = S.conditions[Math.min(lastCond, S.conditions.length - 1)];
  try {
    const r = await (await api("/api/experiment/find", { paths })).json();
    const n = addTo(c, r.found);
    renderConditions(); if (n) await scan();
    status(`${n} pasted into ${c.name}` + (r.missing.length ? `; not there: ${r.missing.slice(0, 3).join(", ")}` : ""), !!r.missing.length);
  } catch (err) { status(err.message, true); }
});
async function pick(kind, start = "") {
  try { return await pickPaths(kind, start); }
  catch (e) { status(e.message, true); return null; }
}
async function addPaths(c, kind) {
  const paths = await pick(kind);
  if (paths === null) { c.folders.push(""); renderConditions(); return; }  // no dialog: an empty box to type or paste the folder in
  if (!paths.length) return;
  c.folders.push(...paths);
  renderConditions(); scan();
}
// the images ticked on the Experiment page, to analyze only those (their ids are their paths: kept for next time)
const chosen = new Set(Array.isArray(store("fa.chosen")) ? store("fa.chosen") : []);
let lastChosen = -1;  // the image ticked last, for Shift+click
function choose(e, i) {
  const on = e.target.checked;
  const [a, b] = e.shiftKey && lastChosen >= 0 ? [Math.min(lastChosen, i), Math.max(lastChosen, i)] : [i, i];
  for (let k = a; k <= b; k++) { if (on) chosen.add(S.images[k].id); else chosen.delete(S.images[k].id); }
  lastChosen = i; renderImages();
}
function renderChosen() {
  if (!S.loaded) return;
  const ids = new Set(S.images.map((im) => im.id));
  for (const id of [...chosen]) if (!ids.has(id)) chosen.delete(id);  // removed from the experiment
  store("fa.chosen", [...chosen]);
  const n = chosen.size, words = `${n} ${n === 1 ? "image" : "images"}`;
  $("chosen-bar").hidden = !n; $("chosen-count").textContent = `${words} selected`;
  $("run-chosen").hidden = !n; $("run-chosen").textContent = `Selected images only (${n})`;
  syncRunCond();
  const out = new Set(S.left_out || []), some = [...chosen];
  $("leave-out").hidden = !some.some((id) => !out.has(id)); $("take-in").hidden = !some.some((id) => out.has(id));
  const all = $("choose-all"); all.checked = n > 0 && n === S.images.length; all.indeterminate = n > 0 && n < S.images.length;
}
$("choose-all").onchange = (e) => {
  chosen.clear(); if (e.target.checked) for (const im of S.images) chosen.add(im.id);
  lastChosen = -1; renderImages();
};
$("unchoose").onclick = () => { chosen.clear(); lastChosen = -1; renderImages(); };
// ---- the images of the experiment: pictures per condition (or a list), with their state in the analysis shown
// on the Results page (S.analyzed.states, from the server) and in the viewer (Analysis preview, this session)
const STATE = {
  done: { mark: "●", text: "analyzed", title: "Analyzed with the current settings" },
  other: { mark: "●", text: "other settings", title: "Analyzed with other settings than the current ones" },
  changed: { mark: "◐", text: "out of date", title: "" },
  failed: { mark: "✕", text: "failed", title: "" },
  new: { mark: "○", text: "not yet", title: "Not analyzed yet" },
  viewed: { mark: "◇", text: "previewed", title: "Analyzed in the viewer with the current settings (Analysis preview), not in the results folder" },
  out: { mark: "⊘", text: "left out", title: "Left out: not analyzed, and not used on the Results page (Take in again undoes it)" },
};
const NEEDS = new Set(["new", "changed", "failed", "other", "viewed"]);
function stateOf(id) {
  const st = (S.analyzed.states || {})[id] || { state: "new" };
  if (st.out) return { ...st, key: "out" };
  if (st.state === "new" && viewed[id] && viewed[id] === JSON.stringify(S.settings)) return { ...st, key: "viewed" };
  return { ...st, key: st.state };
}
function stateTitle(st) {
  const base = st.key === "changed" || st.key === "failed" ? `${STATE[st.key].text[0].toUpperCase()}${STATE[st.key].text.slice(1)}: ${st.why}` : STATE[st.key].title;
  const foci = Object.entries(st.foci || {}).map(([ch, v]) => `${v} foci per cell in ${ch.replace("ch", "channel ")}`);
  return [base, st.cells !== undefined ? `${st.cells} cells` : "", ...foci].filter(Boolean).join("\n");
}
let imageFilter = "all";
const view = () => (store("fa.imageView") === "list" ? "list" : "pictures");
function renderImages() {
  const listView = view() === "list";
  for (const b of $("image-view").children) b.classList.toggle("on", b.dataset.v === view());
  $("images").hidden = !listView; $("thumbs").hidden = listView;
  const states = S.images.map((im) => stateOf(im.id));
  const show = (st) => imageFilter === "all" || (imageFilter === "needs" ? NEEDS.has(st.key) : st.key === imageFilter);
  // the list
  const body = $("images").tBodies[0]; body.replaceChildren();
  if (listView) for (const [i, im] of S.images.entries()) {
    if (!show(states[i])) continue;
    const st = states[i];
    const row = el("tr", { class: "click" + (chosen.has(im.id) ? " chosen" : "") + (st.key === "out" ? " out" : ""), "data-id": im.id, onclick: () => { showPage("analyze"); openImage(im.id); },
      title: "Drag to put it elsewhere, also in another condition", ...dragImage(im) },
      el("td", { class: "pick", onclick: (e) => e.stopPropagation() }, el("input", { type: "checkbox", checked: chosen.has(im.id), title: "Select this image (Shift+click: a range)", onclick: (e) => choose(e, i) })),
      el("td", { class: analyzedMark(im.id), textContent: { failed: "✕", out: "⊘", "": "" }[analyzedMark(im.id)] ?? "✓", title: analyzedTitle(im.id) }), el("td", { textContent: im.name }),
      el("td", { class: "isize xy muted", textContent: "…" }), el("td", { class: "isize z muted", textContent: "…" }), el("td", { class: "isize t muted", textContent: "…" }),
      el("td", {}, condDot(condIndex(im.condition)), im.condition), el("td", { class: "path", textContent: im.folder, title: im.folder }),
      el("td", { class: `st st-${st.key}`, title: stateTitle(st) }, `${STATE[st.key].mark} ${STATE[st.key].text}`, st.cells !== undefined ? el("span", { class: "muted", textContent: ` · ${st.cells} cells` }) : ""));
    Object.assign(row, dropSpot(row, im, true));
    body.append(row);
  }
  // the pictures, per condition
  const box = $("thumbs"); box.replaceChildren();
  if (!listView) S.conditions.forEach((c, ci) => {
    const mine = S.images.map((im, i) => [im, i]).filter(([im]) => im.condition === c.name);
    if (!mine.length) return;
    const shown = mine.filter(([, i]) => show(states[i]));
    const folders = new Set(mine.map(([im]) => im.folder)).size;
    const count = (k) => mine.filter(([, i]) => states[i].key === k).length;
    const parts = [["done", "analyzed"], ["other", "other settings"], ["changed", "out of date"], ["new", "not yet"], ["viewed", "previewed"], ["failed", "failed"], ["out", "left out"]]
      .map(([k, t]) => [count(k), k, t]).filter(([n]) => n);
    box.append(el("div", { class: "thumb-group", style: `--g: ${condColor(ci)}`,
      ondragover: (e) => { if (dragged) { e.preventDefault(); e.dataTransfer.dropEffect = "move"; } },
      ondrop: (e) => { if (dragged) { e.preventDefault(); placeImage(dragged.id, c.name, null); } } },
      el("div", { class: "thumb-head" }, condDot(ci), el("b", { textContent: c.name }),
        el("span", { class: "muted", textContent: `${imgs(mine.length)} · ` }),
        el("span", { class: "muted", textContent: `${folders} ${folders === 1 ? "folder" : "folders"} = ${folders} ${folders === 1 ? "replicate" : "replicates"} ` }),
        helpIcon("Each folder of a condition counts as one replicate (an independent experiment). On the Results page, Test per: folders compares the conditions with one value per folder (the mean of its cells), the way experiments are compared in a paper. So keep the images of each replicate in a folder of their own, and add the folders to the condition."),
        ...parts.map(([n, k, t]) => el("span", { class: `st st-${k}`, textContent: ` · ${STATE[k].mark} ${n} ${t}` }))),
      shown.length ? el("div", { class: "thumb-grid" }, shown.map(([im, i]) => thumbCard(im, i, states[i])))
        : el("div", { class: "muted", textContent: "None of its images are shown (see Show above)." })));
  });
  if (!listView && !S.images.length) box.append(el("div", { class: "muted", textContent: "No images yet: open images or a folder above, or add folders to a condition." }));
  $("image-count").textContent = S.images.length ? `· ${S.images.length} in total` : "";
  renderAnalysisBar(states);
  renderChosen();
  watchThumbs();
  $("remarks").replaceChildren(...S.remarks.map((r) => el("li", { textContent: r })));
  if (S.remarks.some((r) => r.includes("Bio-Formats, which is not installed")))
    $("remarks").prepend(el("li", { class: "bad" }, "Some files need Bio-Formats to be read. ",
      el("button", { class: "primary", textContent: "Install Bio-Formats…", onclick: goBioformats })));
  const sel = $("image-select"); sel.replaceChildren(el("option", { value: "", textContent: "Choose an image…" }));
  for (const im of S.images) {
    const m = analyzedMark(im.id);
    // the light color of its condition behind every image, as on the condition cards
    sel.append(el("option", { value: im.id, textContent: `${{ done: "✓ ", failed: "✕ ", out: "⊘ " }[m] || (m ? "✓ " : "")}${im.condition} · ${im.name}`, title: analyzedTitle(im.id),
      style: `background-color: ${condColor(condIndex(im.condition))}26; ${{ done: "color:#2e9e5b", viewed: "color:#2f7fc8", old: "color:#888", failed: "color:#c9503a", out: "color:#888", "": "" }[m]}` }));
  }
  if (V.id && !S.images.some((im) => im.id === V.id)) closeImage();  // it was removed from the experiment
  sel.value = V.id;
  tintSelect();
  $("output").value = S.output || "";
}
function renderAnalysisBar(states) {
  const a = S.analyzed, needs = S.images.filter((im, i) => NEEDS.has(states[i].key));
  $("analysis-bar").hidden = !S.images.length;
  const n = (k) => states.filter((st) => st.key === k).length;
  const sum = [["done", "analyzed"], ["other", "with other settings"], ["changed", "out of date"], ["new", "not yet"], ["failed", "failed"], ["out", "left out"]]
    .filter(([k]) => n(k)).map(([k, t]) => el("span", { class: `st st-${k}`, textContent: `${STATE[k].mark} ${n(k)} ${t}` }));
  $("analysis-sum").replaceChildren(a.name ? el("span", {}, `Analysis “`, el("b", { textContent: a.name }), `”${a.last ? "" : " (not the latest)"}: `) : el("span", { textContent: "No analysis in the results folder yet: " }),
    ...sum.flatMap((x, i) => (i ? [" · ", x] : [x])));
  $("analyze-needed").hidden = !needs.length;
  $("analyze-needed").textContent = !a.name && needs.length === S.images.length - n("out") ? `Analyze all ${imgs(needs.length)}` : `Analyze the ${needs.length} that need it`;
  $("analyze-needed").onclick = () => run(needs.map((im) => im.id));
  const counts = { all: S.images.length, needs: needs.length, failed: n("failed"), out: n("out") };
  $("image-filter").replaceChildren(el("span", { class: "muted", textContent: "Show" }),
    ...[["all", "all"], ["needs", "needs analysis"], ["failed", "failed"], ["out", "left out"]].filter(([k]) => k === "all" || counts[k] || imageFilter === k)
      .map(([k, t]) => el("button", { class: "chip" + (imageFilter === k ? " on" : ""), textContent: `${t} (${counts[k]})`, onclick: () => { imageFilter = k; renderImages(); } })));
}
$("image-view").onclick = (e) => { if (e.target.dataset.v) { store("fa.imageView", e.target.dataset.v); renderImages(); } };
async function leaveOut(out) {
  try {
    const r = await (await api("/api/experiment/leave-out", { ids: [...chosen], out })).json();
    Object.assign(S, r);
    status(out ? `${imgs(chosen.size)} left out: not analyzed, and not used on the Results page` : `${imgs(chosen.size)} taken in again`);
    chosen.clear(); renderImages();
  } catch (e) { status(e.message, true); }
}
$("leave-out").onclick = () => leaveOut(true);
// Remove: an image added as a file loses its line in the condition; one found in a folder is listed as removed there
// (the condition shows it, with Put back)
$("remove-images").onclick = async () => {
  const ids = [...chosen], n = ids.length;
  if (!n || !await ask(`Remove ${imgs(n)} from the experiment? The files stay on the disk, and so do their results.`, { ok: "Remove", danger: true })) return;
  const norm = (s) => s.trim().replace(/\//g, "\\").replace(/\\+$/, "").toLowerCase();
  for (const id of ids) {
    const im = S.images.find((x) => x.id === id), c = im && S.conditions.find((x) => x.name === im.condition);
    if (!c) continue;
    const j = c.folders.findIndex((f) => norm(f) === norm(im.path));
    const whole = S.images.filter((x) => x.path === im.path).every((x) => chosen.has(x.id));  /* all series of the file */
    if (j >= 0 && whole) c.folders.splice(j, 1);
    else c.removed = [...new Set([...(c.removed || []), id])];
  }
  chosen.clear();
  if (await scan()) status(`${imgs(n)} removed from the experiment`);
};
$("take-in").onclick = () => leaveOut(false);

// Dragging an image (a picture, a line of the list, or onto a condition) to another place, also in another condition.
// The condition keeps the order (Condition.order); an image found in a folder that goes to another condition is
// listed as removed in the first (it cannot leave its folder) and its file is added to the other.
let dragged = null, draggedFolder = null;
const normPath = (s) => s.trim().replace(/\//g, "\\").replace(/\\+$/, "").toLowerCase();
async function placeImage(id, cname, target, after) {
  const im = S.images.find((x) => x.id === id);
  const from = im && S.conditions.find((c) => c.name === im.condition), to = S.conditions.find((c) => c.name === cname);
  if (!from || !to || (target === id)) return;
  if (from !== to) {
    const j = from.folders.findIndex((f) => normPath(f) === normPath(im.path));
    const alone = S.images.filter((x) => x.path === im.path && x.condition === from.name).length === 1;
    if (j >= 0 && alone) from.folders.splice(j, 1);
    else from.removed = [...new Set([...(from.removed || []), id])];
    from.order = (from.order || []).filter((x) => x !== id);
    const back = (to.removed || []).includes(id);  /* back to the condition whose folder holds it */
    to.removed = (to.removed || []).filter((x) => x !== id);
    if (!back && !to.folders.some((f) => normPath(f) === normPath(im.path))) {
      to.folders.push(im.path);
      const others = S.images.filter((x) => x.path === im.path && x.id !== id).map((x) => x.id);  /* a file with several images: only this one */
      if (others.length) to.removed = [...new Set([...to.removed, ...others])];
    }
    im.condition = to.name;
  }
  const ids = S.images.filter((x) => x.condition === to.name && x.id !== id).map((x) => x.id);
  ids.splice(target ? ids.indexOf(target) + (after ? 1 : 0) : ids.length, 0, id);
  to.order = ids;
  const byId = new Map(S.images.map((x) => [x.id, x]));
  S.images = S.conditions.flatMap((c) => c === to ? ids.map((x) => byId.get(x)) : S.images.filter((x) => x.condition === c.name));
  renderConditions(); renderImages();  /* at once; then kept with the experiment */
  try { Object.assign(S, await (await api("/api/experiment", { conditions: S.conditions, output: $("output").value })).json()); renderConditions(); renderImages(); }
  catch (e) { status(e.message, true); }
}
// a place to drop on: a picture or a line of the list (before or after it, by where the mouse is)
function dropSpot(node, im, vertical) {
  const clear = () => node.classList.remove("drop-before", "drop-after");
  return {
    ondragover: (e) => {
      if (!dragged || dragged.id === im.id) return;
      e.preventDefault(); e.stopPropagation(); e.dataTransfer.dropEffect = "move";
      const r = node.getBoundingClientRect(), after = vertical ? e.clientY > r.top + r.height / 2 : e.clientX > r.left + r.width / 2;
      node.classList.toggle("drop-after", after); node.classList.toggle("drop-before", !after);
    },
    ondragleave: clear,
    ondrop: (e) => {
      const after = node.classList.contains("drop-after"); clear();
      if (!dragged || dragged.id === im.id) return;
      e.preventDefault(); e.stopPropagation(); placeImage(dragged.id, im.condition, im.id, after);
    },
  };
}
const dragImage = (im) => ({
  draggable: "true", ondragstart: (e) => { dragged = im; e.dataTransfer.effectAllowed = "move"; e.dataTransfer.setData("text/x-fa-image", im.id); },
  ondragend: () => { dragged = null; },
});

// A picture: the image (or the part with the most cells), its state, a box to select it; a time-lapse shows ▶
// and goes through its frames under the mouse.
function thumbCard(im, i, st) {
  const cv = el("canvas", { width: 224, height: 224, class: "thumb-pic" });
  const pic = el("div", { class: "pic loading", "data-id": im.id, onclick: () => { showPage("analyze"); openImage(im.id); },
    ...dragImage(im) }, cv,
    el("span", { class: `badge st-${st.key}`, textContent: `${STATE[st.key].mark} ${st.key === "done" || st.key === "other" ? `${st.cells ?? 0} cells` : STATE[st.key].text}` }),
    el("input", { type: "checkbox", class: "thumb-check", checked: chosen.has(im.id), title: "Select this image (Shift+click: a range)", onclick: (e) => { e.stopPropagation(); choose(e, i); } }));
  pic.cv = cv;
  Object.assign(pic, dropSpot(pic, im, false));
  pic.title = `${im.name}\n${stateTitle(st)}\nDrag to put it elsewhere, also in another condition`;
  const foci = Object.values(st.foci || {});
  return el("div", { class: "thumb" + (chosen.has(im.id) ? " chosen" : "") + (st.key === "out" ? " out" : "") + (st.key === "new" || st.key === "changed" ? " pale" : "") },
    pic, el("div", { class: "cap", title: im.path }, el("span", { class: "name", textContent: im.name }), foci.length && st.key !== "out" ? el("span", { class: "muted", textContent: ` · ${foci[0]}` , title: "Mean number of foci per cell" }) : ""),
    el("div", { class: "props muted", title: "Size in pixels (x × y), number of slices (z) and of time points (t)" }));
}
// the size of an image (from what its picture says): x × y in pixels, slices, time points
function showProps(node, meta, error) {
  if (node.tagName === "TR") {
    const [xy, z, t] = node.querySelectorAll("td.isize");
    xy.textContent = error ? "?" : `${meta.size[0]} × ${meta.size[1]}`; z.textContent = error ? "" : meta.slices; t.textContent = error ? "" : meta.of_frames;
    xy.title = error || "";
  } else {
    const box = node.closest(".thumb")?.querySelector(".props");
    if (box) box.textContent = error ? "" : `${meta.size[0]} × ${meta.size[1]} px · ${meta.slices} z · ${meta.of_frames} t`;
  }
}
// pictures are asked when they come into view, a few at a time; kept per image (the colors as the viewer's)
const THUMBS = new Map();  // image id → { meta, frames: [ImageData] } or a promise
let thumbWatch = null, thumbBusy = 0;
const thumbWait = [];
const lookKey = () => JSON.stringify({ mode: colorMode(), picked: store("fa.colors") || {} });
let thumbLook = "";
function watchThumbs() {
  if (thumbLook !== lookKey()) { THUMBS.clear(); thumbLook = lookKey(); }
  if (!thumbWatch) thumbWatch = new IntersectionObserver((entries) => {
    for (const e of entries) if (e.isIntersecting) { thumbWatch.unobserve(e.target); wantThumb(e.target); }
  }, { rootMargin: "300px" });
  // the pictures, or the rows of the list (which show the size of each image, from its picture)
  for (const node of thumbNodes()) {
    const have = THUMBS.get(node.dataset.id);
    if (have && have.frames) showThumb(node, have); else thumbWatch.observe(node);
  }
}
const thumbNodes = (id) => document.querySelectorAll(id === undefined ? "#thumbs .pic, #images tr[data-id]"
  : `#thumbs .pic[data-id="${CSS.escape(id)}"], #images tr[data-id="${CSS.escape(id)}"]`);
function showThumb(node, t) { if (node.tagName === "TR") showProps(node, t.meta); else drawThumb(node, t); }
function wantThumb(pic) { thumbWait.push(pic); nextThumb(); }
async function nextThumb() {
  while (thumbBusy < 3 && thumbWait.length) {
    const pic = thumbWait.shift();
    if (!pic.isConnected) continue;
    thumbBusy++;
    const id = pic.dataset.id;
    loadThumb(id).then((t) => { for (const p of thumbNodes(id)) showThumb(p, t); })
      .catch((e) => {
        for (const p of thumbNodes(id)) {
          if (p.tagName === "TR") { showProps(p, null, e.message); continue; }
          if (p.classList.contains("broken")) continue;
          p.classList.remove("loading"); p.classList.add("broken"); p.dataset.error = e.message; p.title += `\n${e.message}`;
        }
      })
      .finally(() => { thumbBusy--; nextThumb(); });
  }
}
async function loadThumb(id, url = `/api/thumb?path=${encodeURIComponent(id)}`) {
  const have = THUMBS.get(id);
  if (have) return have.frames ? have : have.wait;
  const wait = (async () => {
    const r = await fetch(`${url}&look=${encodeURIComponent(thumbLook)}`, { headers: { "X-Token": window.TOKEN } });
    if (!r.ok) { let m = r.statusText; try { m = (await r.json()).error; } catch { /* not JSON */ } throw new Error(m); }
    const meta = JSON.parse(r.headers.get("X-Thumb"));
    const bmp = await createImageBitmap(await r.blob());
    const c = new OffscreenCanvas(bmp.width, bmp.height), g = c.getContext("2d");
    g.drawImage(bmp, 0, 0);
    const gray = g.getImageData(0, 0, bmp.width, bmp.height).data, { w, h, channels: C } = meta, n = w * h;
    const cols = meta.colors.map((hx) => [1, 3, 5].map((k) => parseInt(hx.slice(k, k + 2), 16) / 255));
    const frames = meta.frames.map((_, f) => {
      const out = new ImageData(w, h), d = out.data;
      for (let ch = 0; ch < C; ch++) {
        const [r, gg, b] = cols[ch], base = (f * C + ch) * n * 4;
        for (let p = 0; p < n; p++) { const v = gray[base + p * 4]; d[p * 4] += v * r; d[p * 4 + 1] += v * gg; d[p * 4 + 2] += v * b; }
      }
      for (let p = 3; p < d.length; p += 4) d[p] = 255;
      return out;
    });
    const t = { meta, frames };
    THUMBS.set(id, t);
    return t;
  })();
  THUMBS.set(id, { wait });
  wait.catch(() => THUMBS.delete(id));
  return wait;
}
function drawThumb(pic, t) {
  const { meta, frames } = t, cv = pic.cv || pic.querySelector("canvas");
  cv.width = meta.w; cv.height = meta.h;
  cv.getContext("2d").putImageData(frames[0], 0, 0);
  pic.classList.remove("loading");
  showProps(pic, meta);
  const tags = [];
  if (meta.crop) tags.push(el("span", { class: "tag part", textContent: "part", title: `The part of the image with the most cells: ${meta.crop[2]} × ${meta.crop[3]} of ${meta.size[0]} × ${meta.size[1]} pixels` }));
  if (meta.slices > 1) tags.push(el("span", { class: "tag", textContent: `${meta.slices} z`, title: `A stack of ${meta.slices} slices: the maximum projection` }));
  if (meta.of_frames > 1) {
    tags.push(el("span", { class: "tag", textContent: `${meta.of_frames} frames` }));
    const play = el("span", { class: "play-sign", "aria-hidden": "true" });
    const bar = el("span", { class: "time-bar" }, el("span"));
    pic.append(play, bar);
    const at = (f) => { cv.getContext("2d").putImageData(frames[f], 0, 0); bar.firstChild.style.width = `${(100 * (f + 1)) / frames.length}%`; bar.title = `frame ${meta.frames[f]} of ${meta.of_frames}`; };
    pic.onmousemove = (e) => { const r = cv.getBoundingClientRect(); at(Math.max(0, Math.min(frames.length - 1, Math.floor(((e.clientX - r.left) / r.width) * frames.length)))); };
    pic.onmouseleave = () => at(0);
    pic.title += `\nA time-lapse of ${meta.of_frames} frames: move the mouse over it to see ${frames.length < meta.of_frames ? `${frames.length} of them` : "them"}`;
  }
  pic.querySelector(".tags")?.remove();
  if (tags.length) pic.append(el("span", { class: "tags" }, tags));
}
function condIndex(name) { return S.conditions.findIndex((c) => c.name === name); }
// the image box takes the color of the condition of the chosen image
function tintSelect() {
  const sel = $("image-select"), im = S.images.find((x) => x.id === sel.value);
  sel.style.setProperty("--g", im ? condColor(condIndex(im.condition)) : "transparent");
  sel.classList.toggle("cond-tint", !!im);
  const i = S.images.indexOf(im);
  $("image-prev").disabled = !S.images.length || i === 0 || !im;
  $("image-next").disabled = !S.images.length || i === S.images.length - 1;
  refreshRemoved();
}
// the previous or the next image of the list (buttons beside the list, Page Up and Page Down)
function stepImage(d) {
  const i = S.images.findIndex((x) => x.id === V.id), j = i < 0 ? 0 : i + d;
  if (j >= 0 && j < S.images.length && j !== i) openImage(S.images[j].id);
}
$("image-prev").onclick = () => stepImage(-1);
$("image-next").onclick = () => stepImage(1);
// Cells removed by hand, in this image and in all images, with buttons to put them all back
var removedCounts = { all: 0, images: 0 }, removedShown = 0, removedAsk = 0;  // var: tintSelect can run before this line
async function refreshRemoved() {
  const ask = ++removedAsk;
  try {
    const c = await (await api(`/api/cells/removed?path=${encodeURIComponent(shownId())}`)).json();
    if (ask === removedAsk) showRemoved(c);
  } catch { /* no results folder yet */ }
}
function shownId() { return $("image-select").value || ""; }  // set before V.id while an image opens
function showRemoved(c) {
  removedShown++;
  const box = $("removed-cells");
  box.hidden = !c || !c.all;
  if (box.hidden) return;
  const cells = (n) => `${n} ${n === 1 ? "cell" : "cells"}`;
  const mine = shownId() ? c.image : 0, others = c.all - mine, n = c.images - (mine ? 1 : 0);
  $("removed-text").textContent = "Removed by hand: " + [mine ? `${cells(mine)} in this image` : "",
    others ? `${cells(others)} in ${n} ${mine || shownId() ? "other " : ""}${n === 1 ? "image" : "images"}` : ""].filter(Boolean).join(", ") + ".";
  $("reset-image").hidden = !mine; $("reset-image").textContent = `Restore ${mine === 1 ? "it" : `these ${mine}`}`;
  $("reset-all").hidden = !others;  /* only this image has removed cells: one button does it */
  $("reset-all").textContent = c.images === 1 ? `Restore ${c.all === 1 ? "it" : "them"} there…` : `Restore all ${c.all} in ${c.images} images…`; removedCounts = c;
}
async function resetCells(scope) {
  if (scope === "all" && !await ask(`You removed ${removedCounts.all} ${removedCounts.all === 1 ? "cell" : "cells"} by hand, in ${removedCounts.images} ${removedCounts.images === 1 ? "image" : "images"} of this experiment. Undo all these removals, so that they count again?\n\nCtrl+Z undoes this.`,
    { title: "Restore all removed cells", ok: "Restore all" })) return;
  try {
    const r = await (await api("/api/cells/reset", { scope, path: shownId(), t: V.t })).json();
    if (r.changed) remember({ reset: scope, id: V.id, t: V.t, rows: r.rows, n: r.changed });
    afterCells(r);
    status(r.changed ? `${r.changed} ${r.changed === 1 ? "cell is" : "cells are"} back in the analysis${scope === "all" ? " (all images)" : ""} (Analyze all images again to update the tables in the results folder)` : "No cells to restore");
  } catch (e) { status(e.message, true); }
}
function afterCells(r) {  // the answer of a reset or restore: the analysis shown and the counts
  if (r.preview && V.preview) { V.preview = r.preview; V.multi.clear(); renderCellColor(); syncLayers(); previewInfo(); selectCell(0, null); }
  showRemoved(r.counts);
}
$("reset-image").onclick = () => resetCells("image");
$("reset-all").onclick = () => resetCells("all");
// green: in the results folder with the current settings (Analyze all images); blue: analyzed in the viewer
// with the current settings (Analysis preview); gray: analyzed, but with other settings
const viewed = {};  // image id: the settings it was analyzed with in the viewer (this session)
function analyzedMark(id) {
  const st = stateOf(id);
  return { done: "done", viewed: "viewed", other: "old", changed: "old", failed: "failed", out: "out" }[st.key] || "";
}
function analyzedTitle(id) { return stateTitle(stateOf(id)); }
async function refreshAnalyzed() {
  try {
    const before = JSON.stringify(S.analyzed.settings || null);
    S.analyzed = await (await api("/api/analyzed")).json(); renderImages(); markLegend();
    if (JSON.stringify(S.analyzed.settings || null) !== before) renderSettings();  // other marks: a new run
  } catch { /* not important */ }
}
async function scan() {
  try {
    status("Looking for images…", false, -1);
    Object.assign(S, await (await api("/api/experiment", { conditions: S.conditions, output: $("output").value })).json());
    renderConditions(); renderImages(); renderHead(); status(`${S.images.length} images`);
    return true;
  } catch (e) { status(e.message, true); return false; }
}
$("add-condition").onclick = () => { S.conditions.push({ name: `Condition ${S.conditions.length + 1}`, folders: [], pattern: "*", recursive: false, removed: [], order: [] }); renderConditions(); };
$("scan").onclick = scan;
$("clear-all").onclick = async () => {
  if (!S.conditions.length) return;
  if (!await ask("Remove all conditions and images from the experiment? Nothing is deleted from the disk.", { ok: "Remove all", danger: true })) return;
  S.conditions = []; renderConditions(); scan();
};
$("output").onchange = scan;
$("pick-output").onclick = async () => { const p = await pick("folder"); if (p && p[0]) { $("output").value = p[0]; scan(); } };
async function quick(kind) {
  const paths = await pick(kind);
  if (!paths || !paths.length) return;
  const empty = S.conditions.every((c) => !c.folders.length);
  if (empty) S.conditions = [{ name: "Images", folders: paths, pattern: "*", recursive: false }];
  else {
    let c = S.conditions.find((x) => x.name === "Images");
    if (!c) { c = { name: "Images", folders: [], pattern: "*", recursive: false }; S.conditions.push(c); }
    c.folders.push(...paths);
  }
  if (await scan() && S.images.length) status(`${S.images.length} images · click an image in the list below to open it on the Analyze page`);
}
$("quick-files").onclick = () => quick("files");
$("quick-folder").onclick = () => quick("folder");

// ---------------------------------------------------------------- the experiments (start screen)
// An experiment lives in its results folder (experiment.json); the program remembers the ones it opened.
function showHome(on) {
  $("exp-home").hidden = !on; $("exp-body").hidden = on;
  if (on) loadHome();
}
function renderHead() {
  $("exp-name").textContent = S.name || "New experiment";
  $("exp-name").title = S.named ? "" : "Named after its results folder: ✎ gives it a name of its own";
  $("exp-where").textContent = S.results_folder ? `results in ${S.results_folder}` : "";
}
const MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
function shortDay(when) {  // "2026-12-09 14:30" → "9 Dec" (with the year when it is not this year)
  const m = /^(\d{4})-(\d{2})-(\d{2})/.exec(when || "");
  return m ? `${+m[3]} ${MONTHS[+m[2] - 1]}${+m[1] !== new Date().getFullYear() ? ` ${m[1]}` : ""}` : "";
}
async function loadHome() {
  try {
    const r = await (await api("/api/experiments")).json();
    tellRecent(r);
    const box = $("home-cards");
    box.replaceChildren(...r.experiments.map((x) => homeCard(x, x.results === r.current)), dropCard());
    watchHomeThumbs();
  } catch (e) { status(e.message, true); }
}
function homeCard(x, open) {
  const cover = el("div", { class: "cover" }, [0, 1, 2, 3].map((k) => {
    const cv = el("canvas", { width: 1, height: 1 });
    if (x.cover[k]) { cv.dataset.id = x.cover[k]; cv.dataset.results = x.results; }
    return cv;
  }));
  const L = x.latest, total = x.images ?? null;
  const analysis = !x.found ? "The results folder is not found (moved, or on a drive that is not connected)"
    : L ? `Analysis “${L.name}” · ${L.images} of ${imgs(L.of)}${x.analyses > 1 ? ` · ${x.analyses} analyses` : ""}`
    : total !== null ? `${imgs(total)} · not analyzed yet` : "Not analyzed yet";
  return el("div", { class: "exp-card" + (open ? " open" : "") + (x.found ? "" : " missing"), title: x.results,
    onclick: () => openExperiment({ results: x.results }) },
    cover,
    el("div", { class: "body" },
      el("div", { class: "title" }, el("b", { textContent: x.name }), open ? el("span", { class: "tag-open", textContent: "open" }) : el("span", { class: "muted", textContent: shortDay(x.opened) })),
      el("div", { class: "chips" }, x.conditions.map((c, i) => el("span", { style: `--g: ${condColor(i)}`, textContent: `${c.name}${c.images !== null && c.images !== undefined ? ` ${c.images}` : ""}` }))),
      el("div", { class: "muted", textContent: analysis + (x.left_out ? ` · ${x.left_out} left out` : "") }),
      L ? el("div", { class: "meter" }, el("span", { style: `width:${L.of ? Math.round((100 * L.images) / L.of) : 0}%` })) : ""),
    el("button", { class: "forget", textContent: "×", title: "Take this experiment off the list (nothing is deleted; Open a results folder… brings it back)",
      onclick: async (e) => { e.stopPropagation(); try { await api("/api/experiments/forget", { results: x.results }); loadHome(); } catch (err) { status(err.message, true); } } }));
}
function dropCard() {
  const card = el("div", { class: "drop-card",
    ondragover: (e) => { e.preventDefault(); e.dataTransfer.dropEffect = "copy"; card.classList.add("drop"); },
    ondragleave: (e) => { if (!card.contains(e.relatedTarget)) card.classList.remove("drop"); },
    ondrop: (e) => { e.preventDefault(); card.classList.remove("drop"); dropNew(e.dataTransfer); } },
    el("b", { textContent: "Drop images or folders here" }),
    "A new experiment starts with them: one condition per folder, named after it. Rename and regroup them afterwards.");
  return card;
}
function watchHomeThumbs() {
  if (thumbLook !== lookKey()) { THUMBS.clear(); thumbLook = lookKey(); }
  const io = new IntersectionObserver((entries) => {
    for (const e of entries) {
      if (!e.isIntersecting) continue;
      io.unobserve(e.target);
      const cv = e.target, key = `${cv.dataset.results}|${cv.dataset.id}`;
      loadThumb(key, `/api/experiments/thumb?results=${encodeURIComponent(cv.dataset.results)}&id=${encodeURIComponent(cv.dataset.id)}`)
        .then((t) => { cv.width = t.meta.w; cv.height = t.meta.h; cv.getContext("2d").putImageData(t.frames[0], 0, 0); }).catch(() => {});
    }
  }, { rootMargin: "200px" });
  for (const cv of $("home-cards").querySelectorAll("canvas[data-id]")) io.observe(cv);
}
// an experiment opened: its conditions, images and settings
function adoptExperiment(r) {
  const { settings, opened, missing, ...exp } = r;
  Object.assign(S, exp);
  if (!S.conditions.length) S.conditions.push({ name: "Condition 1", folders: [], pattern: "*", recursive: false });
  chosen.clear(); store("fa.chosen", []); imageFilter = "all";
  renderConditions(); renderImages(); renderHead();
  if (V.id && !S.images.some((i) => i.id === V.id)) closeImage();
  if (settings) { settingsBefore = null; useAnalysisSettings(settings); }
  showHome(false);
  refreshRecent();
  return missing;
}
async function openExperiment(body) {
  try {
    status("Opening the experiment…", false, -1);
    const r = await apiChoosing("/api/experiments/open", body);
    if (r.canceled) { status(""); return; }
    const missing = adoptExperiment(r);
    status(`Opened “${r.opened}”: ${imgs(S.images.length)}${missing ? ` (${missing} not found)` : ""}`);
  } catch (e) { status(e.message, true); }
}
async function newExperiment(conditions) {
  try {
    adoptExperiment(await (await api("/api/experiments/new", {})).json());
    if (conditions) { S.conditions = conditions; renderConditions(); await scan(); renderHead(); }
    else status("A new experiment: open images or a folder, or add folders to a condition");
  } catch (e) { status(e.message, true); }
}
// dropped on the start screen: a new experiment, one condition per folder (files: per folder they are in)
async function dropNew(dt) {
  try {
    const got = await droppedPaths(dt);
    if (!got) return;
    if (!got.found.length) { status(`Nothing was opened${notOnDisk(got)}`, true); return; }
    const dirs = new Set(got.folders);
    const base = (p) => p.replace(/[\\/]+$/, "").split(/[\\/]/).pop();
    const parent = (p) => p.replace(/[\\/][^\\/]*$/, "");
    const groups = new Map();
    for (const p of got.found) {
      const folder = dirs.has(p) ? p : parent(p);
      if (!groups.has(folder)) groups.set(folder, []);
      if (folder !== p) groups.get(folder).push(p);
    }
    const names = new Set(), conditions = [];
    for (const [folder, list] of groups) {
      let name = base(folder) || "Images", k = 2;
      while (names.has(name)) name = `${base(folder)} ${k++}`;
      names.add(name);
      conditions.push({ name, folders: list.length ? list : [folder], pattern: "*", recursive: false });
    }
    await newExperiment(conditions);
    if (got.missing.length) status(`The other files were not opened${notOnDisk(got)}`, true);
  } catch (e) { status(e.message, true); }
}
$("exp-all").onclick = () => showHome(true);
$("home-new").onclick = () => newExperiment();
$("home-open").onclick = () => openExperiment({ browse: true });
$("exp-rename").onclick = async () => {
  const name = await askText("A name for this experiment, as it appears in the list of experiments.", { title: "Rename the experiment", value: S.name || "", ok: "Rename" });
  if (name === null || !name.trim()) return;
  try { Object.assign(S, await (await api("/api/experiment/rename", { name })).json()); renderHead(); refreshRecent(); } catch (e) { status(e.message, true); }
};

// ---------------------------------------------------------------- settings form
let changeTimer = 0;
// The settings as the server checked them, copied into the objects the form controls write into: replacing
// S.settings would leave the controls writing into the old objects, so later changes were lost.
function adoptSettings(server) {
  let redraw = false;
  for (const [k, v] of Object.entries(server)) {
    const old = S.settings[k];
    if (Array.isArray(v) && Array.isArray(old) && old.length === v.length) v.forEach((g, i) => Object.assign(old[i], g));
    else if (v && typeof v === "object" && !Array.isArray(v) && old && typeof old === "object") Object.assign(old, v);
    else { S.settings[k] = v; redraw = true; }
  }
  if (redraw) renderSettings();
}
function settingsChanged(delay = 300, full = false) {
  clearTimeout(changeTimer); checkSettings(); settingsBefore = null;
  const opened = V.load;  // another image opened within the delay is not analyzed
  changeTimer = setTimeout(async () => {
    updateChannelColors(); renderOverlays(); syncMode(); segmentLabel();
    // the preview request also saves the settings; Live repeats what was done last (segmenting only, or all)
    if (V.id && opened === V.load && (V.preview || ofShown(previewNow)) && $("live").checked) {
      if (await loadStored(true)) { refreshAnalyzed(); return; }  // back at the settings of the analysis in the results folder
      return runPreview(full ? false : lastKind());
    }
    try {
      adoptSettings(await (await api("/api/settings", { settings: S.settings })).json());
      status(V.id ? "Settings saved · press Analysis preview (A) to see their effect" : "Settings saved");
      refreshAnalyzed();
    }
    catch (e) { status(e.message, true); }
  }, delay);
}
// Marks before a setting that differs from its default (blue) or from the last Analyze all images (orange);
// a click sets it back. fields: the setting, or the two ends of a range.
function valueText(f, v) {
  if (f.type === "bool") return v ? "on" : "off";
  if (f.zero && v === 0) return f.zero;
  if (v === "") return "(empty)";
  if (f.names && f.names[v]) return f.names[v];
  return `${v}${f.unit ? ` ${f.unit}` : ""}`;
}
function changeMarks(fields, group, sectionKey, index) {
  const box = el("span", { class: "marks" });
  box.reset = el("span", { class: "reset-slot" });  // after the name: ↺ to the default, shown while the mouse is on the setting
  const lastGroup = () => {
    const run = S.analyzed && S.analyzed.settings;
    if (!run || !run[sectionKey]) return null;
    return Array.isArray(run[sectionKey]) ? run[sectionKey][index] || null : run[sectionKey];
  };
  const same = (a, b) => JSON.stringify(a) === JSON.stringify(b);
  const shownValue = (f, v) => (f.catalog ? modelLabel(group.method, v) : valueText(f, v));
  const text = (pick) => fields.map((f) => shownValue(f, pick(f))).join(" – ");
  const back = (pick, run) => {
    const before = group.method;
    for (const f of fields) group[f.key] = pick(f);
    if (sectionKey === "segmentation" && fields.some((f) => f.key === "method")) methodChanged(group, before, run && run.method === group.method ? run.model : undefined);
    renderSettings(); settingsChanged();
  };
  box.refresh = () => {
    box.replaceChildren(); box.reset.replaceChildren();
    const run = lastGroup();
    // (the channel of a foci channel has no default that means anything: every channel has its own)
    if (!(sectionKey === "foci" && fields[0].key === "channel") && fields.some((f) => !same(group[f.key], f.default)))
      box.reset.append(el("button", { type: "button", class: "reset-default", textContent: "↺", "aria-label": "Set back to the default",
        title: `Default: ${text((f) => f.default)}. Click to set it back.`, onclick: () => back((f) => f.default) }));
    // a setting that depends on another one (the model on the method, the microscope on Deconvolve) is only
    // compared with the analysis when that one is the same: else the dot of that one says it already
    const comparable = run && fields.every((f) => f.key in run
      && (!f.catalog || run.method === group.method)
      && Object.keys(f.when || {}).every((k) => same(run[k], group[k])));
    if (comparable && fields.some((f) => !same(group[f.key], run[f.key])))
      box.append(el("button", { type: "button", class: "mark run", "aria-label": "Set back to the value of the analysis on the Results page",
        title: `Changed since the analysis${S.analyzed.when ? ` of ${S.analyzed.when}` : ""} shown on the Results page, which used ${text((f) => run[f.key])}. Click to set it back.`,
        onclick: () => back((f) => run[f.key], run) }));
    queueMicrotask(markLegend);
  };
  box.refresh();
  return box;
}
// The orange dots compare with the analysis on the Results page, the ↺ with the default: a line above the
// settings says so whenever a dot is shown.
function markLegend() {
  const legend = $("mark-legend"), n = $("settings").querySelectorAll(".mark.run").length;
  const differs = !!(S.analyzed && S.analyzed.settings && !S.analyzed.current);
  const of = S.analyzed && S.analyzed.when ? ` of ${S.analyzed.when}` : "";
  if (!differs && settingsBefore) {  // just set back: the changes can be had again
    legend.hidden = false;
    legend.replaceChildren(`The settings of the analysis${of} (Results page) are in use again. `,
      el("button", { class: "small-btn", textContent: "Undo", title: "The settings as they were before Set all back", onclick: undoSetBack }));
    return;
  }
  legend.hidden = !n && !differs;
  if (legend.hidden) return;
  const back = el("button", { class: "small-btn", textContent: "Set all back", title: `Use the settings of the analysis${of} again: the viewer shows its outlines and foci at once`, onclick: setAllBack });
  legend.replaceChildren(el("span", { class: "mark run static" }),
    n ? ` ${n === 1 ? "A setting differs" : `${n} settings differ`} from the analysis${of} (Results page); click a dot to set it back, or `
      : ` The settings differ from the analysis${of} (Results page): `, back,
    n ? el("span", {}, ". ", el("span", { class: "reset-sample", textContent: "↺" }), " (pointing at a setting): back to the default.") : "");
}
// Set all back: the settings of the analysis on the Results page; Undo: the settings before that
var settingsBefore = null;  // var: markLegend can run before this line
async function setAllBack() {
  const before = JSON.parse(JSON.stringify(S.settings));
  try {
    const s = await (await api("/api/results/use-settings", {})).json();
    settingsBefore = before;
    useAnalysisSettings(s);
    status(`The settings of the analysis${S.analyzed.when ? ` of ${S.analyzed.when}` : ""} are in use again`);
  } catch (e) { status(e.message, true); }
}
function undoSetBack() {
  if (!settingsBefore) return;
  S.settings = settingsBefore; settingsBefore = null;
  renderSettings(); settingsChanged(0);
}
function useAnalysisSettings(settings) {  // the viewer shows what that analysis found in the image
  S.settings = settings; renderSettings(); updateChannelColors(); segmentLabel(); refreshAnalyzed();
  V.preview = null; V.cand = []; renderCellColor(); syncMode(); syncLayers(); previewInfo(); loadStored();
}
// the model of each segmentation method: switching the method takes its own model back (its default at first)
// and every model its own Expected diameter: a model not used before starts at auto (0). Both kept for next time.
const modelFor = store("fa.modelFor") || {}, diameterFor = store("fa.diameterFor") || {};
function modelSwitched(group, method, model) {  // the segmentation goes from (method, model) to the current ones
  const from = `${method}|${model}`, to = `${group.method}|${group.model}`;
  if (from === to) return;
  diameterFor[from] = group.diameter;
  group.diameter = diameterFor[to] ?? 0;
  store("fa.diameterFor", diameterFor);
}
function modelLabel(method, name) {
  const m = (S.catalog.models[method] || []).find((x) => x.name === name);
  return m ? m.label.split(":")[0] : name ? `own model (${name})` : "automatic";
}
function methodChanged(group, before, model) {
  if (before === group.method) return;
  const old = group.model;
  modelFor[before] = old;
  group.model = model ?? modelFor[group.method] ?? "";
  store("fa.modelFor", modelFor);
  modelSwitched(group, before, old);
}
const installed = (net) => !S.installed || !!S.installed[net];
const OWN = "\u0001own";
function modelControl(f, group, id, sectionKey, index) {
  const net = group.method && S.catalog.models[group.method] ? group.method : "spotiflow", v = group[f.key];
  const list = S.catalog.models[net] || [], known = list.some((m) => m.name === v);
  const marks = changeMarks([f], group, sectionKey, index);
  const save = (value) => {
    const old = group[f.key];
    group[f.key] = value;
    if (sectionKey === "segmentation") { modelSwitched(group, group.method, old); renderSettings(); }  // its own diameter
    marks.refresh(); settingsChanged();
  };
  const path = el("input", { type: "text", value: known ? "" : v, placeholder: "The folder or file of your model", "aria-label": "Path of your own model", onchange: (e) => save(e.target.value.trim()) });
  const browse = el("button", { textContent: "Browse…", onclick: async () => {
    const p = await pick(net === "cellpose" || net === "instanseg" ? "file" : "folder");
    if (p && p[0]) { path.value = p[0]; save(p[0]); } } });
  const own = el("div", { class: "row own-model" }, path, browse);
  own.hidden = known;
  const sel = el("select", { id, onchange: (e) => {
    if (e.target.value === OWN) { own.hidden = false; path.focus(); } else { own.hidden = true; save(e.target.value); renderSettings(); } } },
  list.map((m) => el("option", { value: m.name, disabled: !installed(m.network) && m.name !== v,
    textContent: m.label + (installed(m.network) ? (m.name === "cpsam_v2" && S.gpu && S.gpu.cellpose4 === false ? " · slow without a modern graphics card" : "")
      : m.network === "cellpose3" && installed("cellpose") ? " · needs Cellpose 3" : " · not installed (Preferences page)") })),
  el("option", { value: OWN, textContent: "Own model…" }));
  sel.value = known ? v : OWN;
  sel.title = known ? list.find((m) => m.name === v).label : "Own model";  // the box is narrow: the whole name
  return el("div", { class: "field" }, el("label", { htmlFor: id }, marks, f.label, marks.reset), helpIcon(f.help, S.catalog.docs[net]),
    el("div", { class: "control" }, sel), own);
}
// a logarithmic slider: its place for a value, and the value at a place (in steps of 0.1, from 100 on in 3 digits)
const LOG_STEPS = 500;
const logPlace = (v, lo, hi) => Math.round(LOG_STEPS * Math.log(Math.min(hi, Math.max(lo, v)) / lo) / Math.log(hi / lo));
const logValue = (p, lo, hi) => { const v = lo * (hi / lo) ** (p / LOG_STEPS); return v < 100 ? Math.round(v * 10) / 10 : +v.toPrecision(3); };
const isOff = (f, group) => !!f?.off_when && Object.entries(f.off_when).every(([k, values]) => values.includes(group[k]));
function control(f, group, sectionKey, index) {
  const marks = changeMarks([f], group, sectionKey, index);
  const set = (v, delay) => {
    const before = group[f.key];
    group[f.key] = v; marks.refresh();
    if (sectionKey === "segmentation" && f.key === "method") methodChanged(group, before);
    if (sectionKey === "segmentation" && f.key === "dimension" && v === "3D") S.settings.foci_general.dimension = "3D";
    settingsChanged(delay); if (f.type === "choice" || f.type === "bool") renderSettings();
  };
  const id = `f${Math.random().toString(36).slice(2)}`, v = group[f.key];
  if (f.catalog) return modelControl(f, group, id, sectionKey, index);
  // cells in 3D: the foci are found in 3D too (a projected focus has no slice to belong to)
  const lock3d = sectionKey === "foci_general" && f.key === "dimension" && S.settings.segmentation.dimension === "3D";
  const number = (e) => { const n = f.type === "int" ? parseInt(e.target.value, 10) : parseFloat(e.target.value); return Number.isFinite(n) ? n : null; };
  let input, range = null;
  // shown, but not used with the current choices (for example the border shift when foci count in the whole image)
  const off = isOff(f, group);
  if (f.type === "bool") input = el("input", { id, type: "checkbox", checked: v, onchange: (e) => set(e.target.checked) });
  else if (f.type === "choice") {
    input = el("select", { id, onchange: (e) => set(e.target.value) },
      f.choices.map((c) => el("option", { value: c, textContent: f.names?.[c] || c, disabled: lock3d && c !== "3D" })));
    input.value = v;
  }
  else if (f.type === "str") input = el("input", { id, type: "text", value: v, onchange: (e) => set(e.target.value) });
  else {
    // f.zero: 0 means automatic, none or no limit; the field is then empty and shows that word
    const shown = (x) => (f.zero && x === 0 ? "" : x);
    input = el("input", { id, type: "number", value: shown(v), min: f.min ?? "", max: f.max ?? "", step: f.step ?? (f.type === "int" ? 1 : "any"),
      placeholder: f.zero || "",
      onchange: (e) => {
        const n = f.zero && e.target.value.trim() === "" ? 0 : number(e);
        if (n === null) e.target.value = shown(group[f.key]);
        else { if (range) { if (n > top) { top = f.max; if (!f.log) range.max = top; } place(n); } set(n); e.target.value = shown(n); }
      } });
    // the slider can end before the highest value that can be typed: further with deconvolution (higher foci)
    let top = f.slider_max ? (v > f.slider_max[1] ? f.max : v > f.slider_max[0] || S.settings.foci_general?.deconvolve ? f.slider_max[1] : f.slider_max[0]) : f.max;
    // f.log: the slider gives a place from 0 to LOG_STEPS on a logarithmic scale, else the value itself
    const place = (n) => { range.value = f.log ? logPlace(n, f.min, top) : n; if (f.log) range.setAttribute("aria-valuetext", n); };
    if (f.slider) range = el("input", { type: "range", ...(f.log ? { min: 0, max: LOG_STEPS, step: 1 } : { min: f.min, max: top, step: f.step }), "aria-label": f.label,
      oninput: (e) => { const n = f.log ? logValue(+e.target.value, f.min, top) : number(e); input.value = n; if (f.log) range.setAttribute("aria-valuetext", n); liveThreshold(sectionKey, index, f.key, n); set(n, 120); } });
    if (range) place(v);
  }
  if (off) { input.disabled = true; if (range) range.disabled = true; }
  const iters = sectionKey === "foci_general" && f.key === "iterations";
  return el("div", { class: `field${f.type === "bool" ? " check" : ""}${range ? " slider" : ""}${off ? " off" : ""}` },
    el("label", { htmlFor: id }, marks, f.label, marks.reset), helpIcon(f.help, f.link, f.link && f.link.includes("cellpose") ? "The Cellpose settings ↗" : "More ↗"),
    el("div", { class: "control" }, input, f.unit ? el("span", { class: "unit", textContent: f.unit }) : null,
      iters ? el("button", { class: "small-btn", textContent: "Estimate", title: "Estimate the number of iterations from the image in the viewer (see the ? of Iterations)", onclick: estimateIterations }) : null), range,
    lock3d ? el("div", { class: "sub", textContent: "The cells are segmented in 3D, so the foci are detected in 3D too. Set 'Segment in' to 2D to use a projection." }) : null,
    off && v && f.off_note ? el("div", { class: "sub", textContent: f.off_note }) : null,
    iters && iterEstimate && iterEstimate.value === v ? el("div", { class: "sub", textContent: iterEstimate.text }) : null);
}
// Two settings that are the ends of one range (`range_of` in config.py), for example the smallest and largest foci
// size: two numbers and one slider with two ends, on a logarithmic scale.
const RANGE_LO = Math.log(0.1), RANGE_HI = Math.log(5);
const rangePos = (v) => Math.round(1000 * (Math.log(Math.min(5, Math.max(0.1, v))) - RANGE_LO) / (RANGE_HI - RANGE_LO));
const rangeValue = (p) => Math.max(0.05, +(Math.round(Math.exp(RANGE_LO + (p / 1000) * (RANGE_HI - RANGE_LO)) / 0.05) * 0.05).toFixed(2));
function rangeControl(f, g, group, sectionKey, index) {
  const marks = changeMarks([f, g], group, sectionKey, index);
  const id = `f${Math.random().toString(36).slice(2)}`, fill = el("div", { class: "fill" });
  const show = () => {
    lo.value = rangePos(group[f.key]); hi.value = rangePos(group[g.key]);
    fill.style.left = `${lo.value / 10}%`; fill.style.right = `${100 - hi.value / 10}%`;
  };
  const set = (key, v, delay) => { group[key] = v; show(); marks.refresh(); settingsChanged(delay); };
  const number = (key, isLow) => el("input", { id: isLow ? id : undefined, type: "number", value: group[key], min: f.min ?? "", max: f.max ?? "", step: f.step ?? "any",
    "aria-label": isLow ? f.label : g.label,
    onchange: (e) => {
      let n = parseFloat(e.target.value);
      if (!Number.isFinite(n)) { e.target.value = group[key]; return; }
      n = isLow ? Math.min(n, group[g.key]) : Math.max(n, group[f.key]);
      e.target.value = n; set(key, n);
    } });
  const a = number(f.key, true), b = number(g.key, false);
  const lo = el("input", { type: "range", min: 0, max: 1000, step: 1, "aria-label": f.label,
    oninput: (e) => { const v = Math.min(rangeValue(+e.target.value), group[g.key]); a.value = v; set(f.key, v, 250); } });
  const hi = el("input", { type: "range", min: 0, max: 1000, step: 1, "aria-label": g.label,
    oninput: (e) => { const v = Math.max(rangeValue(+e.target.value), group[f.key]); b.value = v; set(g.key, v, 250); } });
  show();
  return el("div", { class: "field slider range" }, el("label", { htmlFor: id }, marks, `${f.label} range`, marks.reset),
    helpIcon(`From the smallest to the largest foci size. ${g.help}`),
    el("div", { class: "control" }, a, el("span", { class: "unit", textContent: "–" }), b, f.unit ? el("span", { class: "unit", textContent: f.unit }) : null),
    el("div", { class: "dual" }, el("div", { class: "track" }), fill, lo, hi));
}
// the Z spacing of the image: from the file, else as entered in the Image settings (0: not known)
function zSpacing(i = V.info) {
  return i?.z_spacing || (i?.slices > 1 && i?.unit === "µm" && S.settings.image?.z_spacing) || 0;
}
function fieldsOf(section, group, index) {
  const shown = section.fields.filter((f) => (!f.when || Object.entries(f.when).every(([k, values]) => values.includes(group[k])))
    && !(f.stack && V.info && V.info.slices === 1)  /* a choice for stacks only */
    && !(f.missing && !(V.info && V.info.slices > 1 && V.info.unit === "µm" && !V.info[f.missing]))  /* e.g. Z spacing: when the file has none */
    && (f.group !== "Deconvolution" || S.settings.foci_general?.deconvolve));  // e.g. the emission of a foci channel
  const upper = (f) => shown.find((g) => g.range_of === f.key);  // f is the lower end of a range that is shown
  const one = (f) => (upper(f) ? rangeControl(f, upper(f), group, section.key, index) : control(f, group, section.key, index));
  const basic = shown.filter((f) => !f.advanced && !f.range_of), adv = shown.filter((f) => f.advanced && !f.range_of);
  const open = store(`fa.adv.${section.key}`);
  // advanced settings of one topic (f.group, such as deconvolution) come last, under a subheading of their own
  const groups = [...new Set(adv.map((f) => f.group || ""))].sort((a, b) => (a ? 1 : 0) - (b ? 1 : 0));
  const advanced = groups.flatMap((g) => [g ? el("div", { class: "subhead" }, g,
    g === "Deconvolution" && section.key === "foci_general" && group.deconvolve ? el("span", { class: "estimate" },
      el("button", { class: "small-btn", textContent: "Deconvolve image", title: "Deconvolve the shown image and show it (View: Deconvolved)", onclick: deconvolveImage }),
      helpIcon(DECONVOLVE_HELP)) : null) : null,
    ...adv.filter((f) => (f.group || "") === g).map(one)]);
  return [...basic.map(one),
    adv.length ? el("details", { class: "advanced", open: !!open, ontoggle: (e) => store(`fa.adv.${section.key}`, e.target.open) },
      el("summary", { textContent: "Advanced" }),
      advanced) : null];
}
// The number of deconvolution iterations, estimated on some areas of the shown image (the image is not deconvolved)
let iterEstimate = null;
async function estimateIterations() {
  if (!V.id) { status("Open an image first: the estimate uses the image in the viewer", true); return; }
  status("Estimating the number of iterations, on a few areas spread over the image…", false, -1);
  try {
    const r = await (await api("/api/estimate/iterations", { path: V.id, t: V.t })).json();
    const per = r.channels.map((c) => `channel ${c.channel}: ${c.best === c.stopped_at ? `${c.best} or more` : c.best}`).join(", ");
    const notes = r.notes.length ? ` ${r.notes.join("; ")}.` : "";
    // best after 1 or 2 iterations in every channel: deconvolution hardly changes the image; say why, if we can
    const hardly = r.channels.every((c) => c.best <= 2);
    // channels that need clearly different numbers get their own (Iterations of the foci channel); else one for all
    const own = r.per_channel && !hardly;
    const text = hardly
      ? `Deconvolution hardly helps this image: best after ${Math.max(...r.channels.map((c) => c.best))} iteration${r.channels.some((c) => c.best > 1) ? "s" : ""} (${r.iterations}, the lowest, is set).${notes} `
        + (r.coarse ? `The ${r.coarse}: check the pixel size, or switch deconvolution off.` : "Switch it off, or check the microscope settings.")
      : own
        ? `Estimated: the channels need different numbers (${per}): ${r.channels.map((c) => `${c.iterations} for channel ${c.channel}`).join(", ")}, filled in per foci channel (Advanced).${notes}${r.coarse ? ` The ${r.coarse}: check the pixel size.` : ""} Use the same numbers for all images of an experiment.`
        : `Estimated: ${r.iterations} iterations (${per}).${notes}${r.coarse ? ` The ${r.coarse}: check the pixel size.` : ""} Use the same number for all images of an experiment.`;
    iterEstimate = { value: r.iterations, text };
    S.settings.foci_general.iterations = r.iterations;  // also for a channel without an estimate of its own
    for (const fc of S.settings.foci) {
      const c = r.channels.find((x) => x.channel === fc.channel);
      fc.iterations = own && c ? c.iterations : 0;
    }
    renderSettings(); settingsChanged(0, true);
    status(iterEstimate.text);
  } catch (e) { status(e.message, true); }
}
const DECONVOLVE_HELP = "Deconvolves the foci channels of the image in the viewer with the current settings (and the nuclei or cell channel, with Deconvolve before segmenting on), without "
  + "finding cells or foci, and shows the result (View: Deconvolved), to judge the deconvolution settings. With Visible "
  + "part only on, only that part. The deconvolution is kept, so Analysis preview with the same settings does not "
  + "deconvolve again. Nothing is written to the results folder.";
function deconvolveImage() {
  if (!V.id) { status("Open an image first", true); return; }
  V.wantView = "deconvolved";
  runPreview("deconvolve");
}
const ESTIMATE_HELP = "Estimate the foci size and threshold of this channel from the shown image (after Analysis preview), "
  + "as a starting point. It uses at least 10 nuclei or cells when the image has them: zoomed in, also those around the view. Threshold: the number "
  + "of foci is counted at many thresholds; where that number levels off (a plateau between the noise and the foci) the "
  + "threshold is taken there; without such a plateau, Otsu's method splits the peak heights into a low (noise) and a high "
  + "(foci) group. Size: the median width at half height of the foci above that threshold (at most 500, spread over the "
  + "cells); the filter then runs again at that size, until the size stays the same. Multi-scale: the filter runs over a wide range of sizes, the threshold is found in the same way, and the "
  + "size range spans the sizes of most foci above it (10th to 90th percentile, one filter step wider on both ends). "
  + "Check the result in the image, for example with Filtered (key R).";
const estimates = {};
// which nuclei or cells an estimate used (zoomed in more than those in view); few of them make it less certain
function estimatedIn(r) {
  if (!r.cells || (!r.zoomed && r.cells >= 10)) return "";
  const one = S.settings.image.cell_channel ? "cell" : "nucleus", many = S.settings.image.cell_channel ? "cells" : "nuclei";
  const n = `${r.cells} ${r.cells === 1 ? one : many}`;
  return r.part ? `, from ${n} in and around the view` : r.cells >= 10 ? `, from all ${n} of the image`
    : `, from the only ${n} of this image: less certain than with 10 or more`;
}
async function estimateFoci(i) {
  if (!V.id || !V.preview) { status(`Press ${$("segment-label").textContent} (S) or Analysis preview (A) first: the estimate uses the cells found`, true); return; }
  const said = `Estimating the foci size and threshold of foci channel ${i + 1}…`;
  status(said, false, -1);
  // after Segment nuclei the channel is deconvolved first, when the foci are detected in the deconvolved image
  let decon = false, done = false;
  const watch = setInterval(async () => {
    try {
      const a = await (await api("/api/activity")).json();
      if (done || previewBusy) return;
      if (a.busy && (a.stage === "deconvolve" || a.stage === "segment")) {
        decon = true;
        status(`${a.text}${a.detail ? ` · ${a.detail}` : "…"}${a.seconds >= 2 ? ` · ${Math.round(a.seconds)} s` : ""}`, false, a.part !== undefined ? a.part : -1, true);
      } else if (decon) { decon = false; status(said, false, -1); }
    } catch { /* the answer of the estimate itself reports problems */ }
  }, 300);
  try {
    const r = await (await api("/api/estimate", { path: V.id, t: V.t, index: i })).json();
    const g = S.settings.foci[i];
    g.size = r.size;
    if (r.size_max !== undefined) g.size_max = r.size_max;
    if (g.threshold_scope === "fixed value") g.fixed_threshold = Math.round(r.threshold * r.noise * 100) / 100; else g.sensitivity = r.threshold;
    // the note under the channel stays while these values are kept (the status bar is taken by the analysis)
    estimates[i] = { size: g.size, size_max: g.size_max, sensitivity: g.sensitivity, fixed: g.fixed_threshold,
      text: `Estimated: ${r.size_max !== undefined ? `${r.size}–${r.size_max}` : r.size} µm, threshold ${r.threshold} × noise (${r.how === "plateau" ? "where the number of foci levels off" : "Otsu: no plateau in the number of foci"}), about ${r.foci} foci${r.measured ? ` (size measured on ${r.measured})` : r.measured === 0 ? " (too few to measure the size: kept)" : ""}${estimatedIn(r)}. A starting point: check it in the image.` };
    renderSettings(); settingsChanged(0, true);
    status(estimates[i].text);
  } catch (e) { if (e.message === "stopped") status("Stopped"); else status(e.message, true); }
  finally { done = true; clearInterval(watch); }
}
// The Z and T sliders: the thumb is as wide as one slice or frame of the bar (at least 14 px), as in napari.
function sizeThumbs() {
  for (const id of ["z", "t"]) {
    const r = $(id), n = +r.max + 1;
    if (r.clientWidth) r.style.setProperty("--thumb", `${Math.max(14, r.clientWidth / n)}px`);
  }
}
new ResizeObserver(sizeThumbs).observe($("dims"));
function renderSettings() {
  const box = $("settings"); box.replaceChildren(); segmentLabel();
  for (const sec of S.schema) {
    const div = el("div", { class: "section" });
    if (!sec.repeat) { div.append(el("h3", { textContent: sec.title }), ...fieldsOf(sec, S.settings[sec.key], 0).filter(Boolean)); box.append(div); continue; }
    const list = S.settings[sec.key];
    div.append(el("h3", {}, `${sec.title}s`, el("button", { textContent: "Add", title: "Add a foci channel", onclick: () => {
      const g = Object.fromEntries(sec.fields.map((f) => [f.key, f.default]));
      if ("channel" in g) g.channel = Math.max(...list.map((x) => x.channel)) + 1;
      list.push(g); renderSettings(); settingsChanged(); } })));
    list.forEach((g, i) => div.append(el("div", sec.key === "foci" ? { class: "group tinted", "data-foci": i, style: `--g:${hex(fociColor(g.channel))}` } : { class: "group" },
      el("div", { class: "group-head" }, `${sec.title} ${i + 1}`,
        sec.key === "foci" && (g.method === "watershed" || g.method === "multi-scale") ? el("span", { class: "estimate" }, el("button", { class: "small-btn", textContent: "Estimate", onclick: () => estimateFoci(i) }), helpIcon(ESTIMATE_HELP)) : null,
        list.length > 1 ? el("button", { class: "link", textContent: "Remove", onclick: () => { list.splice(i, 1); renderSettings(); settingsChanged(); } }) : null),
      ...fieldsOf(sec, g, i).filter(Boolean),
      sec.key === "foci" && estimates[i] && estimates[i].size === g.size && estimates[i].size_max === g.size_max && estimates[i].sensitivity === g.sensitivity && estimates[i].fixed === g.fixed_threshold
        ? el("div", { class: "sub", textContent: estimates[i].text }) : null)));
    box.append(div);
  }
  renderOverlays(); checkSettings();
}

// ---------------------------------------------------------------- viewer
const viewer = new Viewer($("canvas"), $("markers"), (url) => api(url));
const V = { colorBy: "", id: "", info: null, mode: "mip", z: 0, t: 0, ch: [], preview: null, cand: [], load: 0, slots: {}, fociOn: {}, lastDim: "",
  polys: {}, polysPrev: {}, sel: 0, selPt: null, multi: new Map(), vr: [0, 1] };
const rgba = (c, a) => `rgba(${c.map((v) => Math.round(v * 255)).join(",")},${a})`;
// the view of the projection the foci are detected on, when it is not the max projection ("mip")
const DET = { "extended depth of focus": "edf", "sum projection": "sum" };
const sumView = () => DET[S.settings.foci_general?.dimension] === "sum";  // offered only when the foci are detected on it
const NUCLEI = [0, 0.5, 1], CELLS = [1, 0.5, 0], OTHER = [[0, 1, 0], [1, 0, 1], [1, 1, 0], [0, 1, 1], [1, 1, 1]];
// the foci of a channel are drawn in a lighter tint of the color of that channel, with a dark edge
const fociColor = (channel) => tint(V.ch[channel - 1] ? V.ch[channel - 1].color : channelColor(channel - 1));
const hex = (c) => `#${c.map((v) => Math.round(v * 255).toString(16).padStart(2, "0")).join("")}`;
const unhex = (h) => [1, 3, 5].map((i) => parseInt(h.slice(i, i + 2), 16) / 255);

function channelColor(c) {
  const saved = (store("fa.colors") || {})[c];
  if (saved) return unhex(saved);
  const given = colorMode() === "image" && V.info && V.info.colors ? V.info.colors[c] : null;
  if (given) return unhex(given);  /* the color the file gives the channel (gray counts as none) */
  if (c + 1 === S.settings.image.nuclei_channel) return NUCLEI;
  if (c + 1 === S.settings.image.cell_channel) return CELLS;
  // the others by channel number, so changing the foci channels never changes a color
  const special = [S.settings.image.nuclei_channel - 1, S.settings.image.cell_channel - 1];
  return OTHER[[...Array(c).keys()].filter((x) => !special.includes(x)).length % OTHER.length];
}
const colorMode = () => store("fa.colorMode") || "image";  /* "image": the colors of the file, "fa": Foci Analyzer's */
// a focus lies on the brightest signal of its own channel, shown in the full channel color: a lighter tint of
// that color stands out from it and from the dark background (the same tint as export.foci_color)
const FOCI_TINT = 0.5;
const tint = (col) => col.map((v) => v + (1 - v) * FOCI_TINT);
function renderColorMode() {
  const has = !!(V.info && V.info.colors);
  $("color-mode").value = colorMode();
  $("color-mode").options[0].disabled = !has;
  $("color-mode").title = has ? "" : "This image file has no channel colors: Foci Analyzer colors are used";
}
$("color-mode").onchange = (e) => {
  store("fa.colorMode", e.target.value); store("fa.colors", {});  /* colors picked by hand start over */
  updateChannelColors(); renderOverlays(); previewInfo();
};
function updateChannelColors() {
  V.ch.forEach((ch, c) => { ch.color = channelColor(c); }); renderChannels(); syncLayers(); paintFociBars();
}
function paintFociBars() {  /* the bar of each foci channel in the settings panel shows the color of its channel */
  document.querySelectorAll(".group.tinted[data-foci]").forEach((g) => {
    const f = S.settings.foci[+g.dataset.foci]; if (f) g.style.setProperty("--g", hex(fociColor(f.channel)));
  });
}

async function openImage(id, analyze = false) {
  const load = ++V.load;
  $("image-select").value = id; tintSelect();
  if (!id) { closeImage(); return; }
  const wrap = $("canvas-wrap");
  try {
    status("Reading the image…", false, -1);
    if (V.id && V.id !== id) wrap.classList.add("reading");  // the image shown before is grayed out until the new one is there
    const info = await (await api(`/api/image/info?path=${encodeURIComponent(id)}`)).json();
    if (load !== V.load) return;
    wrap.classList.remove("reading");
    play(false); leaveImage(); V.filtered = "";
    for (const b of $("filter-mode").children) b.classList.toggle("on", b.dataset.f === "raw");
    const shape = formShape(V.info);
    Object.assign(V, { id, info, z: Math.floor(info.slices / 2), t: 0, other: null, preview: null, cand: [], slots: {}, lastDim: "", lastOn: "", wantView: null, polys: {}, polysPrev: {}, sel: 0, selPt: null });
    V.multi.clear(); noTracks();
    const top = info.dtype === "uint8" ? 255 : 65535;
    V.ch = info.ranges.map(([lo, hi], c) => ({ on: true, lo, hi, auto: [lo, hi], top: Math.min(top, Math.max(hi * 3, lo + 10)), color: channelColor(c) }));
    const kept = store("fa.display");  // the contrast and on/off of the image shown before
    if (kept && kept.n === info.channels && kept.dtype === info.dtype && kept.scale === info.scale) {
      kept.ch.forEach((k, c) => { Object.assign(V.ch[c], { on: k.on, lo: k.lo, hi: k.hi }); V.ch[c].top = Math.min(top, Math.max(V.ch[c].top, k.hi + 1)); });
    }
    V.mode = info.slices === 1 ? "mip" : "slice";  // a stack opens on its middle slice: the projection is a click (P) away
    $("z").max = info.slices - 1; $("z").value = V.z; $("t").max = info.frames - 1; $("t").value = 0; sizeThumbs();
    $("viewer-empty").hidden = true; showCell(null);
    // offered when the visible part can be smaller than the image (it is at least 1024 × 1024 pixels); on by
    // default for a large image or stack, or as chosen last
    const offered = info.width > PART_OFFER || info.height > PART_OFFER;
    $("part-wrap").hidden = !offered;
    $("analyze-label").textContent = info.frames > 1 ? "Analysis preview" : "Analysis preview";
    $("run-one").textContent = info.frames > 1 ? "This time-lapse only" : "This image only";
    syncRunCond();
    $("part").checked = offered && info.width * info.height * info.slices >= LARGE;
    viewer.setImage(info.width, info.height); viewer.pixelSize = info.pixel_size; viewer.unit = info.unit;
    renderCellColor(); renderColorMode(); renderChannels(); syncMode(); syncLayers(); viewer.fit(); status("");
    if (formShape(info) !== shape) renderSettings();
    previewInfo();
    if (analyze) runPreview();  // otherwise the user first checks the settings and presses Analysis preview,
    else await loadKnown(load);  // unless it was analyzed before (here, or by Analyze all images) with these settings
  } catch (e) { if (load === V.load) wrap.classList.remove("reading"); status(e.message, true); }
}
// what of the image decides which settings are shown: those for stacks only, and the Z spacing when the file has none
function formShape(i) { return i ? `${i.slices > 1} ${i.slices > 1 && i.unit === "µm" && !i.z_spacing}` : ""; }
function closeImage() {
  V.load++; $("canvas-wrap").classList.remove("reading"); Object.assign(V, { id: "", info: null, preview: null, cand: [], ch: [], slots: {}, polys: {}, polysPrev: {}, sel: 0, selPt: null });
  viewer.setImage(0, 0); $("viewer-empty").hidden = false; $("image-select").value = ""; tintSelect(); noTracks();
  renderCellColor(); renderColorMode(); renderChannels(); syncMode(); syncLayers(); previewInfo(); showCell(null);
}
// The tiles shown before in this place stay until the new ones are there, so nothing flickers.
function slotOf(name, key) {
  const s = V.slots[name] || (V.slots[name] = {});
  if (s.key !== key) { s.prev = s.key; s.key = key; }
  return s.prev;
}
function saveDisplay() {
  if (V.info) store("fa.display", { n: V.info.channels, dtype: V.info.dtype, scale: V.info.scale, ch: V.ch.map((c) => ({ on: c.on, lo: c.lo, hi: c.hi })) });
}
// How an image was looked at, for when the user comes back to it: the view, the slice, raw or deconvolved.
const seen = {};
function leaveImage() {
  if (V.id && V.preview) seen[V.id] = { t: V.t, mode: V.mode, z: V.z, filtered: V.filtered, lastDim: V.lastDim, lastOn: V.lastOn };
}
// the foci of a result, then the result in the viewer; false when the user went to another image or frame meanwhile
async function showResult(r, id, t, shown) {
  const cand = await Promise.all(r.channels.map(async (ch) =>
    new Float32Array(await (await api(`/api/candidates?path=${encodeURIComponent(id)}&t=${t}&ch=${ch.channel}`)).arrayBuffer())));
  if (id !== V.id || t !== V.t || V.preview !== shown) return false;
  V.preview = r; V.cand = cand;
  return true;
}
// What was found in this image (and frame) before: in the viewer, in this session; else by Analyze all images, with
// the current settings. Found in the viewer with other settings than now: shown as it was, and Image info says so.
// Opening an image never starts an analysis; going to another time frame does, with Live on (setT).
async function loadKnown(load = null) {  // load: an image was opened; null: another time frame
  const id = V.id, t = V.t, opened = V.load, here = () => id === V.id && t === V.t && opened === V.load && !V.preview;
  let r = null;
  try { r = await (await api("/api/preview", { path: id, t, settings: S.settings, remembered: true })).json(); } catch { /* nothing to show */ }
  if (!here()) return true;
  if (ofShown(previewNow)) return true;  // Analysis preview was pressed meanwhile: its result comes
  const old = r && r.remembered && !r.stored && !(r.deconvolve_only && !deconAsked()) ? r : null;
  if (!old || !old.current) {
    if (await loadStored()) return true;
    if (!old || !here()) return false;
    if (load === null && $("live").checked) { runPreview(old.deconvolve_only ? "deconvolve" : old.segment_only, old.part); return true; }
  }
  old.outdated = !old.current;
  if (!await showResult(old, id, t, null)) return true;
  const s = seenBefore(id, t);
  followDetection(old);
  viewBefore(s);
  if (V.filtered) renderChannels(); renderCellColor(); syncMode(); syncLayers(); previewInfo();
  status(old.current ? `As ${old.deconvolve_only ? "deconvolved" : old.segment_only ? "segmented" : "analyzed"} before (same settings)${old.deconvolve_only ? "" : ` · ${old.cells} ${old.cells === 1 ? "cell" : "cells"}`}`
    : "Found before with other settings · press Analysis preview (A) to see the effect of the current ones");
  return true;
}
// how this image was looked at before: its view and slice at once, raw or deconvolved (viewBefore) when the result is there
function seenBefore(id, t) {
  const s = seen[id] && seen[id].t === t ? seen[id] : null;
  if (s) { V.lastDim = s.lastDim; V.lastOn = s.lastOn; V.mode = s.mode; V.z = s.z; $("z").value = s.z; }
  return s;
}
function viewBefore(s) {
  if (s && (s.filtered === "" || canShow(s.filtered)) && s.filtered !== V.filtered) setFiltered(s.filtered);
}
// the result of the last batch run for this image and frame, when it used the current settings
async function loadStored(replace = false) {  // replace: also when an analysis is shown
  const id = V.id, t = V.t, shown = V.preview;
  if (!id) return;
  try {
    const r = await (await api("/api/preview", { path: id, t, settings: S.settings, stored: true })).json();
    if (!r.stored && id === V.id && t === V.t && !V.preview) { V.other = r.other_settings || null; previewInfo(); }
    if (!r.stored || id !== V.id || t !== V.t || V.preview !== (replace ? shown : null)) return false;
    const cand = await Promise.all(r.channels.map(async (ch) =>
      new Float32Array(await (await api(`/api/candidates?path=${encodeURIComponent(id)}&t=${t}&ch=${ch.channel}`)).arrayBuffer())));
    if (id !== V.id || t !== V.t || V.preview !== (replace ? shown : null)) return false;
    const s = shown ? null : seenBefore(id, t);
    V.preview = r; V.cand = cand;
    // the results folder does not hold the deconvolved images: that view stays when they are still in memory
    if (V.filtered && !canShow(V.filtered)) setFiltered("");
    V.lastOn = canShow("deconvolved") ? "deconvolved" : "raw";
    viewBefore(s);
    if (V.filtered) renderChannels(); renderCellColor(); syncMode(); syncLayers(); previewInfo();
    status(`From the analysis on the Results page (same settings) · ${r.cells} cells`);
    if (V.follow && hasTracks()) {  // the cell of the track that was selected in the frame before
      const i = r.table.track.indexOf(V.follow), k = r.binning / r.pixel_size;
      if (i >= 0) selectCell(r.table.cell[i], [r.table.x[i] * k + r.border + r.offset[0], r.table.y[i] * k + r.border + r.offset[1]]);
    }
    return true;
  } catch { return false; /* nothing stored: the image waits for Analysis preview */ }
}
function syncLayers() {
  saveDisplay();
  if (!V.info) { viewer.layers = []; viewer.markers = []; viewer.prefetch = null; viewer.requestDraw(); return; }
  const z = shownZ();
  viewer.markers = [];
  const layers = layersFor(z, false);
  // when the viewer has loaded what is on screen: the slices next to this one, nearest first, so that going a
  // slice up or down shows it at once
  viewer.prefetch = V.mode === "slice" && V.info.slices > 1
    ? () => [1, -1, 2, -2, 3, -3].map((d) => V.z + d).filter((q) => q >= 0 && q < V.info.slices).map((q) => layersFor(q, true))
    : null;
  viewer.box = V.preview && V.preview.part ? V.preview.part : null;
  viewer.layers = layers; viewer.zslice = V.mode === "slice" ? V.z : null;
  syncShapes();
}
// The layers of plane z; ahead: of a plane loaded in advance (no stand-ins, no markers)
function layersFor(z, ahead) {
  const slot = ahead ? () => null : slotOf, base = `path=${encodeURIComponent(V.id)}&t=${V.t}&z=${z}`;
  const region = (extra) => (level, x, y, w, h) => `${extra}&${base}&level=${level}&x=${x}&y=${y}&w=${w}&h=${h}`;
  const layers = V.ch.map((ch, c) => {
    const d = shownDisplay(ch, c);
    if (d !== ch) {
      const fit = V.filtered === "deconvolved" && decClip() ? "&fit=clip" : "";
      const key = `${V.filtered}|${V.preview.key}|${c}|${z}${fit}`;
      return { type: "image", key, prevKey: slot(`i${c}`, key), url: region(`/api/overlay?kind=${V.filtered}&ch=${c + 1}${fit}`), lo: d.lo, hi: d.hi, color: ch.color, on: ch.on };
    }
    const key = `i|${V.id}|${V.t}|${c}|${z}`;
    return { type: "image", key, prevKey: slot(`i${c}`, key), url: region(`/api/image/region?c=${c}`), lo: ch.lo, hi: ch.hi, color: ch.color, on: ch.on };
  });
  if (V.preview) {
    // the cells: by the key of the segmentation, so they are not loaded again (and do not blink) when only foci change
    const k = V.preview.key, ks = V.preview.seg_key || k, by = $("cell-color").value, smooth = $("smooth").checked; let key;
    if (by === "label") {  // every cell its own color: where one cell ends and the next begins; tracked: per track
      const tracked = hasTracks();
      key = `${tracked ? "t" : "l"}|cells|${z}|${tracked ? k : ks}`;
      layers.push({ type: "value", key, prevKey: slot("value", key), url: region(`/api/overlay?kind=cells${tracked ? "&by=track" : ""}`), alpha: cellAlpha(), cat: true, on: true });
    } else if (by) {  // under the outlines: every cell filled with the color of one of its numbers
      const span = valueSpan(by), lohi = span ? `&lo=${span[0]}&hi=${span[1]}` : "";
      key = `v|${by}|${z}|${k}${lohi}`;
      layers.push({ type: "value", key, prevKey: slot("value", key), url: region(`/api/overlay?kind=value&col=${encodeURIComponent(by)}${lohi}`), alpha: cellAlpha(), range: V.vr, on: true });
    }
    key = `l|cells|${z}|${ks}`;
    layers.push({ type: "labels", key, prevKey: slot("cells", key), url: region("/api/overlay?kind=cells"),
      color: [1, 1, 1, 0.85], fill: 0, on: $("show-cells").checked && !(smooth && polysThere("cells", "&spline=1", z)) });
    if (!V.preview.deconvolve_only) V.preview.channels.forEach((ch, i) => {  // only deconvolved: no foci yet
      const col = fociColor(ch.channel), shown = V.fociOn[ch.channel] !== false;
      const on = $("show-foci").checked && shown && !(smooth && polysThere("foci", `&ch=${ch.channel}`, z));
      key = `l|foci${ch.channel}|${z}|${k}`;
      const url = region(`/api/overlay?kind=foci&ch=${ch.channel}`);
      layers.push({ type: "labels", key, prevKey: slot(`foci${ch.channel}`, key), url, color: [0, 0, 0, 0.75], width: 2.6, fill: 0, on });  // the dark edge,
      layers.push({ type: "labels", key, prevKey: slot(`foci${ch.channel}`, key), url, color: [...col, 1], fill: 0.35, on });  // the outline in the channel color
      if (!ahead) viewer.markers.push({ pts: V.cand[i], color: hex(col), threshold: ch.live ?? ch.threshold, on: $("show-markers").checked && shown,
        size: (S.settings.foci.find((f) => f.channel === ch.channel)?.size || 0) / (V.info.pixel_size || 1) });
    });
    if ((V.preview.coloc || []).length) {  // the colocalization map, on top
      const on = colocOutlines();
      const line = on && !(smooth && polysThere("coloc", "", z));
      key = `l|coloc|${z}|${k}`;
      const prev = slot("coloc", key), url = region("/api/overlay?kind=coloc");
      layers.push({ type: "labels", key, prevKey: prev, url, color: [0, 0, 0, 1], width: 2.6, on: line });  // the black edge,
      layers.push({ type: "labels", key, prevKey: slot("coloc", key), url, color: [1, 1, 1, 1], width: 1, on: line });  // the white line on it
      // where foci of two channels lie on top of each other: a soft fill in the mix of their colors (green and red
      // give yellow, as in a merged image), only when zoomed in: at a distance it would hide the foci
      const chs = V.preview.channels.map((c) => c.channel);
      chs.forEach((a, i) => chs.slice(i + 1).forEach((b) => {
        const mix = tint([0, 1, 2].map((j) => Math.min(1, V.ch[a - 1].color[j] + V.ch[b - 1].color[j])));
        const pk = `l|overlap${a}-${b}|${z}|${k}`;
        layers.push({ type: "labels", key: pk, prevKey: slot(`overlap${a}-${b}`, pk), url: region(`/api/overlay?kind=overlap&pair=${a},${b}`),
          color: [...mix, 1], fill: 0.55, even: true, minZoom: 1.5, on: on && V.fociOn[a] !== false && V.fociOn[b] !== false });
      }));
    }
  }
  return layers;
}
// the cells of the whole frame shown around an analyzed part are numbered from here (server.App.AROUND)
const AROUND = 1e6;
// the outlines of colocalizing foci: with the foci outlines only, and when colocalizing means overlapping
function colocOutlines() { return $("show-coloc").checked && $("show-foci").checked && V.preview?.coloc_method === "overlap"; }
// outlines as polygons, asked once per plane; until they are there the previous ones stay
function polysKey(kind, extra, z) {
  // the outlines of the cells follow the segmentation only; the rest (foci, reach) every analysis
  const pk = kind === "cells" && V.preview.seg_key ? V.preview.seg_key : V.preview.key;
  return [`${kind + extra}|${z}|${pk}|${V.id}|${V.t}`, `${pk}|${V.id}|${V.t}`];
}
// Smooth outlines that can be drawn in plane z (else the outlines along the pixels stand in: a new frame, slice or
// projection shows its outlines at once, the smooth ones follow). Never those of another plane: in a stack those
// are other foci.
function polysThere(kind, extra, z) {
  if (!V.preview) return false;
  return !!V.polys[polysKey(kind, extra, z)[0]];
}
// stand: until they are there, those of another plane of the same analysis (for what has no outline along the
// pixels to stand in: the selected and removed cells, the numbers, the distance outside cells)
function polys(kind, extra = "", stand = false) {
  const z = shownZ(), name = kind + extra, [k, same] = polysKey(kind, extra, z);
  const have = V.polys[k];
  if (have === undefined) {
    V.polys[k] = null;
    const id = V.id;
    api(`/api/contours?kind=${kind}${extra}&path=${encodeURIComponent(V.id)}&t=${V.t}&z=${z}`).then((r) => r.arrayBuffer())
      .then((b) => { if (id === V.id) { V.polys[k] = parsePolys(b); if ($("smooth").checked) syncLayers(); else syncShapes(); } })
      .catch((e) => {  // too many objects in this plane: the outlines along the pixels stay (smooth stays on for other planes)
        V.polys[k] = false;
        if (kind !== "cells" && $("smooth").checked) { status(`${e.message} in this plane: outlines along the pixels`, true); syncLayers(); }
      });
  }
  const prev = V.polysPrev[name];
  if (have) V.polysPrev[name] = { same, polys: have };
  return have || (stand && prev && prev.same === same ? prev.polys : null);
}
function syncShapes() {
  const p = V.preview;
  if (!p || !V.info) { viewer.shapes = []; viewer.numbers = null; viewer.requestDraw(); return; }
  const smooth = $("smooth").checked, cellsOn = $("show-cells").checked, removed = new Set(p.removed || []);
  // smooth: the nuclei or cells as splines (their steps rounded off), the foci along their pixels, smoothed
  const extra = smooth ? "&spline=1" : "", cells = polys("cells", extra, true), sh = [];
  if (p.outside !== 0 && cellsOn) sh.push({ polys: polys("reach", extra, true), stroke: "rgba(215,215,215,.8)", width: 1, dash: [4, 3], on: true });
  if (smooth) {
    sh.push({ polys: polys("cells", extra), stroke: "rgba(255,255,255,.85)", width: 1.3, on: cellsOn });
    if (!p.deconvolve_only) p.channels.forEach((ch) => {  // only deconvolved: no foci yet
      const col = fociColor(ch.channel);
      sh.push({ polys: polys("foci", `&ch=${ch.channel}`), stroke: hex(col), width: 1.2, halo: 1.4, fill: rgba(col, 0.35),
        on: $("show-foci").checked && V.fociOn[ch.channel] !== false });
    });
    if ((p.coloc || []).length) sh.push({ polys: polys("coloc"), stroke: "#fff", width: 1, halo: 1.6, on: colocOutlines() });
  }
  if (removed.size) sh.push({ polys: cells, only: removed, stroke: "#ff3b3b", width: 2, halo: 1, on: true });
  if (V.sel) sh.push({ polys: cells, only: new Set([V.sel]), stroke: "#ffd400", width: 2.6, halo: 1.6, on: true });
  if (V.multi.size) sh.push({ polys: cells, only: new Set(V.multi.keys()), stroke: "#ffd400", width: 2.6, halo: 1.6, on: true });
  viewer.shapes = sh; viewer.colocRings = $("show-coloc").checked;
  // in a tracked time-lapse the number of a cell is its track, so it stays the same from frame to frame
  const tr = hasTracks() ? new Map(p.table.cell.map((c, i) => [c, p.table.track[i]])) : null;
  viewer.numbers = { on: $("show-numbers").checked, polys: cells, removed,
    text: (id) => (id >= AROUND ? "" : tr ? (tr.get(id) ? String(tr.get(id)) : "") : String(id)) };
  syncTracks();
  viewer.requestDraw();
}
viewer.onview = () => {
  const i = V.info; if (!i) return;
  const z = viewer.zoom() * 100, zt = `${z < 9.95 ? z.toFixed(1) : Math.round(z)}%`;
  if ($("zoom").textContent !== zt) { $("zoom").textContent = zt; $("zoom-wrap").hidden = false; }
  const cal = i.pixel_size ? ` · ${fmt(i.pixel_size)} ${i.unit}/px` : " · not calibrated";
  $("canvas").title = ""; $("image-select").title = `${i.width} × ${i.height} px · ${i.channels} channels · ${i.slices} slices${cal} · zoom ${zt}`;
};

// For a large image the preview can be limited to what is visible (the part is fixed when the analysis starts).
const LARGE = 6e6;  // pixels (× slices): from here on "Visible part only" is on by default
const PART_MIN = 512;  // pixels: the visible part is made at least this wide and high (enough for the noise)
const PART_OFFER = 1024;  // pixels: Visible part only is offered for images wider or higher than this
function visiblePart() {
  if (!V.info || $("part-wrap").hidden || !$("part").checked) return null;
  const { s, tx, ty } = viewer.view, [w, h] = viewer.size();
  let x0 = -tx / s, y0 = -ty / s, x1 = (w - tx) / s, y1 = (h - ty) / s;
  const grow = (a, b) => { const d = Math.max(0, PART_MIN - (b - a)) / 2; return [a - d, b + d]; };  // zoomed in far: still enough image for the noise
  [x0, x1] = grow(x0, x1); [y0, y1] = grow(y0, y1);
  return [Math.floor(x0), Math.floor(y0), Math.ceil(x1), Math.ceil(y1)];
}

// ---- preview: the analysis of the shown image with the current settings
let previewBusy = false, previewNow = null, previewAgain = null;  // the analysis that runs and the one after it: { id, t, segment, part }
const ofShown = (job) => !!job && job.id === V.id && job.t === V.t;
function segmentLabel() {  // the button names what is segmented
  if (S.settings && S.settings.image) $("segment-label").textContent = S.settings.image.cell_channel ? "Segment cells" : "Segment nuclei";
}
// what was asked last for the shown image, to repeat (Live): all (false), the cells only (true), or "deconvolve".
// What is still running counts too: else a repeat of the nuclei only would take the place of the foci it finds.
function lastKind() {
  for (const job of [previewAgain, previewNow]) if (ofShown(job) && !(job.segment === "deconvolve" && V.preview)) return job.segment;
  return V.preview?.deconvolve_only ? "deconvolve" : !!V.preview?.segment_only;
}
// segment: false analyzes, true finds the cells only, "deconvolve" only deconvolves the foci channels (to look at)
// part: the part of the image (x0, y0, x1, y1; null: all of it), default the visible part with Visible part only on
async function runPreview(segment = false, part = undefined) {
  if (!V.id) { status("Choose an image first", true); return; }
  checkSettings();
  const button = segment === true ? $("segment-now") : segment === "deconvolve" ? null : $("analyze-now");
  if (button && button.disabled) { status(button.title, true); return; }  // settings that cannot work
  if (previewBusy) { previewAgain = { id: V.id, t: V.t, segment, part }; return; }
  const decon = segment === "deconvolve";
  previewBusy = true; previewNow = { id: V.id, t: V.t, segment, part };
  status(decon ? "Deconvolving the shown image…" : segment ? "Segmenting the shown image…" : "Analyzing the shown image…", false, -1, true);
  const id = V.id, t = V.t, start = performance.now();
  let best = 0;  // stages of several channels run side by side: the bar only moves forward
  // what the server is doing, asked a few times per second while it works
  const watch = setInterval(async () => {
    try {
      const a = await (await api("/api/activity")).json();
      if (!previewBusy || !a.busy) return;
      const secs = a.seconds >= 2 ? ` · ${Math.round(a.seconds)} s` : "";
      // within a step: how far the network or the deconvolution is, when it says (iterations, slices)
      if (a.steps) best = Math.max(best, (a.step - (a.part !== undefined ? 1 - a.part : 0.5)) / a.steps);
      status(`${a.text}${a.detail ? ` · ${a.detail}` : "…"}${secs}`, false, a.steps || best ? best : -1, true);  // once it shows how far, it never falls back
    } catch { /* the answer of the analysis itself reports problems */ }
  }, 300);
  try {
    const r = await (await api("/api/preview", { path: id, t, settings: S.settings, box: part === undefined ? visiblePart() : part, segment: segment === true, deconvolve: decon })).json();
    const cand = await Promise.all(r.channels.map(async (ch) =>
      new Float32Array(await (await api(`/api/candidates?path=${encodeURIComponent(id)}&t=${t}&ch=${ch.channel}`)).arrayBuffer())));
    viewed[id] = JSON.stringify(S.settings);
    if (id === V.id && t === V.t) {
      V.preview = r; V.cand = cand;
      // foci found on a projection: show that projection (once, so a later choice of the user stays)
      if (V.info.slices > 1 && r.dimension !== "3D" && r.dimension !== V.lastDim) V.mode = DET[r.dimension] || "mip";
      V.lastDim = r.dimension;
      followDetection(r);
      if (V.wantView) { const w = V.wantView; V.wantView = null; if (canShow(w)) setFiltered(w); }
      if (V.filtered) renderChannels(); renderCellColor(); syncMode(); syncLayers(); previewInfo(); selectCell(V.sel, V.selPt);
      const secs = (performance.now() - start) / 1000, why = r.segment_only ? "" : noDecon(r), took = secs < 10 ? secs.toFixed(1) : Math.round(secs);
      if (decon) status(why ? `Not deconvolved · ${why}` : `Ready · deconvolved in ${took} s${r.deconvolve_only ? " (Analysis preview finds the cells and foci)" : ""}`, !!why);
      else status(`Ready · ${r.cells} ${r.cells === 1 ? "cell" : "cells"}${r.channels.map((c) => `, ${c.foci} foci in channel ${c.channel}`).join("")}`
        + ` · ${r.segment_only ? "segmented" : "analyzed"} in ${took} s` + (why ? ` · ${why}` : ""), !!why);
    } else status("");
  } catch (e) {
    if (e.message === "stopped") { previewAgain = null; status("Stopped"); } else status(e.message, true);
  }
  clearInterval(watch);
  previewBusy = false; previewNow = null;
  refreshAnalyzed();
  const again = previewAgain; previewAgain = null;
  if (ofShown(again)) runPreview(again.segment, again.part);  // not when another image was opened meanwhile
}
// Tiles that take long to make (the extended depth of focus of a large stack): the status bar says what is being made,
// and afterwards what it said before.
let tilesWait = 0, tilesSaid = "", saidBefore = "";
setInterval(async () => {
  if (previewBusy) { tilesWait = 0; tilesSaid = ""; return; }
  if (!viewer.busy) {
    if (tilesSaid && $("status").textContent === tilesSaid) status(saidBefore);
    tilesWait = 0; tilesSaid = ""; return;
  }
  if (++tilesWait < 2) return;
  try {
    const a = await (await api("/api/activity")).json();
    if (!a.busy || a.stage !== "view" || previewBusy || !viewer.busy) return;
    const now = $("status").textContent;
    if (now !== tilesSaid) saidBefore = now;
    tilesSaid = `${a.text}${a.detail ? ` · ${a.detail}` : "…"}`;
    status(tilesSaid, false, a.part ?? -1);
  } catch { /* the tiles themselves report problems */ }
}, 250);
function liveCount(pts, thr, removed) {  // foci above the threshold, not in a removed cell
  let n = countAbove(pts, thr);
  if (removed.size) for (let i = n - 1; i >= 0; i--) if (removed.has(pts[i * 6 + 4])) n--;
  return n;
}
function countAbove(pts, thr) {  // heights are sorted from high to low
  let lo = 0, hi = pts.length / 6;
  while (lo < hi) { const m = (lo + hi) >> 1; if (pts[m * 6 + 3] >= thr) lo = m + 1; else hi = m; }
  return lo;
}
// the size and pixel size of the shown image, as the file gives them (before XY binning)
function imageFacts() {
  const i = V.info; if (!i) return null;
  const n = (v) => v >= 10 ? fmt(v) : v.toPrecision(3);
  const size = `${i.width} × ${i.height} px` + (i.slices > 1 ? ` · ${i.slices} slices` : "") + ` · ${i.channels} ${i.channels === 1 ? "channel" : "channels"}`
    + (i.frames > 1 ? ` · ${i.frames} time points` : "");
  const px = !i.pixel_size || i.unit !== "µm" ? "not in the file" : `${n(i.pixel_size)} × ${n(i.pixel_size)} µm`
    + (i.slices > 1 ? (i.z_spacing ? ` · Z ${n(i.z_spacing)} µm` : zSpacing(i) ? ` · Z ${n(zSpacing(i))} µm (Image settings)` : " · Z not in the file") : "");
  const binned = S.settings.image.xy_binning > 1 && i.pixel_size ? ` (analyzed binned ${S.settings.image.xy_binning} × ${S.settings.image.xy_binning}: ${n(i.pixel_size * S.settings.image.xy_binning)} µm)` : "";
  return el("table", { class: "kv facts" },
    el("tr", {}, el("td", { textContent: "Size" }), el("td", { textContent: size })),
    el("tr", {}, el("td", { textContent: "Pixel size" }), el("td", { textContent: px + binned })));
}
function previewInfo() {
  const p = V.preview, box = $("preview-info"), facts = imageFacts();
  if (!p) {
    // analyzed with other settings than the current ones: Set all back shows that analysis (as the line above the settings)
    const other = V.id && V.other;
    box.replaceChildren(...[facts, !V.id ? null : other
      ? el("div", { title: other.length ? `Changed since that analysis: ${other.join("; ")}` : "" }, "The analysis on the Results page has this image, with other settings than now (the orange dots on the left). ",
        el("button", { class: "small-btn", textContent: "Set all back", title: "Use the settings of that analysis again; Undo above the settings brings yours back", onclick: setAllBack }),
        " shows it; or press Analysis preview (A) to analyze it with the current settings.")
      : el("div", { textContent: "Not analyzed yet. Check the settings, then press Analysis preview (A)." })].filter(Boolean));
    return;
  }
  if (p.deconvolve_only) {  // only deconvolved, to look at: no cells or foci yet
    box.replaceChildren(...[facts, el("div", {}, "Deconvolved only. Press Analysis preview (A) for the cells and foci."),
      ...p.remarks.map((r) => el("div", { textContent: r }))].filter(Boolean));
    return;
  }
  // the remarks of a foci channel ("channel 2: …", "channel 2 deconvolved: …") go with that channel
  const perChannel = {}, general = p.segmented_on ? [p.segmented_on] : [];
  if (p.outdated) general.unshift("found with other settings than now: press Analysis preview (A) for the current ones");
  for (const r of p.remarks) {
    const m = r.match(/^channel (\d+)( deconvolved)?: (.*)$/s);
    if (!m || !p.channels.some((ch) => ch.channel === +m[1])) { general.push(r); continue; }
    const rows = (perChannel[m[1]] ||= []);
    if (!m[2]) { rows.push(["Note", m[3]]); continue; }
    // "widefield, NA 1.30, …, on the CPU processor (NA 1.30 estimated …; emission 520 nm assumed …)": the optics on
    // one line, what was estimated or assumed on lines of their own
    // where it ran (graphics card or CPU processor) does not change the result, nor that it was kept: left out here
    const [main, notes] = splitNotes(m[3].replace(/, on the [^,;()]*(\(PyTorch\))?(; kept [^;()]*)?/, ""));
    rows.push(["Deconvolved", dots(main)], ...notes.map((n) => ["", n, "note"]));
  }
  const kv = (rows) => el("table", { class: "kv" }, rows.filter(Boolean).map(([k, v, c]) => el("tr", { class: c || "" }, el("td", { textContent: k }), el("td", { textContent: v }))));
  const lines = [facts, p.stored ? el("div", { class: "sub", style: "margin-left:0", textContent: "From the analysis on the Results page:" }) : null,
    p.part ? el("div", { class: "sub", style: "margin-left:0", textContent: "Of the part inside the dashed frame only:" }) : null,
    el("div", { class: "info-head" }, el("b", { textContent: `${big(p.cells)} ${p.cells === 1 ? "cell" : "cells"}` }))];
  p.channels.forEach((ch, i) => {
    const live = ch.live !== undefined, n = live ? liveCount(V.cand[i], ch.live, new Set(p.removed || [])) : ch.foci;
    const thr = ch.height_unit === "× noise" ? [["Threshold", fmt((ch.live ?? ch.threshold) * ch.noise)], ["Noise", fmt(ch.noise)]]
      : ch.height_unit === "filtered" ? [["Threshold", fmt(ch.threshold)], ["Noise", fmt(ch.noise)]] : [["Probability", `≥ ${fmt(ch.live ?? ch.threshold)}`]];
    lines.push(el("div", { class: "info-channel" },
      el("div", { class: "info-head" }, el("span", { class: "dot", style: `background:${hex(fociColor(ch.channel))}` }),
        el("b", { textContent: `Channel ${ch.channel}` }), el("b", { class: "count", textContent: `${live ? "≈ " : ""}${big(n)} foci` })),
      kv([["Per cell", fmt(n / Math.max(1, p.cells))], ...thr, ...(perChannel[ch.channel] || [])])));
  });
  // colocalization: a part of its own, as the channels
  const coloc = p.coloc || [], colocOff = p.channels.length > 1 && !S.settings.colocalization.enabled;
  if (coloc.length || colocOff) lines.push(el("div", { class: "info-channel" },
    el("div", { class: "info-head" }, el("b", { textContent: "Colocalization" })),
    ...coloc.map((c) => el("div", { class: "info-coloc" }, `Channel ${c.a} foci on a channel ${c.b} focus: `,
      el("b", { textContent: `${c.with} of ${c.n} (${Math.round(100 * c.with / c.n)} %)` }),
      c.chance !== null ? el("div", { class: "sub", textContent: `by chance about ${Math.round(100 * c.chance)} %` }) : null)),
    el("div", { class: "sub", textContent: coloc.length
      ? "Colocalization (key O), zoomed in: a white ring marks a colocalizing focus." + (p.coloc_method === "overlap" ? " With Foci outlines (key F) also a white outline, and the mix of both colors where foci of two channels overlap." : "")
      : "Switched off (see the settings on the left)." })));
  if ((p.removed || []).length) lines.push(el("div", { class: "sub", style: "margin-left:0", textContent: `${p.removed.length} ${p.removed.length === 1 ? "cell" : "cells"} removed by hand (red outline), not counted` }));
  if (general.length) lines.push(el("ul", { class: "info-notes" }, general.map((r) => el("li", { textContent: r }))));
  box.replaceChildren(...lines.filter(Boolean));
}
// 65716 -> "65 716" (a thin space between thousands, as in the SI)
function big(n) { return Number.isInteger(n) && Math.abs(n) >= 10000 ? n.toLocaleString("en-US").replace(/,/g, " ") : fmt(n); }
// "widefield, NA 1.40, emission 517 nm (estimated, from …), 65 iterations" -> the same with " · " between the parts
// "main text (note; note)" -> ["main text", ["note", "note"]]; brackets inside the notes stay
function splitNotes(text) {
  const t = text.trim();
  if (!t.endsWith(")")) return [t, []];
  let depth = 0;
  for (let i = t.length - 1; i >= 0; i--) {
    depth += t[i] === ")" ? 1 : t[i] === "(" ? -1 : 0;
    if (depth === 0) {
      const inner = t.slice(i + 1, -1), parts = [];
      let d = 0, cur = "";
      for (const c of inner) {
        d += c === "(" ? 1 : c === ")" ? -1 : 0;
        if (c === ";" && d === 0) { parts.push(cur.trim()); cur = ""; } else cur += c;
      }
      parts.push(cur.trim());
      return [t.slice(0, i).trim(), parts.filter(Boolean).map((x) => x[0].toUpperCase() + x.slice(1))];
    }
  }
  return [t, []];
}
function dots(text) {
  let depth = 0, out = "";
  for (let i = 0; i < text.length; i++) {
    const c = text[i];
    depth += c === "(" ? 1 : c === ")" ? -1 : 0;
    if (c === "," && depth === 0 && text[i + 1] === " ") { out += " ·"; continue; }
    out += c;
  }
  // a line ends only between the parts: "n 1.406" and "20 iterations" stay together
  return out.split(" · ").map((part) => part.replace(/ /g, " ")).join(" · ");
}
// the slider moves: the markers and the count follow at once, the outlines when the server has answered
function liveThreshold(section, index, key, value) {
  if (section !== "foci" || !V.preview || !V.preview.channels[index]) return;
  const ch = V.preview.channels[index];
  if ((key === "sensitivity" && ch.height_unit === "× noise") || (key === "probability" && ch.height_unit === "probability")) {
    ch.live = value; if (viewer.markers[index]) viewer.markers[index].threshold = value;
    viewer.requestDraw(); previewInfo();
  }
}
// the choice "Color cells by" and its legend, from the numbers of the analyzed image
// the numbers of a cell in groups: the cell itself, the foci per channel, colocalization, the rest
function colourGroups(names) {
  const groups = new Map(), add = (g, n, text) => { if (!groups.has(g)) groups.set(g, []); groups.get(g).push([n, text]); };
  const FOCI = { "": "number of foci", total_intensity: "total foci intensity", total_size: "total foci size", mean_size: "mean focus size", mean_intensity: "mean focus intensity" };
  const COLOC = [[/^pearson_ch(\d+)_ch(\d+)$/, "Pearson correlation ch$1 – ch$2"], [/^coloc_ch(\d+)_ch(\d+)$/, "colocalizing foci ch$1 – ch$2"],
    [/^fraction_ch(\d+)_with_ch(\d+)$/, "share of ch$1 foci on a ch$2 focus"], [/^manders_ch(\d+)_in_ch(\d+)$/, "Manders ch$1 in ch$2"],
    [/^chance_ch(\d+)_with_ch(\d+)$/, "chance level ch$1 on ch$2"]];
  groups.set("Cell", []);
  for (const n of names) if ((n.match(/^foci_ch(\d+)/) || [])[1]) groups.set(`Foci in channel ${n.match(/^foci_ch(\d+)/)[1]}`, []);
  groups.set("Colocalization", []);
  for (const n of names) {
    let m;
    const co = COLOC.find(([re]) => re.test(n));
    if (n === "area") add("Cell", n, names.includes("volume") ? "area (in the projection)" : "area");
    else if (n === "volume") add("Cell", n, "volume");
    else if ((m = n.match(/^mean_ch(\d+)$/))) add("Cell", n, `mean intensity ch${m[1]}`);
    else if ((m = n.match(/^foci_ch(\d+)_?(.*)$/))) add(`Foci in channel ${m[1]}`, n, `ch${m[1]}: ${FOCI[m[2]] || m[2].replaceAll("_", " ")}`);
    else if (co) add("Colocalization", n, n.replace(co[0], co[1]));
    else add("Other", n, n.replaceAll("_", " "));
  }
  return [...groups].filter(([, items]) => items.length);
}
function renderCellColor() {
  const p = V.preview, sel = $("cell-color"), keep = V.colorBy;  // the choice, kept also while a frame or slice loads
  const names = p && p.table.cell ? Object.keys(p.table).filter((n) => !["cell", "x", "y"].includes(n) && !n.startsWith("background_") && p.table[n].some((v) => typeof v === "number")) : [];
  $("cell-color-wrap").hidden = !names.length; $("coloc-wrap").hidden = !(p && (p.coloc || []).length);
  sel.replaceChildren(el("option", { value: "", textContent: "nothing" }), el("option", { value: "label", textContent: hasTracks() ? "track (a color per track, the same in every frame)" : "label (a color per cell)" }),
    ...colourGroups(names).map(([group, items]) => el("optgroup", { label: group }, items.map(([n, text]) => el("option", { value: n, textContent: text })))));
  sel.value = names.includes(keep) || (keep === "label" && names.length) ? keep : "";
  cellLegend();
}
// how strongly the cells are filled with the colors of Color cells by (kept for the next time)
function cellAlpha() { const a = store("fa.cellAlpha"); return typeof a === "number" ? a : 0.6; }
$("cell-alpha").value = Math.round(100 * cellAlpha());
$("cell-alpha").oninput = (e) => { store("fa.cellAlpha", +e.target.value / 100); $("cell-alpha-val").textContent = `${e.target.value} %`; syncLayers(); };
$("cell-alpha-val").textContent = `${$("cell-alpha").value} %`;
// A time-lapse from the results folder: one color scale for all its frames (the lowest and highest value of the
// measure in any frame), so that a color means the same number over time; null: the scale of the frame shown
const RANGES = { id: "", list: null };
function valueSpan(by) {
  const p = V.preview;
  if (!p || !p.stored || !V.info || V.info.frames < 2) return null;
  const key = `${V.id}|${S.analyzed && S.analyzed.when}`;
  if (RANGES.id !== key) {
    RANGES.id = key; RANGES.list = null;
    api(`/api/ranges?path=${encodeURIComponent(V.id)}`).then((r) => r.json())
      .then((r) => { if (RANGES.id === key) { RANGES.list = r.ranges; cellLegend(); syncLayers(); } }).catch(() => {});
  }
  return (RANGES.list && RANGES.list[by]) || null;
}
function cellLegend() {
  $("cell-alpha-row").hidden = !$("cell-color").value;
  const by = $("cell-color").value, v = by && by !== "label" && V.preview && V.preview.table[by] ? V.preview.table[by].filter((x) => typeof x === "number") : [];
  $("cell-legend").hidden = !v.length;
  if (!v.length) return;
  const span = valueSpan(by), [lo, hi] = span || [Math.min(...v), Math.max(...v)], at = (f) => lo + f * (hi - lo);
  $("cell-legend").title = span ? "One color scale for all frames of the time-lapse: its ends are the lowest and highest value in any frame" : "";
  $("legend-lo").textContent = fmt(at(V.vr[0])); $("legend-hi").textContent = fmt(at(V.vr[1]));
  $("legend-a").value = Math.round(1000 * V.vr[0]); $("legend-b").value = Math.round(1000 * V.vr[1]);
  $("legend-fill").style.left = `${100 * V.vr[0]}%`; $("legend-fill").style.right = `${100 - 100 * V.vr[1]}%`;
}
$("cell-color").onchange = (e) => { V.colorBy = e.target.value; V.vr = [0, 1]; cellLegend(); syncLayers(); };
$("legend-a").oninput = (e) => { V.vr = [Math.min(+e.target.value / 1000, V.vr[1] - 0.01), V.vr[1]]; cellLegend(); syncLayers(); };
$("legend-b").oninput = (e) => { V.vr = [V.vr[0], Math.max(+e.target.value / 1000, V.vr[0] + 0.01)]; cellLegend(); syncLayers(); };

function showCell(rows) {
  $("cell-info").replaceChildren(rows ? el("table", {}, rows) : V.preview ? "Click a cell in the image for its numbers." : "");
}
viewer.onclick = (x, y, e) => {
  const p = V.preview, ctrl = !!e && (e.ctrlKey || e.metaKey);
  if (!ctrl) V.multi.clear();
  if (!p || !p.table.cell) { selectCell(0, null); return; }
  const cells = polys("cells");  // the cell under the click; else the nearest center
  let id = 0;
  if (cells) id = (cells.find((poly) => inside(poly, x, y)) || {}).id || 0;
  if (id >= AROUND) { selectCell(0, null); status("This cell lies outside the analyzed part (the dashed frame): preview the whole image to analyze it", true); return; }
  else {
    const k = p.binning / p.pixel_size; let bestD = Infinity;
    p.table.cell.forEach((c, i) => {
      const d = Math.hypot(p.table.x[i] * k + p.border + p.offset[0] - x, p.table.y[i] * k + p.border + p.offset[1] - y);
      if (d < bestD && d < 1.2 * Math.sqrt(p.table.area[i] / Math.PI) * k) { id = c; bestD = d; }
    });
  }
  if (ctrl) { if (id) pickCells([[id, [x, y]]], true); return; }
  selectCell(id, id ? [x, y] : null);
};
// several cells at once: Ctrl + click adds or drops one, Shift + drag a box adds those whose center is in it
function cellCentres() {
  const p = V.preview, k = p.binning / p.pixel_size, cells = polys("cells");
  if (cells) {  // the outlines hold every cell, also the removed ones (the table leaves those out)
    const seen = new Map();
    for (const q of cells) {
      if (seen.has(q.id)) continue;
      let sx = 0, sy = 0; const n = q.pts.length / 2;
      for (let i = 0; i < q.pts.length; i += 2) { sx += q.pts[i]; sy += q.pts[i + 1]; }
      seen.set(q.id, [sx / n, sy / n]);
    }
    return [...seen];
  }
  return p.table.cell.map((c, i) => [c, [p.table.x[i] * k + p.border + p.offset[0], p.table.y[i] * k + p.border + p.offset[1]]]);
}
function pickCells(list, toggle) {
  if (!V.multi.size && V.sel && V.selPt) V.multi.set(V.sel, V.selPt);  // the cell selected before counts too
  for (const [id, pt] of list) { if (toggle && V.multi.has(id)) V.multi.delete(id); else V.multi.set(id, pt); }
  V.sel = 0; V.selPt = null;
  showSelection();
}
viewer.onbox = (x0, y0, x1, y1) => {
  if (!V.preview || !V.preview.table.cell) return;
  const cells = polys("cells");
  const hit = cellCentres().filter(([, [x, y]]) => x >= x0 && x <= x1 && y >= y0 && y <= y1)
    // a point that lies in the cell itself (the center of a bent cell can lie outside it)
    .map(([id, pt]) => { const poly = cells && cells.find((q) => q.id === id); return [id, poly && !inside(poly, ...pt) ? pointIn(poly, pt) : pt]; });
  if (hit.length) pickCells(hit, false); else status("No cell has its center in the box", true);
};
function pointIn(poly, [cx, cy]) {  // a point just inside the outline, on the way from a corner to the center
  for (let i = 0; i < poly.pts.length; i += 2) {
    const x = poly.pts[i], y = poly.pts[i + 1], d = Math.hypot(cx - x, cy - y) || 1;
    for (const step of [0.5, 1, 2]) { const px = x + step * (cx - x) / d, py = y + step * (cy - y) / d; if (inside(poly, px, py)) return [px, py]; }
  }
  return [cx, cy];
}
function showSelection() {
  const n = V.multi.size, removed = new Set((V.preview && V.preview.removed) || []);
  if (!n) { selectCell(0, null); return; }
  const back = [...V.multi.keys()].every((id) => removed.has(id));
  $("cell-actions").hidden = false;
  $("toggle-cell").firstChild.textContent = back ? `Put ${n} ${n === 1 ? "cell" : "cells"} back ` : `Remove ${n} ${n === 1 ? "cell" : "cells"} from the analysis `;
  $("cell-info").replaceChildren(el("div", { textContent: `${n} ${n === 1 ? "cell" : "cells"} selected: ${[...V.multi.keys()].sort((a, b) => a - b).join(", ")}` }),
    el("div", { class: "muted", textContent: "Ctrl + click: add or drop a cell. Shift + drag: a box. Esc: clear." }));
  syncShapes();
}
function selectCell(id, pt) {
  const p = V.preview;
  V.sel = p ? id : 0; V.selPt = V.sel ? pt : null;
  const removed = !!p && (p.removed || []).includes(V.sel), row = p && p.table.cell ? p.table.cell.indexOf(V.sel) : -1;
  $("cell-actions").hidden = !V.sel;
  $("toggle-cell").firstChild.textContent = removed ? "Put back in the analysis " : "Remove from the analysis ";
  if (!V.sel) showCell(null);
  else if (removed) $("cell-info").replaceChildren(el("div", { textContent: `Cell ${V.sel} is removed from the analysis.` }));
  else if (row >= 0) showCell(Object.entries(p.table).filter(([name, col]) => !["x", "y"].includes(name) && col[row] !== null && col[row] !== "")
    .map(([name, col]) => el("tr", {}, el("td", { textContent: name.replaceAll("_", " ") }), el("td", { textContent: fmt(col[row]) }))));
  if (row >= 0 && !removed && hasTracks() && p.table.track[row] > 0) $("cell-info").append(trackInfo(p.table.track[row]));
  if (row >= 0 || removed || !V.sel) { /* shown above */ } else $("cell-info").replaceChildren(el("div", { textContent: `Cell ${V.sel} is not in the tables (for example on the image edge).` }));
  syncShapes();
}
async function toggleCell() {
  if (V.multi.size && V.preview) {
    const removed = new Set(V.preview.removed || []), ids = [...V.multi.keys()], back = ids.every((id) => removed.has(id));
    const z = V.mode === "slice" ? V.z : -1;
    try {
      const points = [...V.multi.values()].map(([x, y]) => [x, y, z]);
      const r = await (await api("/api/cells/set", { path: V.id, t: V.t, remove: !back, points })).json();
      remember({ id: V.id, t: V.t, points, remove: !back, n: r.changed });
      V.preview = r; V.multi.clear(); renderCellColor(); syncLayers(); previewInfo(); selectCell(0, null); refreshRemoved();
      status(back ? `${r.changed} cells are back in the analysis`
        : `${r.changed} cells removed from the analysis; remembered in the results folder (Analyze all images again to update its tables)`);
    } catch (e) { status(e.message, true); }
    return;
  }
  if (!V.sel || !V.selPt || !V.preview) return;
  const cell = V.sel;
  try {
    const z = V.mode === "slice" ? V.z : -1;
    const r = await (await api("/api/cells/toggle", { path: V.id, t: V.t, x: V.selPt[0], y: V.selPt[1], z })).json();
    remember({ id: V.id, t: V.t, points: [[V.selPt[0], V.selPt[1], z]], remove: r.toggled === "removed", n: 1, cell });
    V.preview = r; renderCellColor(); syncLayers(); previewInfo(); selectCell(cell, V.selPt); refreshRemoved();
    status(r.toggled === "removed" ? `Cell ${cell} removed from the analysis; remembered in the results folder (Analyze all images again to update its tables)`
      : `Cell ${cell} is back in the analysis`);
  } catch (e) { status(e.message, true); }
}
$("toggle-cell").onclick = toggleCell;
// Ctrl+Z undoes the last removal (or putting back) of cells, Ctrl+Y (Ctrl+Shift+Z) does it again
const UNDO = { back: [], forth: [] };
function remember(step) { UNDO.back.push(step); UNDO.back.splice(0, UNDO.back.length - 50); UNDO.forth = []; syncUndo(); }
function stepText(step, redo) {
  if (step.reset) return redo ? `put ${step.n} removed ${step.n === 1 ? "cell" : "cells"} back again` : `remove the ${step.n} ${step.n === 1 ? "cell" : "cells"} again that were put back`;
  const what = step.n === 1 ? (step.cell ? `cell ${step.cell}` : "1 cell") : `${step.n} cells`;
  return (redo ? step.remove : !step.remove) ? `remove ${what} from the analysis again` : `put ${what} back in the analysis`;
}
function syncUndo() {
  const back = UNDO.back.at(-1), forth = UNDO.forth.at(-1);
  $("undo-cells").disabled = !back; $("redo-cells").disabled = !forth;
  $("undo-cells").title = back ? `Undo: ${stepText(back, false)} (Ctrl+Z)` : "Nothing to undo (Ctrl+Z)";
  $("redo-cells").title = forth ? `Redo: ${stepText(forth, true)} (Ctrl+Y)` : "Nothing to redo (Ctrl+Y)";
}
$("undo-cells").onclick = () => undoCells(false);
$("redo-cells").onclick = () => undoCells(true);
async function undoCells(redo) {
  const from = redo ? UNDO.forth : UNDO.back, to = redo ? UNDO.back : UNDO.forth;
  const step = from.at(-1);
  if (!step) return status(redo ? "Nothing to do again" : "Nothing to undo: no cells were removed or put back");
  if (step.reset) {  // putting all back, in one image or in all images
    try {
      const r = await (await api(redo ? "/api/cells/reset" : "/api/cells/restore",
        redo ? { scope: step.reset, path: step.id, t: V.t } : { rows: step.rows, path: V.id, t: V.t })).json();
      from.pop(); to.push(step); syncUndo(); afterCells(r);
      status(`${redo ? "Done again" : "Undone"}: ${step.n} ${step.n === 1 ? "cell is" : "cells are"} ${redo ? "back in" : "removed from"} the analysis`);
    } catch (e) { status(e.message, true); }
    return;
  }
  if (step.id !== V.id) return status("That was in another image: open it to undo", true);
  if (step.t !== V.t) return status(`That was in frame ${step.t + 1}: go there to undo`, true);
  const remove = redo ? step.remove : !step.remove;
  try {
    const r = await (await api("/api/cells/set", { path: step.id, t: step.t, remove, points: step.points })).json();
    from.pop(); to.push(step); syncUndo();
    V.preview = r; V.multi.clear(); renderCellColor(); syncLayers(); previewInfo(); selectCell(0, null); refreshRemoved();
    const what = step.n === 1 ? (step.cell ? `Cell ${step.cell}` : "1 cell") : `${step.n} cells`;
    status(`${redo ? "Done again" : "Undone"}: ${what} ${remove ? (step.n === 1 ? "is" : "are") + " removed from" : (step.n === 1 ? "is" : "are") + " back in"} the analysis`);
  } catch (e) { status(e.message, true); }
}
document.addEventListener("keydown", (e) => {
  if ($("page-analyze").hidden || !(e.ctrlKey || e.metaKey) || e.altKey) return;
  const tag = e.target.tagName;
  if (tag === "TEXTAREA" || (tag === "INPUT" && !["checkbox", "range", "color"].includes(e.target.type))) return;
  const k = e.key.toLowerCase();
  if (k === "z" && !e.shiftKey) undoCells(false);
  else if (k === "y" || (k === "z" && e.shiftKey)) undoCells(true);
  else return;
  e.preventDefault();
});

function syncMode() {
  checkSettings();  // the channels of the image in the viewer
  const i = V.info, stack = !!i && i.slices > 1;
  if (V.mode === "sum" && !sumView()) V.mode = "mip";
  $("mode").querySelector("[data-mode=sum]").hidden = !sumView();
  for (const m of $("mode").children) m.classList.toggle("on", m.dataset.mode === V.mode);
  // the Z slider keeps its place in a projection (only dimmed), so the bar and the image do not jump
  $("mode-wrap").hidden = !stack; $("z-wrap").hidden = !stack;
  $("z-wrap").classList.toggle("off", V.mode !== "slice"); $("z").disabled = V.mode !== "slice";
  $("t-wrap").hidden = !i || i.frames === 1; sizeThumbs();
  // the slice and its depth (from the first slice), or, in a projection, that all slices are in it
  $("z-label").textContent = !i ? "" : V.mode !== "slice" ? `all ${i.slices}`
    : `${V.z + 1} / ${i.slices}` + (zSpacing(i) ? ` · ${(V.z * zSpacing(i)).toFixed(zSpacing(i) < 1 ? 2 : 1)} ${i.unit}` : ""); $("t-label").textContent = i ? `${V.t + 1} / ${i.frames}` : "";
  syncViewButtons();
}
// Filtered and Deconvolved stay in their place, muted while that image is not there yet: a click computes it
const VIEW_TIPS = {
  filtered: ["The foci channels after the filter, as a percentage of the threshold (100 = at the threshold)",
    "Not there yet: a click analyzes the shown image"],
  deconvolved: ["The deconvolved channels: of the foci (Deconvolve the foci channels, under Foci), and of the nuclei or cells (Deconvolve before segmenting)",
    "Not there yet: a click deconvolves the shown image, without finding cells or foci"],
};
function syncViewButtons() {
  for (const [mode, [ready, later]] of Object.entries(VIEW_TIPS)) {
    const b = $("filter-mode").querySelector(`[data-f="${mode}"]`), there = canShow(mode);
    b.classList.toggle("later", !there); b.title = there ? ready + (mode === "filtered" ? filteredOn() : "") : later;
  }
}
// which image Filtered shows filtered: the deconvolved one when the foci are detected in it
function filteredOn() {
  const on = new Set((V.preview?.channels || []).filter((c) => c.filtered).map((c) => c.detected_on || "raw"));
  if (on.has("deconvolved") && on.size === 1) return ". It is the deconvolved image that is filtered (Detect foci on image: deconvolved).";
  if (on.has("deconvolved, raw heights")) return ". It is the raw image that is filtered (the heights); the positions of the foci come from the deconvolved image.";
  if (on.has("deconvolved")) return ". Of the channels whose foci are detected in the deconvolved image, the deconvolved image is filtered.";
  return ". It is the raw image that is filtered.";
}
function setMode(mode) { if (!V.info || V.info.slices === 1) return; V.mode = mode; syncMode(); syncLayers(); }
function nextMode() {
  const order = ["slice", "mip", "edf", ...(sumView() ? ["sum"] : [])];
  setMode(order[(order.indexOf(V.mode) + 1) % order.length]);
}
function stepZ(d) {  // the slice keys: they also leave a projection, otherwise nothing would be seen
  if (!V.info || V.info.slices === 1) return;
  if (V.mode !== "slice") { V.mode = "slice"; setZ(V.z); } else setZ(V.z + d);
}
function setZ(z) { if (!V.info) return; V.z = Math.min(V.info.slices - 1, Math.max(0, z)); $("z").value = V.z; syncMode(); syncLayers(); }
function setT(t) {
  if (!V.info) return;
  t = Math.min(V.info.frames - 1, Math.max(0, t)); if (t === V.t) return;
  const had = V.preview && { kind: lastKind() };
  // a selected cell of a track stays selected in the other frame (the cell of the same track there)
  const row = V.sel && hasTracks() ? V.preview.table.cell.indexOf(V.sel) : -1;
  V.follow = row >= 0 ? V.preview.table.track[row] : 0;
  V.t = t; $("t").value = t; V.preview = null; V.other = null; V.cand = []; V.sel = 0; V.multi.clear(); if (V.filtered) renderChannels(); syncMode(); syncLayers(); previewInfo(); selectCell(0, null);
  // the analysis in the results folder (with the current settings) is shown when there is one; else, with Live
  // on, a frame of an image that was analyzed in the viewer is analyzed too. Color cells by keeps its list and
  // choice until then (no flash of "nothing"); a frame without an analysis empties it.
  V.frameReady = loadKnown().then((ok) => {
    if (ok || t !== V.t || V.preview) return;
    if ($("live").checked && (had || viewed[V.id])) runPreview(had ? had.kind : false); else renderCellColor();
  });
}
$("mode").addEventListener("click", (e) => { if (e.target.dataset.mode) setMode(e.target.dataset.mode); });
$("z").addEventListener("input", (e) => setZ(+e.target.value));
$("t").addEventListener("change", (e) => setT(+e.target.value));
viewer.onstep = (axis, d) => {  // Ctrl + wheel: Z, Alt + wheel: T; with only one of the two, both wheels step that one
  if (V.info && axis === "z" && V.info.slices === 1) axis = "t";
  else if (V.info && axis === "t" && V.info.frames === 1) axis = "z";
  if (axis === "z") stepZ(d); else setT(V.t + d);
};
// play through the time frames, 4 per second, round and round
let playing = null;
function play(on) {
  clearTimeout(playing); playing = null;
  $("t-play").innerHTML = on ? "&#10074;&#10074;" : "&#9654;"; $("t-play").setAttribute("aria-label", on ? "Pause" : "Play");
  if (!on || !V.info || V.info.frames < 2) return;
  // the next frame once this one is there (from the results folder), so none is skipped on a slow computer
  const tick = async () => {
    if (!playing) return;
    setT((V.t + 1) % V.info.frames);
    const t0 = performance.now();
    await Promise.race([V.frameReady, new Promise((ok) => setTimeout(ok, 2000))]);
    if (playing) playing = setTimeout(tick, Math.max(0, 250 - (performance.now() - t0)));
  };
  playing = setTimeout(tick, 250);
}
$("t-play").onclick = () => play(!playing);
$("fit").onclick = () => viewer.fit();
$("zoom100").onclick = () => viewer.zoomTo(1);
$("image-select").onchange = (e) => openImage(e.target.value);
$("analyze-now").onclick = () => runPreview();
$("segment-now").onclick = () => runPreview(true);
segmentLabel();
for (const id of ["show-cells", "show-markers", "show-coloc"]) $(id).onchange = syncLayers;
// ---- tracks of a time-lapse (from the analysis in the results folder): lines from center to center over time
// another image: no tracks until its analysis is there (they stay while a frame of the same image loads)
function noTracks() { viewer.tracks = null; $("tracks-wrap").hidden = true; }
function hasTracks() { const p = V.preview; return !!(p && p.table && p.table.track && p.table.track.some((x) => x > 0)); }
const TRACKS = { id: "", list: null, asking: "" };
async function syncTracks() {
  const p = V.preview, want = hasTracks() && V.info && V.info.frames > 1;
  $("tracks-wrap").hidden = !want;
  for (const row of $("tracks-wrap").querySelectorAll(".alpha-row")) row.hidden = !$("show-tracks").checked;  // the tails: with the tracks on
  if (!want) { viewer.tracks = null; return; }
  syncTails();
  const key = `${V.id}|${S.analyzed && S.analyzed.when}`;
  if (TRACKS.id !== key && TRACKS.asking !== key) {
    TRACKS.asking = key;
    try {
      const r = await (await api(`/api/tracks?path=${encodeURIComponent(V.id)}`)).json();
      Object.assign(TRACKS, { id: key, list: r.tracks, asking: "" });
    } catch { TRACKS.asking = ""; return; }
  }
  if (TRACKS.id !== key || !V.preview) return;
  const k = p.binning / p.pixel_size;
  const row = V.sel && p.table.cell ? p.table.cell.indexOf(V.sel) : -1;
  viewer.tracks = { on: $("show-tracks").checked, list: TRACKS.list, t: V.t + 1, back: tail("back"), ahead: tail("ahead"), sel: row >= 0 ? p.table.track[row] : 0,
    px: (x) => x * k + p.border + p.offset[0], py: (y) => y * k + p.border + p.offset[1] };
  viewer.requestDraw();
}
// the track of the selected cell: where it comes from, where it divides, and its foci over time (click: that frame)
function trackInfo(id) {
  const list = TRACKS.list || [], tr = list.find((x) => x.id === id);
  const box = el("div", { class: "track-info" });
  if (!tr) return box;
  const kids = list.filter((x) => x.parent === id), first = tr.f[0], last = tr.f.at(-1), frames = V.info.frames;
  box.append(el("div", { class: "track-head" }, el("b", { textContent: `Track ${id}` }), ` · frames ${first}–${last}`,
    tr.parent ? ` · from track ${tr.parent} (division at frame ${first})` : "",
    kids.length ? ` · divides at frame ${Math.min(...kids.map((k) => k.f[0]))} into ${kids.map((k) => k.id).join(" and ")}` : ""));
  for (const [col, n] of Object.entries(tr.foci)) {
    const ch = +col.replace("foci_ch", ""), W = 260, H = 56, top = Math.max(1, ...n), X = (f) => 6 + (W - 12) * (f - 1) / Math.max(frames - 1, 1), Y = (v) => H - 14 - (H - 22) * v / top;
    const svgNS = "http://www.w3.org/2000/svg", svg = document.createElementNS(svgNS, "svg");
    svg.setAttribute("viewBox", `0 0 ${W} ${H}`); svg.setAttribute("class", "spark");
    const add = (tag, attrs) => { const e = document.createElementNS(svgNS, tag); for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v); svg.append(e); return e; };
    add("line", { x1: X(V.t + 1), x2: X(V.t + 1), y1: 4, y2: H - 12, class: "spark-now" });
    add("polyline", { points: tr.f.map((f, i) => `${X(f)},${Y(n[i])}`).join(" "), fill: "none", stroke: hex(fociColor(ch)), "stroke-width": 1.6 });
    tr.f.forEach((f, i) => add("circle", { cx: X(f), cy: Y(n[i]), r: f === V.t + 1 ? 3 : 1.6, fill: hex(fociColor(ch)) }));
    add("text", { x: 2, y: 10, class: "spark-text" }).textContent = `${top}`;
    add("text", { x: 2, y: H - 2, class: "spark-text" }).textContent = "frame 1";
    add("text", { x: W - 2, y: H - 2, class: "spark-text", "text-anchor": "end" }).textContent = `${frames}`;
    svg.onclick = (e) => { const r = svg.getBoundingClientRect(), f = Math.round(1 + (frames - 1) * ((e.clientX - r.left) / r.width * W - 6) / (W - 12)); setT(f - 1); };
    box.append(el("div", { class: "spark-title", textContent: `Foci in channel ${ch} over time (click: go to that frame)` }), svg);
  }
  return box;
}
$("show-tracks").checked = store("fa.show-tracks") !== false;
$("show-tracks").onchange = (e) => { store("fa.show-tracks", e.target.checked); syncTracks(); };
// the tails of the tracks: frames before (trailing) and after (leading) the frame shown; ALL: the whole track,
// also in a longer time-lapse (kept for the next time)
const ALL = 9999, TAIL0 = { back: store("fa.tracks-mode") === 0 ? ALL : store("fa.tracks-mode") ?? 10, ahead: store("fa.tracks-mode") === 0 ? ALL : 0 };
function tail(which) { const v = store(`fa.tail-${which}`); return v >= ALL ? Infinity : typeof v === "number" ? v : TAIL0[which] >= ALL ? Infinity : TAIL0[which]; }
function syncTails() {
  const max = Math.max(1, (V.info ? V.info.frames : 2) - 1);
  for (const which of ["back", "ahead"]) {
    const v = tail(which), input = $(`tail-${which}`);
    input.max = max; input.value = Math.min(v, max);
    $(`tail-${which}-val`).textContent = v >= max ? "whole track" : v === 0 ? "none" : `${v} frame${v === 1 ? "" : "s"}`;
  }
}
for (const which of ["back", "ahead"]) $(`tail-${which}`).oninput = (e) => {
  store(`fa.tail-${which}`, +e.target.value >= +e.target.max ? ALL : +e.target.value); syncTracks();
};
for (const [id, first] of [["show-foci", false], ["show-numbers", false], ["smooth", true]]) {  /* at first; kept for the next time */
  $(id).checked = store(`fa.${id}`) ?? first;
  $(id).onchange = (e) => { store(`fa.${id}`, e.target.checked); syncLayers(); };
}
viewer.rings = $("rings").checked = store("fa.rings") === true;
$("rings").onchange = (e) => {
  store("fa.rings", viewer.rings = e.target.checked);
  if (e.target.checked) $("show-markers").checked = true;  // else nothing would be seen
  $("ring-row").hidden = !viewer.rings; syncLayers(); viewer.requestDraw();
};
$("ring-row").hidden = !viewer.rings;
// the slider holds the 2log of the size, so half and double are as far from the middle
function ringSize(v) {
  viewer.ringSize = 2 ** v; $("ring-size-val").textContent = `${Math.round(100 * viewer.ringSize)} %`; viewer.requestDraw();
}
$("ring-size").value = store("fa.ring-size") ?? 0; ringSize(+$("ring-size").value);
$("ring-size").oninput = (e) => { store("fa.ring-size", +e.target.value); ringSize(+e.target.value); };
function overlayAlpha(v) {
  viewer.opacity = v / 100; $("overlay-alpha-val").textContent = `${v} %`; viewer.requestDraw();
}
$("overlay-alpha").value = store("fa.overlay-alpha") ?? 100; overlayAlpha(+$("overlay-alpha").value);
$("overlay-alpha").oninput = (e) => { store("fa.overlay-alpha", +e.target.value); overlayAlpha(+e.target.value); };
$("live").checked = store("fa.live") !== false;
$("live").onchange = (e) => store("fa.live", e.target.checked);

// Filtered: the foci channels show their filtered image (percent of the threshold) with a contrast of its own.
// Deconvolved: the deconvolved foci channels (the option Deconvolve), also with a contrast of their own.
// V.filtered: "" (raw), "filtered" or "deconvolved".
function filteredOf(c) {
  return V.filtered ? shownChannels().find((x) => x.channel === c + 1 && x[V.filtered]) : null;
}
// the channels with images to show: the foci channels, and the nuclei or cell channel when it is deconvolved
function shownChannels() { const p = V.preview; return p ? [...(p.channels || []), ...(p.views || [])] : []; }
// the settings ask for deconvolved images: of the foci channels, or of the nuclei or cells
function deconAsked() { return !!(S.settings.foci_general?.deconvolve || cellsDecon()); }
// Deconvolve before segmenting is on, and used: not for the extended depth of focus
function cellsDecon() {
  const g = S.settings.segmentation, f = S.schema.find((x) => x.key === "segmentation")?.fields.find((x) => x.key === "deconvolve");
  return !!g?.deconvolve && !isOff(f, g);
}
// the nuclei or cells should be deconvolved but are not there yet (the cells came from an earlier analysis)
function cellsToCome() {
  const im = S.settings.image, there = shownChannels().filter((x) => x.deconvolved).map((x) => x.channel);
  return cellsDecon() && [im.nuclei_channel, im.cell_channel].some((c) => c && V.info && c <= V.info.channels && !there.includes(c))
    && !(V.preview?.remarks || []).some((r) => r.includes("not deconvolved before segmenting"));
}
// The brightest value shown in the deconvolved or filtered image (values: of the bright spots there, sorted) so
// that as many of the brightest spots of the raw image reach it as reach the brightest value of the raw image as it
// is shown now: foci look as bright as in the raw image. Above the brightest spot: in proportion.
function matchedHi(raw, rawLo, rawHi, values, lo) {
  const n = raw.length;
  if (!n || values.length !== n) return null;
  if (rawHi >= raw[n - 1]) return lo + (values[n - 1] - lo) * (rawHi - rawLo) / Math.max(raw[n - 1] - rawLo, 1e-9);
  // below the faintest spot: in proportion to the middle one (the faintest can be almost 0 after deconvolution)
  const m = n >> 1;
  if (rawHi <= raw[0]) return lo + (values[m] - lo) * (rawHi - rawLo) / Math.max(raw[m] - rawLo, 1e-9);
  let i = 0;
  while (raw[i + 1] < rawHi) i++;
  const t = (rawHi - raw[i]) / Math.max(raw[i + 1] - raw[i], 1e-9);
  return values[i] + t * (values[i + 1] - values[i]);
}
function shownDisplay(ch, c) {
  const x = filteredOf(c);
  if (!x) return ch;
  const spots = x.spots || {};
  if (V.filtered === "deconvolved") {
    // once per deconvolved image (and when scaled or clipped peaks switch), not with every threshold
    const key = `${(x.view_keys || {}).deconvolved || V.preview.key}|${decClip() ? "clip" : "scale"}`;
    if (!ch.d || ch.d.key !== key) {
      // peaks above 65535 (the 16 bits of the viewer): the image is shown scaled down to fit, or cut off
      const m0 = x.deconvolved[2] || 0, f = m0 > 65535 && !decClip() ? 65535 / m0 : 1;
      const [a, b, m] = x.deconvolved.map((v) => Math.min(65535, Math.max(0, Math.round(v * f))));
      const auto = () => {  // as bright as the raw image looks now; without spots the 99.9 percentile, as before
        const h = spots.deconvolved ? matchedHi(spots.raw, ch.lo, ch.hi, spots.deconvolved.map((v) => v * f), a) : null;
        // never much darker than the bright part of the image itself (the 99.9 percentile), or everything would be
        // white; lower only as far as the contrast of the raw image is set lower than its own automatic one
        const low = a + 0.5 * (b - a) * Math.min(1, (ch.hi - ch.lo) / Math.max(ch.auto[1] - ch.auto[0], 1));
        // and never a narrower range than that of the raw image: deconvolution moves light, it does not add any, so
        // what is smooth (the haze in a nucleus) stays about as bright as it was above the background
        const hi = Math.min(65535, Math.round(Math.max(h ?? b, low, (ch.hi - ch.lo) * f)));
        return [a, Math.max(hi, a + 1)];
      };
      const [lo, hi] = auto();
      // the slider reaches the brightest pixel (the peaks of deconvolved foci are far above the 99.9 percentile)
      ch.d = { lo, hi, top: Math.min(65535, Math.max(m || 0, 3 * hi, a + 10)), auto, key, f };
    }
    return ch.d;
  }
  // filtered: percent of the threshold (100 = at the threshold); once per filtered image
  const key = (x.view_keys || {}).filtered || "";
  if (!ch.f || ch.f.key !== key) {
    const auto = () => {
      const pct = (spots.filtered || []).map((v) => 100 * v / Math.max(x.threshold, 1e-12));
      const h = spots.filtered ? matchedHi(spots.raw, ch.lo, ch.hi, pct, 0) : null;
      return [0, Math.max(50, Math.round(h ?? 300))];  // at least half the threshold: below it is noise
    };
    const [lo, hi] = auto(), maxSpot = spots.filtered ? 100 * spots.filtered.at(-1) / Math.max(x.threshold, 1e-12) : 0;
    ch.f = { lo, hi, top: Math.max(2000, Math.round(3 * hi), Math.round(maxSpot)), auto, key };
  }
  return ch.f;
}
// Deconvolved peaks above 65535: scaled to fit (the default) or cut off; the switch shows only when there are any
function decClip() { return store("fa.decClip") === true; }
function decAbove16() { return V.filtered === "deconvolved" && shownChannels().some((x) => x.deconvolved && x.deconvolved[2] > 65535); }
function decSwitch() {
  const set = (clip) => { store("fa.decClip", clip); renderChannels(); syncLayers(); };
  return el("div", { class: "row dec-fit" },
    el("span", { class: "muted", textContent: "Above 65535" }),
    el("span", { class: "seg" },
      el("button", { textContent: "Scale", class: decClip() ? "" : "on", onclick: () => set(false) }),
      el("button", { textContent: "Clip", class: decClip() ? "on" : "", onclick: () => set(true) })),
    helpIcon("The deconvolved image has values above 65535, more than the viewer shows (16 bits). "
      + "Scale: the whole image is scaled down so the brightest pixel is 65535 (the numbers below stay those of the image itself). Clip: the values are shown as they are, everything above "
      + "65535 as 65535. Only for viewing: the foci are measured in the raw image."));
}
// The view follows the image the foci are detected in: Deconvolved when they are found in the deconvolved image,
// back to Raw when no longer. Only when that changes, so a view the user chose afterwards stays.
function followDetection(r) {
  const on = (r.channels || []).some((c) => c.detected_on === "deconvolved") ? "deconvolved" : "raw";
  if (on === V.lastOn) return;
  V.lastOn = on;
  if (on === "deconvolved" && V.filtered !== "deconvolved") setFiltered("deconvolved");
  else if (on === "raw" && V.filtered === "deconvolved") setFiltered("");
}
// why Deconvolve is on but nothing was deconvolved (the file lacks what it needs), from the remarks of the analysis
function noDecon(r) {
  if (!deconAsked() || [...(r.channels || []), ...(r.views || [])].some((c) => c.deconvolved)) return "";
  return (r.remarks || []).find((x) => x.includes("no deconvolution") || x.includes("not deconvolved before segmenting")) || "";
}
function canShow(mode) { return shownChannels().some((x) => x[mode]); }
function setFiltered(mode, clicked = false) {  // clicked: on the button (which also computes what is missing)
  if (mode && (!canShow(mode) || (clicked && mode === "deconvolved" && cellsToCome()))) {
    const fs = S.settings.foci || [];
    if (mode === "deconvolved" && !deconAsked()) {
      status("No deconvolved image: switch on Deconvolve the foci channels (Foci) or Deconvolve before segmenting (Nuclei / cells)", true);
    } else if (mode === "deconvolved" && V.preview && !V.preview.segment_only && noDecon(V.preview)) {
      status(`No deconvolved image: ${noDecon(V.preview).replace(/^.*?(no deconvolution|before segmenting): /, "")}`, true);
    } else if (mode === "filtered" && fs.length && fs.every((f) => f.method === "spotiflow")) {
      status("No filtered image: Spotiflow finds the foci without the filter", true);
    } else if (V.id && (mode === "deconvolved" || !V.preview?.segment_only)) {
      // not there yet, or results of Analyze all images (they hold the foci, not these images): analyze this image,
      // then show it
      V.wantView = mode;
      // the deconvolved image needs no cells or foci: only that is computed (an analysis later takes it from the cache)
      // of the part that is shown: the cells and foci found there stay
      runPreview(mode === "deconvolved" ? "deconvolve" : false, V.preview && !V.preview.deconvolve_only ? V.preview.part : undefined);
      return;
    } else status("Press Analysis preview first", true);
    mode = "";
  }
  V.filtered = mode;
  for (const b of $("filter-mode").children) b.classList.toggle("on", b.dataset.f === (mode || "raw"));
  renderChannels(); syncLayers();
}
$("filter-mode").addEventListener("click", (e) => { if (e.target.dataset.f) setFiltered(e.target.dataset.f === "raw" ? "" : e.target.dataset.f, true); });
// Key R: raw, deconvolved, filtered, raw, ... but only the images that are there (or the deconvolution kept on
// disk, which is read, not computed): R never starts a deconvolution or an analysis; the buttons do.
async function nextFiltered() {
  const id = V.id, t = V.t;
  let kept = false;
  if (id && deconAsked() && !canShow("deconvolved")) {
    try { kept = (await (await api(`/api/kept?path=${encodeURIComponent(id)}&t=${t}`)).json()).deconvolved; } catch { kept = false; }
    if (id !== V.id || t !== V.t) return;
  }
  const modes = ["", ...(canShow("deconvolved") || kept ? ["deconvolved"] : []), ...(canShow("filtered") ? ["filtered"] : [])];
  if (modes.length === 1) {
    status(V.id ? "Only the raw image is there: click Deconvolved or Filtered to compute it" : "Choose an image first", !V.id);
    return;
  }
  setFiltered(modes[(modes.indexOf(V.filtered || "") + 1) % modes.length]);
}
function renderChannels() {
  const dbtn = $("filter-mode").querySelector('[data-f="deconvolved"]');
  if (dbtn) dbtn.hidden = !(S.settings && deconAsked()) && V.filtered !== "deconvolved";
  $("channels").replaceChildren(...(decAbove16() ? [decSwitch()] : []), ...V.ch.map((raw, c) => {
    const ch = shownDisplay(raw, c), alt = ch !== raw, pct = alt && V.filtered === "filtered";
    const values = el("span", { class: "values", title: pct ? `Filtered image: percent of the threshold${filteredOn()}` : alt ? "Deconvolved image" : "" }), fill = el("div", { class: "fill" });
    const show = () => {
      // in the values of the image itself, also when it is shown scaled down (peaks above 65535)
      const v = (x) => Math.round(x / (alt && ch.f ? ch.f : 1));
      values.textContent = pct ? `${ch.lo} – ${ch.hi} %` : `${v(ch.lo)} – ${v(ch.hi)}`;
      fill.style.left = `${100 * ch.lo / ch.top}%`; fill.style.right = `${100 - 100 * Math.min(ch.hi, ch.top) / ch.top}%`;
    };
    const lo = el("input", { type: "range", min: 0, max: ch.top, value: ch.lo, title: "Darkest value shown", "aria-label": `Minimum of channel ${c + 1}`,
      oninput: (e) => { ch.lo = Math.min(+e.target.value, ch.hi - 1); e.target.value = ch.lo; show(); syncLayers(); } });
    const hi = el("input", { type: "range", min: 0, max: ch.top, value: ch.hi, title: "Brightest value shown", "aria-label": `Maximum of channel ${c + 1}`,
      oninput: (e) => { ch.hi = Math.max(+e.target.value, ch.lo + 1); e.target.value = ch.hi; show(); syncLayers(); } });
    show();
    return el("div", { class: "channel" },
      el("div", { class: "channel-head" },
        el("input", { type: "checkbox", id: `ch${c}`, checked: raw.on, title: `Show channel ${c + 1} (key ${c + 1})`, onchange: (e) => { raw.on = e.target.checked; syncLayers(); } }),
        el("input", { type: "color", value: hex(raw.color), title: "Color of this channel", "aria-label": `Color of channel ${c + 1}`,
          oninput: (e) => { raw.color = unhex(e.target.value); store("fa.colors", { ...(store("fa.colors") || {}), [c]: e.target.value }); syncLayers(); renderOverlays(); previewInfo(); paintFociBars(); } }),
        el("label", { htmlFor: `ch${c}`, textContent: alt ? `Ch ${c + 1} ${V.filtered}` : `Ch ${c + 1}` }), c < 9 ? el("kbd", { textContent: c + 1 }) : null, values,
        el("button", { textContent: "Auto", title: alt ? "Contrast as in the raw image: the brightest spots as bright as they look there now"
            : "Contrast from the image (0.1 to 99.9 percentile)",
          onclick: () => { [ch.lo, ch.hi] = typeof ch.auto === "function" ? ch.auto() : ch.auto; ch.top = Math.max(ch.top, ch.hi);
            lo.max = hi.max = ch.top; lo.value = ch.lo; hi.value = ch.hi; show(); syncLayers(); } })),
      el("div", { class: "dual" }, el("div", { class: "track" }), fill, lo, hi));
  }));
}
// per foci channel: show or hide its foci and markers
function renderOverlays() {
  $("foci-toggles").replaceChildren(...((S.settings.foci || []).length > 1 ? S.settings.foci : []).map((f, i) => el("label", {},
    el("input", { type: "checkbox", checked: V.fociOn[f.channel] !== false, onchange: (e) => { V.fociOn[f.channel] = e.target.checked; syncLayers(); } }),
    " ", el("span", { class: "dot", style: `background:${hex(fociColor(f.channel))}` }), `channel ${f.channel}`)));
}

// ---- the keys of the Analyze page: one table for what they do and for the list under "Keys" at the top
const toggleBox = (id) => { $(id).checked = !$(id).checked; $(id).onchange({ target: $(id) }); };
const hasFrames = () => !!(V.info && V.info.frames > 1);
const KEYS = [
  { group: "Image", keys: ["pageup", "pagedown"], show: ["Page Up", "Page Down"], what: "previous / next image", act: (k) => stepImage(k === "pageup" ? -1 : 1) },
  { group: "Image", keys: ["a"], show: ["A"], what: "analyze the image (Analysis preview)", act: () => runPreview() },
  { group: "Image", keys: ["s"], show: ["S"], what: "segment the nuclei or cells only", act: () => runPreview(true) },
  { group: "Image", keys: ["l"], show: ["L"], what: "Live on / off", act: () => toggleBox("live") },
  { group: "View", keys: ["0"], show: ["0"], what: "fit the whole image", act: () => viewer.fit() },
  { group: "View", keys: ["+", "=", "-", "_"], show: ["+", "−"], what: "zoom in / out", free: true, act: (k) => viewer.zoomTo(viewer.zoom() * (k === "+" || k === "=" ? 1.5 : 1 / 1.5)) },
  { group: "View", keys: ["1", "2", "3", "4", "5", "6", "7", "8", "9"], show: ["1", "…", "9"], what: "channel on / off",
    act: (k) => { const c = V.ch[+k - 1]; if (c) { c.on = !c.on; renderChannels(); syncLayers(); } } },
  { group: "View", keys: ["r"], show: ["R"], what: "raw, deconvolved or filtered image", act: () => nextFiltered() },
  { group: "View", keys: ["p"], show: ["P"], what: "slice, max projection or EDF projection (a stack)", act: () => nextMode() },
  { group: "Time and slices", keys: ["arrowleft", "arrowright"], show: ["←", "→"], what: "previous / next frame", free: true, when: hasFrames, act: (k) => setT(V.t + (k === "arrowleft" ? -1 : 1)) },
  { group: "Time and slices", keys: ["[", "]"], show: ["[", "]"], what: "previous / next frame (a slice when there is no time-lapse)",
    act: (k) => { const d = k === "[" ? -1 : 1; if (hasFrames()) setT(V.t + d); else stepZ(d); } },
  { group: "Time and slices", keys: [" "], show: ["Space"], what: "play / pause the time-lapse", free: true, strict: true, when: hasFrames, act: () => play(!playing) },
  { group: "Time and slices", keys: ["arrowup", "arrowdown"], show: ["↑", "↓"], what: "next / previous slice", free: true, act: (k) => stepZ(k === "arrowup" ? 1 : -1) },
  { group: "Time and slices", keys: [",", "."], show: [",", "."], what: "previous / next slice", act: (k) => stepZ(k === "," ? -1 : 1) },
  { group: "Overlays", keys: ["c"], show: ["C"], what: "cells", act: () => toggleBox("show-cells") },
  { group: "Overlays", keys: ["f"], show: ["F"], what: "foci outlines", act: () => toggleBox("show-foci") },
  { group: "Overlays", keys: ["m"], show: ["M"], what: "foci markers", act: () => toggleBox("show-markers") },
  { group: "Overlays", keys: ["d"], show: ["D"], what: "foci markers as dots or rings", act: () => toggleBox("rings") },
  { group: "Overlays", keys: ["n"], show: ["N"], what: "numbers", act: () => toggleBox("show-numbers") },
  { group: "Overlays", keys: ["t"], show: ["T"], what: "tracks (a tracked time-lapse)", when: () => !$("tracks-wrap").hidden, act: () => toggleBox("show-tracks") },
  { group: "Overlays", keys: ["e"], show: ["E"], what: "smooth outlines", act: () => toggleBox("smooth") },
  { group: "Overlays", keys: ["o"], show: ["O"], what: "colocalization", act: () => toggleBox("show-coloc") },
  { group: "Cells", keys: ["x"], show: ["X"], what: "remove the selected cells from the analysis, or put them back", act: () => toggleCell() },
  { group: "Cells", keys: [], show: ["Esc"], what: "clear the selection" },
  { group: "Cells", keys: [], show: ["Ctrl", "Z"], what: "undo removing or putting back" },
  { group: "Cells", keys: [], show: ["Ctrl", "Y"], what: "redo" },
  { group: "Window", keys: [], show: ["F11"], what: "full screen" },
];
const MOUSE = [["Wheel", "zoom"], ["Ctrl + wheel", "slice"], ["Alt + wheel", "frame"], ["Drag", "move the image"], ["Click", "a cell: its numbers"],
  ["Ctrl + click", "add or drop a cell"], ["Shift + drag", "the cells in a box"]];
document.addEventListener("keydown", (e) => {
  if ($("page-analyze").hidden || e.ctrlKey || e.metaKey || e.altKey) return;
  if (e.key === "Escape" && (V.multi.size || V.sel)) { V.multi.clear(); selectCell(0, null); return; }
  const t = e.target, tag = t.tagName, type = t.type;
  if (tag === "SELECT" || tag === "TEXTAREA" || t.isContentEditable || (tag === "INPUT" && !["checkbox", "range", "color"].includes(type))) return;
  const k = { BracketLeft: "[", BracketRight: "]", Comma: ",", Period: "." }[e.code] || e.key.toLowerCase();
  const entry = KEYS.find((x) => x.keys.includes(k));
  if (!entry || (entry.when && !entry.when())) return;
  // the arrows, space, + and −: not while a slider has them (it moves), nor space on a button or a box (it presses it)
  if (entry.free && (type === "range" || (entry.strict && (tag === "BUTTON" || tag === "INPUT" || tag === "SUMMARY")))) return;
  e.preventDefault();
  entry.act(k);
});
// the list under "Keys" at the top (on the Analyze page)
function renderKeys() {
  const kbd = (s) => el("kbd", { textContent: s });
  const groups = [...new Set(KEYS.map((k) => k.group))];
  $("keys-menu").replaceChildren(...groups.flatMap((g) => [el("div", { class: "grp", textContent: g }),
    ...KEYS.filter((k) => k.group === g).map((k) => el("div", { class: "krow" },
      el("span", { class: "kk" }, ...k.show.flatMap((x, i) => i ? [k.show[0] === "Ctrl" ? "+" : " ", kbd(x)] : [kbd(x)])), el("span", { textContent: k.what })))]),
  el("div", { class: "grp", textContent: "Mouse" }), ...MOUSE.map(([m, what]) => el("div", { class: "krow" }, el("span", { class: "kk", textContent: m }), el("span", { textContent: what }))));
}
renderKeys();
document.addEventListener("click", (e) => { const m = $("keys"); if (m.open && !e.target.closest("#keys")) m.open = false; });
document.addEventListener("keydown", (e) => { if (e.key === "Escape") $("keys").open = false; });

// ---------------------------------------------------------------- batch
let pollTimer = 0;
// the time left, from the images analyzed so far (the server estimates it)
function timeLeft(sec) {
  if (sec == null) return "";
  if (sec < 60) return "less than a minute left";
  const min = Math.round(sec / 60);
  return min < 60 ? `about ${min} min left` : `about ${Math.floor(min / 60)} h ${min % 60} min left`;
}
// Settings that cannot work: the buttons that would fail are switched off, with the reason on them and in a
// box above the settings. Only what is known here at once (no image is read): a network that is not installed,
// StarDist with two channels, labels from file without a folder, and the channels of the image in the viewer.
function settingsProblems() {
  const s = S.settings, img = s.image, seg = s.segmentation, out = { cells: [], foci: [], image: [] };
  if (!img || !seg) return out;
  if (img.nuclei_channel || img.cell_channel) {
    const entry = (S.catalog.models[seg.method] || []).find((m) => m.name === seg.model);
    const net = entry ? entry.network : seg.method;
    const name = { stardist: "StarDist", cellpose: "Cellpose", cellpose3: "Cellpose 3", cellpose4: "Cellpose 4", instanseg: "InstanSeg" }[net];
    if (name && !installed(net)) out.cells.push(`${name} is not installed: install it on the Preferences page, or choose another Method (Nuclei / cells)`);
    if (seg.method === "stardist" && img.nuclei_channel && img.cell_channel)
      out.cells.push("StarDist uses one channel: choose Cellpose or InstanSeg for cells with their nuclei, or set the Nuclei channel or the Cell channel to none");
    if (seg.method === "labels from file" && !String(seg.labels_folder || "").trim()) out.cells.push("Labels from file: choose the Labels folder (Nuclei / cells)");
  }
  if ((s.foci || []).some((f) => f.method === "spotiflow") && !installed("spotiflow")) out.foci.push("Spotiflow is not installed: install it on the Preferences page, or choose another foci method");
  const n = V.info && V.info.channels;
  if (n) {
    const have = `this image has only ${n} channel${n === 1 ? "" : "s"}`;
    for (const [label, c] of [["Nuclei channel", img.nuclei_channel], ["Cell channel", img.cell_channel]])
      if (c > n) out.image.push(`The ${label} is ${c}, but ${have} (Image settings)`);
    (s.foci || []).forEach((f, i) => { if (f.channel > n) out.image.push(`Foci channel ${i + 1} is set to channel ${f.channel}, but ${have}`); });
  }
  return out;
}
function checkSettings() {
  const p = settingsProblems(), running = !!(S.batch && S.batch.running);
  const all = [...p.cells, ...p.foci], shown = [...all, ...p.image];
  const cellsOnly = [...p.cells, ...p.image.filter((t) => !t.startsWith("Foci channel"))];
  const set = (id, problems, batch = true) => {  // batch: also off while Analyze all images runs
    const b = $(id); if (!b) return;
    if (b.dataset.tip === undefined) b.dataset.tip = b.title || "";
    b.disabled = (batch && running) || problems.length > 0;
    b.title = problems.length ? `Not possible with these settings: ${problems.join("; ")}` : b.dataset.tip;
  };
  set("segment-now", cellsOnly, false); set("analyze-now", shown, false); set("run-one", shown);
  set("run", all); set("run-cond", all); set("run-chosen", all); set("analyze-chosen", all);
  const box = $("settings-problems");
  box.hidden = !shown.length;
  box.replaceChildren(...shown.map((t) => el("div", { textContent: t })));
}
function showProgress(b) {
  S.batch = b;
  $("progress").hidden = !b.running; checkSettings();
  const far = b.total ? Math.min(1, (b.done + (b.part || 0)) / b.total) : 0;  // a time-lapse: also the frames done
  $("progress-bar").style.width = `${100 * far}%`;
  const parts = [b.current, ...(b.steps || []), b.reused ? `${b.reused} from before` : "", timeLeft(b.left)].filter(Boolean).join(" · ");
  if (b.running) status(`Analyzing ${b.total === (S.images.length || b.total) ? "all images" : "images"}: ${b.done} of ${b.total}${parts ? ` · ${parts}` : ""}`, false, b.total ? far : -1, true);
  if (shell) shell.progress(b.running ? (b.total ? far : -1) : null);  // on the taskbar
  if (b.running) $("progress-text").textContent = `${b.done} of ${b.total} images${parts ? ` · ${parts}` : ""}`;
  else $("progress-text").replaceChildren(...runErrors(b));
}
/* the errors of Analyze all images: images with the same problems together, their names in bold, a problem a line */
function runErrors(b) {
  const failed = b.failed || [], other = (b.errors || []).filter((e) => !failed.some((f) => e.startsWith(`${f.image}: `)));
  if (!failed.length && !other.length) return [];
  const groups = new Map();
  for (const f of failed) {
    const key = f.problems.join("\n");
    if (!groups.has(key)) groups.set(key, { images: [], problems: f.problems });
    groups.get(key).images.push(f.image);
  }
  const upper = (t) => t.charAt(0).toUpperCase() + t.slice(1);
  const n = failed.length;
  return [el("div", { class: "run-errors" },
    n ? el("div", { class: "run-errors-title", textContent: `${n === 1 ? "1 image" : `${n} images`} could not be analyzed` }) : "",
    ...[...groups.values()].map((g) => el("div", { class: "run-error" },
      el("div", {}, ...g.images.flatMap((name, i) => [i ? ", " : "", el("b", { textContent: name })])),
      el("ul", {}, g.problems.map((t) => el("li", { textContent: upper(t) }))))),
    ...other.map((t) => el("div", { class: "run-error", textContent: upper(t) })))];
}
async function poll() {
  clearTimeout(pollTimer);
  try {
    const b = await (await api("/api/batch")).json(); showProgress(b);
    if (b.running) { S.batchRunning = true; pollTimer = setTimeout(poll, 600); return; }
    const ended = S.batchRunning; S.batchRunning = false;
    tellWindows({ type: "results" });
    if (b.stop) status("Stopped");
    else if (b.total) {
      const failed = (b.errors || []).length, analyzed = b.done - failed - (b.reused || 0);
      const text = !b.reused ? `Analyzed ${analyzed} of ${b.total} images`
        : !analyzed && !failed ? `All ${b.total} images were analyzed with these settings before: their tables are taken over`
        : `Analyzed ${analyzed} of ${b.total} images; the other ${b.reused} were analyzed with these settings before, and are taken over`;
      await refreshAnalyzed();
      const a = S.analyzed, where = a.name ? `; the analysis “${a.name}” holds ${imgs(a.ids.length)}` : "";
      status(text + where, !!failed);
      if (ended) tellDone(failed ? "The analysis is done, with errors" : "The analysis is done", text + where);
      if (!failed && !resultsApart) showPage("results");
    }
  } catch (e) { status(e.message, true); }
}
// a long task is done: a notice of the system and a short sound, when the window is not in front
async function tellDone(title, body) {
  if (!shell || !await shell.notify(title, body)) return;
  try {
    const ac = new AudioContext(), o = ac.createOscillator(), g = ac.createGain();
    o.frequency.value = 880; g.gain.setValueAtTime(0.0001, ac.currentTime);
    g.gain.exponentialRampToValueAtTime(0.15, ac.currentTime + 0.02);
    g.gain.exponentialRampToValueAtTime(0.0001, ac.currentTime + 0.5);
    o.connect(g).connect(ac.destination); o.start(); o.stop(ac.currentTime + 0.5);
    o.onended = () => ac.close();
  } catch { /* no sound */ }
}
async function run(images, how0 = null) {  // how0: which analysis, decided already (else asked when needed)
  // first what would make the run useless: settings that cannot work, images that do not fit them
  let plan = null;
  try {
    status("Checking the settings and the images…", false, -1);
    const c = await (await api("/api/batch/check", { settings: S.settings, images })).json();
    status(""); plan = c.plan;
    if (c.warnings.length) {
      const checked = c.checked < c.of ? `\n\n(Checked ${c.checked === 1 ? "the first image" : `the first image of each condition, ${c.checked} images`}; the others were not read.)` : "";
      if (!await ask(`• ${c.warnings.join("\n• ")}${checked}\n\nAnalyze anyway?`, { title: `Before analyzing ${!images ? "all images" : images.length === 1 ? "this image" : `${images.length} images`}`, ok: "Analyze anyway" })) return;
    }
  } catch (e) { status(e.message, true); return; }
  const how = how0 || await whichAnalysis(plan);
  if (!how) return;
  try { showProgress(await (await api("/api/batch/start", { settings: S.settings, images, ...how, labels: $("save-labels").checked, images_overlay: $("save-images").checked, color_mode: colorMode() })).json()); poll(); }
  catch (e) { status(e.message, true); }
}
// With other settings than the latest analysis: update it, start a new one, or (when a previous analysis has
// exactly these settings) add the images to that one. With the same settings the images join it without a question.
async function whichAnalysis(plan) {
  if (!plan || !plan.latest || plan.same) return { how: "add" };
  const L = plan.latest, gone = L.images - L.in_experiment;
  const options = [];
  if (plan.match) options.push({ value: "switch", on: true, label: `Add to “${plan.match.name}”`,
    detail: `A previous analysis with exactly these settings (${imgs(plan.match.images)}). The ${imgs(plan.asked)} join it, and it becomes the latest analysis again; “${L.name}” moves to the previous analyses.` });
  options.push({ value: "new", on: !plan.match, label: "Start a new analysis",
    detail: `“${L.name}” stays as it is (in the folder 'previous analyses' of the results folder, shown on the Results page). The new analysis starts with the ${imgs(plan.asked)} analyzed now.`,
    input: { label: "Name", value: plan.suggest } });
  options.push({ value: "update", label: `Update “${L.name}”`,
    detail: `Its ${imgs(L.in_experiment)}${L.update > L.in_experiment ? ` and the ${L.update - L.in_experiment} asked now` : ""} are analyzed with the new settings; its tables are replaced.`
      + (gone > 0 ? ` ${gone === 1 ? "1 image of it is" : `${gone} images of it are`} no longer in the experiment and ${gone === 1 ? "is" : "are"} left out.` : "") });
  const r = await chooseWay(`The settings differ from those of “${L.name}”, the latest analysis in the results folder:`,
    { title: "Which analysis?", options, ok: "Analyze", list: L.differences.slice(0, 12).concat(L.differences.length > 12 ? [`and ${L.differences.length - 12} more`] : []) });
  if (!r) return null;
  if (r.value === "switch") return { how: "switch", path: plan.match.path };
  if (r.value === "new") return { how: "new", name: r.text || plan.suggest };
  return { how: "update" };
}
$("save-labels").checked = store("fa.labels") === true;
$("save-labels").onchange = (e) => store("fa.labels", e.target.checked);
$("save-images").checked = store("fa.images") === true;
$("save-images").onchange = (e) => store("fa.images", e.target.checked);

// ---------------------------------------------------------------- settings files and saving pictures
// saving from the Save images card: the button shows a green tick for a moment, and a line under the buttons
// names the file, with a button that opens its folder
async function saved(what, request, button) {
  status(`Saving ${what}…`, false, -1);
  const label = button ? button.textContent : "";
  if (button) button.disabled = true;
  try {
    const r = await (await request()).json();
    status(r.canceled ? "" : `Saved ${what}: ${r.path}`);
    if (button && !r.canceled) {
      button.classList.add("saved"); button.textContent = "✓ Saved";
      setTimeout(() => { button.classList.remove("saved"); button.textContent = label; }, 1500);
      const file = String(r.path).split(/[\\/]/), sub = file.length > 1 ? file.at(-2) : "";
      $("save-note").hidden = false;
      $("save-note").replaceChildren(`Saved ${file.at(-1)}`, el("button", { textContent: "Show in folder", title: r.path,
        onclick: async () => { try { await api("/api/results/open", { sub }); } catch (e) { status(e.message, true); } } }));
    }
    return r;
  } catch (e) { status(e.message, true); return null; } finally { if (button) button.disabled = false; }
}
$("load-settings").onclick = async () => {
  try {
    const r = await apiChoosing("/api/settings/load", {});
    if (r.canceled) return;
    S.settings = r.settings; renderSettings(); updateChannelColors();
    status(`Settings loaded from ${r.path}`);
    segmentLabel();
    if (V.id && (V.preview || ofShown(previewNow)) && $("live").checked) runPreview(lastKind());
  } catch (e) { status(e.message, true); }
};
$("save-settings").onclick = () => saved("the settings", async () => {
  const r = await apiChoosing("/api/settings/save", { settings: S.settings });
  return { json: () => r };
});
function shownZ() { return V.mode === "slice" ? V.z : V.mode; }
$("save-view").onclick = () => {
  if (!V.info) return status("Choose an image first", true);
  const name = `${S.images.find((im) => im.id === V.id)?.name || "view"}_view`;
  return saved("the view", () => api("/api/export/view", { png: viewer.snapshot(), name }), $("save-view"));
};
// the foci in pictures made by the server: always as outlines, so also when the viewer shows only their markers
const fociShown = () => $("show-foci").checked || $("show-markers").checked;
// what the viewer shows, for the pictures made by the server: the outlines that are on, the channels in their contrast
function shownOverlays() {
  const p = V.preview;
  return p ? { cells: $("show-cells").checked, coloc: $("show-coloc").checked && (p.coloc || []).length > 0 && p.coloc_method === "overlap" && fociShown(),
    opacity: viewer.opacity, foci: fociShown() ? p.channels.map((c) => c.channel).filter((c) => V.fociOn[c] !== false) : [] } : {};
}
const displayForServer = () => V.ch.map((c) => ({ on: c.on, lo: c.lo, hi: c.hi, color: c.color.map((v) => Math.round(255 * v)) }));
$("save-rgb").onclick = () => {
  if (!V.info) return status("Choose an image first", true);
  const overlays = shownOverlays(), display = displayForServer();
  return saved("the full image", () => api("/api/export/rgb", { path: V.id, t: V.t, z: shownZ(), display, overlays }), $("save-rgb"));
};
$("save-figure").onclick = () => {
  if (!V.info) return status("Choose an image first", true);
  const overlays = shownOverlays(), display = displayForServer();
  const { s, tx, ty } = viewer.view, [w, h] = viewer.size();
  const box = [-tx / s, -ty / s, (w - tx) / s, (h - ty) / s];
  const cell = V.sel && !V.multi.size ? V.sel : 0;
  return saved(cell ? `a figure of cell ${cell}` : "a figure of the visible part",
    () => api("/api/export/figure", { path: V.id, t: V.t, z: shownZ(), display, overlays, box, cell }), $("save-figure"));
};
$("save-imagej").onclick = () => {
  if (!V.info) return status("Choose an image first", true);
  return saved("the image for Fiji", () => api("/api/export/imagej", { path: V.id, colors: V.ch.map((c) => c.color), ranges: V.ch.map((c) => [c.lo, c.hi]) }), $("save-imagej"));
};
$("run").onclick = () => run(null);
$("run-one").onclick = () => { if (V.id) run([V.id]); else status("Choose an image first", true); };
// This condition only: the images of the condition of the image in the viewer (offered with two conditions or more)
function condImages() {
  const im = S.images.find((x) => x.id === V.id), out = new Set(S.left_out || []);
  return im ? { name: im.condition, ids: S.images.filter((x) => x.condition === im.condition && !out.has(x.id)).map((x) => x.id) } : null;
}
function syncRunCond() {
  const c = condImages(), b = $("run-cond");
  b.hidden = !c || !c.ids.length || new Set(S.images.map((x) => x.condition)).size < 2;
  if (b.hidden) return;
  b.textContent = `This condition only (${c.ids.length})`;
  b.dataset.tip = c.ids.length === 1 ? `Analyze the one image of “${c.name}” and add it to the analysis`
    : `Analyze the ${c.ids.length} images of “${c.name}” and add them to the analysis`;
  if (!b.title.startsWith("Not possible")) b.title = b.dataset.tip;  // checkSettings: the problems, else this
}
$("run-cond").onclick = () => { const c = condImages(); if (c && c.ids.length) run(c.ids); };
const runChosen = () => { if (chosen.size) run(S.images.filter((im) => chosen.has(im.id)).map((im) => im.id)); };
$("run-chosen").onclick = runChosen;
$("analyze-chosen").onclick = runChosen;

$("cancel").onclick = async () => {
  status("Stopping…", false, -1);
  try { await api("/api/cancel", {}); } catch (e) { status(e.message, true); }
};

// ---------------------------------------------------------------- settings page
function goBioformats() {  // the Bio-Formats card of the Preferences page, for files that need it
  showPage("settings");
  const card = $("bioformats-card");
  card.scrollIntoView({ behavior: "smooth", block: "center" });
  card.classList.add("flash"); setTimeout(() => card.classList.remove("flash"), 2500);
}
function renderBioformats(p) {
  const bf = p.bioformats || {}, busy = p.install.running && p.install.network === "bioformats";
  $("bioformats").classList.remove("muted");
  $("bioformats").replaceChildren(
    bf.installed && !busy ? el("div", { textContent: `Installed${bf.version ? `: Bio-Formats ${bf.version}` : ""} (${bf.python})` })
      : !p.can_install ? el("div", { textContent: "Not installed. Run the setup of Foci Analyzer again to be able to install it here." })
      : el("div", { class: "row" }, el("span", { textContent: busy ? "Installing…" : "Not installed. " }),
        el("button", { class: "primary", textContent: busy ? "Installing…" : "Install Bio-Formats", disabled: p.install.running,
          title: "Download Java and Bio-Formats into the folder of Foci Analyzer (about 120 MB; a minute or two)",
          onclick: () => installNetwork("bioformats", "Bio-Formats") })),
    el("pre", { id: "bioformats-log", hidden: !(busy || (p.install.network === "bioformats" && p.install.ok === false)) || !p.install.lines.length,
      textContent: p.install.network === "bioformats" ? p.install.lines.join("\n") : "" }));
}

let programSeq = 0, envRedraw = null;
async function loadProgram(change) {
  status(change && change.ask_again ? "Checking the versions of the networks…" : "Reading the networks…", false, -1);
  const seq = ++programSeq;
  try {
    const p = await (await api("/api/program", change)).json();
    if (seq !== programSeq) return;  // a newer answer (after Apply or Use) is coming: this one would undo it
    const inputs = {};
    S.installed = p.installed; S.gpu = p.gpu_ready; renderSettings();
    $("opt-gpu").checked = p.gpu !== false; $("opt-workers").value = p.workers || "";
    const version = (n) => n.version ? n.version : !p.can_install ? "not installed"
      : el("button", { textContent: p.install.running && p.install.network === n.name ? "Installing…" : "Install", disabled: p.install.running,
        title: "Download and install this network into the folder of Foci Analyzer (a few GB; takes minutes)", onclick: () => installNetwork(n.name, n.label) });
    const device = (n) => n.error ? n.error : !n.version ? "–" : n.name === "stardist" ? "CPU processor (TensorFlow)"
      : n.device === "cuda" ? `graphics card: ${n.gpu}${n.gpu_memory ? `, ${n.gpu_memory} GB` : ""}` : n.device === "cpu" ? "CPU processor (no usable graphics card)" : "–";
    /* what the network runs with: PyTorch and the CUDA it was built for (StarDist: TensorFlow), and the Python */
    const framework = (n) => !n.version ? "–" : n.name === "stardist" ? (n.tensorflow ? `TensorFlow ${n.tensorflow}` : "TensorFlow")
      : !n.torch ? "–" : `PyTorch ${n.torch.split("+")[0]} · ${n.cuda ? `CUDA ${n.cuda}` : "CPU processor only"}`;
    const apply = () => loadProgram({ pythons: Object.fromEntries(Object.entries(inputs).map(([k, i]) => [k, i.value])) });
    // Browse: the folder of an environment (its python is found in it), then applied
    const browse = (input) => el("button", { class: "browse", textContent: "Browse…", title: "Choose the folder of the environment",
      onclick: async () => {
        try {
          const got = await pickPaths("env", input.value);
          if (got && got[0]) { input.value = got[0]; apply(); }
        } catch (e) { status(e.message, true); }
      } });
    $("program").replaceChildren(
      el("table", {}, el("thead", {}, el("tr", {}, ["Network", "Version", "Runs on", "Built with", "Python used", "Own Python for this network"].map((h) => el("th", { textContent: h })))),
        el("tbody", {}, p.networks.map((n) => el("tr", {},
          el("td", { textContent: n.label || n.name }), el("td", {}, version(n)),
          el("td", { class: n.error ? "bad" : "", textContent: device(n) }), el("td", { textContent: framework(n) }),
          el("td", { class: "path", textContent: n.python, title: n.python + (n.python_version ? `\nPython ${n.python_version}` : "") }),
          el("td", { class: "own" }, el("div", {}, inputs[n.name] = el("input", { type: "text", value: p.pythons[n.name] || "", placeholder: "installed with Foci Analyzer", "aria-label": `Environment for ${n.name}`,
            onchange: apply }), browse(inputs[n.name]), p.pythons[n.name] ? el("button", { class: "browse", textContent: "Installed",
              title: "Use the one installed with Foci Analyzer again instead of this Python", onclick: () => { inputs[n.name].value = ""; apply(); } }) : "")))))),
      upgradesBox(p),
      el("pre", { id: "program-log", hidden: !(p.install.running || p.install.ok === false) || !p.install.lines.length, textContent: p.install.lines.join("\n") }),
      envFinder(p, inputs, apply));
    envRedraw = () => $("env-finder")?.replaceWith(envFinder(p, inputs, apply));
    renderBioformats(p);
    const gb = (b) => (b >= 1e9 ? `${(b / 1e9).toFixed(1)} GB` : `${Math.round(b / 1e6)} MB`);
    const mv = p.kept.moving || {};
    $("kept-info").textContent = `Kept deconvolutions: ${gb(p.kept.bytes)} of at most ${gb(p.kept.limit)}`
      + (mv.running ? ` · moving to the new folder: ${gb(mv.done)} of ${gb(mv.total)}…` : "")
      + (p.kept.free != null && p.kept.free < p.kept.reserve ? ` · the disk has only ${gb(p.kept.free)} free: nothing new is kept (at least ${gb(p.kept.reserve)} is left free)` : "");
  $("kept-info").classList.toggle("warn", p.kept.free != null && p.kept.free < p.kept.reserve);
    $("kept-info").title = p.kept.folder;
    $("kept-clear").disabled = !p.kept.bytes || mv.running;
    keptState = p.kept;
    if (document.activeElement !== $("kept-gb")) $("kept-gb").value = p.kept.gb ?? "";
    $("kept-folder").value = p.kept.folder; $("kept-folder").title = p.kept.own_folder ? p.kept.folder : `${p.kept.folder} (the default)`;
    $("kept-default").disabled = !p.kept.own_folder || mv.running; $("kept-choose").disabled = !!mv.running;
    clearTimeout(keptTimer);
    if (mv.running) keptTimer = setTimeout(() => { if (!$("page-settings").hidden) loadProgram(); }, 2000);
    $("program-about").replaceChildren(el("b", { textContent: `Foci Analyzer ${p.version}` }), p.build ? ` (${p.build})` : "",
      ` · Python ${p.app_python} · the window keeps its state in ${p.home}`);
    status("");
  } catch (e) { status(e.message, true); }
}

// ---- environments with networks elsewhere on this computer (another Foci Analyzer, conda), to use instead of installing
const NET_LABEL = { cellpose: "Cellpose 3", cellpose4: "Cellpose 4", stardist: "StarDist", instanseg: "InstanSeg", spotiflow: "Spotiflow", trackastra: "Trackastra" };
let envFound = null, envSearched = false;
async function searchEnvs(body) {
  status(body.browse ? "Choose the folder…" : "Looking for environments with networks on this computer…", false, -1);
  try {
    const r = await apiChoosing("/api/program/search", body);
    if (r.canceled) { status(""); return; }
    envFound = r;
    status(r.found.length ? `${r.found.length} environments with networks found` : `No environments with networks found${r.folder ? ` in ${r.folder}` : ""}`);
    if (envRedraw) envRedraw(); else loadProgram();
  } catch (e) { status(e.message, true); }
}
function envFinder(p, inputs, apply) {
  // nothing installed here: look for networks elsewhere once, so a new user sees them without asking
  if (!envSearched && !envFound && !p.networks.some((n) => n.version) && !p.install.running) { envSearched = true; setTimeout(() => searchEnvs({}), 0); }
  const used = new Set(p.networks.map((n) => n.python));
  const use = (e, only) => {  // the networks of this environment (or one of them) from now on come from it
    for (const net of only ? [only] : Object.keys(e.networks)) if (inputs[net]) inputs[net].value = e.folder;
    apply();
  };
  const rows = (envFound?.found || []).map((e) => el("tr", {},
    el("td", { class: "path", textContent: e.folder, title: e.python }), el("td", { textContent: e.where }),
    el("td", {}, ...Object.entries(e.networks).map(([net, v]) => el("button", { class: "chip", textContent: `${NET_LABEL[net] || net} ${v}`,
      title: `Use ${NET_LABEL[net] || net} from this environment`, onclick: () => use(e, net) }))),
    el("td", {}, used.has(e.python) ? el("span", { class: "muted", textContent: "in use" })
      : el("button", { textContent: "Use", title: "Use all its networks from this environment", onclick: () => use(e) }))));
  return el("div", { class: "env-finder", id: "env-finder" },
    el("div", { class: "row" },
      el("button", { textContent: "Find environments", title: "Look for environments with networks on this computer: other Foci Analyzer installations and conda environments", onclick: () => searchEnvs({}) }),
      el("button", { textContent: "Look in a folder…", title: "Choose a folder: an environment, or a folder that holds environments", onclick: () => searchEnvs({ browse: true }) }),
      el("button", { textContent: "Check versions", title: "Check the version and graphics card of every network again", onclick: () => loadProgram({ ask_again: true }) }),
      helpIcon("Instead of installing the networks for every user, use them from another environment: for example a Foci Analyzer installed once with its networks in a shared folder (D:/FociAnalyzer) on a server, or a conda environment with Cellpose. Use takes all networks of that environment; a network button takes only that one. When a network is found in several environments, choose the one you want.")),
    rows.length ? el("table", { class: "env-table" }, el("thead", {}, el("tr", {}, ["Environment", "Found in", "Networks (click one to use only that)", ""].map((h) => el("th", { textContent: h })))),
      el("tbody", {}, ...rows)) : envFound ? el("div", { class: "muted", textContent: `No environments with networks found${envFound.folder ? ` in ${envFound.folder}` : " on this computer"}.` }) : "");
}

// ---- newer networks and PyTorch for the environments installed with the program (install.py --check-upgrades)
const PKG_LABEL = { cellpose: "Cellpose", "instanseg-torch": "InstanSeg", spotiflow: "Spotiflow", trackastra: "Trackastra",
  stardist: "StarDist", csbdeep: "CSBDeep", torch: "PyTorch" };
const pkgText = (pkg, v) => pkg !== "torch" ? `${PKG_LABEL[pkg] || pkg} ${v}`
  : `PyTorch ${v.split("+")[0]}${/\+cu(\d+)(\d)$/.test(v) ? ` (CUDA ${v.replace(/.*\+cu(\d+)(\d)$/, "$1.$2")})` : v.includes("+cpu") ? " (CPU processor)" : ""}`;
const pkgList = (versions) => Object.entries(versions).map(([k, v]) => pkgText(k, v)).join(", ");
let upgradeWait = null;
function upgradesBox(p) {
  const u = p.upgrades;
  if (!p.can_install || !u) return el("div", { id: "upgrades", hidden: true });
  if (u.state === "idle" && !p.install.running) api("/api/program/upgrades", {}).then(() => watchUpgrades()).catch(() => {});
  else if (u.state === "checking") watchUpgrades();
  const again = el("button", { class: "link", textContent: "Look again", onclick: async () => {
    try { await api("/api/program/upgrades", { again: true }); watchUpgrades(); } catch (e) { status(e.message, true); } } });
  const box = el("div", { id: "upgrades" }, el("h3", { textContent: "Newer versions" }));
  if (u.state === "idle" || u.state === "checking") {
    box.append(el("p", { class: "muted", textContent: "Looking for newer versions of the networks and PyTorch…" }));
    return box;
  }
  if (u.state === "done" && !u.envs.length) return el("div", { id: "upgrades", hidden: true });  /* none installed with the program */
  if (u.state === "error") { box.append(el("p", { class: "muted" }, `Could not look for newer versions (${u.error}). `, again)); return box; }
  const rows = u.envs.filter((e) => Object.keys(e.upgrade).length || Object.keys(e.setup).length);
  if (!rows.length) {
    box.append(el("p", { class: "muted" }, `The networks and PyTorch are the newest that fit ${u.gpu ? `the ${u.gpu}` : "this computer"}. `, again));
    return box;
  }
  const busy = p.install.running;
  box.append(el("table", { class: "env-table" }, el("tbody", {}, rows.map((e) => el("tr", {},
    el("td", { textContent: e.label }),
    el("td", { textContent: Object.keys(e.upgrade).length ? `${pkgList(e.upgrade)} (now ${pkgList(Object.fromEntries(Object.keys(e.upgrade).map((k) => [k, e.now[k]])))})` : "up to date" }),
    el("td", {}, Object.keys(e.upgrade).length ? el("button", { textContent: "Upgrade", disabled: busy,
      title: "Download and install the newer versions (a few GB); the versions from before come back if the networks fail",
      onclick: async () => {
        const shared = ["networks-env", "models-env"].includes(e.env) ? "\n\nCellpose 3, InstanSeg, Spotiflow and Trackastra share this environment: all of them get the newer PyTorch." : "";
        if (await ask(`Upgrade ${e.label} to ${pkgList(e.upgrade)}?${shared}\n\nResults can differ slightly with other versions.`, { ok: "Upgrade" }))
          installNetwork(e.env, e.label, { action: "upgrade", env: e.env });
      } }) : "",
    Object.keys(e.setup).length ? el("button", { textContent: "Back to the setup's versions", disabled: busy, title: pkgList(e.setup),
      onclick: async () => { if (await ask(`Put back ${pkgList(e.setup)} for ${e.label}?`, { ok: "Put back" })) installNetwork(e.env, e.label, { action: "back", env: e.env }); } }) : ""))))),
    el("p", { class: "muted" }, "Newer versions of the same Cellpose (3 or 4); PyTorch the newest that fits ", u.gpu ? `the ${u.gpu}` : "this computer",
      ". TensorFlow (StarDist) stays: newer ones are much slower on Windows. ", again));
  return box;
}
function watchUpgrades() {
  clearTimeout(upgradeWait);
  upgradeWait = setTimeout(async () => {
    try {
      const p = await (await api("/api/program")).json();
      if (p.upgrades.state === "checking") { watchUpgrades(); return; }
      $("upgrades")?.replaceWith(upgradesBox(p));
    } catch { /* the page shows the last state */ }
  }, 2000);
}

async function installNetwork(name, label, body = { network: name }) {
  try { await api("/api/program/install", body); } catch (e) { status(e.message, true); return; }
  const poll = async () => {
    try {
      const st = await (await api("/api/program/install")).json();
      const log = $(name === "bioformats" ? "bioformats-log" : "program-log");
      if (log) { log.hidden = false; log.textContent = st.lines.join("\n"); log.scrollTop = log.scrollHeight; }
      if (st.running) { status(`Installing ${label}… ${st.lines.at(-1) || ""}`, false, -1); setTimeout(poll, 1500); return; }
      status(st.ok ? `${label} is installed` : `Installing ${label} failed: see the messages on the Preferences page`, !st.ok);
      tellDone(st.ok ? `${label} is installed` : `Installing ${label} failed`, st.ok ? "Foci Analyzer can use it now." : "See the messages on the Preferences page.");
      loadProgram();
      if (st.ok && name === "bioformats") scan();  // the files that needed it are images now
    } catch (e) { status(e.message, true); }
  };
  loadProgram().then(poll);
}
// the kept deconvolutions: at most how many GB, and in which folder (what is kept can move along)
let keptState = null, keptTimer = 0;
$("kept-gb").onchange = (e) => loadProgram({ cache_gb: e.target.value === "" ? null : Number(e.target.value) });
async function keptFolder(folder) {
  const size = keptState ? keptState.bytes : 0;
  let move = true;
  if (size > 0) {
    const gb = (b) => (b >= 1e9 ? `${(b / 1e9).toFixed(1)} GB` : `${Math.round(b / 1e6)} MB`);
    const r = await chooseWay(`${gb(size)} of deconvolutions is kept in ${keptState.folder}.`, { title: "Kept deconvolutions in another folder", ok: "Change the folder",
      options: [{ value: "move", on: true, label: "Move them along", detail: "They are moved in the background; until then a deconvolution not moved yet is computed again when needed." },
        { value: "leave", label: "Leave them", detail: "They stay where they are (Clear first to remove them) and the new folder starts empty." }] });
    if (!r) return;
    move = r.value === "move";
  }
  loadProgram({ cache_dir: folder, move });
}
$("kept-choose").onclick = async () => { const p = await pick("folder"); if (p && p[0]) keptFolder(p[0]); };
$("kept-default").onclick = () => keptFolder("");
$("opt-apply").onclick = () => loadProgram({ gpu: $("opt-gpu").checked, workers: parseInt($("opt-workers").value, 10) || 0 });

// The program stopped without this window (closed by the setup, or ended otherwise): say so instead of a window
// that no longer answers, and load the window again as soon as Foci Analyzer runs again.
let leaving = false;
setInterval(() => {
  if (leaving) return;
  fetch("/api/activity", { headers: { "X-Token": window.TOKEN }, cache: "no-store" }).then((r) => {
    if (r.status === 403) reloadOnce();  /* another program by now: load its window */
  }).catch(() => {
    if (leaving) return;
    leaving = true;
    document.body.replaceChildren(el("div", { style: "margin:60px auto;max-width:560px;font-size:16px;line-height:1.5" },
      el("p", { textContent: "Foci Analyzer has stopped (for example closed by its setup, or because of a problem)." }),
      el("p", { style: "color:var(--muted)", textContent: "Start Foci Analyzer again to go on where you were." })));
    const back = () => fetch("/", { cache: "no-store" }).then((r) => { if (r.ok) location.reload(); else setTimeout(back, 1000); }).catch(() => setTimeout(back, 1000));
    back();
  });
}, 3000);

// Full screen: the button, the menu and F11.
function toggleFullscreen() {
  if (document.fullscreenElement) document.exitFullscreen().catch(() => {});
  else document.documentElement.requestFullscreen().catch((e) => status(`Full screen is not possible here: ${e.message}`, true));
}
$("fullscreen").onclick = toggleFullscreen;
document.addEventListener("fullscreenchange", () => { $("fullscreen").textContent = document.fullscreenElement ? "Exit full screen" : "Full screen"; });
document.addEventListener("keydown", (e) => {
  if (e.key === "F11" && !e.ctrlKey && !e.metaKey && !e.altKey) { e.preventDefault(); toggleFullscreen(); }
});

// ---------------------------------------------------------------- updates (updates.py)
let U = null, updateLater = false;
/* Release notes (Markdown as in CHANGELOG.md) as paragraphs and lists: lines that continue an item or a paragraph
   join it, so the text wraps to the window instead of at the line ends of the file. */
function releaseNotes(md) {
  const out = [];
  let list = null, last = null;
  const plain = (s) => s.replace(/\*\*|`/g, "");
  for (const raw of md.replace(/\r/g, "").replace(/^#+\s*v?[\d.]+[^\n]*\n+/, "").split("\n")) {
    const line = raw.trim();
    if (!line) { last = null; list = null; continue; }
    const head = line.match(/^#+\s*(.*)/), item = line.match(/^[-*]\s+(.*)/);
    if (head) { out.push(el("h3", { textContent: plain(head[1]) })); list = last = null; }
    else if (item) {
      if (!list) out.push(list = el("ul"));
      list.append(last = el("li", { textContent: plain(item[1]) }));
    } else if (last) last.textContent += " " + plain(line);
    else { out.push(last = el("p", { textContent: plain(line) })); list = null; }
  }
  return out;
}

function renderUpdate(u) {
  U = u;
  $("upd-auto").checked = u.check;
  const when = u.last_check ? new Date(u.last_check * 1000).toLocaleString() : "not yet";
  const what = u.newer ? `Version ${u.latest.version} is available.` : u.latest ? "This is the newest version." : u.last_check ? "No release was found on GitHub." : "";
  $("upd-info").replaceChildren(`You have Foci Analyzer ${u.current}. Last check: ${when}. ${what} `,
    u.newer ? el("button", { textContent: "Show the new version…", onclick: () => showUpdate(true) }) : "",
    el("div", { class: "links" }, el("a", { href: `https://github.com/${u.repository || "BioImaging-NKI/Foci-analyzer"}`, target: "_blank", rel: "noopener", textContent: "Foci Analyzer on GitHub" }),
      " (releases, questions and problems) · ",
      el("a", { href: "https://bioimaging-nki.github.io/Foci-analyzer/", target: "_blank", rel: "noopener", textContent: "User manual" })));
}
function showUpdate(asked) {
  if (!U || !U.newer || (!asked && (!U.show || updateLater))) return;
  const d = $("upd-dialog");
  const choose = async (choice) => {
    d.hidden = true;
    if (choice === "later") { updateLater = true; return; }
    try { renderUpdate(await (await api("/api/update/choice", { choice })).json()); } catch (e) { status(e.message, true); }
  };
  const go = U.can_update ? el("button", { class: "primary", textContent: "Update now", onclick: startUpdate })
    : el("a", { href: U.latest.page, target: "_blank", rel: "noopener", textContent: "Open the release page" });
  d.replaceChildren(el("div", { class: "dialog-box" },
    el("h2", { textContent: `Foci Analyzer ${U.latest.version} is available` }),
    el("p", { class: "muted", textContent: `You have ${U.current}.${U.latest.date ? ` Released ${U.latest.date}.` : ""} ` + (U.can_update
      ? "Updating takes a few minutes; Foci Analyzer then starts again. Your settings, experiment, results and networks stay."
      : "This copy was not installed with the setup (a developer's copy): update it with git pull.") }),
    el("div", { class: "notes" }, ...releaseNotes(U.latest.notes || "No release notes.")),
    el("div", { class: "row" }, go,
      el("button", { textContent: "Later", title: "Ask again the next time Foci Analyzer starts", onclick: () => choose("later") }),
      el("button", { textContent: "Not for a week", onclick: () => choose("week") }),
      el("button", { textContent: "Skip this version", title: "Only a version newer than this one is offered again", onclick: () => choose("skip") }))));
  d.hidden = false;
}
async function loadUpdate() {
  try { renderUpdate(await (await api("/api/update")).json()); showUpdate(false); } catch { /* not important */ }
}
async function startUpdate() {
  $("upd-dialog").hidden = true;
  if (S.batch.running) { status("An analysis is running: wait for it or stop it, then update.", true); return; }
  try { await api("/api/update/start", {}); } catch (e) { status(e.message, true); return; }
  leaving = true;  /* the update has its own waiting */
  const poll = async () => {
    let u;
    try { u = await (await api("/api/update")).json(); } catch { waitForUpdater(); return; }
    if (u.state === "failed") { status(`The update failed: ${u.error}`, true); return; }
    if (u.state === "restarting") { status("Foci Analyzer stops for the update…", false, -1); setTimeout(waitForUpdater, 1000); return; }
    status(`Downloading Foci Analyzer ${U.latest.version}…`, false, u.total ? u.done / u.total : -1);
    setTimeout(poll, 500);
  };
  poll();
}
function waitForUpdater() {  /* the page of the updater, or already the new window: anything but this program */
  fetch("/", { cache: "no-store" }).then((r) => r.text()).then((t) => {
    if (t.indexOf("(updating)") >= 0 || t.indexOf(window.TOKEN) < 0) location.reload(); else setTimeout(waitForUpdater, 1000);
  }).catch(() => setTimeout(waitForUpdater, 1000));
}
$("upd-auto").onchange = async () => { try { renderUpdate(await (await api("/api/update/choice", { check: $("upd-auto").checked })).json()); } catch (e) { status(e.message, true); } };
$("upd-check").onclick = async () => {
  status("Looking for a newer version on GitHub…", false, -1);
  try {
    renderUpdate(await (await api("/api/update/check", {})).json());
    status(U.newer ? `Foci Analyzer ${U.latest.version} is available` : "This is the newest version");
    if (U.newer) showUpdate(true);
  } catch (e) { status(e.message, true); }
};

// ---------------------------------------------------------------- the problem report (Preferences page)
async function problemReport() {
  status("Collecting the problem report (asks the networks and the graphics card)…", false, -1);
  const text = await (await api("/api/report")).text();
  status("");
  return text;
}
$("report-save").onclick = async () => {
  try {
    const text = await problemReport(), name = `foci-analyzer-report-${new Date().toISOString().slice(0, 16).replace(/[T:]/g, "-")}.txt`;
    if (!shell) throw new Error("Saving needs the window of Foci Analyzer: use Copy instead");
    const path = await shell.saveText(name, text);
    status(path ? `Saved ${path}: read it, then send it to whoever helps you` : "");
  } catch (e) { status(e.message, true); }
};
$("report-copy").onclick = async () => {
  try { await navigator.clipboard.writeText(await problemReport()); status("The problem report is on the clipboard: paste it into an e-mail, an issue or an AI assistant"); }
  catch (e) { status(e.message, true); }
};
$("report-issue").onclick = () => {
  const body = "**What did you do, and what went wrong?**\n\n\n**What did you expect?**\n\n\n"
    + "**Problem report**: please save it (Settings > Problem report > Save report…) and drag the file into this box.\n";
  window.open(`https://github.com/${(U && U.repository) || "BioImaging-NKI/Foci-analyzer"}/issues/new?body=${encodeURIComponent(body)}`, "_blank", "noopener");
};

// ---------------------------------------------------------------- start
/* The first time the window opens (later it opens where it was, electron/main.js): as high as the screen and as wide
   as makes the viewer square. Then the window is shown: it waits for the page to be drawn. */
async function fitWindow() {
  if (!shell) return;
  const viewerBox = () => {  // the viewer of the Analyze page, also while another page is shown (no repaint in between)
    const pages = [...document.querySelectorAll(".page")], was = pages.map((p) => p.hidden);
    pages.forEach((p) => { p.hidden = p.id !== "page-analyze"; });
    const r = $("canvas-wrap").getBoundingClientRect();
    pages.forEach((p, i) => { p.hidden = was[i]; });
    return r;
  };
  let w = await shell.fit();  // null: it has a place already
  for (let i = 0; w && i < 4; i++) {  // again when the bar above the viewer wraps differently at the new width
    const r = viewerBox(), want = Math.round(w + r.height - r.width);
    if (i && Math.abs(want - w) < 4) break;
    const now = await shell.fit(want);
    if (i && now === w) break;  // not wider than the screen, nor narrower than the page needs
    w = now; await new Promise((ok) => setTimeout(ok, 150));
  }
  shell.reveal();
}

// ---------------------------------------------------------------- the Results window, next to this one
// What the Results page needs of this window, and may ask of it: the same when it is a window of its own
// (results-window.js), which then gets what the viewer shows as messages, and sends what it asks.
const forResults = {
  openCell: async (id, frame, x, y, width, z) => {  // from a clicked point on the Results page
    showPage("analyze");
    if (V.id !== id) await openImage(id);
    if (frame) setT(frame - 1);
    if (typeof z === "number" && V.info.slices > 1) {  // a focus found in 3D: its slice (z is in µm)
      V.mode = "slice"; setZ(Math.round(z / (zSpacing() || V.info.pixel_size || 1)));
    }
    if (x !== undefined) viewer.centerOn(x, y, width);
    if (!V.preview) runPreview();  // after centring: of a large image only the part around the cell is analyzed
  },
  // another run on the Results page: the marks in the settings and the checks in the image list follow it
  runChanged: () => refreshAnalyzed(),
  // Analyze the other n (a card on the Results page): the images of the experiment that analysis does not hold yet,
  // with its settings, added to it
  analyzeInto: async (r) => {
    if (!r.current) {
      if (!await ask(`Analyze the other ${imgs(r.missing.length)} with the settings of “${r.name}”? Its settings replace the current settings (save yours first with Save settings… on the Analyze page to keep them).`, { title: "Analyze with its settings", ok: "Analyze" })) return;
      try {
        const s = await (await api("/api/results/use-settings", { path: r.path })).json();
        settingsBefore = null; useAnalysisSettings(s);
      } catch (e) { status(e.message, true); return; }
    }
    await run(r.missing, r.last ? { how: "add" } : { how: "switch", path: r.path });
  },
  // the channels as the viewer shows them, for the pictures of the Cell card of the Results page (else its own)
  display: (id) => (V.id === id && V.info && V.ch && V.ch.length === V.info.channels ? displayForServer() : null),
  // of an image that is not open: how the viewer would show it on opening (its color choice, the contrast kept)
  look: () => ({ mode: colorMode(), picked: store("fa.colors") || {}, kept: store("fa.display") || null }),
  // the overlays as chosen in the viewer (also without a preview)
  overlays: () => {
    const on = [...Array(16).keys()].map((c) => c + 1).filter((c) => V.fociOn[c] !== false);
    return { cells: $("show-cells").checked, smooth: $("smooth").checked, coloc: $("show-coloc").checked, opacity: viewer.opacity,
      foci: $("show-foci").checked ? on : [], markers: $("show-markers").checked ? on : [], rings: viewer.rings, ring_size: viewer.ringSize,
      removed: removedShown };  // asks for a new picture after a cell was removed or restored (it is red then)
  },
  // the projection or slice the viewer shows (the slice only of that image)
  view: (id) => ({ mode: V.mode === "slice" ? "slice" : "mip", z: V.id === id && V.mode === "slice" ? V.z : null }),
  // its settings: the viewer shows what that run found in the image
  useSettings: (settings) => { settingsBefore = null; useAnalysisSettings(settings); },
  // its images: the experiment of that analysis (Experiment page), and its settings
  useImages: (state) => {
    const { settings, missing, ...experiment } = state;
    Object.assign(S, experiment); renderConditions(); renderImages(); renderHead();
    if (V.id && !S.images.some((i) => i.id === V.id)) closeImage();
    settingsBefore = null; useAnalysisSettings(settings);
  },
};
initResults(forResults);
window.FA = { viewer, V, S };  // for looking at the state from the developer tools, and for the tools of the manual
$("results-window").onclick = () => openResultsWindow();
function openResultsWindow() {
  if (!shell) return;
  shell.openResults();
  if (!$("page-results").hidden) showPage("analyze");  // the graphs there, the images here
}
let toldView = "";
function tellView(again) {  // what the viewer shows (channels, overlays, slice), for the pictures of the Cell card
  if (!resultsApart) return;
  const message = { type: "view", id: V.id, display: V.id ? forResults.display(V.id) : null, look: forResults.look(), overlays: forResults.overlays(), view: forResults.view(V.id) };
  const text = JSON.stringify(message);
  if (text !== toldView || again) { toldView = text; tellWindows(message); }
}
setInterval(tellView, 500);
onWindows((m) => {
  if (m.type === "hello") tellView(true);  // the Results window has opened (or was loaded again)
  if (m.type !== "ask" || !Object.hasOwn(forResults, m.what)) return;
  if (shell) shell.raiseMain(m.what !== "openCell" && m.what !== "runChanged");
  forResults[m.what](...m.args);
});

// ---------------------------------------------------------------- the menu bar and closing (electron/main.js)
// A choice in the menu: the same as the button on the page
function press(id) {
  const b = $(id);
  if (b.disabled) status(b.title || "Not possible now", true); else b.click();
}
const COMMANDS = {
  "page-experiment": () => showPage("experiment"), "page-analyze": () => showPage("analyze"), "page-results": () => showPage("results"), "page-settings": () => showPage("settings"),
  "new-experiment": () => { showPage("experiment"); press("home-new"); },
  "all-experiments": () => { showPage("experiment"); showHome(true); },
  "open-experiment": () => { showPage("experiment"); press("home-open"); },
  "open-images": () => { showPage("experiment"); showHome(false); press("quick-files"); },
  "open-folder": () => { showPage("experiment"); showHome(false); press("quick-folder"); },
  "load-settings": () => { showPage("analyze"); press("load-settings"); },
  "save-settings": () => press("save-settings"),
  "save-view": () => { showPage("analyze"); if (V.id) press("save-view"); else status("Open an image first", true); },
  "open-recent": (results) => { showPage("experiment"); openExperiment({ results }); },
  "results-folder": async () => { try { await api("/api/results/open", {}); } catch (e) { status(e.message, true); } },
  "results-window": () => openResultsWindow(),
  "analyze-now": () => { showPage("analyze"); if (V.id) press("analyze-now"); else status("Choose an image first", true); },
  "analyze-all": () => { showPage("analyze"); press("run"); },
  "analyze-chosen": () => selectedImages("analyze-chosen"),
  "leave-out": () => selectedImages("leave-out"), "take-in": () => selectedImages("take-in"), "remove-images": () => selectedImages("remove-images"),
  "show-file": () => showFile(false), "open-file": () => showFile(true),
  "show-log": async () => { try { await api("/api/show", { what: "log" }); } catch (e) { status(e.message, true); } },
  "clear-cells": () => { showPage("analyze"); V.multi.clear(); selectCell(0, null); },
  "whats-new": () => whatsNew(),
  stop: () => { if ($("cancel").hidden) status("Nothing is being analyzed"); else press("cancel"); },
  keys: () => { showPage("analyze"); $("keys").open = true; },
  "check-updates": () => { showPage("settings"); press("upd-check"); },
  report: () => { showPage("settings"); $("report-save").scrollIntoView({ block: "center" }); $("report-save").focus(); },
  fullscreen: () => toggleFullscreen(),
  undo: () => undoCommand(false), redo: () => undoCommand(true),
  "theme-dark": () => setTheme("dark"), "theme-light": () => setTheme("light"), "theme-auto": () => setTheme("auto"),
};
// Images > the selected images: as the buttons above the images on the Experiment page
function selectedImages(id) {
  showPage("experiment");
  if (!chosen.size) status("Select images first: tick them on the Experiment page", true);
  else if ($(id).hidden) status(id === "take-in" ? "None of the selected images is left out" : "The selected images are left out already", true);
  else press(id);
}
// Images > Show / Open the image file: the image in the viewer, or else the one selected image
async function showFile(open) {
  const id = V.id || (chosen.size === 1 ? [...chosen][0] : "");
  if (!id) { status("Open an image first, or select one on the Experiment page", true); return; }
  try { await api("/api/show", { what: "image", id, open }); } catch (e) { status(e.message, true); }
}
// a key of the Analyze page chosen in the menu (View, Images, Edit): as if it was pressed there
function menuKey(k) {
  showPage("analyze");
  const entry = KEYS.find((x) => x.keys.includes(k));
  if (!entry) return;
  if (!V.id && !["l", "pageup", "pagedown"].includes(k)) status("Open an image first", true);
  else if (entry.when && !entry.when()) status("Not possible for this image", true);
  else entry.act(k);
}
// what the menu shows: the boxes of the overlays, Live and the channels ticked or not; what this image has
const MENU_BOXES = { c: "show-cells", f: "show-foci", m: "show-markers", d: "rings", n: "show-numbers", t: "show-tracks", e: "smooth", o: "show-coloc", l: "live" };
let toldMenu = "";
function tellMenu() {
  const checked = {}, enabled = {}, visible = {};
  for (const [k, id] of Object.entries(MENU_BOXES)) checked[`key-${k}`] = $(id).checked;
  enabled["key-t"] = !$("tracks-wrap").hidden; enabled["key-o"] = !$("coloc-wrap").hidden;
  for (let c = 1; c <= 9; c++) {
    const ch = (V.ch || [])[c - 1];
    checked[`key-${c}`] = !!(ch && ch.on); enabled[`key-${c}`] = !!ch; visible[`key-${c}`] = c === 1 || !!ch;
  }
  const frames = hasFrames(), slices = !!(V.info && V.info.slices > 1);
  for (const k of ["arrowleft", "arrowright", " "]) enabled[`key-${k}`] = frames;
  for (const k of ["arrowup", "arrowdown", "p"]) enabled[`key-${k}`] = slices;
  const state = { checked, enabled, visible }, text = JSON.stringify(state);
  if (text !== toldMenu) { toldMenu = text; shell.menuState(state); }
}
function tellRecent(r) {
  if (shell && r && r.experiments) shell.recent(r.experiments.map((x) => ({ name: x.name, results: x.results, found: x.found })));
}
async function refreshRecent() {
  if (shell) try { tellRecent(await (await api("/api/experiments")).json()); } catch { /* the menu keeps the list it had */ }
}
// Help > What's new: the changes of this version, from CHANGELOG.md
async function whatsNew() {
  let r;
  try { r = await (await api("/api/whats-new")).json(); } catch (e) { status(e.message, true); return; }
  const inline = (t) => t.split(/(\*\*[^*]+\*\*|\*[^*]+\*|`[^`]+`)/).map((x) =>
    x.startsWith("**") ? el("b", { textContent: x.slice(2, -2) }) : x.startsWith("*") && x.length > 2 ? el("i", { textContent: x.slice(1, -1) })
      : x.startsWith("`") && x.length > 2 ? el("code", { textContent: x.slice(1, -1) }) : x);
  const body = (text) => {
    const blocks = [];
    for (const line of text.split("\n")) {
      if (!line.trim()) blocks.push(null);
      else if (line.startsWith("- ")) blocks.push({ li: true, text: line.slice(2) });
      else if (blocks.length && blocks[blocks.length - 1]) blocks[blocks.length - 1].text += ` ${line.trim()}`;
      else blocks.push({ li: false, text: line.trim() });
    }
    const out = [];
    for (const b of blocks.filter(Boolean)) {
      if (b.li) { if (!out.length || out[out.length - 1].tagName !== "UL") out.push(el("ul")); out[out.length - 1].append(el("li", {}, ...inline(b.text))); }
      else out.push(el("p", {}, ...inline(b.text)));
    }
    return out;
  };
  const sections = r.sections.length ? r.sections.flatMap((x) => [el("h3", { textContent: x.title === "Unreleased" ? "Not released yet" : `Version ${x.title}` }), ...body(x.text)])
    : [el("p", { textContent: `Foci Analyzer ${r.version}: the list of changes is not found.` })];
  const ok = el("button", { class: "primary", textContent: "OK" });
  const box = el("dialog", { class: "ask whats-new" }, el("h2", { textContent: "What's new" }), el("div", { class: "scroll" }, ...sections),
    el("div", { class: "ask-buttons" }, el("a", { href: "https://github.com/BioImaging-NKI/Foci-analyzer/blob/main/CHANGELOG.md", target: "_blank", textContent: "All changes" }), ok));
  const done = () => { box.close(); box.remove(); };
  ok.onclick = done; box.oncancel = (e) => { e.preventDefault(); done(); }; box.onclick = (e) => { if (e.target === box) done(); };
  document.body.append(box); box.showModal(); ok.focus();
}
function undoCommand(redo) {  // in a text box: of the typing; else of removing cells
  const a = document.activeElement, typing = a && (a.tagName === "TEXTAREA" || (a.tagName === "INPUT" && ["text", "number"].includes(a.type)));
  if (typing) shell.undoText(redo);
  else if ($("page-analyze").hidden) status(`Nothing to ${redo ? "redo" : "undo"} on this page`);
  else undoCells(redo);
}
const DURING_QUESTION = ["fullscreen", "theme-dark", "theme-light", "theme-auto", "undo", "redo"];
if (shell) {
  shell.onCommand((name, ...args) => {
    const keyed = typeof name === "string" && name.startsWith("key:");
    if (leaving || (!COMMANDS[name] && !keyed) || (document.querySelector("dialog[open]") && !DURING_QUESTION.includes(name))) return;
    if (keyed) menuKey(name.slice(4)); else COMMANDS[name](...args);
  });
  setInterval(tellMenu, 500);
  refreshRecent();
  shell.onResults((open) => {
    resultsApart = open;
    if (!open) reloadChoices();  // its graphs and choices, when the page is shown here again
  });
  shell.resultsOpen().then((open) => { resultsApart = open; });
  let asking = false;
  shell.onClosing(async () => {
    shell.closingSeen();
    if (asking) return;
    asking = true;
    try { if (leaving || await mayClose()) shell.close(); } finally { asking = false; }
  });
}
// Closing the window stops Foci Analyzer: while something runs, that is asked first
async function mayClose() {
  let b = S.batch || {}, installing = false;
  try {
    b = await (await api("/api/batch")).json();
    installing = (await (await api("/api/program/install")).json()).running;
  } catch { return true; }  // the program has stopped already
  if (b.running && !b.stop) {
    const way = await chooseWay(`${b.done} of ${b.total} images are analyzed.`, { title: "An analysis is running", ok: "Close", options: [
      { value: "go", label: "Finish the analysis without the window", detail: "Foci Analyzer stops when it is done. Starting Foci Analyzer again before that brings the window back." },
      { value: "stop", label: "Stop the analysis", detail: "The images analyzed so far are kept in the analysis; the others can be analyzed later." }] });
    if (!way) return false;
    if (way.value === "go") { shell.hide(); return false; }
    await api("/api/batch/stop", {}).catch(() => {});
  } else if (installing) {
    return ask("An installation is running (see the Preferences page). It is finished first; then Foci Analyzer stops.", { title: "Close Foci Analyzer?", ok: "Close" });
  }
  return true;
}
(async () => {
  try {
    Object.assign(S, await (await api("/api/state")).json());
    if (!S.conditions.length) S.conditions.push({ name: "Condition 1", folders: [], pattern: "*", recursive: false });
    S.loaded = true;  // from now on the selection follows the image list
    renderConditions(); renderImages(); renderSettings(); syncMode(); showProgress(S.batch); renderHead();
    if (S.batch.running) poll();
    // no experiment open: the list of experiments (when there are any)
    if (!S.images.length && !S.conditions.some((c) => c.folders.length)) {
      const list = await (await api("/api/experiments")).json().catch(() => ({ experiments: [] }));
      if (list.experiments.length) showHome(true);
    }
  } catch (e) { status(e.message, true); }
  fitWindow().catch(() => shell && shell.reveal());
  /* the check runs in the background on the server (at start, and when asked here, at most every 6 hours) */
  loadUpdate(); setTimeout(loadUpdate, 20000); setInterval(loadUpdate, 3600 * 1000);
  /* the program stops with the window (cli.py). When it cannot see that (a page that another process shows): a minute
     after this goodbye, or 12 hours after the last word */
  const alive = () => api("/api/alive").catch(() => {});
  setInterval(alive, 30000);
  addEventListener("pagehide", () => { if (!leaving) navigator.sendBeacon(`/api/bye?token=${encodeURIComponent(window.TOKEN)}`); });
})();

$("kept-clear").onclick = async () => {
  try { const r = await (await api("/api/program/clear-kept", {})).json(); status(`Removed the kept deconvolutions (${Math.round(r.freed / 1e6)} MB)`); loadProgram(); } catch (e) { status(e.message, true); }
};
