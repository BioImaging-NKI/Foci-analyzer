// The Results page in a window of its own (View > Results in a window of its own), next to the main window with the
// images: results.js in the same page (app.html) with everything else hidden. What the viewer shows comes from the
// main window as messages; a click on a cell, or a choice that changes the experiment or the settings, goes to it.

import { $, shell, status, reloadOnce, onWindows, tellWindows } from "./util.js";
import { initResults, loadResults, lookChanged } from "./results.js";

document.body.classList.add("apart");
for (const p of document.querySelectorAll(".page")) p.hidden = p.id !== "page-results";

let shown = { id: null, display: null, look: null, overlays: null, view: { mode: "mip", z: null } };  // what the viewer shows
const ask = (what) => (...args) => tellWindows({ type: "ask", what, args });
initResults({
  openCell: ask("openCell"), runChanged: ask("runChanged"), analyzeInto: ask("analyzeInto"), useSettings: ask("useSettings"), useImages: ask("useImages"),
  display: (id) => (shown.id === id ? shown.display : null),
  look: () => shown.look,
  overlays: () => shown.overlays,
  view: (id) => ({ mode: shown.view.mode, z: shown.id === id ? shown.view.z : null }),
});

let timer = 0;
onWindows((m) => {
  if (m.type === "view") {
    const before = JSON.stringify([shown.display, shown.look, shown.overlays]);
    shown = m;
    if (JSON.stringify([m.display, m.look, m.overlays]) !== before) lookChanged();
  } else if (m.type === "results") {  // an analysis is done, cells were removed, another experiment, …
    clearTimeout(timer);
    timer = setTimeout(loadResults, 400);
  }
});
tellWindows({ type: "hello" });
loadResults();

function toggleFullscreen() {
  if (document.fullscreenElement) document.exitFullscreen().catch(() => {}); else document.documentElement.requestFullscreen().catch(() => {});
}
$("fullscreen").onclick = toggleFullscreen;
document.addEventListener("fullscreenchange", () => { $("fullscreen").textContent = document.fullscreenElement ? "Exit full screen" : "Full screen"; });
document.addEventListener("keydown", (e) => { if (e.key === "F11") { e.preventDefault(); toggleFullscreen(); } });
if (shell) {
  shell.onCommand((name) => {  // the menu, in this window
    if (name === "fullscreen") toggleFullscreen();
    if (name === "undo" || name === "redo") shell.undoText(name === "redo");
  });
}

// The program stopped: it says so in the main window; here only the status bar. It runs again: load the page again
setInterval(() => {
  fetch("/api/activity", { headers: { "X-Token": window.TOKEN }, cache: "no-store" }).then((r) => { if (r.status === 403) reloadOnce(); })
    .catch(() => status("Foci Analyzer has stopped", true));
}, 5000);
