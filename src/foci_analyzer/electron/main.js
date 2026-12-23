// The window of Foci Analyzer: Electron shows the page that the program (Python) serves on 127.0.0.1.
// Started by foci_analyzer/window.py with
//   electron <this folder> --url=http://127.0.0.1:8770/ --data=<folder> [--icon=<png or ico>] [--launcher=<exe>]
//            [--about=<text>] [--replace]
// The window belongs to the program: closing it stops the program (Python waits for this process to end).
// Nothing of the analysis is here: only the windows, the menu bar, the dialogs and the notices of the system.

const { app, BrowserWindow, Menu, Notification, dialog, ipcMain, nativeTheme, net, screen, session, shell } = require("electron");
const fs = require("fs");
const path = require("path");

const option = (name) => { const a = process.argv.find((x) => x.startsWith(`--${name}=`)); return a ? a.slice(name.length + 3) : ""; };
const flag = (name) => process.argv.includes(`--${name}`);
const URL0 = option("url") || "http://127.0.0.1:8770/";
const ORIGIN = new URL(URL0).origin;
const ICON = option("icon"), LAUNCHER = option("launcher"), ABOUT = option("about") || "Foci Analyzer";
const WINDOWS = process.platform === "win32", MAC = process.platform === "darwin";
const APP_ID = "NKI.FociAnalyzer";
const TOAST_CLSID = "{79274976-0A6F-4AF7-BC90-B00555BCF3E8}";
const HANDED_OVER = 87;  // the exit code when another window of this Foci Analyzer is there (window.py knows it)
const REPOSITORY = "https://github.com/BioImaging-NKI/Foci-analyzer";
const MANUAL = "https://bioimaging-nki.github.io/Foci-analyzer/";

app.setName("Foci Analyzer");
if (option("data")) app.setPath("userData", option("data"));
if (WINDOWS) {
  app.setAppUserModelId(APP_ID);
  // the one Electron registers for clicks on its notices (HKCU\Software\Classes\CLSID\…): a fixed one, which the
  // uninstaller removes (FociAnalyzer.iss), instead of a new random one
  app.setToastActivatorCLSID(TOAST_CLSID);
}
// the viewer draws with WebGL: also on a computer without a graphics card and over a remote desktop, where
// Chromium would otherwise refuse to draw in software. The only page shown is our own
app.commandLine.appendSwitch("enable-unsafe-swiftshader");

let main = null, results = null, splash = null;
let closing = false, hidden = false, askedToClose = null;

// ---------------------------------------------------------------- one window per Foci Analyzer (its data folder)
// --replace: the window that is there is of a program that has stopped (an update): it closes, this one takes over
async function alone() {
  for (let i = 0; i < (flag("replace") ? 60 : 1); i++) {
    if (app.requestSingleInstanceLock({ replace: flag("replace") })) return true;
    await new Promise((ok) => setTimeout(ok, 300));
  }
  return false;
}
app.on("second-instance", (_e, _argv, _dir, data) => {
  if (data && data.replace) { closing = true; app.quit(); return; }
  show(main || splash);
});
function show(win) {
  if (!win || win.isDestroyed()) return;
  hidden = false;
  if (win.isMinimized()) win.restore();
  win.show(); win.focus();
}

// ---------------------------------------------------------------- where the windows were
const STATE = () => path.join(app.getPath("userData"), "window.json");
let places = {};
function readPlaces() { try { places = JSON.parse(fs.readFileSync(STATE(), "utf8")) || {}; } catch { places = {}; } }
function writePlaces() { try { fs.mkdirSync(path.dirname(STATE()), { recursive: true }); fs.writeFileSync(STATE(), JSON.stringify(places)); } catch { /* not remembered */ } }
// the place of before, when enough of it is on a screen that is there now
function placeOf(name) {
  const p = places[name];
  if (!p || ![p.x, p.y, p.width, p.height].every(Number.isFinite)) return null;
  const on = screen.getAllDisplays().some(({ workArea: a }) => Math.min(p.x + p.width, a.x + a.width) - Math.max(p.x, a.x) >= 160
    && p.y >= a.y - 20 && p.y <= a.y + a.height - 80);
  return on ? p : null;
}
function remember(win, name) {
  let timer = 0;
  const save = () => {
    clearTimeout(timer); timer = 0;
    if (win.isDestroyed() || win.isMinimized() || win.isFullScreen() || !win.isVisible()) return;
    places[name] = { ...win.getNormalBounds(), maximized: win.isMaximized() };
    writePlaces();
  };
  const later = () => { clearTimeout(timer); timer = setTimeout(save, 600); };
  for (const e of ["resize", "move", "maximize", "unmaximize"]) win.on(e, later);
  win.on("close", () => { if (timer) save(); });
}

// ---------------------------------------------------------------- the windows
const background = () => (nativeTheme.shouldUseDarkColors ? "#14171d" : "#f4f5f7");
const page = (more = {}) => ({ preload: path.join(__dirname, "preload.js"), contextIsolation: true, sandbox: true, nodeIntegration: false,
  spellcheck: false, backgroundThrottling: false, autoplayPolicy: "no-user-gesture-required", ...more });

function dress(win, name) {
  remember(win, name);
  if (WINDOWS && LAUNCHER) {  // pinned to the taskbar, it starts Foci Analyzer (not Electron)
    win.setAppDetails({ appId: APP_ID, appIconPath: ICON || LAUNCHER, appIconIndex: 0, relaunchCommand: `"${LAUNCHER}"`, relaunchDisplayName: "Foci Analyzer" });
  }
  win.webContents.on("context-menu", (_e, p) => {  // copy and paste with the right mouse button
    const items = [];
    if (p.isEditable) items.push({ role: "cut", enabled: p.editFlags.canCut }, { role: "copy", enabled: p.editFlags.canCopy }, { role: "paste", enabled: p.editFlags.canPaste }, { role: "selectAll", label: "Select all" });
    else if (p.selectionText.trim()) items.push({ role: "copy" });
    if (items.length) Menu.buildFromTemplate(items).popup({ window: win });
  });
  win.webContents.on("render-process-gone", (_e, d) => {  // the page crashed (often the graphics driver): load it again
    if (d.reason !== "clean-exit" && !closing && !win.isDestroyed()) setTimeout(() => { if (!win.isDestroyed()) win.reload(); }, 500);
  });
}

// The starting window: small and without a frame, as long as the program loads (cli.STARTING)
function openSplash() {
  splash = new BrowserWindow({ width: 760, height: 460, frame: false, resizable: false, maximizable: false, fullscreenable: false, show: false,
    title: "Foci Analyzer", icon: ICON || undefined, backgroundColor: "#06080c", webPreferences: page() });
  splash.once("ready-to-show", () => { if (splash) splash.show(); });
  splash.on("closed", () => { splash = null; if (!main) { closing = true; app.quit(); } });
  splash.loadURL(URL0).catch(() => {});
}

let fitted = true, revealed = false;
function openMain() {
  if (main) return;
  const old = placeOf("main"), area = screen.getPrimaryDisplay().workArea;
  fitted = !!old; revealed = false;
  const size = old || { x: area.x + Math.round(area.width * 0.1), y: area.y, width: Math.round(area.width * 0.8), height: area.height };
  main = new BrowserWindow({ x: size.x, y: size.y, width: size.width, height: size.height, minWidth: 760, minHeight: 480, show: false,
    title: "Foci Analyzer", icon: ICON || undefined, backgroundColor: background(), webPreferences: page() });
  if (old && old.maximized) main.maximize();
  dress(main, "main");
  main.once("ready-to-show", () => setTimeout(reveal, 4000));  // the page says when it is drawn; not later than this
  main.on("close", (e) => {
    if (closing) return;
    e.preventDefault();  // the page asks first when an analysis is running; when it does not answer, close anyway
    if (askedToClose) return;
    main.webContents.send("closing");
    askedToClose = setTimeout(() => { askedToClose = null; closing = true; app.quit(); }, 3000);
  });
  main.on("query-session-end", () => { closing = true; });  // Windows is shut down
  main.on("closed", () => { main = null; closing = true; app.quit(); });
  main.loadURL(URL0).catch(() => {});
}
function reveal() {
  if (revealed || !main) return;
  revealed = true;
  main.show();
  if (splash) { const s = splash; splash = null; s.destroy(); }
}

function openResults() {
  if (results) { show(results); return; }
  const old = placeOf("results"), m = main.getBounds(), others = screen.getAllDisplays().filter((d) => d.id !== screen.getDisplayMatching(m).id);
  const a = others.length ? others[0].workArea : null;  // the first time: on the other screen, when there is one
  const size = old || (a ? { x: a.x + Math.round(a.width * 0.05), y: a.y + Math.round(a.height * 0.05), width: Math.round(a.width * 0.9), height: Math.round(a.height * 0.9) }
    : { x: m.x + 60, y: m.y + 60, width: Math.max(900, m.width - 120), height: Math.max(600, m.height - 120) });
  results = new BrowserWindow({ x: size.x, y: size.y, width: size.width, height: size.height, minWidth: 600, minHeight: 400, show: false,
    title: "Results - Foci Analyzer", icon: ICON || undefined, backgroundColor: background(), webPreferences: page() });
  if (old && old.maximized) results.maximize();
  dress(results, "results");
  results.once("ready-to-show", () => { if (results) results.show(); });
  results.on("closed", () => { results = null; if (main && !closing) main.webContents.send("results", false); });
  results.loadURL(`${URL0}?view=results`).catch(() => {});
  main.webContents.send("results", true);
}

// ---------------------------------------------------------------- only our own page; other links in the browser
const ours = (url) => { try { return new URL(url).origin === ORIGIN; } catch { return false; } };
function outside(url) { if (/^https:\/\//i.test(url)) shell.openExternal(url); }
app.on("web-contents-created", (_e, contents) => {
  contents.on("will-navigate", (e, url) => { if (!ours(url)) { e.preventDefault(); outside(url); } });  // also a file dropped beside its place
  contents.on("will-redirect", (e, url) => { if (!ours(url)) e.preventDefault(); });
  contents.on("will-attach-webview", (e) => e.preventDefault());
  contents.setWindowOpenHandler(({ url }) => { outside(url); return { action: "deny" }; });
});

// ---------------------------------------------------------------- what the page asks (preload.js)
const ASKS = {
  ready: () => openMain(),
  fit: (win, width) => {
    if (win !== main || fitted) return null;
    const a = screen.getDisplayMatching(main.getBounds()).workArea;
    if (Number.isFinite(width)) {
      const w = Math.round(Math.max(900, Math.min(a.width, width)));
      main.setBounds({ x: a.x + Math.round((a.width - w) / 2), y: a.y, width: w, height: a.height });
    }
    return main.getBounds().width;
  },
  reveal: () => reveal(),
  closingSeen: () => { clearTimeout(askedToClose); askedToClose = null; },
  close: (win) => { if (win === main) { closing = true; app.quit(); } else win.close(); },
  hide: () => { hidden = true; if (results) results.close(); if (main) main.hide(); },
  progress: (_win, f) => {
    if (!main) return;
    if (f === null || f === undefined) main.setProgressBar(-1); else main.setProgressBar(f < 0 ? 2 : Math.min(1, f));
  },
  notify: (_win, title, body) => {
    const leave = hidden;  // closed while the analysis ran: the program stops a little later, unless it is opened again
    if (leave) setTimeout(() => { if (hidden) { closing = true; app.quit(); } }, 60000);
    if (!leave && BrowserWindow.getFocusedWindow()) return false;
    if (main && !leave) { main.flashFrame(true); main.once("focus", () => { if (main) main.flashFrame(false); }); }
    if (noticesAllowed() && Notification.isSupported()) {
      const n = new Notification({ title: String(title), body: String(body), icon: ICON && !ICON.endsWith(".ico") ? ICON : undefined });
      n.on("click", () => show(main));
      n.show();
    }
    return true;
  },
  theme: (_win, name) => {
    nativeTheme.themeSource = name === "dark" || name === "light" ? name : "system";
    const item = menu && menu.getMenuItemById(`theme-${name}`);
    if (item) item.checked = true;
    for (const w of [main, results]) if (w) w.setBackgroundColor(background());
  },
  menuState: (win, state) => {
    if (win !== main || !state || typeof state !== "object") return;
    menuState = { checked: { ...state.checked }, enabled: { ...state.enabled }, visible: { ...state.visible } };
    applyMenuState();
  },
  recent: (win, list) => {
    if (win !== main || !Array.isArray(list)) return;
    const next = list.slice(0, 8).map((x) => ({ name: String(x.name || x.results), results: String(x.results), found: x.found !== false }));
    if (JSON.stringify(next) === JSON.stringify(recentList)) return;
    recentList = next;
    setMenu();
  },
  undoText: (win, redo) => { if (redo) win.webContents.redo(); else win.webContents.undo(); },
  openResults: () => openResults(),
  resultsOpen: () => !!results,
  raiseMain: (_win, focus) => {
    if (!main) return;
    if (main.isMinimized()) main.restore();
    if (focus) main.focus(); else main.moveTop();
  },
  pick: async (win, o = {}) => {
    const filters = Array.isArray(o.filters) ? o.filters.map((f) => ({ name: String(f.name), extensions: f.extensions.map(String) })) : undefined;
    const common = { title: o.title ? String(o.title) : undefined, defaultPath: o.start ? path.normalize(String(o.start)) : undefined, filters };
    if (o.save) { const r = await dialog.showSaveDialog(win, common); return r.canceled || !r.filePath ? [] : [r.filePath]; }
    const r = await dialog.showOpenDialog(win, { ...common, properties: o.folder ? ["openDirectory", "createDirectory"] : o.many ? ["openFile", "multiSelections"] : ["openFile"] });
    return r.canceled ? [] : r.filePaths;
  },
  saveText: async (win, name, text) => {
    const r = await dialog.showSaveDialog(win, { defaultPath: path.join(app.getPath("documents"), path.basename(String(name))), filters: [{ name: "Text", extensions: ["txt"] }] });
    if (r.canceled || !r.filePath) return "";
    fs.writeFileSync(r.filePath, String(text), "utf8");
    return r.filePath;
  },
};
ipcMain.handle("fa", (e, what, ...args) => {
  const win = BrowserWindow.fromWebContents(e.sender);
  if (!win || !e.senderFrame || !ours(e.senderFrame.url) || !Object.hasOwn(ASKS, what)) throw new Error("not allowed");
  return ASKS[what](win, ...args);
});

// ---------------------------------------------------------------- the menu bar
// Every key of the Analyze page is in it as well (app.js, KEYS): the menu sends "key:<the key>", which the page
// handles as if it was pressed. The page tells which boxes are ticked and what is possible (menuState) and which
// experiments were opened last (recent).
let menu = null, menuState = { checked: {}, enabled: {}, visible: {} }, recentList = [];
const send = (win, name, ...args) => { if (win && !win.isDestroyed()) win.webContents.send("command", name, ...args); };
const command = (name, ...args) => () => send(main, name, ...args);
// a command that shows something in the main window, also when chosen in the Results window
const inMain = (name, ...args) => () => { if (main) { show(main); send(main, name, ...args); } };
// keys that the page handles itself (also in a text box, or depending on the page): only shown in the menu
const shown = (accelerator) => ({ accelerator, registerAccelerator: false });
const key = (label, k, accel, more = {}) => ({ label, id: `key-${k}`, ...shown(accel), click: inMain(`key:${k}`), ...more });
const box = (label, k, accel) => key(label, k, accel, { type: "checkbox" });
function applyMenuState() {
  if (!menu) return;
  for (const [field, values] of Object.entries(menuState)) {
    for (const [id, v] of Object.entries(values || {})) { const item = menu.getMenuItemById(id); if (item) item[field] = !!v; }
  }
}
function setMenu() {
  menu = buildMenu();
  Menu.setApplicationMenu(menu);
  applyMenuState();
  const item = menu.getMenuItemById(`theme-${nativeTheme.themeSource === "system" ? "auto" : nativeTheme.themeSource}`);
  if (item) item.checked = true;
}
function buildMenu() {
  const line = { type: "separator" };
  const edit = (redo) => ({ label: redo ? "Redo" : "Undo", ...shown(redo ? "CmdOrCtrl+Y" : "CmdOrCtrl+Z"),
    click: (_i, win) => send(win, redo ? "redo" : "undo") });
  const recentItems = recentList.length
    ? recentList.map((x) => ({ label: x.name.replace(/&/g, "&&"), enabled: x.found !== false, click: inMain("open-recent", x.results) }))
    : [{ label: "None yet", enabled: false }];
  return Menu.buildFromTemplate([
    ...(MAC ? [{ label: "Foci Analyzer", submenu: [{ label: "About Foci Analyzer", click: about }, line, { label: "Preferences", accelerator: "Cmd+,", click: inMain("page-settings") }, line,
      { role: "hide" }, { role: "hideOthers" }, { role: "unhide" }, line, { role: "quit", label: "Quit Foci Analyzer" }] }] : []),
    { label: "&File", submenu: [
      { label: "New experiment", accelerator: "CmdOrCtrl+N", click: inMain("new-experiment") },
      { label: "Recent experiments", submenu: recentItems },
      { label: "All experiments", click: inMain("all-experiments") },
      { label: "Open a results folder…", click: inMain("open-experiment") }, line,
      { label: "Open images…", accelerator: "CmdOrCtrl+O", click: inMain("open-images") },
      { label: "Open a folder of images…", accelerator: "CmdOrCtrl+Shift+O", click: inMain("open-folder") }, line,
      { label: "Load settings…", click: inMain("load-settings") },
      { label: "Save settings…", accelerator: "CmdOrCtrl+S", click: inMain("save-settings") }, line,
      { label: "Save the view as a picture", accelerator: "CmdOrCtrl+Shift+S", click: inMain("save-view") },
      { label: "Show the results folder", click: command("results-folder") },
      ...(MAC ? [] : [line, { label: "Preferences", accelerator: "Ctrl+,", click: inMain("page-settings") }, line, { label: "Quit", accelerator: "Ctrl+Q", click: () => { if (main) { if (hidden) show(main); main.close(); } } }]),
    ] },
    { label: "&Edit", submenu: [edit(false), edit(true), line, { role: "cut" }, { role: "copy" }, { role: "paste" }, { role: "selectAll", label: "Select all" }, line,
      key("Remove the selected cells, or put them back", "x", "X"),
      { label: "Clear the selection of cells", ...shown("Esc"), click: inMain("clear-cells") },
    ] },
    { label: "&View", submenu: [
      { label: "Go to", submenu: [
        { label: "Experiment", accelerator: "CmdOrCtrl+1", click: inMain("page-experiment") },
        { label: "Analyze", accelerator: "CmdOrCtrl+2", click: inMain("page-analyze") },
        { label: "Results", accelerator: "CmdOrCtrl+3", click: command("page-results") },
        { label: "Preferences", ...shown("CmdOrCtrl+,"), click: inMain("page-settings") },
      ] },
      { label: "Results in a window of its own", accelerator: "CmdOrCtrl+Shift+R", click: command("results-window") }, line,
      key("Fit the whole image", "0", "0"), key("Zoom in", "+", "Plus"), key("Zoom out", "-", "-"),
      { label: "Channels", submenu: [1, 2, 3, 4, 5, 6, 7, 8, 9].map((c) => box(`Channel ${c}`, String(c), String(c))) },
      key("Raw, deconvolved or filtered image", "r", "R"),
      key("Slice, max projection or EDF projection", "p", "P"),
      { label: "Time and slices", submenu: [
        key("Previous frame", "arrowleft", "Left"), key("Next frame", "arrowright", "Right"), key("Play or pause", " ", "Space"), line,
        key("Next slice", "arrowup", "Up"), key("Previous slice", "arrowdown", "Down"),
      ] },
      { label: "Overlays", submenu: [
        box("Cells", "c", "C"), box("Foci outlines", "f", "F"), box("Foci markers", "m", "M"), box("Rings instead of dots", "d", "D"),
        box("Numbers", "n", "N"), box("Tracks", "t", "T"), box("Smooth outlines", "e", "E"), box("Colocalization", "o", "O"),
      ] }, line,
      { label: "Theme", submenu: [["dark", "Dark"], ["light", "Light"], ["auto", "As the computer"]].map(([id, label]) => ({ id: `theme-${id}`, label, type: "radio", checked: id === "dark", click: command(`theme-${id}`) })) },
      { label: "Larger text and buttons", role: "zoomIn" }, { label: "Smaller text and buttons", role: "zoomOut" }, { label: "Normal size", role: "resetZoom" }, line,
      { label: "Full screen", ...shown("F11"), click: (_i, win) => send(win, "fullscreen") },
      { label: "Load the window again", accelerator: "CmdOrCtrl+R", click: (_i, win) => { if (win) win.reload(); } },
    ] },
    { label: "&Images", submenu: [
      key("Previous image", "pageup", "PageUp"), key("Next image", "pagedown", "PageDown"), line,
      key("Analysis preview", "a", "A"), key("Segment only", "s", "S"), box("Live", "l", "L"), line,
      { label: "Analyze all images", click: inMain("analyze-all") },
      { label: "Analyze the selected images", click: inMain("analyze-chosen") },
      { label: "Stop", click: command("stop") }, line,
      { label: "Leave the selected images out", click: inMain("leave-out") },
      { label: "Take the selected images in again", click: inMain("take-in") },
      { label: "Remove the selected images from the experiment", click: inMain("remove-images") }, line,
      { label: "Show the image file in its folder", click: inMain("show-file") },
      { label: "Open the image file with its program", click: inMain("open-file") },
    ] },
    { label: "&Help", submenu: [
      { label: "User manual", ...(MAC ? {} : { accelerator: "F1" }), click: () => outside(MANUAL) },
      { label: "Keyboard shortcuts", click: inMain("keys") },
      { label: "What's new", click: inMain("whats-new") }, line,
      { label: "Check for updates", click: inMain("check-updates") },
      { label: "Report a problem", click: inMain("report") },
      { label: "Show the log file", click: command("show-log") },
      { label: "Foci Analyzer on GitHub", click: () => outside(REPOSITORY) },
      { label: "Developer tools", accelerator: "CmdOrCtrl+Shift+I", click: (_i, win) => { if (win) win.webContents.toggleDevTools(); } },
      ...(MAC ? [] : [line, { label: "About Foci Analyzer", click: about }]),
    ] },
  ]);
}
function about() {
  dialog.showMessageBox(BrowserWindow.getFocusedWindow() || main, { type: "info", title: "About Foci Analyzer", message: ABOUT, buttons: ["OK"], noLink: true,
    detail: `Netherlands Cancer Institute, BioImaging Facility\n\nWindow: Electron ${process.versions.electron}, Chromium ${process.versions.chrome}` });
}

// The shortcuts of the setup get the identity of the window: one button on the taskbar, also when the shortcut is
// pinned, and the notices carry the name and the logo. Only shortcuts to this Foci Analyzer
function tagShortcuts() {
  if (!WINDOWS || !LAUNCHER) return;
  for (const folder of [path.join(app.getPath("appData"), "Microsoft", "Windows", "Start Menu", "Programs"), app.getPath("desktop")]) {
    const link = path.join(folder, "Foci Analyzer.lnk");
    try {
      const now = shell.readShortcutLink(link);
      if (path.normalize(now.target).toLowerCase() === path.normalize(LAUNCHER).toLowerCase() && now.appUserModelId !== APP_ID) shell.writeShortcutLink(link, "update", { ...now, appUserModelId: APP_ID });
    } catch { /* no such shortcut */ }
  }
}

// A notice of Windows needs a Start-menu shortcut with the identity of the window. Electron makes or rewrites it
// itself the first time it shows one: Programs\Foci Analyzer.lnk, pointing at "Foci Analyzer.exe" one folder above
// its own (install.py puts a copy of the launcher there, electron\Foci Analyzer.exe), or else at Electron, which
// without the program shows only its own example page. So notices only from an installed Foci Analyzer with that
// copy, and not when the shortcut belongs to another Foci Analyzer (a second installation, a developer's checkout,
// a test copy): that shortcut stays as it is. Otherwise the taskbar button flashes.
function noticesAllowed() {
  if (!WINDOWS) return true;
  if (!LAUNCHER) return false;
  const stub = path.join(path.dirname(path.dirname(process.execPath)), path.basename(process.execPath));
  if (!fs.existsSync(stub)) return false;
  const home = path.dirname(path.normalize(LAUNCHER)).toLowerCase() + path.sep;
  try {
    const now = shell.readShortcutLink(path.join(app.getPath("appData"), "Microsoft", "Windows", "Start Menu", "Programs", "Foci Analyzer.lnk"));
    return path.normalize(now.target).toLowerCase().startsWith(home);
  } catch { return true; }  // no such shortcut: Electron makes it
}

// ---------------------------------------------------------------- start
(async () => {
  if (!await alone()) { app.exit(HANDED_OVER); return; }
  await app.whenReady();
  if (MAC && ICON) app.dock.setIcon(ICON);
  readPlaces();
  nativeTheme.themeSource = places.theme || "dark";
  session.defaultSession.setPermissionRequestHandler((contents, what, answer) => answer(ours(contents.getURL()) && ["clipboard-sanitized-write", "fullscreen"].includes(what)));
  session.defaultSession.setPermissionCheckHandler((_c, what, origin) => ours(origin) && ["clipboard-sanitized-write", "fullscreen"].includes(what));
  nativeTheme.on("updated", () => { if (places.theme !== nativeTheme.themeSource) { places.theme = nativeTheme.themeSource; writePlaces(); } });
  setMenu();
  // the program is still loading: the starting window; it runs already: the window
  let text = "";
  try { text = await (await net.fetch(URL0, { cache: "no-store" })).text(); } catch { /* the starting window waits for it */ }
  if (!text || text.includes("data-starting")) openSplash(); else openMain();
  tagShortcuts();
})();
app.on("window-all-closed", () => { if (!splash) app.quit(); });
