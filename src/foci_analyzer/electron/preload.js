// What the page may ask of the window (main.js), as window.fociShell. The page itself has no access to the
// computer: it runs in Chromium's sandbox, and everything else goes through the server of Foci Analyzer.

const { contextBridge, ipcRenderer, webUtils } = require("electron");

const ask = (what, ...args) => ipcRenderer.invoke("fa", what, ...args);
const on = (name) => (call) => ipcRenderer.on(name, (_e, ...args) => call(...args));

contextBridge.exposeInMainWorld("fociShell", {
  platform: process.platform,
  // where a dropped file or folder is ("" when it is not a file on a disk, for example an attachment of an e-mail)
  pathOf: (file) => { try { return webUtils.getPathForFile(file); } catch { return ""; } },
  // the dialogs of the system: the paths chosen ([] when canceled)
  pick: (options) => ask("pick", options),
  saveText: (name, text) => ask("saveText", name, text),
  // the window
  ready: () => ask("ready"),              // the starting window: the program answers, show the real one
  fit: (width) => ask("fit", width),      // the first time: a width with which the viewer is square, or null to only ask for the size
  reveal: () => ask("reveal"),            // the page is drawn
  close: () => ask("close"),              // after onClosing: close (the program stops with it)
  hide: () => ask("hide"),                // after onClosing: go on without a window, until the analysis is done
  closingSeen: () => ask("closingSeen"),
  onClosing: on("closing"),               // the user wants to close the window
  onCommand: on("command"),               // a choice in the menu bar
  menuState: (state) => ask("menuState", state),  // which boxes in the menu are ticked, which items can be chosen
  recent: (list) => ask("recent", list),  // the experiments opened last (File > Recent experiments)
  progress: (fraction) => ask("progress", fraction),   // on the taskbar: 0..1, -1 = busy, null = nothing
  notify: (title, body) => ask("notify", title, body), // when the window is not in front; tells whether it did
  theme: (name) => ask("theme", name),
  undoText: (redo) => ask("undoText", redo),
  // the Results page in a window of its own
  openResults: () => ask("openResults"),
  raiseMain: (focus) => ask("raiseMain", focus),
  resultsOpen: () => ask("resultsOpen"),
  onResults: on("results"),               // it opened (true) or closed (false)
});
