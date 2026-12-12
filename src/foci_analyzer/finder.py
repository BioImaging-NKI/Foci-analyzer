"""Files dropped on the window, found on the disk.

A browser gives a page the name and size of a dropped file, never its path, while Foci Analyzer reads the
images where they are. So a dropped file is looked up by its name and size. First where it was dragged
from: the items selected in the open Explorer (Windows) or Finder (macOS) windows, then the folders those
windows show; the page asks for them as soon as something is dragged over it, so they are ready at the drop.
Then in the folders of the experiment and around them, in the folders chosen recently in a dialog, and in the
usual folders of the user (Desktop, Downloads, Documents, Pictures). Found once: added. Found in more than one
place, or not at all: the user is told, and chooses in the dialog.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import threading
import time
from pathlib import Path

RECENT_MAX = 20
DEPTH = 3  # folders below a place that are looked in
MAX_ENTRIES = 60000  # a search never looks at more files than this (a dropped file is usually near)
MAX_SECONDS = 8.0
WINDOWS_SECONDS = 6.0  # asking the file windows: PowerShell takes about a second to start
FRESH = 20.0  # the file windows asked when the drag came over the page are used for a drop this soon after

# F<tab>folder shown in a window, S<tab>item selected in it; one per line
_EXPLORER = (
    "[Console]::OutputEncoding = [Text.Encoding]::UTF8; "
    "foreach ($w in (New-Object -ComObject Shell.Application).Windows()) { try { $d = $w.Document; "
    "'F' + [char]9 + $d.Folder.Self.Path; foreach ($i in $d.SelectedItems()) { 'S' + [char]9 + $i.Path } } catch {} }"
)
_FINDER = """set out to ""
tell application "Finder"
  repeat with w in (every Finder window)
    try
      set out to out & "F" & tab & (POSIX path of (target of w as alias)) & linefeed
    end try
  end repeat
  try
    repeat with s in (selection as alias list)
      set out to out & "S" & tab & (POSIX path of s) & linefeed
    end repeat
  end try
end tell
return out"""
NO_WINDOWS = {"folders": [], "selected": []}


def file_windows() -> dict:
    """The folders shown in the open Explorer (Windows) or Finder (macOS) windows, and the items selected in
    them: a dropped file was nearly always dragged from one of them. Nothing on Linux, or when it fails."""
    try:
        if sys.platform == "win32":
            cmd = ["powershell", "-NoProfile", "-NonInteractive", "-ExecutionPolicy", "Bypass", "-Command", _EXPLORER]
            flags = subprocess.CREATE_NO_WINDOW
        elif sys.platform == "darwin":
            cmd, flags = ["osascript", "-e", _FINDER], 0
        else:
            return dict(NO_WINDOWS)
        out = subprocess.run(cmd, check=False, capture_output=True, timeout=WINDOWS_SECONDS, creationflags=flags).stdout
    except (OSError, subprocess.SubprocessError):
        return dict(NO_WINDOWS)
    got = {"folders": [], "selected": []}
    for line in out.decode("utf-8", "replace").splitlines():
        kind, _, path = line.partition("\t")
        path = path.strip()
        bare = path.rstrip("/\\")  # a folder in Finder ends in /; a drive root keeps its slash
        if path and kind in ("F", "S"):
            got["folders" if kind == "F" else "selected"].append(bare if bare and not bare.endswith(":") else path)
    return got


_asked = {"when": 0.0, "value": None, "thread": None}
_lock = threading.Lock()


def _ask() -> None:
    value = file_windows()
    with _lock:
        _asked["when"], _asked["value"] = time.time(), value


def prefetch() -> None:
    """Something is dragged over the page: ask the file windows now, so the answer is there at the drop."""
    with _lock:
        if (_asked["thread"] and _asked["thread"].is_alive()) or time.time() - _asked["when"] < FRESH / 2:
            return
        _asked["thread"] = threading.Thread(target=_ask, daemon=True)
        _asked["thread"].start()


def windows_now() -> dict:
    """The file windows for a drop: those asked when the drag came over the page, or asked now."""
    thread = _asked["thread"]
    if thread and thread.is_alive():
        thread.join(WINDOWS_SECONDS)
    with _lock:
        if _asked["value"] is not None and time.time() - _asked["when"] < FRESH:
            return _asked["value"]
    _ask()
    return _asked["value"] or dict(NO_WINDOWS)


def _recent_file(home: Path) -> Path:
    return home / "recent_folders.json"


def recent(home: Path) -> list[str]:
    try:
        return [str(p) for p in json.loads(_recent_file(home).read_text(encoding="utf-8")) if isinstance(p, str)]
    except (OSError, ValueError):
        return []


def remember(home: Path, paths: list[str]) -> None:
    """The folders of paths chosen in a dialog: places where dropped files are looked for later."""
    folders = []
    for p in paths:
        q = Path(p)
        folders.append(str(q if q.is_dir() else q.parent))
    old = recent(home)
    new = list(dict.fromkeys(folders + old))[:RECENT_MAX]
    if new != old:
        try:
            home.mkdir(parents=True, exist_ok=True)
            _recent_file(home).write_text(json.dumps(new), encoding="utf-8")
        except OSError:
            pass


def places(hints: list[str], home: Path) -> list[Path]:
    """Where to look, nearest first: the experiment's folders (and the folder above each), recent folders, the
    user's usual folders."""
    out: list[Path] = []
    for h in hints:
        p = Path(str(h).strip().strip('"'))
        if not str(h).strip():
            continue
        folder = p if p.is_dir() else p.parent
        out += [folder, folder.parent]
    out += [Path(p) for p in recent(home)]
    user = Path.home()
    out += [user / n for n in ("Desktop", "Downloads", "Documents", "Pictures", "OneDrive")]
    seen, unique = set(), []
    for p in out:
        key = os.path.normcase(str(p))
        if key not in seen and p.is_dir():
            seen.add(key)
            unique.append(p)
    return unique


def find(files: list[dict], hints: list[str], home: Path, shown: dict | None = None) -> dict:
    """files: [{"name", "size" (bytes, files), "dir" (true for a folder)}] as the browser gives them; shown: the
    open file windows (file_windows), looked in first. Returns {"found": [path], "missing": [name],
    "ambiguous": {name: [paths]}}."""
    want = {}
    for f in files:
        name = str(f.get("name", "")).strip()
        if name:
            want[(name.lower(), bool(f.get("dir")))] = (name, int(f.get("size") or 0))
    hits: dict[tuple, set[str]] = {k: set() for k in want}
    start, n = time.time(), 0
    done_dirs: set[str] = set()
    shown = shown or NO_WINDOWS

    def matches(k: tuple, path: str, is_dir: bool) -> bool:
        size = want[k][1]
        try:
            return is_dir or not size or os.stat(path).st_size == size
        except OSError:
            return False

    # 1. selected in a file window: that is what was dragged
    for p in map(os.path.normpath, shown.get("selected", [])):
        is_dir = os.path.isdir(p)
        k = (os.path.basename(p).lower(), is_dir)
        if k in want and (is_dir or os.path.isfile(p)) and matches(k, p, is_dir):
            hits[k].add(os.path.normpath(p))
    # 2. in a folder that a file window shows (only its own items: it was dragged from there)
    settled = {k for k in want if hits[k]}
    for folder in shown.get("folders", []):
        if all(hits[k] for k in want):
            break
        try:
            entries = list(os.scandir(folder))
        except OSError:
            continue
        for e in entries:
            try:
                is_dir = e.is_dir()
            except OSError:
                continue
            k = (e.name.lower(), is_dir)
            if k in want and k not in settled and matches(k, e.path, is_dir):
                hits[k].add(os.path.normpath(e.path))
    settled = {k for k in want if hits[k]}  # found where it was dragged from: not looked for elsewhere

    def walk(folder: Path, depth: int) -> None:
        nonlocal n
        key = os.path.normcase(str(folder))
        if key in done_dirs or n > MAX_ENTRIES or time.time() - start > MAX_SECONDS:
            return
        done_dirs.add(key)
        try:
            entries = list(os.scandir(folder))
        except OSError:
            return
        subs = []
        for e in entries:
            n += 1
            try:
                is_dir = e.is_dir()
            except OSError:
                continue
            k = (e.name.lower(), is_dir)
            if k in want and k not in settled and matches(k, e.path, is_dir):
                hits[k].add(os.path.normpath(e.path))
            if is_dir and not e.name.startswith((".", "$")):
                subs.append(Path(e.path))
        if depth > 0:
            for s in subs:
                walk(s, depth - 1)

    for place in places(hints, home):
        if all(hits[k] for k in want):
            break  # everything found already: nearer places come first
        walk(place, DEPTH)
    found, missing, ambiguous = [], [], {}
    for k, (name, _) in want.items():
        paths = sorted(hits[k])
        if len(paths) == 1:
            found.append(paths[0])
        elif paths:
            ambiguous[name] = paths
        else:
            missing.append(name)
    return {"found": found, "missing": missing, "ambiguous": ambiguous}


def existing(paths: list[str]) -> dict:
    """Pasted paths (Explorer: Copy as path): those that are there, and those that are not."""
    ok, bad = [], []
    for p in paths:
        q = str(p).strip().strip('"').strip()
        if not q:
            continue
        (ok if Path(q).exists() else bad).append(q)
    return {"found": ok, "missing": bad}
