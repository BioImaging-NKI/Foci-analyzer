"""Files dropped on the window, found on the disk.

A browser gives a page the name and size of a dropped file, never its path, while Foci Analyzer reads the
images where they are. So a dropped file is looked up by its name and size: in the folders of the
experiment and around them, in the folders chosen recently in a dialog, and in the usual folders of the
user (Desktop, Downloads, Documents, Pictures). Found once: added. Found in more than one place, or not
at all: the user is told, and chooses in the dialog.
"""

from __future__ import annotations

import json
import os
import time
from pathlib import Path

RECENT_MAX = 20
DEPTH = 3  # folders below a place that are looked in
MAX_ENTRIES = 60000  # a search never looks at more files than this (a dropped file is usually near)
MAX_SECONDS = 8.0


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


def find(files: list[dict], hints: list[str], home: Path) -> dict:
    """files: [{"name", "size" (bytes, files), "dir" (true for a folder)}] as the browser gives them.
    Returns {"found": [path], "missing": [name], "ambiguous": {name: [paths]}}."""
    want = {}
    for f in files:
        name = str(f.get("name", "")).strip()
        if name:
            want[(name.lower(), bool(f.get("dir")))] = (name, int(f.get("size") or 0))
    hits: dict[tuple, set[str]] = {k: set() for k in want}
    start, n = time.time(), 0
    done_dirs: set[str] = set()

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
            if k in want:
                size = want[k][1]
                try:
                    if is_dir or not size or e.stat().st_size == size:
                        hits[k].add(os.path.normpath(e.path))
                except OSError:
                    pass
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
