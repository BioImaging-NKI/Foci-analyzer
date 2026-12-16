"""Deconvolved stacks kept on disk, so that changing a setting after the deconvolution (the cell border shift, the
threshold, the foci size) does not deconvolve again, also after a restart and for Analyze all images.

A deconvolution of a large stack takes minutes; its result (about 0.6 GB for 34 × 2048 × 2048) is kept in
`<home>/cache/deconvolved` (or the folder `FOCI_ANALYZER_CACHE_DIR`, chosen on the Preferences page) under what it
depends on: the pixels of the channel (a sample of them, with the size of the stack), the optics and the number of
iterations. Only deconvolutions that took 3 seconds or more are kept. At most `FOCI_ANALYZER_CACHE_GB` (default
10, also on the Preferences page) GB is kept; the ones used longest ago go first. 0 keeps nothing.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import threading
from pathlib import Path

import numpy as np

MIN_SECONDS = 3.0
RESERVE = 5e9  # bytes always left free on the disk: with less, nothing new is kept
_lock = threading.Lock()


def home() -> Path:
    """Where the window keeps its settings and this cache (the same as server.home)."""
    return Path(os.environ.get("FOCI_ANALYZER_HOME") or Path.home() / ".foci_analyzer")


def default_folder() -> Path:
    return home() / "cache" / "deconvolved"


def folder() -> Path:
    return Path(os.environ.get("FOCI_ANALYZER_CACHE_DIR") or default_folder())


def limit() -> float:
    try:
        return float(os.environ.get("FOCI_ANALYZER_CACHE_GB", "10")) * 1e9
    except ValueError:
        return 10e9


def key(stack: np.ndarray, what: str) -> str:
    """A name for the deconvolution of `stack` (Z, Y, X) with `what` (optics and iterations): from the size of the
    stack and every 7th pixel in X and Y of every slice (enough to tell images, and parts of one, apart)."""
    h = hashlib.sha1()
    h.update(json.dumps([list(stack.shape), str(stack.dtype), what]).encode())
    h.update(np.ascontiguousarray(stack[:, ::7, ::7]).tobytes())
    h.update(np.ascontiguousarray(stack[:, 3::11, 5::13]).tobytes())
    return h.hexdigest()[:24]


def has(name: str) -> bool:
    """Whether this deconvolution is kept."""
    return limit() > 0 and (folder() / f"{name}.npy").exists()


def get(name: str) -> tuple[np.ndarray, str] | None:
    """The kept deconvolution and where it ran, or None."""
    if limit() <= 0:
        return None
    p = folder() / f"{name}.npy"
    try:
        where = json.loads(p.with_suffix(".json").read_text(encoding="utf-8"))["where"]
        arr = np.load(p, mmap_mode=None)
        os.utime(p)  # used now: goes last
        where = "CPU " + where if where.startswith("processor") else where  # kept by a version up to 2.0.0b25
        return arr, f"{where}; kept from an earlier deconvolution"
    except (OSError, ValueError, KeyError):
        return None


def put(name: str, arr: np.ndarray, where: str) -> None:
    """Keep a deconvolution (when it fits in the limit and the disk has room), dropping the ones used longest ago."""
    size, lim = arr.nbytes, limit()
    if lim <= 0 or size > lim / 2:
        return
    d = folder()
    try:
        d.mkdir(parents=True, exist_ok=True)
        if shutil.disk_usage(d).free < size + RESERVE:  # never fill the disk
            return
        with _lock:
            files = sorted(d.glob("*.npy"), key=lambda q: q.stat().st_mtime)
            total = sum(q.stat().st_size for q in files)
            while files and total + size > lim:
                old = files.pop(0)
                total -= old.stat().st_size
                old.unlink(missing_ok=True)
                old.with_suffix(".json").unlink(missing_ok=True)
        tmp = d / f"{name}.{os.getpid()}.{threading.get_ident()}.tmp"
        with open(tmp, "wb") as f:
            np.save(f, np.ascontiguousarray(arr, np.float32))
        (d / f"{name}.json").write_text(json.dumps({"where": where}), encoding="utf-8")
        tmp.replace(d / f"{name}.npy")
    except OSError:
        pass  # only a help: the next time it is deconvolved again


def clear() -> int:
    """Remove everything kept; the number of bytes freed."""
    freed = 0
    for p in folder().glob("*"):
        try:
            freed += p.stat().st_size
            p.unlink()
        except OSError:
            pass
    return freed


def move(src: Path, dest: Path, done=None) -> int:
    """Move what is kept in `src` to `dest` (another folder chosen on the Preferences page); the number of bytes
    moved. done(bytes so far): for the progress. What cannot be moved is left."""
    moved = 0
    try:
        dest.mkdir(parents=True, exist_ok=True)
        if src.resolve() == dest.resolve():
            return 0
        files = sorted(src.glob("*.npy"), key=lambda q: q.stat().st_mtime, reverse=True)  # the newest first
    except OSError:
        return 0
    for npy in files:
        try:
            size = npy.stat().st_size
            if shutil.disk_usage(dest).free < size + RESERVE:
                break
            for p in (npy.with_suffix(".json"), npy):  # the head first: the stack makes it complete
                if p.exists():
                    shutil.move(str(p), str(dest / p.name))
            moved += size
            if done:
                done(moved)
        except OSError:
            continue
    return moved


def free_bytes() -> float | None:
    """Free space on the disk of the folder (None when it cannot be told)."""
    d = folder()
    while not d.exists() and d.parent != d:
        d = d.parent
    try:
        return float(shutil.disk_usage(d).free)
    except OSError:
        return None


def used_bytes() -> int:
    try:
        return sum(p.stat().st_size for p in folder().glob("*.npy"))
    except OSError:
        return 0
