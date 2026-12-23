"""The window: a small web server on this computer only, and the pages in `static/`.

Requests under /api/ need the token that is written into the page when it is served, and a Host header of
this computer, so that other web pages cannot use the server.
"""

from __future__ import annotations

import json
import mimetypes
import os
import re
import secrets
import shutil
import subprocess
import sys
import threading
import time
import urllib.parse
from collections import OrderedDict
from contextlib import contextmanager
from dataclasses import replace
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from importlib import resources
from pathlib import Path

import numpy as np
import pandas as pd

from . import (
    __version__,
    batch,
    bioformats,
    build,
    config,
    curation,
    deconvolution,
    envs,
    experiment,
    export,
    keep,
    models,
    pipeline,
    recent,
    report,
    stats,
    thumbs,
    updates,
    window,
)
from . import analysis as an
from .imagestore import ImageStore
from .io import read_image
from .stages import KeyLocks, StageCache, held, memory


def _env_stamp(py: str) -> list:
    """What changes when something is installed in the environment of this python: the times of its python and
    of its packages folder(s)."""
    exe = Path(py)
    out = []
    for f in [exe, *[d for base in {exe.parent, exe.parent.parent} for d in [base / "Lib" / "site-packages", *base.glob("lib/python3*/site-packages")]]]:
        try:
            out.append([str(f), f.stat().st_mtime_ns])
        except OSError:
            pass
    return out


def home() -> Path:
    """Where the window keeps its last settings and experiment."""
    return keep.home()


class ApiError(Exception):
    def __init__(self, message: str, status: int = 400):
        super().__init__(message)
        self.status = status


def _wrap16(labels: np.ndarray) -> np.ndarray:
    """Labels as 16-bit for the viewer (it only needs neighbors to differ)."""
    if labels.max(initial=0) < 65536:
        return labels.astype("<u2")
    return np.where(labels > 0, (labels - 1) % 65535 + 1, 0).astype("<u2")


LABELS = {"cellpose": "Cellpose 3", "cellpose4": "Cellpose 4", "stardist": "StarDist", "instanseg": "InstanSeg",
          "spotiflow": "Spotiflow", "trackastra": "Trackastra"}


def _columns(df) -> dict:
    """A table as {column: values} for JSON (NaN becomes null)."""
    d = json.loads(df.to_json(orient="split", index=False))
    return {c: [row[j] for row in d["data"]] for j, c in enumerate(d["columns"])}


_grown_cache: OrderedDict = OrderedDict()
_grown_lock = threading.Lock()


def _grown(r: pipeline.FrameResult, d: float) -> np.ndarray:
    """The cells of a result grown by the distance `d` (the dashed outline), made once per result and distance:
    growing a large 3D stack takes seconds, and was done again for every slice looked at and for the smooth
    outlines, while the window showed the outline of before (elsewhere) or none."""
    if r.grown is not None and r.grown_by == d:  # made by the analysis
        return r.grown
    key = (r.key, r.offset, id(r.labels), d)
    with _grown_lock:
        if key in _grown_cache:
            _grown_cache.move_to_end(key)
            return _grown_cache[key]
    out = an.expand(r.labels, r.cal, d)
    with _grown_lock:
        _grown_cache[key] = out
        while len(_grown_cache) > 2:
            _grown_cache.popitem(last=False)
    return out



def _general_to_own(python: str, pythons: dict) -> bool:
    """The one environment for all networks of earlier versions (Preferences: Environment of the networks, now
    gone) as the own environment of each network it holds that has none yet; StarDist and Cellpose 4 kept their
    own installed environments before it, and still do. True when there was one."""
    if not python:
        return False
    held = envs.networks_of(python) if Path(python).is_file() else {}
    for op in models.NETWORKS:
        if pythons.get(op) or (op in ("stardist", "cellpose4") and f"{op}-env" in models.default_python(op)):
            continue
        if op in held or (op == "cellpose" and "cellpose4" in held):
            pythons[op] = python
    return True

class App:
    """What the window works on: the settings, the experiment, the opened images and the results."""

    def __init__(self):
        self.token = secrets.token_urlsafe(16)
        # folders of network processes left in the temporary folder (by versions up to 2.0.0b23, or after a crash)
        threading.Thread(target=models.clean_old, daemon=True).start()
        self.lock = threading.Lock()
        self.compute_lock = threading.Lock()  # one analysis at a time
        self.store = ImageStore()
        self.cache = StageCache(keep=150)
        self.settings = config.Settings()
        self.conditions: list[experiment.Condition] = []
        self.images: list[experiment.ImageEntry] = []
        self.remarks: list[str] = []
        self.output = ""
        self.left_out: set[str] = set()  # images left out on the Experiment page: not analyzed, not in the Results
        self.use_all = False  # the Results page uses the images left out (or not in the experiment) as well
        self.exp_name = ""  # the name given to the experiment ("": named after its results folder)
        self.exp_key = ""  # the results folder it was remembered under (recent.py)
        self.results = batch.Results()
        self.other: batch.Results | None = None  # an earlier run shown next to the last one on the Results page
        self.progress = batch.Progress()
        self._planes: OrderedDict[tuple, np.ndarray] = OrderedDict()
        self._making = KeyLocks()
        self._showing_now: dict[int, list] = {}  # what is being made for the viewer (text, start time, how far)
        self.last: OrderedDict[tuple, pipeline.FrameResult] = OrderedDict()  # what the viewer shows, per image and frame
        self.program = {"pythons": {}, "gpu": True, "workers": 0,  # of this computer, not of an analysis
                        "cache_dir": "", "cache_gb": None}  # the kept deconvolutions: where, and at most how much
        self.moving = {"running": False, "done": 0, "total": 0}  # kept deconvolutions moving to another folder
        self.warm = False  # start the networks ahead of their first use (the window does, tests do not)
        self._warming: set[str] = set()
        self._curated: dict[tuple, tuple] = {}  # per image and frame: (raw result, removal version, curated result)
        self._removed: tuple[str, object] | None = None  # (results folder, table of removed cells)
        self.removed_version = 0
        self._contours: OrderedDict[tuple, bytes] = OrderedDict()
        # frames from the results folder in self.last, with what they were read for (see _stamp)
        self._stamps: dict[tuple, tuple] = {}
        # reading ahead (_read_ahead): the outlines asked per image (their query without the frame), the frame shown
        self._wants: dict[str, OrderedDict] = {}
        self._ahead: tuple | None = None
        self._ahead_gen = 0
        self._ahead_event = threading.Event()
        self._ahead_thread: threading.Thread | None = None
        self._ranges: dict[tuple, dict] = {}
        # the cells of parts of images segmented before: (image, frame, settings, x, y) -> (labels, border, binning)
        self._segs: OrderedDict[tuple, tuple] = OrderedDict()
        self._whole: OrderedDict[tuple, pipeline.FrameResult] = OrderedDict()  # last result of each whole frame
        # deconvolutions of parts (or the whole image), for a part inside them: (image, t, settings, x, y) ->
        # ({decon_id: (stack, where)}, border). Few: the stacks are large (they are in the stage cache as well)
        self._decs: OrderedDict[tuple, tuple] = OrderedDict()
        self._parts: OrderedDict[tuple, tuple] = OrderedDict()  # the parts analyzed: where they are, by their key in the cache
        self.install = {"network": "", "running": False, "lines": [], "ok": None}
        # newer versions for the environments installed with the program (install.py --check-upgrades)
        self.upgrades: dict = {"state": "idle", "envs": [], "gpu": None, "error": None}
        self.updates = updates.Preferences(home() / "updates.json")
        self.updating = {"state": "", "done": 0, "total": 0, "error": ""}  # "", downloading, restarting, failed
        self.last_seen: float | None = None  # the last request of a window (time.monotonic), for stopping unused
        self.closed = False  # that last request was a window's goodbye (closed or reloading)
        self.port = 0
        self.quit_when_idle = False  # its window has ended (cli.main): stop when nothing runs any more
        self.stop_server = None  # set by cli.main: stops serving (after handing over to the update)
        self._set_env: set[str] = set()
        self._load()

    # ---- state on disk
    def _load(self) -> None:
        try:
            saved = json.loads((home() / "program.json").read_text(encoding="utf-8"))
            self.program = {"pythons": dict(saved.get("pythons", {})),
                            "gpu": bool(saved.get("gpu", True)), "workers": int(saved.get("workers", 0) or 0),
                            "cache_dir": str(saved.get("cache_dir") or ""),
                            "cache_gb": float(saved["cache_gb"]) if saved.get("cache_gb") is not None else None}
            if _general_to_own(str(saved.get("python") or ""), self.program["pythons"]):
                (home() / "program.json").write_text(json.dumps(self.program), encoding="utf-8")
        except (OSError, ValueError, AttributeError, TypeError):
            pass
        self._apply_program()
        try:
            self.settings = config.load(home() / "last_settings.toml")
        except (OSError, ValueError, TypeError):
            # the default method is the best one that is installed
            if "stardist-env" not in models.default_python("stardist"):
                self.settings.segmentation.method = "cellpose" if models.default_python() else "threshold"
        try:
            saved = json.loads((home() / "last_experiment.json").read_text(encoding="utf-8"))
            if isinstance(saved, list):
                saved = {"conditions": saved}
            self.exp_name = str(saved.get("name") or "")
            self.set_conditions(saved.get("conditions", []), saved.get("output", ""), save=False,
                                left_out=saved.get("left_out") or [])
            self.exp_key = self.results_folder() if self.images else ""
            self.results.load(self.results_folder())
            # opened by a version before the list of experiments (2.0.0b20): it joins the list
            if self.images and not any(recent.same(x["results"], self.results_folder()) for x in recent.load(home())):
                self._save_experiment()
        except (OSError, ValueError, ApiError):
            pass

    def set_settings(self, data: dict) -> dict:
        try:
            settings = config.from_dict(data)
        except (ValueError, TypeError, AttributeError) as e:
            raise ApiError(str(e)) from e
        with self.lock:
            self.settings = settings
        config.save(settings, home() / "last_settings.toml")
        self.warm_up()
        return config.to_dict(settings)

    # ---- the networks
    def warm_up(self) -> None:
        """Start the model process and import the networks in use, so their first use does not wait for it."""
        s = self.settings
        seg = s.segmentation
        ops = ({models.network_of(seg.method, seg.model)} & {"cellpose", "cellpose4", "stardist", "instanseg"}) | (
            {"spotiflow"} if any(f.method == "spotiflow" for f in s.foci) else set())
        ops -= self._warming
        if not self.warm or not ops:
            return
        self._warming |= ops

        def go():
            for op in ops:
                try:
                    models.worker(op).call("warm", params={"ops": ["cellpose" if op == "cellpose4" else op]})
                except ValueError:
                    pass

        threading.Thread(target=go, daemon=True).start()

    def program_info(self) -> dict:
        """For the Preferences page: which networks there are, from which Python, and whether they use the GPU."""
        asked: dict[str, dict] = {}
        rows = []
        # While a network is installed, its environment is not asked: a network process started now would
        # fail (red errors on the page) and keep files open that the installation has to replace.
        busy = self.install["running"] and getattr(self, "_rows", None)
        for op in [] if busy else models.NETWORKS:
            py = models.python_for(op)
            if py not in asked:
                asked[py] = self._versions(py) if py else {"error": "no Python with the networks"}
            info = asked[py]
            version = info.get({"instanseg": "instanseg-torch", "cellpose4": "cellpose"}.get(op, op))
            error = info.get("error")
            if version and op == "cellpose4" and int(version.split(".")[0]) < 4:
                error, version = f"this environment has Cellpose {version}; the Cellpose 4 models need Cellpose 4", None
            elif version and op == "cellpose" and int(version.split(".")[0]) >= 4:
                version += " (Cellpose 4: automatic uses cpsam; nuclei, cyto3 and tissuenet_cp3 need Cellpose 3)"
            rows.append({"name": op, "label": LABELS.get(op, op), "python": py, "version": version, "torch": info.get("torch"),
                         "cuda": info.get("cuda"), "tensorflow": info.get("tensorflow"),
                         "python_version": info.get("python_version"),
                         "device": info.get("device"), "gpu": info.get("gpu"), "gpu_memory": info.get("gpu_memory"),
                         "error": error})
        if busy:
            rows = self._rows
        self._rows = rows
        return {"version": __version__, "build": build(), "app_python": sys.version.split()[0], "home": str(home()),
                "default_python": models.default_python(), **self.program, "networks": rows, "installed": models.installed(), "gpu_ready": models.gpu_ready(),
                "can_install": bool(self._installer()), "install": self.install, "upgrades": self.upgrades,
                "bioformats": {"installed": bioformats.installed(), "python": bioformats.python(),
                               "version": None if busy else bioformats.version()},
                "kept": {"bytes": keep.used_bytes(), "limit": keep.limit(), "folder": str(keep.folder()),
                         "default_folder": str(keep.default_folder()), "own_folder": bool(self.program.get("cache_dir")),
                         "gb": self.program.get("cache_gb"), "moving": self.moving,
                         "free": keep.free_bytes(), "reserve": keep.RESERVE}}

    # ---- installing a network from the Preferences page (installer/install.py --networks-only)
    @staticmethod
    def _installer() -> tuple[str, str, str] | None:
        """(uv, install.py, the program folder) when networks can be installed from the window."""
        target = Path(sys.prefix).parent  # the folder that holds .venv, networks-env, ...
        exe = "uv.exe" if sys.platform == "win32" else "uv"
        uv = next((str(p) for p in (target / "bin" / exe,) if p.is_file()), None) or shutil.which("uv")
        script = next((p for p in (target / "program" / "installer" / "install.py",
                                   Path(__file__).resolve().parents[2] / "installer" / "install.py") if p.is_file()), None)
        return (uv, str(script), str(target)) if uv and script else None

    def check_upgrades(self, body: dict) -> dict:
        """Look (in the background) for newer networks and PyTorch for the environments of the program: once per
        start of the program, or again when asked."""
        found = self._installer()
        if not found or self.install["running"] or self.upgrades["state"] == "checking":
            return self.upgrades
        if self.upgrades["state"] == "done" and not body.get("again"):
            return self.upgrades
        uv, script, target = found
        self.upgrades = {"state": "checking", "envs": [], "gpu": None, "error": None}

        def go():
            try:
                r = subprocess.run([uv, "run", "--no-project", "--python", "3.12", script, "--target", target, "--uv", uv,
                                    "--check-upgrades"], check=False, capture_output=True, text=True, encoding="utf-8",
                                   errors="replace", timeout=900, env={**os.environ, "NO_COLOR": "1"},
                                   creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
                lines = [s for s in r.stdout.strip().splitlines() if s.startswith("{")]
                got = json.loads(lines[-1]) if r.returncode == 0 and lines else None
                tail = (r.stderr.strip().splitlines() or ["no answer"])[-1]
                self.upgrades = ({"state": "done", "envs": got["envs"], "gpu": got.get("gpu"), "error": None} if got else
                                 {"state": "error", "envs": [], "gpu": None, "error": tail})
            except (OSError, ValueError, subprocess.TimeoutExpired) as e:
                self.upgrades = {"state": "error", "envs": [], "gpu": None, "error": str(e)}

        threading.Thread(target=go, daemon=True).start()
        return self.upgrades

    def install_network(self, body: dict) -> dict:
        net = str(body.get("network", ""))
        action, env_name = body.get("action"), str(body.get("env", ""))
        if action in ("upgrade", "back"):
            if not re.fullmatch(r"[a-z0-9]+-env", env_name):
                raise ApiError("no such environment")
            net = env_name
        elif net not in models.NETWORKS and net != "bioformats":
            raise ApiError("no such network")
        if self.install["running"]:
            raise ApiError(f"{self.install['network']} is being installed")
        found = self._installer()
        if not found:
            raise ApiError("the installer is not on this computer: run the setup of Foci Analyzer again and choose the network")
        uv, script, target = found
        models.stop_all()  # Windows cannot replace files of a package that a running network has open
        self.install = {"network": net, "running": True, "lines": [], "ok": None}
        if net == "bioformats":  # Java and Bio-Formats in an environment of their own (bioformats.py)
            def say(line):
                self.install["lines"] = (self.install["lines"] + [line])[-12:]

            def go_bf():
                try:
                    self.install["ok"] = bioformats.install(uv, say)
                except OSError as e:
                    say(str(e))
                    self.install["ok"] = False
                if not self.install["ok"]:
                    say("Installing Bio-Formats failed. It needs the internet (about 120 MB).")
                self.install["running"] = False

            threading.Thread(target=go_bf, daemon=True).start()
            return self.install
        cmd = [uv, "run", "--no-project", "--python", "3.12", script, "--target", target, "--uv", uv,
               "--networks", net, "--networks-only", "--device", "auto" if self.program.get("gpu", True) else "cpu"]
        if action in ("upgrade", "back"):  # the build of PyTorch follows the one there (card or CPU processor)
            cmd = [*cmd[:10], f"--{action}", env_name, "--device", "auto"]  # up to and with --uv uv

        def go():
            try:
                proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8",
                                        errors="replace", env={**os.environ, "NO_COLOR": "1", "UV_NO_PROGRESS": "1"},
                                        creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
                for line in proc.stdout:
                    line = re.sub(r"\x1b\[[0-9;]*m", "", line).rstrip()
                    if line.strip():
                        self.install["lines"] = (self.install["lines"] + [line])[-12:]
                self.install["ok"] = proc.wait() == 0
            except OSError as e:
                self.install["lines"].append(str(e))
                self.install["ok"] = False
            if not self.install["ok"]:
                self.install["lines"].append("If a file was in use: close other Foci Analyzer windows and try again.")
            models.stop_all()  # the next use starts the network from its new environment
            models._asked.clear()  # and has other versions
            self._warming.clear()
            self.upgrades = {"state": "idle", "envs": [], "gpu": None, "error": None}  # look again
            self.install["running"] = False

        threading.Thread(target=go, daemon=True).start()
        return self.install

    def _apply_program(self) -> None:
        models.set_pythons("", self.program["pythons"])
        if models.USE_GPU != self.program.get("gpu", True):
            models.USE_GPU = self.program.get("gpu", True)
            models.stop_all()
        batch.WORKERS = int(self.program.get("workers", 0) or 0)
        # the kept deconvolutions (keep.py): environment variables, so that processes started later have them too
        for var, value in (("FOCI_ANALYZER_CACHE_DIR", self.program.get("cache_dir")),
                           ("FOCI_ANALYZER_CACHE_GB", self.program.get("cache_gb"))):
            if value not in (None, ""):
                os.environ[var] = str(value)
                self._set_env.add(var)
            elif var in self._set_env:  # set back to the default (an own value from outside is left)
                os.environ.pop(var, None)
                self._set_env.discard(var)

    # What the networks of an environment answered (versions, graphics card) is kept in versions.json in the home
    # folder, also after a restart, and asked again only when the environment changed: its packages folder (a
    # package installed, updated or removed) or its python, the GPU option, or Foci Analyzer's version.
    def _versions(self, py: str) -> dict:
        stamp = _env_stamp(py) + [bool(self.program.get("gpu", True)), __version__]
        cache_file = home() / "versions.json"
        try:
            cache = json.loads(cache_file.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            cache = {}
        if py in cache and cache[py].get("stamp") == stamp and not getattr(self, "_ask_again", False):
            return cache[py]["info"]
        try:
            info = models.versions(py)
        except ValueError as e:
            return {"error": str(e)}  # not kept: asked again next time
        if not info.get("error"):
            cache[py] = {"stamp": stamp, "info": info}
            try:
                home().mkdir(parents=True, exist_ok=True)
                cache_file.write_text(json.dumps(cache), encoding="utf-8")
            except OSError:
                pass
        return info

    def set_program(self, body: dict) -> dict:
        if body.get("ask_again"):  # the button on the page: ask every environment again
            self._ask_again = True
            try:
                return self.program_info()
            finally:
                self._ask_again = False
        pythons = body.get("pythons") if isinstance(body.get("pythons"), dict) else {}
        try:
            workers = max(0, min(32, int(body.get("workers", self.program.get("workers", 0)) or 0)))
        except (TypeError, ValueError) as e:
            raise ApiError("images at a time must be a number") from e
        def resolve(path) -> str:  # an environment folder is good enough: its python is found in it
            path = str(path or "").strip().strip('"')
            if path and Path(path).is_dir():
                py = envs.python_in(path)
                if not py:
                    raise ApiError(f"there is no Python in {path}: give the folder of a Python environment (the one "
                                   "with python.exe, or with the Scripts or bin folder)")
                return py
            return path

        self.program = {"pythons": {k: resolve(v) for k, v in pythons.items() if k in models.NETWORKS and str(v).strip()}
                        if "pythons" in body else self.program["pythons"],
                        "gpu": bool(body.get("gpu", self.program.get("gpu", True))), "workers": workers,
                        "cache_dir": self.program.get("cache_dir", ""), "cache_gb": self.program.get("cache_gb")}
        if "cache_gb" in body:
            try:
                gb = None if body["cache_gb"] in (None, "") else float(body["cache_gb"])
            except (TypeError, ValueError) as e:
                raise ApiError("the size of the kept deconvolutions must be a number of GB") from e
            if gb is not None and not 0 <= gb <= 10000:
                raise ApiError("the size of the kept deconvolutions must be between 0 and 10000 GB")
            self.program["cache_gb"] = gb
        if "cache_dir" in body:
            self._move_kept(str(body["cache_dir"] or "").strip().strip('"'), bool(body.get("move", True)))
        for path in self.program["pythons"].values():
            if path and not Path(path).is_file():
                raise ApiError(f"there is no such file or folder: {path} (give the folder of the environment, or its python)")
        home().mkdir(parents=True, exist_ok=True)
        (home() / "program.json").write_text(json.dumps(self.program), encoding="utf-8")
        self._apply_program()
        self._warming.clear()
        return self.program_info()

    def _move_kept(self, new: str, move: bool) -> None:
        """Keep the deconvolutions in another folder (empty: the default one); move: the ones kept so far go along
        (in the background: gigabytes take a while)."""
        if self.moving["running"]:
            raise ApiError("the kept deconvolutions are still being moved")
        old, dest = keep.folder(), Path(new) if new else keep.default_folder()
        if new:
            try:
                dest.mkdir(parents=True, exist_ok=True)
                probe = dest / ".write-test"
                probe.write_text("", encoding="utf-8")
                probe.unlink()
            except OSError as e:
                raise ApiError(f"Foci Analyzer cannot write to {dest}: {e.strerror or e}") from e
        self.program["cache_dir"] = new
        if not move or not old.is_dir() or old.resolve() == dest.resolve():
            return
        total = keep.used_bytes()
        self.moving = {"running": True, "done": 0, "total": total, "from": str(old), "to": str(dest)}

        def go():
            try:
                keep.move(old, dest, lambda n: self.moving.update(done=n))
            finally:
                self.moving["running"] = False
        threading.Thread(target=go, daemon=True).start()

    def search_envs(self, body: dict) -> dict:
        """Environments with networks on this computer (envs.py), or in the folder the user chose."""
        folder = str(body.get("folder") or "").strip().strip('"')
        if body.get("browse"):
            if not body.get("chosen"):
                return choose("env", folder)
            folder = str(body["chosen"])
        if folder and not Path(folder).is_dir():
            raise ApiError(f"there is no such folder: {folder}")
        return {"found": envs.search(folder), "folder": folder}

    # ---- updates (updates.py)
    def update_info(self) -> dict:
        d = self.updates.data
        return {"current": __version__, "check": d["check"], "last_check": d["last_check"], "latest": d["latest"],
                "newer": bool(d["latest"] and updates.is_newer(d["latest"]["version"])), "show": self.updates.show(),
                "can_update": updates.layout() is not None, "repository": updates.REPOSITORY, **self.updating}

    def check_updates(self, quiet: bool = False) -> dict:
        try:
            found = updates.latest()
        except (OSError, ValueError) as e:
            if quiet:
                return self.update_info()
            raise ApiError(f"could not reach GitHub: {e}") from e
        with self.updates.lock:
            self.updates.data.update(latest=found, last_check=time.time())
            self.updates.save()
        return self.update_info()

    def check_updates_soon(self) -> None:
        """In the background, at most every 6 hours: at start, and whenever the window asks (every hour), so
        a program that keeps running still hears of a new version."""
        with self.updates.lock:
            if not self.updates.due() or getattr(self, "_checking", False):
                return
            self._checking = True

        def check():
            try:
                self.check_updates(quiet=True)
            finally:
                self._checking = False
        threading.Thread(target=check, daemon=True).start()

    def update_choice(self, body: dict) -> dict:
        d = self.updates.data
        choice = body.get("choice")
        if choice == "week":
            d["snooze_until"] = time.time() + 7 * updates.DAY
        elif choice == "skip" and d["latest"]:
            d["skip"] = d["latest"]["version"]
        if "check" in body:
            d["check"] = bool(body["check"])
        self.updates.save()
        return self.update_info()

    def start_update(self) -> dict:
        new = self.updates.data["latest"]
        if not new or not updates.is_newer(new["version"]):
            raise ApiError("there is no newer version")
        if updates.layout() is None:
            raise ApiError("this Foci Analyzer was not installed with the setup or install.sh; update it with git pull")
        if self.progress.running:
            raise ApiError("an analysis of all images is running; wait for it or stop it first")
        if self.updating["state"] in ("downloading", "restarting"):
            return self.update_info()
        nets = updates.networks_installed(updates.layout()["target"], models.installed(), models.python_for)
        self.updating.update(state="downloading", done=0, total=0, error="")

        def progress(done, total):
            self.updating.update(done=done, total=total)

        def go():
            try:
                updates.start(new, self.port, nets, progress)
            except Exception as e:  # noqa: BLE001 - shown in the window
                self.updating.update(state="failed", error=str(e))
                return
            self.updating["state"] = "restarting"
            time.sleep(1.5)  # the window reads "restarting" before the server stops
            models.stop_all()
            if self.stop_server:
                self.stop_server()

        threading.Thread(target=go, daemon=True).start()
        return self.update_info()

    def cancel(self) -> dict:
        """Stop what is being analyzed: before its next stage, and at once when a network is running."""
        self.cache.canceled = True
        if self.progress.running:
            self.progress.stop = True
        models.stop_all()
        self._warming.clear()
        return {"stopped": True}

    def set_conditions(self, items: list[dict], output: str = "", save: bool = True, left_out=None) -> dict:
        try:
            conditions = experiment.conditions_from_dicts(items)
        except (ValueError, TypeError, AttributeError) as e:
            raise ApiError(str(e)) from e
        images, remarks = experiment.scan(conditions)
        with self.lock:
            before = self.results_folder() if self.images else None
            self.conditions, self.images, self.remarks = conditions, images, remarks
            self.output = str(output or "").strip().strip('"')
            if left_out is not None:
                self.left_out = {str(i) for i in left_out}
            if not conditions:  # emptied (Clear all): what comes next is another experiment
                self.exp_name, self.exp_key = "", ""
        if save and self.results_folder() != before and not self.progress.running:
            # another results folder: the Results page and the viewer show its last run (or nothing)
            self.results, self.other = batch.Results(), None
            if self.results_folder():
                self.results.load(self.results_folder())
        if save:
            self._save_experiment()
        return self.experiment_state()

    def _save_experiment(self) -> None:
        """The experiment, for the next start (home folder), in the list of experiments (start screen), and with
        its results (experiment.json in the results folder, once that exists: a colleague who opens the folder gets
        the conditions): its name, conditions, images left out, the current settings and its images."""
        ids = {i.id for i in self.images}
        counts: dict[str, int] = {}
        for i in self.images:
            counts[i.condition] = counts.get(i.condition, 0) + 1
        state = {"name": self.exp_name, "conditions": self._conditions(), "output": self.output,
                 "left_out": sorted(i for i in self.left_out if i in ids), "settings": config.to_dict(self.settings),
                 "counts": counts, "images": [i.id for i in self.images],
                 "image_conditions": [i.condition for i in self.images]}
        home().mkdir(parents=True, exist_ok=True)
        (home() / "last_experiment.json").write_text(json.dumps(state), encoding="utf-8")
        folder = Path(self.results_folder()) if self.results_folder() else None
        if folder and self.images:
            recent.remember(home(), str(folder), state, before=self.exp_key)
            self.exp_key = str(folder)
        if folder and folder.is_dir() and self.images:
            try:
                batch._replace(folder / "experiment.json", lambda p: p.write_text(
                    json.dumps({"version": __version__, **state, "output": str(folder)}, indent=1), encoding="utf-8"))
            except OSError:
                pass  # a folder that cannot be written: the results cannot be either, the check says so

    # ---- experiments (the start screen of the Experiment page)
    def experiments(self) -> dict:
        """The experiments opened before, newest first, as cards; which one is open."""
        return {"experiments": [recent.card(e) for e in recent.load(home())],
                "current": recent.key(self.results_folder()) if self.images else ""}

    def open_experiment(self, body: dict) -> dict:
        """Open an experiment: one of the list (results: its results folder), or a folder chosen (browse): a results
        folder, or a folder that holds one. Its conditions, results folder and settings become the current ones;
        the experiment open until now keeps its own (in its experiment.json). A results folder of an older version
        (no experiment.json): its latest analysis's images and settings."""
        if self.progress.running:
            raise ApiError("an analysis is running: open another experiment when it is done")
        if body.get("browse"):
            folder = str(body.get("chosen") or "")
            if not folder:
                return choose("folder", self._beside_results())
            for name in ("Foci_Analyzer_results", "results"):  # the folder of the images: its results folder
                if not (Path(folder) / "experiment.json").is_file() and not (Path(folder) / "run.json").is_file() \
                        and (Path(folder) / name).is_dir():
                    folder = str(Path(folder) / name)
        else:
            folder = str(body.get("results") or "")
        if not folder:
            raise ApiError("which experiment?")
        state = recent.stored(home(), folder)
        if state is None and not (Path(folder) / "run.json").is_file():
            raise ApiError(f"{folder} holds no experiment of Foci Analyzer (experiment.json, or the tables of an "
                           "analysis): choose its results folder")
        if self.images:
            self._save_experiment()  # the experiment open until now, with its last settings
        self.other, self.use_all = None, False
        if state is None:  # results of a version before 2.0.0b20: the images of its latest analysis
            r = batch.Results()
            if not r.load(folder):
                raise ApiError(f"{folder} holds no experiment of Foci Analyzer")
            self.results, self.exp_name, self.exp_key = r, "", str(folder)
            out = self.use_run_images({})
            return {**out, "opened": self.experiment_state()["name"]}
        self.exp_name, self.exp_key = str(state.get("name") or ""), str(folder)
        self.results = batch.Results()
        self.set_conditions(state.get("conditions") or [], state.get("output") or folder, save=False,
                            left_out=state.get("left_out") or [])
        self.exp_name, self.exp_key = str(state.get("name") or ""), str(folder)
        if self.results_folder():
            self.results.load(self.results_folder())
        settings = state.get("settings") or (self.results.meta or {}).get("settings")
        if settings:
            try:
                self.set_settings(settings)
            except ApiError:
                pass  # settings of another version that no longer fit: the current ones stay
        self._save_experiment()
        return {**self.experiment_state(), "settings": config.to_dict(self.settings),
                "opened": self.experiment_state()["name"]}

    def new_experiment(self) -> dict:
        """An empty experiment (the one open until now is kept, in the list and its results folder)."""
        if self.progress.running:
            raise ApiError("an analysis is running: start another experiment when it is done")
        if self.images:
            self._save_experiment()
        self.other, self.use_all = None, False
        self.results = batch.Results()
        self.set_conditions([], "", save=False, left_out=[])
        self._save_experiment()
        return self.experiment_state()

    def forget_experiment(self, body: dict) -> dict:
        """Take an experiment off the list (nothing is deleted)."""
        recent.forget(home(), str(body.get("results") or ""))
        return self.experiments()

    def rename_experiment(self, body: dict) -> dict:
        self.exp_name = " ".join(str(body.get("name") or "").split())
        self._save_experiment()
        return self.experiment_state()

    def experiment_thumb(self, q: dict) -> tuple[bytes, str]:
        """The picture of an image of an experiment in the list (for its card): kept in its results folder, or made."""
        results, image_id = q.get("results", ""), q.get("id", "")
        state = recent.stored(home(), results) or {}
        if image_id not in (state.get("images") or []):
            raise ApiError("this image is not in that experiment", 404)
        path, _, series = image_id.rpartition("::")
        path, series = (path, int(series)) if path and series.isdigit() else (image_id, 0)
        folders = [Path(results) / ".thumbs", home() / "cache" / "thumbs"]
        nuclei = ((state.get("settings") or {}).get("image") or {}).get("nuclei_channel", self.settings.image.nuclei_channel)
        try:
            png, meta = thumbs.get(folders, image_id, path, series, int(nuclei or 0), lambda: read_image(path, series))
        except (OSError, ValueError, TypeError) as err:
            raise ApiError(f"cannot read {Path(path).name}: {report.explain(err)}") from err
        return self._thumb_reply(png, meta, q, int(nuclei or 0),
                                 int(((state.get("settings") or {}).get("image") or {}).get("cell_channel", 0) or 0))

    def leave_out(self, body: dict) -> dict:
        """Leave images out of the experiment (not analyzed, not used on the Results page; their results are kept)
        or take them in again."""
        ids = {str(i) for i in body.get("ids") or []}
        if body.get("out", True):
            self.left_out |= ids
        else:
            self.left_out -= ids
        self._save_experiment()
        return self.experiment_state()

    def results_folder(self) -> str:
        """The chosen results folder, or `Foci_Analyzer_results` next to the first image."""
        if self.output:
            return self.output
        return str(Path(self.images[0].folder) / "Foci_Analyzer_results") if self.images else ""

    def _conditions(self) -> list[dict]:
        return [vars(c) for c in self.conditions]

    def experiment_state(self) -> dict:
        folder = self.results_folder()
        return {"name": self.exp_name or (recent.default_name(folder) if folder else ""), "named": bool(self.exp_name),
                "conditions": self._conditions(), "images": [i.to_dict() for i in self.images],
                "remarks": self.remarks, "output": self.output, "results_folder": self.results_folder(),
                "left_out": sorted(self.left_out & {i.id for i in self.images}), "analyzed": self.analyzed()}

    def analyzed(self) -> dict:
        """The analysis on the Results page (the latest one, unless another is shown): its images, whether it used
        the current settings, and per image of the experiment its state there."""
        meta = self.results.meta or {}
        return {"ids": list(meta.get("images", {})), "current": bool(meta) and meta.get("settings") == config.to_dict(self.settings),
                "settings": meta.get("settings"), "when": meta.get("when"),
                "name": self._run_label(self.results.folder) if self.results.folder else None,
                "last": bool(self.results.folder) and Path(self.results.folder).resolve() == Path(self.results_folder() or ".").resolve(),
                "states": self.image_states()}

    def image_states(self) -> dict:
        """Per image of the experiment, in the analysis on the Results page: state "done" (analyzed with the
        current settings), "other" (with other settings), "changed" (the file changed, or cells were removed or
        put back by hand, since), "failed" (with why) or "new" (not in it); its number of cells (in the first frame)
        and its mean number of foci per cell (per foci channel)."""
        r, meta = self.results, self.results.meta or {}
        had, failed = meta.get("images") or {}, meta.get("failed") or {}
        same = bool(meta) and meta.get("settings") == config.to_dict(self.settings)
        try:
            removed = self.removed_table() if had else None
        except (OSError, ValueError):
            removed = None
        counts: dict = {}
        c = r.cells
        if len(c) and "path" in c:
            first = c[c["frame"] == 1] if "frame" in c else c
            foci = [k for k in first.columns if re.fullmatch(r"foci_ch\d+", k)]
            g = first.groupby("path", sort=False)
            n = g.size()
            means = g[foci].mean() if foci else None
            for path, k in n.items():
                counts[path] = {"cells": int(k), "foci": {col.removeprefix("foci_"): round(float(means.loc[path, col]), 1)
                                                         for col in foci} if means is not None else {}}
        out = {}
        for e in self.images:
            if e.id in had:
                st = {"state": "done" if same else "other"}
                stamp = had[e.id].get("stamp") if isinstance(had[e.id], dict) else None
                if isinstance(stamp, list) and len(stamp) == 2 and removed is not None:
                    now = batch.image_stamp(e, removed)
                    if now[0] != stamp[0]:
                        st = {"state": "changed", "why": "the file changed since it was analyzed"}
                    elif now[1] != stamp[1]:
                        st = {"state": "changed", "why": "cells were removed or put back by hand since it was analyzed"}
                st.update(counts.get(e.id, {"cells": 0}))
            elif e.id in failed:
                st = {"state": "failed", "why": str(failed[e.id])}
            else:
                st = {"state": "new"}
            if e.id in self.left_out:
                st["out"] = True
            out[e.id] = st
        return out

    def state(self) -> dict:
        return {"version": __version__, "schema": config.schema(), "settings": config.to_dict(self.settings),
                "models": models.available(), "catalog": models.catalog(), "installed": models.installed(), "gpu": models.gpu_ready(), "batch": self.progress.to_dict(),
                **self.experiment_state()}

    # ---- images
    def entry(self, image_id: str) -> experiment.ImageEntry:
        for i in self.images:  # only images of the experiment can be read
            if i.id == image_id:
                return i
        raise ApiError("this image is not in the experiment", 404)

    def image(self, image_id: str):
        e = self.entry(image_id)
        try:
            return self.store.get(e.id, e.path, e.series)
        except (OSError, ValueError) as err:
            raise ApiError(f"cannot read {Path(e.path).name}: {err}") from err

    def thumb(self, q: dict) -> tuple[bytes, str]:
        """The small picture of an image for the Experiment page (thumbs.py): a PNG of 8-bit gray rows (frame by
        frame, channel by channel) and what it shows, with the colors of its channels as the viewer would show the
        image (look: {"mode": "image"|"fa", "picked": {channel: "#rrggbb"}})."""
        e = self.entry(q.get("path", ""))
        folders = [Path(self.results_folder()) / ".thumbs"] if self.results_folder() else []
        folders.append(home() / "cache" / "thumbs")  # when the results folder cannot be written

        def read():
            if self.store.has(e.id):
                im = self.store.get(e.id, e.path, e.series)
                return im.data, im.info
            return read_image(e.path, e.series)
        try:
            png, meta = thumbs.get(folders, e.id, e.path, e.series, self.settings.image.nuclei_channel, read)
        except (OSError, ValueError) as err:
            raise ApiError(f"cannot read {Path(e.path).name}: {report.explain(err)}") from err
        return self._thumb_reply(png, meta, q, self.settings.image.nuclei_channel, self.settings.image.cell_channel)

    @staticmethod
    def _thumb_reply(png: Path, meta: dict, q: dict, nuclei: int, cell: int) -> tuple[bytes, str]:
        """A picture and what it shows, with the colors of its channels (look: {"mode", "picked"})."""
        try:
            look = json.loads(q["look"]) if q.get("look") else {}
        except ValueError:
            look = {}
        look = look if isinstance(look, dict) else {}
        n = meta["channels"]
        colors = export.default_colours(n, nuclei, cell, meta.get("colors") if look.get("mode", "image") == "image" else None)
        picked = look.get("picked") if isinstance(look.get("picked"), dict) else {}
        hexes = []
        for c in range(n):
            h = picked.get(str(c))
            hexes.append(h if isinstance(h, str) and re.fullmatch(r"#[0-9a-fA-F]{6}", h) else "#{:02x}{:02x}{:02x}".format(*colors[c]))
        info = {k: meta[k] for k in ("w", "h", "channels", "frames", "of_frames", "slices", "size", "crop")}
        return png.read_bytes(), json.dumps({**info, "colors": hexes})

    def image_info(self, image_id: str) -> dict:
        im = self.image(image_id)
        return {**im.info.to_dict(), "ranges": [im.display_range(c) for c in range(im.info.channels)],
                "scale": im.scale}

    def _plane_args(self, q: dict, info):
        try:
            t, level = int(q.get("t", 0)), int(q.get("level", 0))
            z = q.get("z", "mip")
            z = None if z == "mip" else z if z in ("edf", "sum") else int(z)
        except (KeyError, ValueError) as e:
            raise ApiError("t, z and level must be numbers (z may be 'mip')") from e
        if not (0 <= t < info.frames and 0 <= level <= 8 and (not isinstance(z, int) or 0 <= z < info.slices)):
            raise ApiError("outside the image")
        return t, z, level

    @staticmethod
    def _crop(plane: np.ndarray, q: dict) -> tuple[bytes, int, int]:
        h, w = plane.shape
        try:
            x0, y0 = int(q.get("x", 0)), int(q.get("y", 0))
            x1, y1 = x0 + int(q.get("w", w)), y0 + int(q.get("h", h))
        except ValueError as e:
            raise ApiError("x, y, w and h must be numbers") from e
        x0, y0, x1, y1 = max(0, x0), max(0, y0), min(w, x1), min(h, y1)
        if x1 <= x0 or y1 <= y0:
            raise ApiError("outside the image")
        return np.ascontiguousarray(plane[y0:y1, x0:x1]).astype("<u2", copy=False).tobytes(), x1 - x0, y1 - y0

    @contextmanager
    def _showing(self, text: str):
        """Something the viewer waits for, for the status bar (activity); gives the function that tells how far it is."""
        entry = [text, time.time(), None]

        def progress(done, total):
            entry[2] = done / max(total, 1)
        with self.lock:
            self._showing_now[id(entry)] = entry
        try:
            yield progress
        finally:
            with self.lock:
                self._showing_now.pop(id(entry), None)

    def region(self, q: dict) -> tuple[bytes, int, int]:
        im = self.image(q.get("path", ""))
        t, z, level = self._plane_args(q, im.info)
        try:
            c = int(q["c"])
        except (KeyError, ValueError) as e:
            raise ApiError("c must be a number") from e
        if not 0 <= c < im.info.channels:
            raise ApiError("outside the image")
        if z == "edf" and not im.has(t, c, z):  # takes a few seconds for a large stack
            with self._showing(f"EDF projection of channel {c + 1}") as progress:
                return self._crop(im.plane(t, c, z, level, progress), q)
        return self._crop(im.plane(t, c, z, level), q)

    # ---- analysis of the image in the viewer
    def frame(self, image_id: str, t: int, only_candidates: bool = False, box: list | None = None,
              segment_only: bool = False, deconvolve_only: bool = False, show: bool = True) -> pipeline.FrameResult:
        """Analyze frame t of an image; `box` (x0, y0, x1, y1 in pixels) limits it to a part, for the preview.
        segment_only: the cells only. A part inside a part segmented before with the same settings takes its
        cells from there instead of segmenting again. deconvolve_only: the deconvolved foci channels, to look at.
        show=False: the viewer keeps showing the result it has."""
        im = self.image(image_id)
        if not 0 <= t < im.info.frames:
            raise ApiError("outside the image")
        with self.lock:
            settings = self.settings
        asked, settings = settings, pipeline.for_image(settings, im.info)  # the automatic projection filled in
        data, key, offset = im.data[t], f"{image_id}|{t}", (0, 0)
        x0, y0, x1, y1 = 0, 0, im.info.width, im.info.height
        if box:
            try:
                x0, y0, x1, y1 = (int(v) for v in box)
            except (TypeError, ValueError) as e:
                raise ApiError("the part to analyze must be four numbers") from e
            x0, y0, x1, y1 = max(0, x0), max(0, y0), min(im.info.width, x1), min(im.info.height, y1)
            if x1 - x0 < 32 or y1 - y0 < 32:
                raise ApiError("the visible part of the image is too small to analyze")
        seg_key = (image_id, t, json.dumps(pipeline.finding_key(settings) | config.image_key(settings.image), sort_keys=True,
                                           default=str))
        known, (x0, y0), by = self._known_cells(seg_key, x0, y0, x1, y1, im.info, settings)
        if known is None and not deconvolve_only and self._kept_cells(image_id, t, seg_key, im.info, settings):
            known, (x0, y0), by = self._known_cells(seg_key, x0, y0, x1, y1, im.info, settings)
        dec_key = (image_id, t, json.dumps(config.prepare_key(settings.image), sort_keys=True, default=str))
        wanted = {did for did, _, foci in pipeline.wanted_deconvolutions(im.info, settings) if not (foci and segment_only)}
        decons, (x0, y0) = self._known_decon(dec_key, wanted, x0, y0, x1, y1, settings, moveable=known is None)
        missing = wanted - set(decons)
        if missing and (x0, y0, x1, y1) != (0, 0, im.info.width, im.info.height):
            # a part: cut from the whole frame as an analysis deconvolved it (kept on disk), not deconvolved again
            with self._showing("Looking for the deconvolved image kept from before"):
                kept = pipeline.kept_deconvolutions(data, im.info, settings, only=missing)
            if kept:
                self._remember_decon(dec_key, *kept, 0, 0)
                decons, (x0, y0) = self._known_decon(dec_key, wanted, x0, y0, x1, y1, settings,
                                                     moveable=known is None and not decons)
        whole = (x0, y0, x1, y1) == (0, 0, im.info.width, im.info.height)
        if not whole:
            data, key, offset = data[:, :, y0:y1, x0:x1], f"{key}|{x0},{y0},{x1},{y1}", (x0, y0)
        try:
            with self.compute_lock:
                r = pipeline.analyze_frame(self.cache, key, data, im.info, asked, only_candidates, segment_only,
                                           known, deconvolve_only, decons, by, self._larger_parts(dec_key, key, x0, y0, x1, y1, settings))
        except ValueError as e:
            raise ApiError("stopped" if self.cache.canceled else str(e)) from e
        with self.lock:
            self._parts[(*dec_key, key)] = (x0, y0, r.border, r.labels.shape[1:])
            self._parts.move_to_end((*dec_key, key))
            while len(self._parts) > 100:
                self._parts.popitem(last=False)
        r.offset = offset
        r.sigs = pipeline.view_signatures(settings)
        r.asked, r.boxed = self._asked_with(asked), bool(box) and not whole  # all of it was visible: not a part
        if known is None and not deconvolve_only:
            with self.lock:
                self._segs[seg_key + (x0, y0)] = (r.found, r.border, r.binning, "")
                self._trim(self._segs, 24, 0.05)
            if whole:
                self._keep_cells(image_id, settings, r, im.info)
        # deconvolved here: parts inside this one take it from here
        self._remember_decon(dec_key, {did: d for did, d in r.decon.items() if did not in decons}, r.border, x0, y0)
        if not show:
            return r
        if deconvolve_only:  # cells and foci that are shown (with these settings, of this part) stay
            with self.lock:
                have = self.last.get((image_id, t))
            if (have is not None and have.asked == r.asked and not have.key.endswith("|deconvolved")
                    and have.offset == r.offset and have.labels.shape[1:] == r.labels.shape[1:]):
                have = have.with_deconvolved(r)
                self._keep(image_id, t, have, self._stamps.get((image_id, t)), whole)
                return have
        if not only_candidates:
            self._keep(image_id, t, r, None, whole)
        return r

    @staticmethod
    def _asked_with(settings) -> str:
        return json.dumps(config.to_dict(settings), sort_keys=True, default=str)

    @staticmethod
    def _trim(items: OrderedDict, most: int, share: float) -> None:
        """Keep at most this many, and at most this part of the memory of the computer (the last one always stays)."""
        while len(items) > most or (len(items) > 1 and held(*items.values()) > share * memory()):
            items.popitem(last=False)

    def _kept_cells(self, image_id: str, t: int, seg_key: tuple, info, s) -> bool:
        """The nuclei or cells of this frame as an analysis in the results folder found them with these settings
        (its `.segmentation`), made known like a segmentation of the whole frame: changing a foci setting of an
        image analyzed before does not segment again. True when found."""
        folder = self.results_folder()
        have = self._segs.get(seg_key + (0, 0))
        if not folder or (have and have[3] in ("", pipeline.chosen_by(s))):
            return False
        try:
            found = batch.find_segmentation(folder, self.entry(image_id), s)
        except ApiError:
            return False
        if not found or t >= len(found[0]):
            return False
        lab, (n, b) = found[0][t], (s.image.xy_binning, s.image.crop_border)
        b = b if b and min(info.height, info.width) > 2 * b + 8 else 0
        if lab.ndim != 3 or lab.shape[1:] != ((info.height - 2 * b) // n, (info.width - 2 * b) // n):
            return False
        with self.lock:
            self._segs[seg_key + (0, 0)] = (lab, b, n, found[2])
            self._trim(self._segs, 24, 0.05)
        return True

    def _keep_cells(self, image_id: str, s, r: pipeline.FrameResult, info) -> None:
        """A segmentation of a whole single image goes to the results folder (`.segmentation`, in the background),
        so that Analyze all images and a later preview take it instead of segmenting again."""
        folder = self.results_folder()
        if not folder or info.frames != 1 or not (s.image.cell_channel or s.image.nuclei_channel):
            return
        try:
            entry = self.entry(image_id)
        except ApiError:
            return
        fp = batch.segmentation_fingerprint(entry, s)
        if not fp or batch.has_segmentation(folder, image_id, fp):
            return
        notes = [n for n in r.remarks if n.startswith(("nuclei: ", "cells: "))]

        def go():
            try:
                batch.save_segmentation(folder, image_id, fp, [r.found], [notes])
            except OSError:
                pass  # only a help
        threading.Thread(target=go, daemon=True, name="keep-cells").start()

    # ---- the frames the viewer shows (self.last): the shown one, the ones before, and those read ahead
    def _keep(self, image_id: str, t: int, r: pipeline.FrameResult, stamp: tuple | None, whole: bool = True) -> None:
        """Frame t is shown or read ahead: kept, the oldest go. stamp: what a frame from the results folder was read
        for (None: analyzed here). whole: of the whole frame (not a part): a part analyzed later shows its cells and
        images around it (_context)."""
        with self.lock:
            self.last[(image_id, t)] = r
            self.last.move_to_end((image_id, t))
            if whole:
                self._whole[(image_id, t)] = r
                self._whole.move_to_end((image_id, t))
                while len(self._whole) > 2:
                    self._whole.popitem(last=False)
            if stamp is None:
                self._stamps.pop((image_id, t), None)
            else:
                self._stamps[(image_id, t)] = stamp
            # the images looked at before, with their deconvolved and filtered images: going back to one shows it at
            # once. At most 16 frames, and a quarter of the memory of the computer
            before = list(self.last)
            self._trim(self.last, 16, 0.25)
            for old in before:
                if old not in self.last:
                    self._stamps.pop(old, None)

    def _stamp(self) -> tuple:
        """What a frame read from the results folder depends on: that analysis, the settings, the cells removed by hand."""
        return (self.results.folder, (self.results.meta or {}).get("when"), json.dumps(config.to_dict(self.settings), sort_keys=True),
                self.removed_version)

    def _read_ahead(self, image_id: str, t: int) -> None:
        """A frame from the results folder is shown: the frames next to it (in the direction of the last step first) are
        read, and their outlines made, in the background, so stepping or playing through a time-lapse shows them at
        once. A newer frame shown stops it."""
        with self.lock:
            last = self._ahead
            step = -1 if last and last[0] == image_id and t < last[1] else 1
            self._ahead_gen += 1
            self._ahead = (image_id, t, step, self._ahead_gen)
            if self._ahead_thread is None:
                self._ahead_thread = threading.Thread(target=self._ahead_loop, daemon=True, name="read-ahead")
                self._ahead_thread.start()
        self._ahead_event.set()

    def _ahead_loop(self) -> None:
        while True:
            self._ahead_event.wait()
            self._ahead_event.clear()
            with self.lock:
                image_id, t, step, gen = self._ahead
            try:
                frames = self.image(image_id).info.frames
                for nt in (t + step, t + 2 * step, t - step):
                    if not 0 <= nt < frames:
                        continue
                    # after what the window asks for the frame shown (it asks within a fraction of a second)
                    waited = 0.0
                    while waited < 3 and self.last_seen is not None and time.monotonic() - self.last_seen < 0.25:
                        time.sleep(0.05)
                        waited += 0.05
                    if gen != self._ahead_gen or self.progress.running:
                        break
                    stamp = self._stamp()
                    with self.lock:
                        have = self._stamps.get((image_id, nt)) == stamp
                    if not have:
                        r = self.stored(image_id, nt)
                        if r is None or gen != self._ahead_gen:
                            break
                        self._keep(image_id, nt, r, stamp)
                        with self.lock:  # behind the frame shown, which must not be the first to go
                            if (image_id, t) in self.last:
                                self.last.move_to_end((image_id, t))
                    with self.lock:
                        wants = list(self._wants.get(image_id, {}))
                    for q in wants:
                        if gen != self._ahead_gen:
                            break
                        try:
                            self.contours({**dict(q), "path": image_id, "t": str(nt)})
                        except Exception:  # noqa: BLE001, S110 - only reading ahead: the window asks again itself
                            pass
            except Exception:  # noqa: BLE001, S110 - only reading ahead
                pass


    @staticmethod
    def _inside(sx: int, sy: int, sb: int, shape: tuple, x0: int, y0: int, x1: int, y1: int, s) -> tuple | None:
        """Where the prepared image of the part (x0, y0, x1, y1) lies in that of a part prepared before (its corner
        sx, sy, its border sb, the shape (Y, X) of its prepared image): (rows, columns, corner), with the corner
        moved left and up by less than the binning so that the pixels line up; None when it is not inside."""
        n, b = s.image.xy_binning, s.image.crop_border
        px, py = sx + sb, sy + sb  # where the prepared image of that part starts
        ax, ay = x0 - (x0 + b - px) % n, y0 - (y0 + b - py) % n
        bb = b if b and min(x1 - ax, y1 - ay) > 2 * b + 8 else 0
        if bb != b:
            return None
        w, h = (x1 - ax - 2 * b) // n, (y1 - ay - 2 * b) // n
        i, j = (ay + b - py) // n, (ax + b - px) // n
        if ax >= 0 and ay >= 0 and i >= 0 and j >= 0 and i + h <= shape[0] and j + w <= shape[1]:
            return slice(i, i + h), slice(j, j + w), (ax, ay)
        return None

    def _known_cells(self, seg_key: tuple, x0: int, y0: int, x1: int, y1: int, info, s) -> tuple:
        """The cells of the part (x0, y0, x1, y1) cut from a part segmented before with the same settings, the
        corner of the part, moved left and up by less than the binning so that the pixels line up, and the sizes they
        were chosen by ("": all objects found); or None and the corner unchanged."""
        with self.lock:
            found = [(k[-2:], v) for k, v in self._segs.items() if k[:-2] == seg_key]
        for (sx, sy), (lab, sb, _, by) in reversed(found):
            if by and by != pipeline.chosen_by(s):  # kept by an earlier version, for other sizes
                continue
            at = self._inside(sx, sy, sb, lab.shape[1:], x0, y0, x1, y1, s)
            if at:
                return lab[:, at[0], at[1]].copy(), at[2], by
        return None, (x0, y0), ""

    def kept_views(self, q: dict) -> dict:
        """Whether the deconvolved foci channels of this frame are kept on disk (key R then includes Deconvolved:
        it is read, not computed)."""
        im = self.image(q.get("path", ""))
        try:
            t = int(q.get("t", 0))
        except ValueError as e:
            raise ApiError("t must be a number") from e
        if not 0 <= t < im.info.frames:
            raise ApiError("outside the image")
        with self.lock:
            s = self.settings
        return {"deconvolved": bool(pipeline.kept_deconvolutions(im.data[t], im.info, s, look_only=True))}

    def _larger_parts(self, dec_key: tuple, key: str, x0: int, y0: int, x1: int, y1: int, s) -> list:
        """The parts of this frame analyzed before that this part (with this key in the cache) lies in, the last one first:
        their key, and the rows and columns of this part in them."""
        with self.lock:
            parts = [(k[-1], v) for k, v in self._parts.items() if k[:-1] == dec_key and k[-1] != key]
        out = []
        for k, (sx, sy, sb, shape) in reversed(parts):
            at = self._inside(sx, sy, sb, shape, x0, y0, x1, y1, s)
            if at and at[2] == (x0, y0):
                out.append((k, at[0], at[1]))
        return out

    def _remember_decon(self, dec_key: tuple, stacks: dict, border: int, x0: int, y0: int) -> None:
        """Deconvolved channels (by decon_id) of the part with this corner, each kept by itself: the nuclei and the foci
        channels are not always deconvolved together."""
        with self.lock:
            for did, (stack, where) in stacks.items():
                key = (*dec_key, did, x0, y0)
                self._decs[key] = (stack, where, border)
                self._decs.move_to_end(key)
            self._trim(self._decs, 24, 0.2)

    def _known_decon(self, dec_key: tuple, wanted: set, x0: int, y0: int, x1: int, y1: int, s, moveable: bool) -> tuple:
        """Those of the wanted deconvolved channels (by decon_id) that are there for the part (x0, y0, x1, y1), cut from
        a part deconvolved before (the whole image, or a larger part), and the corner of the part (moved only when
        `moveable`: the cells may have fixed it already). Cut from a larger part, the deconvolution is even better than
        of the part itself: no edge of the part to deconvolve at."""
        with self.lock:
            found = [(k, v) for k, v in self._decs.items() if k[:-3] == dec_key and k[-3] in wanted]
        out: dict = {}
        for (*_, did, sx, sy), (stack, where, sb) in reversed(found):
            at = None if did in out else self._inside(sx, sy, sb, stack.shape[1:], x0, y0, x1, y1, s)
            if at and (moveable or at[2] == (x0, y0)):
                # the whole of it, or a copy of the part (so that the whole can go)
                whole = all(p.stop - p.start == n for p, n in zip(at[:2], stack.shape[1:]))
                out[did] = (stack if whole else stack[:, at[0], at[1]].copy(), where)
                (x0, y0), moveable = at[2], False  # the other channels on the same pixels
        return out, (x0, y0)

    def shown(self, image_id: str, t: int) -> pipeline.FrameResult:
        """The last finished analysis of this frame: overlays never start an analysis themselves."""
        r = self.last_result(image_id, t)
        if r is None:
            raise ApiError("this image is not analyzed yet", 404)
        return r

    def removed_table(self):
        folder = self.results_folder()
        if self._removed is None or self._removed[0] != folder:
            self._removed = (folder, curation.load(folder))
        return self._removed[1]

    def last_result(self, image_id: str, t: int) -> pipeline.FrameResult | None:
        """The last analysis of this frame without the cells removed by hand (in the tables), or None."""
        with self.lock:
            raw = self.last.get((image_id, t))
            have = self._curated.get((image_id, t))
        if raw is None:
            return None
        if have and have[0] is raw and have[1] == self.removed_version:
            return have[2]
        r = curation.apply(raw, curation.points(self.removed_table(), image_id, t))
        with self.lock:
            self._curated[(image_id, t)] = (raw, self.removed_version, r)
        return r

    def toggle_cell(self, body: dict) -> dict:
        """Remove the clicked cell from the analysis, or put it back; kept in the results folder."""
        image_id, t = body.get("path", ""), int(body.get("t", 0))
        with self.lock:
            raw = self.last.get((image_id, t))
        if raw is None:
            raise ApiError("this image is not analyzed yet", 404)
        folder = self.results_folder()
        if not folder:
            raise ApiError("there is no results folder: add images on the Experiment page first")
        try:
            df, now = curation.toggle(self.removed_table(), raw, image_id, t, float(body["x"]), float(body["y"]),
                                      int(body.get("z", -1)))
        except (KeyError, TypeError, ValueError) as e:
            raise ApiError(str(e)) from e
        curation.save(folder, df)
        self._removed = (folder, df)
        self.removed_version += 1
        out = self._payload(self.last_result(image_id, t), stored=False)
        out["toggled"] = "removed" if now else "back"
        return out

    def set_cells(self, body: dict) -> dict:
        """Remove several cells (points in them) from the analysis at once, or put them back."""
        image_id, t = body.get("path", ""), int(body.get("t", 0))
        with self.lock:
            raw = self.last.get((image_id, t))
        if raw is None:
            raise ApiError("this image is not analyzed yet", 404)
        folder = self.results_folder()
        if not folder:
            raise ApiError("there is no results folder: add images on the Experiment page first")
        try:
            pts = [(float(x), float(y), int(z)) for x, y, z in body["points"]]
            df, n = curation.set_removed(self.removed_table(), raw, image_id, t, pts, bool(body.get("remove", True)))
        except (KeyError, TypeError, ValueError) as e:
            raise ApiError(str(e)) from e
        curation.save(folder, df)
        self._removed = (folder, df)
        self.removed_version += 1
        out = self._payload(self.last_result(image_id, t), stored=False)
        out["changed"] = n
        return out

    def removed_counts(self, image_id: str) -> dict:
        """How many cells are removed by hand: in this image (all its frames) and in all images, and in how many."""
        df = self.removed_table()
        return {"image": int((df["image"] == image_id).sum()), "all": len(df), "images": int(df["image"].nunique())}

    def reset_cells(self, body: dict) -> dict:
        """Put all cells removed by hand back: in one image (all its frames) or in all images. The rows that were
        taken out come back to the browser, so that the putting back can be undone (restore_cells)."""
        folder = self.results_folder()
        if not folder:
            raise ApiError("there is no results folder: add images on the Experiment page first")
        image_id, t = body.get("path", ""), int(body.get("t", 0))
        df = self.removed_table()
        out = df["image"] == image_id if body.get("scope") == "image" else pd.Series(True, index=df.index)
        rows = df[out][curation.COLUMNS].astype({"image": str}).values.tolist()
        return self._set_removed(folder, df[~out].reset_index(drop=True), image_id, t, {"rows": rows, "changed": len(rows)})

    def restore_cells(self, body: dict) -> dict:
        """Remove again the cells of rows that reset_cells took out (undo)."""
        folder = self.results_folder()
        if not folder:
            raise ApiError("there is no results folder: add images on the Experiment page first")
        try:
            rows = pd.DataFrame([[str(i), int(f), float(x), float(y), int(z)] for i, f, x, y, z in body.get("rows", [])],
                                columns=curation.COLUMNS)
        except (TypeError, ValueError) as e:
            raise ApiError(str(e)) from e
        df = self.removed_table()
        df = rows if df.empty else pd.concat([df, rows], ignore_index=True).drop_duplicates(ignore_index=True)
        return self._set_removed(folder, df, body.get("path", ""), int(body.get("t", 0)), {"changed": len(rows)})

    def _set_removed(self, folder, df, image_id: str, t: int, out: dict) -> dict:
        curation.save(folder, df)
        self._removed = (folder, df)
        self.removed_version += 1
        r = self.last_result(image_id, t) if image_id else None
        if r is not None:
            out["preview"] = self._payload(r, stored=False)
        out["counts"] = self.removed_counts(image_id)
        return out

    def estimate(self, body: dict) -> dict:
        """Foci size and threshold for one foci channel, in the cells of the last analysis of the shown frame; after the
        analysis of a part with too few of them, in more of the frame (_more_for_estimate)."""
        image_id, t = body.get("path", ""), int(body.get("t", 0))
        r = self.shown(image_id, t)
        with self.lock:
            s = self.settings
        try:
            fc = s.foci[int(body["index"])]
        except (KeyError, ValueError, IndexError) as e:
            raise ApiError("no such foci channel") from e
        if fc.method not in ("watershed", "multi-scale"):
            raise ApiError("the estimate is for the watershed and multi-scale methods only")
        what = "cells" if s.image.cell_channel else "nuclei"
        if r.key.endswith("|deconvolved"):  # Deconvolve image only: no cells yet
            raise ApiError(f"no estimate: the estimate uses the {what} found, so press Segment {what} (S) or "
                           "Analysis preview (A) first")
        zoomed = r.offset != (0, 0) or r.boxed
        if zoomed:
            self.cache.canceled = False  # of a Cancel before this
            r = self._more_for_estimate(image_id, t, r, self.image(image_id), s, fc)
        part = r.offset != (0, 0) or r.boxed
        if not r.labels.any():
            raise ApiError(f"no estimate: no {what} were found in this image. Check the settings under Nuclei / cells, "
                           f"then press Segment {what} (S) again")
        im = self.image(image_id)
        problems = pipeline.channel_problems(im.info.channels, s, cells=False)
        mine = [p for p in problems if p.startswith(f"Foci channel {int(body['index']) + 1} ")]
        if mine:
            raise ApiError("no estimate: " + mine[0])
        data = im.data[t]
        if r.offset != (0, 0) or r.labels.shape[1] * r.binning + 2 * r.border < im.info.height - r.binning:
            x0, y0 = r.offset  # the analyzed part of a large image
            data = data[:, :, y0:y0 + r.labels.shape[1] * r.binning + 2 * r.border, x0:x0 + r.labels.shape[2] * r.binning + 2 * r.border]
        prepared, cal, _ = pipeline._prepare(data, im.info, s)
        if prepared.shape[-2:] != r.labels.shape[-2:]:
            raise ApiError("the analysis does not fit this image any more: press Analysis preview")
        # the image the foci will be detected in: the deconvolved one when they are detected in it. After Segment nuclei
        # (or with other deconvolution settings than the last analysis) it is made here; the analysis then takes it over
        stack = prepared[fc.channel - 1]
        did = next((d for d, c, foci in pipeline.wanted_deconvolutions(im.info, s) if foci and c == fc.channel), None)
        on = s.foci_general.detect_on  # the raw heights are for the watershed method only, as in the analysis
        in_decon = on == "deconvolved" or (on == "deconvolved, raw heights" and fc.method != "watershed")
        if did and in_decon and prepared.shape[1] > 1:
            x0, y0 = r.offset
            box = [x0, y0, x0 + data.shape[-1], y0 + data.shape[-2]] if data.shape != im.data[t].shape else None
            self.cache.canceled = False
            made = self.frame(image_id, t, box=box, deconvolve_only=True, show=False)
            if did not in made.decon or made.decon[did][0].shape != stack.shape or made.offset != r.offset:
                raise ApiError("no estimate: the image could not be deconvolved: press Analysis preview first")
            stack = made.decon[did][0]
        try:
            return {**an.estimate_foci(stack, r.labels, cal, s.foci_general, fc), "part": part, "zoomed": zoomed}
        except ValueError as e:
            raise ApiError(f"no estimate: {e}") from e

    def _more_for_estimate(self, image_id: str, t: int, r: pipeline.FrameResult, im, s, fc) -> pipeline.FrameResult:
        """For an estimate after the analysis of a part (zoomed in): the cells of the whole frame, as the viewer draws them
        around the part, when they are known and nothing has to be deconvolved for it. Else the part, made larger until it
        has ENOUGH_CELLS cells (or is the whole frame): the few foci of one nucleus give no good estimate."""
        info = im.info
        base = self._context(image_id, t, r, "cells", {})
        if base is None and not pipeline.deconvolves_cells(s):  # segmented as a whole before, perhaps by Analyze all images
            f = pipeline.for_image(s, info)
            key = (image_id, t, json.dumps(pipeline.finding_key(f) | config.image_key(f.image), sort_keys=True, default=str))
            self._kept_cells(image_id, t, key, info, f)
            if self._known_cells(key, 0, 0, info.width, info.height, info, f)[0] is not None:
                base = self.frame(image_id, t, segment_only=True, show=False)
        in_decon = s.foci_general.detect_on == "deconvolved" or (s.foci_general.detect_on != "raw" and fc.method != "watershed")
        did = next((d for d, c, foci in pipeline.wanted_deconvolutions(info, s) if foci and c == fc.channel), None)
        if base is not None and base.labels.any():
            key = (image_id, t, json.dumps(config.prepare_key(s.image), sort_keys=True, default=str))
            if (not (did and in_decon) or info.slices <= 1
                    or did in self._known_decon(key, {did}, 0, 0, info.width, info.height, s, moveable=False)[0]
                    or pipeline.kept_deconvolutions(im.data[t], info, s, look_only=True, only={did})):
                return base
        while (r.offset != (0, 0) or r.boxed) and (n := len(np.unique(r.labels)) - 1) < an.ENOUGH_CELLS:
            (x0, y0), h, w = r.offset, *(v * r.binning + 2 * r.border for v in r.labels.shape[1:])
            # as much larger as the number of cells asks for, with some to spare: 1.5 to 3 times as wide and high
            more = min(3.0, max(1.5, (1.3 * an.ENOUGH_CELLS / n) ** 0.5)) if n else 2.0
            w2, h2 = min(info.width, int(w * more) + 1), min(info.height, int(h * more) + 1)
            x0 = min(max(0, x0 - (w2 - w) // 2), info.width - w2)
            y0 = min(max(0, y0 - (h2 - h) // 2), info.height - h2)
            if (w2, h2) == (w, h):
                break
            r = self.frame(image_id, t, box=[x0, y0, x0 + w2, y0 + h2], segment_only=True, show=False)
        return r

    def estimate_iterations(self, body: dict) -> dict:
        """The number of deconvolution iterations for the shown frame: per foci channel on some areas of it
        (deconvolution.estimate_iterations), and one number for all (the mean, in steps of 5); per_channel: the
        channels need clearly different numbers (each its own then). The image itself is not deconvolved."""
        image_id, t = body.get("path", ""), int(body.get("t", 0))
        if not image_id:
            raise ApiError("open an image first")
        with self.lock:
            s = self.settings
        im = self.image(image_id)
        if im.info.slices <= 1:
            raise ApiError("deconvolution needs a stack: this image has one plane")
        problems = pipeline.channel_problems(im.info.channels, s, cells=False)
        if problems:
            raise ApiError("no estimate: " + "; ".join(problems))
        prepared, cal, _ = pipeline._prepare(im.data[min(t, im.info.frames - 1)], im.info, s)
        channels, notes, coarse = [], [], None
        for fc in s.foci:
            optics, why = deconvolution.resolve(pipeline.calibrated(im.info, s), cal, s.foci_general, fc)
            if optics is None:
                notes.append(f"channel {fc.channel}: " + "; ".join(why))
                continue
            coarse = coarse or deconvolution.coarse_sampling(optics, cal.pixel_size, cal.z_spacing,
                                                             any(w.startswith("NA ") for w in why))
            k = deconvolution.psf(optics, cal.pixel_size, cal.z_spacing, prepared.shape[1])
            try:
                r = deconvolution.estimate_iterations(prepared[fc.channel - 1], k)
            except ValueError as e:
                notes.append(f"channel {fc.channel}: no estimate ({e})")
                continue
            channels.append({"channel": fc.channel, **r})
        if not channels:
            raise ApiError("no estimate: " + "; ".join(notes))
        def step5(x: float) -> int:
            return max(5, min(200, int(5 * round(x / 5))))
        for c in channels:
            c["iterations"] = step5(c["best"])
        mean = sum(c["best"] for c in channels) / len(channels)
        nums = [c["iterations"] for c in channels]
        # clearly different (by more than a quarter, and 10 or more): a number per channel, else one for all
        per_channel = len(nums) > 1 and max(nums) - min(nums) >= 10 and max(nums) > 1.25 * min(nums)
        return {"iterations": step5(mean), "channels": channels, "notes": notes, "coarse": coarse,
                "per_channel": per_channel}

    def busy_without_window(self) -> bool:
        """Work that is finished first when the window has closed: Analyze all images (or its last image, when it was
        stopped), the installation of a network, kept deconvolutions that move, and an update."""
        return (self.progress.running or self.install["running"] or self.moving["running"]
                or self.updating["state"] in ("downloading", "restarting"))

    def unused_for(self) -> float:
        """Seconds since the last request of a window: 0 while there has never been one (started without a window,
        so nobody can close it), and while it is busy (busy_without_window)."""
        if self.last_seen is None or self.busy_without_window():
            return 0.0
        return time.monotonic() - self.last_seen

    def activity(self) -> dict:
        """What the analysis of the shown image is doing now (for the status bar)."""
        now = self.cache.now
        if now is None:
            with self.lock:
                view = next(iter(self._showing_now.values()), None)
            if view is None:
                return {"busy": False}
            return {"busy": True, "stage": "view", "text": view[0], "seconds": time.time() - view[1],
                    **({"part": view[2], "detail": f"{round(100 * view[2])} %"} if view[2] is not None else {})}
        name, note, step, steps, start = now
        network = next((m for m in ("cellpose", "instanseg", "stardist", "spotiflow") if m in note.lower()), "")
        if network and not models.warm(network) and self.cache.part is None:
            note += ": starting the network, the first time can take up to a minute"
        part = self.cache.part
        return {"busy": True, "stage": name, "text": note, "step": step, "steps": steps,
                "seconds": time.time() - start, **({"part": part[0], "detail": part[1]} if part else {})}

    def stored(self, image_id: str, t: int) -> pipeline.FrameResult | None:
        """Frame t as the last batch run left it, when that run used the current settings; else None."""
        meta = self.results.meta
        if not meta or meta.get("settings") != config.to_dict(self.settings) or image_id not in meta.get("images", {}):
            return None
        e = self.entry(image_id)
        c, f = self.results.cells, self.results.foci
        cells = c[(c["path"] == image_id) & (c["frame"] == t + 1)] if len(c) else c
        foci = f[(f["image"] == e.name) & (f["folder"] == e.folder) & (f["frame"] == t + 1)] if len(f) else f
        try:
            r = export.load_store(export.store_path(self.results.folder or meta.get("folder", ""), image_id), t, cells, foci)
        except (OSError, ValueError, KeyError):
            return None
        if r is None:  # the tables have this image, its labels and candidates are not in the folder
            return None
        r.sigs = pipeline.view_signatures(pipeline.for_image(self.settings, self.image(image_id).info))
        return curation.apply(r, curation.points(self.removed_table(), image_id, t))

    def preview(self, body: dict) -> dict:
        if "settings" in body:
            self.set_settings(body["settings"])
        self.cache.canceled = False
        image_id, t = body.get("path", ""), int(body.get("t", 0))
        if body.get("remembered"):  # what was shown of this image before (in this session), without analyzing again
            self.image(image_id)
            r = self.last_result(image_id, t)
            if r is None:
                return {"remembered": False}
            with self.lock:
                self.last.move_to_end((image_id, t))
            return {**self._payload(r, r.key.startswith("stored|"), r.boxed), "remembered": True,
                    "current": r.asked == self._asked_with(self.settings)}
        if body.get("stored"):  # show what the last batch run found, without analyzing again
            self.image(image_id)
            stamp = self._stamp()
            with self.lock:
                r = self.last.get((image_id, t)) if self._stamps.get((image_id, t)) == stamp else None
            if r is None:  # not read ahead
                r = self.stored(image_id, t)
                if r is None:
                    return {"stored": False, **self._other_settings(image_id)}
                r = self._with_known_decon(image_id, t, r)
            r.asked = self._asked_with(self.settings)
            self._keep(image_id, t, r, stamp)
            if self.image(image_id).info.frames > 1:
                self._read_ahead(image_id, t)
        else:
            self.frame(image_id, t, box=body.get("box"), segment_only=bool(body.get("segment")),
                       deconvolve_only=bool(body.get("deconvolve")))
        r = self.last_result(image_id, t)
        return self._payload(r, bool(body.get("stored")), r.boxed)

    def _with_known_decon(self, image_id: str, t: int, r: pipeline.FrameResult) -> pipeline.FrameResult:
        """A result from the results folder (which does not hold the deconvolved images) with those of the result shown
        before, when they were made with the same settings: the viewer stays on them, nothing is deconvolved again."""
        with self.lock:
            known = [self.last.get((image_id, t)), self._whole.get((image_id, t))]
        for k in known:
            if (k is not None and k.sigs and r.sigs and k.sigs["deconvolved"] == r.sigs["deconvolved"]
                    and k.offset == r.offset and k.labels.shape[1:] == r.labels.shape[1:] and k.binning == r.binning
                    and any(c.deconvolved is not None for c in [*k.channels, *k.views])):
                return r.with_deconvolved(k, say=False)
        return r

    def _payload(self, r: pipeline.FrameResult, stored: bool, box: bool = False) -> dict:
        """What the viewer needs to know about the analysis of a frame."""
        coloc = []
        for a in r.channels:  # per pair of channels: how many foci of a lie on a focus of b
            for b in r.channels:
                col = f"with_ch{b.channel}"
                rows = r.foci[r.foci["channel"] == a.channel] if col in r.foci and a is not b else []
                if len(rows):
                    chance = r.cells.get(f"chance_ch{a.channel}_with_ch{b.channel}")
                    chance = None if chance is None or chance.isna().all() else float(chance.mean())
                    coloc.append({"a": a.channel, "b": b.channel, "n": len(rows),
                                  "with": int(rows[col].fillna(0).astype(float).sum()), "chance": chance})
        channels = [c.summary() for c in r.channels]
        views = [c.summary() for c in r.views]  # deconvolved nuclei or cells: images to look at, no foci
        if r.removed and "channel" in r.foci:  # without the foci of the cells removed by hand
            for c in channels:
                c["foci"] = int((r.foci["channel"] == c["channel"]).sum())
        cells = len(r.cells) if "cell" in r.cells else int(r.labels.max())
        # of this analysis, also when the setting was changed since
        method = json.loads(r.asked)["colocalization"]["method"] if r.asked else self.settings.colocalization.method
        return {"key": r.key, "seg_key": f"{r.seg_key or r.key}|{r.offset}", "cells": cells, "channels": channels, "views": views, "removed": r.removed,
                "outside": 0 if self.settings.foci_general.whole_image else self.settings.foci_general.outside_distance,
                "remarks": r.remarks, "segmented_on": r.segmented_on, "pixel_size": r.cal.pixel_size, "binning": r.binning, "border": r.border,
                "table": _columns(r.cells), "coloc": coloc, "coloc_method": method, "dimension": self.settings.foci_general.dimension, "offset": list(r.offset),
                "stored": stored, "segment_only": not r.channels and "focus" not in r.foci,
                "deconvolve_only": r.key.endswith("|deconvolved"),
                "part": [r.offset[0], r.offset[1], r.labels.shape[2] * r.binning + 2 * r.border,
                         r.labels.shape[1] * r.binning + 2 * r.border] if r.offset != (0, 0) or box else None}

    def candidates(self, q: dict) -> bytes:
        """Per candidate: x, y, z (image pixels), height, cell, and 1 when it is a focus, 2 when that
        focus colocalizes with a focus of another channel (float32)."""
        r = self.shown(q.get("path", ""), int(q.get("t", 0)))
        ch = next((c for c in r.channels if str(c.channel) == q.get("ch")), None)
        if ch is None:
            raise ApiError("no such foci channel")
        out = np.zeros((len(ch.height), 6), "<f4")
        off = r.border + (r.binning - 1) / 2
        out[:, 0], out[:, 1] = ch.pos[:, 2] * r.binning + off + r.offset[0], ch.pos[:, 1] * r.binning + off + r.offset[1]
        out[:, 2], out[:, 3], out[:, 4] = ch.pos[:, 0], ch.height, ch.cell
        kept = np.flatnonzero(ch.kept) if ch.kept.dtype == bool else ch.kept
        out[kept, 5] = 1
        # by the number of the focus: the rows of the cells removed by hand are not in the table
        both = [i - 1 for i in export.colocalizing_foci(r).get(ch.channel, ()) if 1 <= i <= len(kept)]
        out[kept[both], 5] = 2
        if ch.labels is not None and ch.labels.shape[0] == 1:
            out[:, 2] = -1  # found in a projection: shown in every slice
        return out.tobytes()

    @staticmethod
    def _one_plane(a: np.ndarray, z) -> np.ndarray:
        """Slice z of a stack (Z, Y, X), or its maximum projection, as a stack of one slice; "all": the stack."""
        if z == "all" or a.shape[0] == 1:
            return a
        return a[z:z + 1] if isinstance(z, int) else a.max(0, keepdims=True)

    @staticmethod
    def _flat(r: pipeline.FrameResult, kind: str, q: dict) -> bool:
        """Whether the image behind an overlay has one slice (found in a projection): the same in every slice, so
        made once, not for every slice that is looked at."""
        ch = next((c for c in r.channels if str(c.channel) == q.get("ch")), None)
        a = {"cells": r.labels, "reach": r.labels,
             "foci": ch.labels if ch else None,
             "filtered": ch.filtered[0] if ch and ch.filtered is not None else None}.get(kind)
        if kind == "deconvolved":
            ch = r.look(int(q.get("ch") or 0), kind)
            a = ch.deconvolved if ch and ch.deconvolved_stack is None else None
        return a is not None and a.shape[0] == 1

    @staticmethod
    def _overlay_labels(r: pipeline.FrameResult, kind: str, q: dict, z="all") -> np.ndarray:
        """The label image (Z, Y, X) behind an overlay.

        z: for the images converted for display (filtered, deconvolved), only this slice (an int) or the maximum
        projection (anything else but "all") is converted, as an image of one slice: converting a whole stack
        for every slice that is looked at is slow.

        cells, foci (of channel `ch`); coloc: only the foci that colocalize with a focus of another channel;
        overlap: 1 where foci of two channels (of the pair `pair`, "a,b") lie on top of each other; value: the cells, numbered 1 to 65535
        by the measure `col` (lowest to highest), for the color map; reach: the cells grown by the distance
        outside cells.
        """
        if kind == "cells":
            if q.get("by") == "track" and "track" in r.cells and len(r.cells):  # a color per track: the same over time
                lut = np.zeros(int(max(r.labels.max(), r.cells["cell"].max())) + 1, np.int64)
                lut[r.cells["cell"].astype(int).to_numpy()] = r.cells["track"].fillna(0).astype(int).to_numpy()
                return lut[r.labels]
            return r.labels
        if kind == "foci":
            ch = next((c for c in r.channels if str(c.channel) == q.get("ch")), None)
            if ch is None:
                raise ApiError("no such foci channel")
            # only deconvolved (Deconvolve image): no foci yet, so no outlines
            return ch.labels if ch.labels is not None else np.zeros_like(r.labels)
        if kind == "filtered":  # the filtered image as a percentage of the threshold (100 = at the threshold)
            ch = next((c for c in r.channels if str(c.channel) == q.get("ch")), None)
            if ch is None or ch.filtered is None:
                raise ApiError("no filtered image for this channel: press Analysis preview")
            F, div = ch.filtered
            return np.clip(App._one_plane(F, z) / div / max(ch.threshold, 1e-12) * 100, 0, 65535).astype(np.uint16)
        if kind == "deconvolved":  # the deconvolved detection image (the option Deconvolve)
            ch = r.look(int(q.get("ch") or 0), kind)
            if ch is None:
                raise ApiError("no deconvolved image for this channel: switch on Deconvolve and press Analysis preview")
            # peaks above 65535: the whole image scaled down to fit, or (fit=clip) cut off at 65535
            f = ch.deconvolved_display(q.get("fit") == "clip")[1]
            return np.clip(np.rint(ch.shown_deconvolved(z)[None] * f), 0, 65535).astype(np.uint16)
        if kind == "overlap":
            if q.get("pair"):  # the foci channels "a,b" only
                want = {int(v) for v in str(q["pair"]).split(",") if v.strip().isdigit()}
                chans = [c for c in r.channels if c.channel in want]
                if len(chans) != 2:
                    raise ApiError("no such pair of foci channels")
            else:
                chans = r.channels
            n = sum((c.labels > 0).astype(np.uint8) for c in chans)
            return (n >= 2).astype(np.uint16)
        if kind == "coloc":
            cols = [c for c in r.foci.columns if c.startswith("with_ch")]
            out, offset = None, 0
            for ch in r.channels:
                rows = r.foci[r.foci["channel"] == ch.channel]
                lut = np.zeros(int(ch.labels.max()) + 1, np.int32)
                if cols and len(rows):
                    ids = rows["focus"].to_numpy()[rows[cols].fillna(0).astype(float).to_numpy().any(axis=1)]
                    ids = ids[ids < len(lut)]
                    lut[ids] = ids + offset
                offset += len(lut)
                part = lut[ch.labels]
                out = part if out is None else np.maximum(out, part)
            if out is None:
                raise ApiError("there are no foci channels")
            return out
        if kind == "value":
            col = q.get("col", "")
            if col not in r.cells or not len(r.cells):
                raise ApiError("no such measure")
            v = r.cells[col].to_numpy(dtype=float)
            lo, hi = np.nanmin(v), np.nanmax(v)
            try:  # the range of a whole time-lapse, so a color means the same in every frame
                lo, hi = float(q["lo"]), float(q["hi"])
            except (KeyError, TypeError, ValueError):
                pass
            code = np.where(np.isnan(v), 0, 1 + np.clip(np.rint(65534 * (v - lo) / (hi - lo if hi > lo else 1.0)), 0, 65534))
            lut = np.zeros(int(r.labels.max()) + 1, np.uint16)
            lut[r.cells["cell"].to_numpy()] = np.nan_to_num(code).astype(np.uint16)
            return lut[r.labels]
        if kind == "reach":
            return _grown(r, float(q.get("d", 0)))
        raise ApiError("no such overlay")

    @staticmethod
    def _small(r: pipeline.FrameResult, kind: str, q: dict, z) -> np.ndarray:
        """The plane z (or the projection) of an overlay, in the grid of the analysis."""
        lab = App._overlay_labels(r, kind, q, z)
        return lab[0] if lab.shape[0] == 1 else (lab[z] if isinstance(z, int) else lab.max(0))

    AROUND = 1_000_000  # the cells of the whole frame around a part are numbered from here (never selected)

    def _context(self, image_id: str, t: int, r: pipeline.FrameResult, kind: str, q: dict):
        """For a part (the visible part analyzed after a change of a foci setting): the last analysis of the whole
        frame, when the overlay `kind` (cells, deconvolved or filtered image) is the same there; else None. Then the
        viewer shows the nuclei and images around the part too, not only the part (the foci only in the part: they
        follow the new settings)."""
        if kind not in ("cells", "deconvolved", "filtered") or (kind == "cells" and q.get("by")):
            return None
        with self.lock:
            base = self._whole.get((image_id, t))
        if (base is None or base.key == r.key or not r.sigs or not base.sigs or base.binning != r.binning
                or (r.offset == base.offset and r.labels.shape == base.labels.shape)):  # not a part of it
            return None
        if kind == "cells":
            same = base.sigs["cells"] == r.sigs["cells"]
        else:
            ch = int(q.get("ch", 0) or 0)
            same = r.sigs[kind].get(ch) is not None and base.sigs[kind].get(ch) == r.sigs[kind].get(ch)
            same = same and base.look(ch, kind) is not None
        dy, dx = (r.offset[1] + r.border - base.offset[1] - base.border), (r.offset[0] + r.border - base.offset[0] - base.border)
        return base if same and dy % r.binning == 0 and dx % r.binning == 0 and dy >= 0 and dx >= 0 else None

    def _around(self, base: pipeline.FrameResult, r: pipeline.FrameResult, small: np.ndarray, kind: str, q: dict, z) -> np.ndarray:
        """The plane of the part `small` inside that of the whole frame, in the grid of the whole frame. Cells: the
        part's own, and around them (and where the part has none: cells on its edge are not in it) those of the
        whole frame, numbered from AROUND."""
        out = self._small(base, kind, q, z)
        if kind == "cells":
            out = np.where(out > 0, out.astype(np.int64) + self.AROUND, 0)
        else:
            out = out.copy()
        i = (r.offset[1] + r.border - base.offset[1] - base.border) // r.binning
        j = (r.offset[0] + r.border - base.offset[0] - base.border) // r.binning
        h, w = min(small.shape[0], out.shape[0] - i), min(small.shape[1], out.shape[1] - j)
        if h > 0 and w > 0:
            part, there = small[:h, :w], out[i:i + h, j:j + w]
            there[...] = np.where(part > 0, part, there) if kind == "cells" else part
        return out

    def contours(self, q: dict) -> bytes:
        """The outlines of an overlay in one plane as polygons in image pixels, for smooth drawing: per object
        float32 [label, n, x1, y1, ..., xn, yn]."""
        im = self.image(q.get("path", ""))
        t, z, _ = self._plane_args(q, im.info)
        r = self.shown(q.get("path", ""), t)
        kind = q.get("kind", "cells")
        if kind == "reach":
            q = {**q, "d": an.reach(self.settings.foci_general)}
        spline = kind in ("cells", "reach") and q.get("spline") == "1"
        if r.key.startswith("stored|"):  # asked for a frame from the results folder: made ahead for the next frames too
            want = tuple(sorted((k, v) for k, v in q.items() if k in ("kind", "ch", "z", "spline", "d")))
            with self.lock:
                w = self._wants.setdefault(q.get("path", ""), OrderedDict())
                w[want] = True
                w.move_to_end(want)
                while len(w) > 8:
                    w.popitem(last=False)
        base = self._context(q.get("path", ""), t, r, kind, q)
        key = (r.key, kind, q.get("ch"), q.get("d"), "flat" if self._flat(r, kind, q) else z, spline,
               base.key if base is not None else "")
        with self.lock:
            out = self._contours.get(key)
        if out is None:
            small = self._small(r, kind, q, z)
            if base is not None:  # a part: with the cells of the whole frame around it
                small, r = self._around(base, r, small, kind, q, z), base
            # reach: one outline per grown cell, so where two meet shows which cell a focus counts for
            if len(np.unique(small)) > 120001:
                raise ApiError("too many objects for smooth outlines", 413)
            parts, shift = [], np.array([r.offset[0] + r.border, r.offset[1] + r.border], np.float32)
            for i, pts in export._contours(small):
                if spline:
                    pts = export.spline_outline(pts)
                xy = ((pts + 0.5) * r.binning + shift).astype(np.float32)
                parts += [np.array([i, len(xy)], np.float32), xy.ravel()]
            out = np.concatenate(parts).astype("<f4").tobytes() if parts else b""
            with self.lock:
                self._contours[key] = out
                while len(self._contours) > 64:
                    self._contours.popitem(last=False)
        return out

    def overlay(self, q: dict) -> tuple[bytes, int, int]:
        """A region of the label image of the cells or of the foci of one channel, in image pixels."""
        im = self.image(q.get("path", ""))
        t, z, level = self._plane_args(q, im.info)
        r = self.shown(q.get("path", ""), t)
        kind = q.get("kind", "cells")
        base = self._context(q.get("path", ""), t, r, kind, q)
        key = (r.key, kind, q.get("ch"), q.get("col"), q.get("lo"), q.get("hi"), q.get("pair"), q.get("fit"), q.get("by"), len(r.removed),
               "flat" if self._flat(r, kind, q) else z, base.key if base is not None else "")
        with self._making(key):  # the tiles of a view are asked side by side: the first makes the plane
            plane = self._overlay_plane(key, im, q, t, z, r, kind, base)
        f = 1 << level
        return self._crop(plane[::f, ::f], q)

    def _overlay_plane(self, key: tuple, im, q: dict, t: int, z, r, kind: str, base) -> np.ndarray:
        with self.lock:
            plane = self._planes.get(key)
        if plane is None:
            if kind == "deconvolved" and z == "edf" and not self._flat(r, kind, q):  # takes a few seconds for a large stack
                stack = (base or r).look(int(q.get("ch") or 0), kind).deconvolved_stack
                if stack is not None:
                    with self._showing(f"EDF projection of channel {q.get('ch')}, deconvolved") as progress:
                        an.edf_once(stack, progress)
            small = self._small(r, kind, q, z)
            if base is not None:  # a part: with the cells or images of the whole frame around it
                small, r = self._around(base, r, small, kind, q, z), base
            if r.binning > 1:
                small = np.repeat(np.repeat(small, r.binning, 0), r.binning, 1)
            plane = np.zeros((im.info.height, im.info.width), "<u2")
            oy, ox = r.offset[1] + r.border, r.offset[0] + r.border
            plane[oy:oy + small.shape[0], ox:ox + small.shape[1]] = (
                small if kind in ("value", "overlap", "filtered", "deconvolved") else _wrap16(small))
            with self.lock:
                self._planes[key] = plane
                self._planes.move_to_end(key)
                self._trim(self._planes, 48, 0.04)
        return plane

    def ranges(self, image_id: str) -> dict:
        """Per measure of the cells: its lowest and highest value in all frames of this image in the analysis on the
        Results page, for one color scale over a whole time-lapse."""
        c = self.results.cells
        key = (image_id, self.results.folder, (self.results.meta or {}).get("when"), len(c))
        if key in self._ranges:
            return self._ranges[key]
        out = {}
        if len(c) and "path" in c:
            rows = c[c["path"] == image_id]
            for col in rows.columns:
                if col in ("frame", "cell", "x", "y", "z", "track", "parent") or not pd.api.types.is_numeric_dtype(rows[col]):
                    continue
                v = rows[col].to_numpy(dtype=float)
                if np.isfinite(v).any():
                    out[col] = [float(np.nanmin(v)), float(np.nanmax(v))]
        self._ranges = {key: {"ranges": out}}
        return self._ranges[key]

    def _other_settings(self, image_id: str) -> dict:
        """When the analysis on the Results page has this image but used other settings: those differences."""
        meta = self.results.meta or {}
        if image_id not in meta.get("images", {}) or not meta.get("settings"):
            return {}
        return {"other_settings": self.settings_differences(config.to_dict(self.settings), meta["settings"])}

    def tracks(self, image_id: str) -> dict:
        """The tracks of a time-lapse in the analysis on the Results page, for the viewer: per track its frames and
        the centers of the cell (µm, as in the table), the track it split off from, and its number of foci."""
        c = self.results.cells
        if not len(c) or "track" not in c or "path" not in c:
            return {"tracks": []}
        c = c[(c["path"] == image_id) & (c["track"].fillna(0) > 0)].sort_values(["track", "frame"])
        foci = sorted(col for col in c.columns if re.fullmatch(r"foci_ch\d+", col))
        out = []
        for trk, g in c.groupby("track"):
            out.append({"id": int(trk), "parent": int(g["parent"].fillna(0).iloc[0]) if "parent" in g else 0,
                        "f": g["frame"].astype(int).tolist(), "x": g["x"].round(3).tolist(), "y": g["y"].round(3).tolist(),
                        "foci": {col: g[col].fillna(0).astype(int).tolist() for col in foci}})
        return {"tracks": out}

    # ---- batch and results
    def start_batch(self, body: dict) -> dict:
        """Analyze images and keep the results in the results folder. how (asked by the window when the settings
        differ from those of the latest analysis): "add" to the latest analysis (with other settings: a new one,
        the latest moves to previous analyses), "update" it (its images in the experiment are analyzed again with
        these settings), "new" (a new analysis named `name`), or "switch": add to the previous analysis `path`,
        which has these settings and becomes the latest one again."""
        if "settings" in body:
            self.set_settings(body["settings"])
        if self.progress.running:
            raise ApiError("an analysis is already running")
        if not self.images:
            raise ApiError("there are no images; add them on the Experiment page")
        how = str(body.get("how") or "add")
        if how not in ("add", "update", "new", "switch"):
            raise ApiError(f"unknown way to analyze: {how}")
        folder = self.results_folder()
        images = self._asked(body.get("images"))
        try:
            Path(folder).mkdir(parents=True, exist_ok=True)
            self._save_experiment()  # experiment.json with the results
        except OSError as e:
            raise ApiError(f"the results cannot be written to {folder}: {e.strerror or e}") from e
        if how == "switch":
            try:
                batch.activate(folder, body.get("path", ""))
            except (ValueError, OSError) as e:
                raise ApiError(f"that analysis cannot be continued: {e}") from e
            how = "add"
        elif how == "update":  # all images of the analysis that are in the experiment, analyzed again
            had = set(batch.read_meta(folder).get("images") or {})
            ids = {i.id for i in images} | had
            images = [i for i in self.images if i.id in ids and i.id not in self.left_out]
        if not images:
            raise ApiError("there are no images to analyze (all are left out on the Experiment page)")
        self.progress.running = True
        threading.Thread(target=batch.run, daemon=True, args=(
            images, self.settings, folder, self.results, self.progress, self.compute_lock,
            bool(body.get("labels")),
            # images with overlays: "fa" for the Foci Analyzer channel colors, else those of the image files
            (body.get("color_mode") or "image") if body.get("images_overlay") else False),
            kwargs={"how": how, "name": " ".join(str(body.get("name") or "").split()),
                    "experiment": list(self.images)}).start()
        return self.progress.to_dict()

    def _asked(self, wanted) -> list:
        """The images to analyze: those asked (all when none are), without those left out."""
        wanted = set(wanted or [])
        return [i for i in self.images if (not wanted or i.id in wanted) and i.id not in self.left_out]

    def batch_plan(self, images: list) -> dict:
        """What Analyze will do with the latest analysis in the results folder, for the question the window asks
        when the settings differ from its settings: its name and images, how many images an update analyzes, and a
        previous analysis with exactly these settings (to add the images to that one)."""
        folder = self.results_folder()
        found = batch.runs(folder) if folder else []
        latest = found[0] if found and found[0]["last"] else None
        now = config.to_dict(self.settings)
        plan = {"latest": None, "same": True, "match": None, "suggest": batch.new_name(folder) if folder else "Analysis 1",
                "asked": len(images), "left_out": len(self.left_out & {i.id for i in self.images})}
        if latest:
            had = set(batch.read_meta(folder).get("images") or {})
            in_exp = [i.id for i in self.images if i.id in had and i.id not in self.left_out]
            plan["latest"] = {"name": latest["name"], "images": latest["images"], "in_experiment": len(in_exp),
                              "update": len(set(in_exp) | {i.id for i in images}),
                              "new_images": sum(i.id not in had for i in images),
                              "differences": self.settings_differences(now, latest["settings"])}
            plan["same"] = latest["settings"] == now
            if not plan["same"]:
                match = next((r for r in found[1:] if r["settings"] == now), None)
                if match:
                    plan["match"] = {"name": match["name"], "path": match["path"], "images": match["images"]}
        return plan

    CHECK_SECONDS = 20.0  # reading images to check them before a run stops after this long

    def check_batch(self, body: dict) -> dict:
        """What would make a run of all images useless, said before it starts: settings that cannot work, and
        what images say about themselves (the first image of every condition, read for this)."""
        if "settings" in body:
            self.set_settings(body["settings"])
        s = self.settings
        images = self._asked(body.get("images"))
        warnings: list[str] = []
        have = models.installed()
        seg = s.segmentation
        nuclei = s.image.cell_channel or s.image.nuclei_channel
        if nuclei and seg.method in ("cellpose", "stardist", "instanseg"):
            op = models.network_of(seg.method, seg.model)
            if not have.get(op):
                warnings.append(f"{seg.method.capitalize() if seg.method != 'stardist' else 'StarDist'} is not installed "
                                "(Preferences page): the nuclei or cells cannot be found")
        if nuclei and seg.method == "labels from file" and not (seg.labels_folder and Path(seg.labels_folder).is_dir()):
            warnings.append("Segmentation 'labels from file': the labels folder is not set or does not exist")
        if any(f.method == "spotiflow" for f in s.foci) and not have.get("spotiflow"):
            warnings.append("Spotiflow is not installed (Preferences page): its foci channels cannot be analyzed")
        if s.timelapse.tracking == "trackastra" and not have.get("trackastra"):
            warnings.append("Trackastra is not installed (Preferences page): the cells cannot be tracked with it")
        chans = [f.channel for f in s.foci]
        for c in sorted({c for c in chans if chans.count(c) > 1}):
            warnings.append(f"channel {c} is analyzed for foci more than once")
        for c in sorted(set(chans) & {s.image.nuclei_channel, s.image.cell_channel} - {0}):
            warnings.append(f"channel {c} is both a foci channel and the {'nuclei' if c == s.image.nuclei_channel else 'cell'} channel")
        folder = self.results_folder()
        try:
            Path(folder).mkdir(parents=True, exist_ok=True)
            probe = Path(folder) / ".write-test"
            probe.write_text("", encoding="utf-8")
            probe.unlink()
        except OSError as e:
            warnings.append(f"the results cannot be written to {folder}: {e.strerror or e}")

        # the images: the first of every condition, as long as reading them takes
        sample, seen = [], set()
        for e in images:
            if e.condition not in seen:
                seen.add(e.condition)
                sample.append(e)
        found: dict[str, list[str]] = {}
        checked, start = 0, time.time()
        for e in sample:
            if time.time() - start > self.CHECK_SECONDS:
                break
            try:
                info = self.store.get(e.id, e.path, e.series).info if self.store.has(e.id) else read_image(e.path, e.series)[1]
            except (OSError, ValueError) as err:
                found.setdefault(f"cannot be read ({err})", []).append(e.name)
                continue
            checked += 1
            need = max([*chans, s.image.nuclei_channel, s.image.cell_channel])
            if need > info.channels:
                found.setdefault(f"has {info.channels} channel{'s' if info.channels > 1 else ''}, the settings use "
                                 f"channel {need}", []).append(e.name)
            if info.unit != "µm":
                found.setdefault("has no pixel size: the sizes in µm in the settings are read as pixels",
                                 []).append(e.name)
            if s.foci_general.deconvolve:
                info = pipeline.calibrated(info, s)
                px = (info.pixel_size or 1.0) * s.image.xy_binning
                cal = an.Calibration(px, info.z_spacing or px, info.unit)
                for fc in s.foci:
                    if fc.channel <= info.channels:
                        optics, why = deconvolution.resolve(info, cal, s.foci_general, fc)
                        if optics is None:
                            found.setdefault(f"cannot be deconvolved ({why[0].removeprefix('no deconvolution: ')})",
                                             []).append(e.name)
                            break
        for what, names in found.items():
            names = sorted(set(names))
            who = (names[0] if len(names) == 1 else f"{', '.join(names[:-1])} and {names[-1]}" if len(names) <= 3
                   else f"{', '.join(names[:2])} and {len(names) - 2} more")
            warnings.append(f"{who} {what.replace('has ', 'have ', 1) if len(names) > 1 and what.startswith('has ') else what}")
        return {"warnings": warnings, "checked": checked, "of": len(images), "sample": len(sample),
                "plan": self.batch_plan(images)}

    def _other_suffix(self) -> str:
        return f" · {self.other.meta.get('label', 'other run')}" if self.other else ""

    def _unused(self, r: batch.Results, always: bool = False) -> dict[str, str]:
        """The images of an analysis that the Results page leaves out, with why: left out on the Experiment page,
        or not in the experiment (any more). None when Use all is on, or when none of its images are in the
        experiment (an analysis of other images, opened from another folder: shown whole)."""
        if (self.use_all and not always) or not len(r.cells) or "path" not in r.cells:
            return {}
        ids = {i.id for i in self.images}
        paths = set(r.cells["path"].astype(str).unique())
        if not paths & ids:
            return {}
        return {p: "left out" if p in self.left_out else "not in the experiment"
                for p in sorted(paths) if p not in ids or p in self.left_out}

    def _used(self, r: batch.Results) -> tuple[pd.DataFrame, pd.DataFrame]:
        """The cells and foci of an analysis without the images the Results page leaves out (kept a while)."""
        unused = self._unused(r)
        if not unused:
            return r.cells, r.foci
        key = (id(r.cells), id(r.foci), tuple(unused))
        cached = getattr(r, "_used", None)
        if cached and cached[0] == key:
            return cached[1]
        out = r.cells["path"].astype(str).isin(unused)
        cells = r.cells[~out].reset_index(drop=True)
        foci = r.foci
        if len(foci) and {"folder", "image"} <= set(foci.columns):
            gone = set(zip(r.cells.loc[out, "folder"], r.cells.loc[out, "image"], strict=True))
            foci = foci[[(f, i) not in gone for f, i in zip(foci["folder"], foci["image"], strict=True)]].reset_index(drop=True)
        r._used = (key, (cells, foci))
        return cells, foci

    def set_use_all(self, body: dict) -> dict:
        self.use_all = bool(body.get("on"))
        return {"use_all": self.use_all}

    def _tables(self):
        """The cells and foci of the analysis shown (without the images left out), with those of the other analysis
        (when comparing) after them; the conditions of the other analysis get its name: "Control · Analysis 2"."""
        r, o = self.results, self.other
        mine_c, mine_f = self._used(r)
        if o is None or not len(r.cells):
            return mine_c, mine_f
        theirs_c, theirs_f = self._used(o)
        out = []
        for mine, theirs in ((mine_c, theirs_c), (mine_f, theirs_f)):
            theirs = theirs.copy()
            if "condition" in theirs:
                theirs["condition"] = theirs["condition"].astype(str) + self._other_suffix()
            out.append(pd.concat([mine, theirs], ignore_index=True) if len(theirs) else mine)
        return out[0], out[1]

    @staticmethod
    def settings_differences(a: dict, b: dict) -> list[str]:
        """The settings that differ between two runs, as "Foci channel 1 · sensitivity: 8 → 12"."""
        out = []
        for sec in sorted(set(a) | set(b)):
            x, y = a.get(sec), b.get(sec)
            if isinstance(x, list) or isinstance(y, list):
                x, y = x or [], y or []
                for i in range(max(len(x), len(y))):
                    gx, gy = (x[i] if i < len(x) else {}), (y[i] if i < len(y) else {})
                    out += [f"{sec} {i + 1} · {k}: {gy.get(k, '—')} → {gx.get(k, '—')}".replace("_", " ")
                            for k in sorted(set(gx) | set(gy)) if gx.get(k) != gy.get(k)]
            elif isinstance(x, dict) or isinstance(y, dict):
                x, y = x or {}, y or {}
                out += [f"{sec} · {k}: {y.get(k, '—')} → {x.get(k, '—')}".replace("_", " ")
                        for k in sorted(set(x) | set(y)) if x.get(k) != y.get(k)]
        return out

    def _run_label(self, folder: str | Path) -> str:
        """The name of an analysis (after its conditions when compared): the name given to it; one made before
        2.0.0b20: its date and time, or (outside the results folder) the name of its folder."""
        folder = Path(folder)
        meta = batch.read_meta(folder)
        mine = folder.parent.name == batch.EARLIER or folder.resolve() == Path(self.results_folder() or ".").resolve()
        return batch.analysis_name(meta, folder) if meta.get("name") or mine else folder.name

    def _run_name(self, folder: str | Path) -> str:
        """The name of an analysis in a sentence: 'analysis “Analysis 2”'."""
        return f"analysis “{self._run_label(folder)}”"

    def runs(self) -> dict:
        """The analyses of the results folder (the latest and the previous ones), for their cards on the Results
        page: which one is shown and compared, the settings in which each differs from the one shown (a short
        description of the settings of the one shown), how many images of each condition it holds, its images that
        are no longer in the experiment, and the images of the experiment it does not hold yet."""
        found = batch.runs(self.results_folder()) if self.results_folder() else []
        shown = str(Path(self.results.folder).resolve()) if self.results.folder else ""
        base = (self.results.meta or {}).get("settings") if shown else (found[0]["settings"] if found else None)
        now = config.to_dict(self.settings)
        exp = {i.id for i in self.images}
        used = [i for i in self.images if i.id not in self.left_out]
        for r in found:
            r["shown"] = str(Path(r["path"]).resolve()) == shown
            r["differences"] = [] if r["shown"] or base is None else self.settings_differences(base, r["settings"])
            r["summary"] = self.settings_summary(r["settings"])
            r["compared"] = bool(self.other) and str(Path(r["path"]).resolve()) == str(Path(self.other.folder).resolve())
            r["current"] = r["settings"] == now
            ids = set(r.pop("ids"))
            r["conditions"] = [{"name": c.name, "images": sum(i.id in ids for i in used if i.condition == c.name),
                                "of": sum(i.condition == c.name for i in used)} for c in self.conditions]
            r["outside"] = len(ids - exp)
            r["missing"] = [i.id for i in used if i.id not in ids]
            del r["settings"]
        return {"runs": found, "shown_elsewhere": bool(shown) and not any(r["shown"] for r in found),
                "shown": self._run_name(self.results.folder) if self.results.folder else None}

    @staticmethod
    def settings_summary(s: dict) -> str:
        """The settings of an analysis in a few words: "StarDist 2D · foci 3D in channels 2, 3 · deconvolved"."""
        seg, fg = s.get("segmentation") or {}, s.get("foci_general") or {}
        names = {"stardist": "StarDist", "cellpose": "Cellpose", "instanseg": "InstanSeg"}
        method = str(seg.get("method") or "")
        parts = [f"{names.get(method, method)} {seg.get('dimension', '')}".strip()] if method else []
        chans = [str(f.get("channel")) for f in s.get("foci") or [] if isinstance(f, dict)]
        if chans:
            parts.append(f"foci {fg.get('dimension', '')} in channel{'s' if len(chans) > 1 else ''} {', '.join(chans)}"
                         .replace("  ", " "))
        if fg.get("deconvolve"):
            parts.append("deconvolved")
        if (s.get("timelapse") or {}).get("tracking", "off") != "off":
            parts.append("tracked")
        return " · ".join(parts)

    def rename_run(self, body: dict) -> dict:
        """Give an analysis (of the results folder, or the one shown) another name."""
        path = body.get("path") or self.results.folder
        if not path:
            raise ApiError("there is no analysis to rename")
        if self.progress.running and Path(path).resolve() == Path(self.results_folder()).resolve():
            raise ApiError("the analysis is running: rename it when it is done")
        try:
            moved = batch.rename(self.results_folder() or path, path, str(body.get("name", "")))
        except (ValueError, OSError) as e:
            raise ApiError(str(e)) from e
        for r in (self.results, self.other):
            if r is not None and r.folder and Path(r.folder).resolve() == Path(path).resolve():
                r.folder = str(moved)
                r.meta["name"] = " ".join(str(body.get("name", "")).split())
        return {"name": self._run_label(moved), "path": str(moved)}

    def delete_run(self, body: dict) -> dict:
        """Delete a previous analysis of the results folder from the disk. Shown on the Results page: the latest
        analysis is shown instead; compared: comparing stops."""
        path, folder = str(body.get("path") or ""), self.results_folder()
        if not path or not folder:
            raise ApiError("there is no previous analysis to delete")
        if self.progress.running:
            raise ApiError("Analyze all images is running: delete an analysis when it is done")
        name = self._run_label(path)
        same = lambda f: bool(f) and Path(f).resolve() == Path(path).resolve()
        try:
            left = batch.delete(folder, path)
        except (ValueError, OSError) as e:
            raise ApiError(f"the analysis could not be deleted: {e}") from e
        if self.other is not None and same(self.other.folder):
            self.other = None
        if same(self.results.folder):
            self.results = batch.Results()
            self.results.load(folder)
        return {"name": name, "left": left}

    def open_run(self, body: dict) -> dict:
        """Show another run on the Results page (and in the viewer): one of the results folder, or of a folder chosen
        (browse). settings: also take over its settings, so the viewer shows its stored outlines."""
        if body.get("browse"):
            folder = str(body.get("chosen") or "")
            if not folder:
                return choose("folder", self._beside_results())
        else:
            folder = body.get("path") or self.results_folder()
        if self.progress.running:
            raise ApiError("Analyze all images is running: open another analysis when it is done")
        r = batch.Results()
        if not r.load(folder):
            raise ApiError(f"{folder} holds no results of Foci Analyzer (cells.tsv and run.json)")
        self.results = r
        if self.other is not None and Path(self.other.folder).resolve() == Path(folder).resolve():
            self.other = None
        out = {"name": self._run_name(folder), "when": r.meta.get("when")}
        if body.get("settings"):
            out["settings"] = self.set_settings(r.meta.get("settings") or {})
        return out

    def _beside_results(self) -> str:
        """The folder a dialog for another results folder starts in: the one that holds this experiment's."""
        return str(Path(self.results_folder()).parent) if self.results_folder() else ""

    def use_run_images(self, body: dict) -> dict:
        """The analysis on the Results page (of any folder) becomes what is worked on: its images, per condition, are
        the experiment, its results folder the results folder, and its settings the settings. The viewer then shows
        what it found (outlines, foci) in every image, without analyzing again."""
        r, meta = self.results, self.results.meta or {}
        if self.progress.running:
            raise ApiError("Analyze all images is running: open the images of another analysis when it is done")
        if not len(r.cells) or "condition" not in r.cells or "path" not in r.cells or not meta.get("settings"):
            raise ApiError("this analysis has no images to open")
        conds: dict[str, list[str]] = {}
        for cond, path in r.cells[["condition", "path"]].drop_duplicates().itertuples(index=False):
            files = conds.setdefault(str(cond), [])
            file = str(path).split("::")[0]  # the file of an image with several series
            if file not in files:
                files.append(file)
        found = sum(Path(f).is_file() for files in conds.values() for f in files)
        if not found:
            raise ApiError("the images of this analysis are not found (moved, or on a drive that is not connected)")
        folder = Path(r.folder)
        # a previous analysis lies in "previous analyses" of the results folder: new analyses go to that folder
        output = str(folder.parent.parent if folder.parent.name == batch.EARLIER else folder)
        shown = r
        self.set_conditions([{"name": c, "folders": files, "pattern": "*", "recursive": False} for c, files in conds.items()], output)
        self.results, self.other = shown, None  # the analysis shown stays (also a previous one)
        settings = self.set_settings(meta["settings"])
        total = sum(len(files) for files in conds.values())
        return {**self.experiment_state(), "settings": settings, "missing": total - found}

    def use_run_settings(self, body: dict) -> dict:
        """The settings of an analysis (path: one of the results folder; else the one on the Results page) become the
        current settings."""
        meta = batch.read_meta(body["path"]) if body.get("path") else self.results.meta
        if not (meta or {}).get("settings"):
            raise ApiError("there is no analysis with settings")
        return self.set_settings(meta["settings"])

    def compare_with(self, body: dict) -> dict:
        """Show an earlier run (its results folder) next to the last one on the Results page; clear: stop that."""
        if body.get("clear"):
            self.other = None
            return {"other": None}
        folder = body.get("path") or body.get("chosen")
        if not folder:
            return choose("folder", self._beside_results())
        if not len(self.results.cells):
            raise ApiError("there is no analysis shown yet to compare with")
        if Path(folder).resolve() == Path(self.results.folder or self.results_folder()).resolve():
            raise ApiError("that is the analysis shown itself: choose another one")
        other = batch.Results()
        if not other.load(folder):
            raise ApiError(f"{folder} holds no results of Foci Analyzer (cells.tsv and run.json)")
        other.meta["label"] = self._run_label(folder)
        if self.results.folder and other.meta["label"] == self._run_label(self.results.folder):
            other.meta["label"] += f" ({Path(folder).name})"  # two analyses of the same name: which folder
        other.meta["title"] = self._run_name(folder)
        other.meta["folder"] = str(folder)
        self.other = other
        return {"other": other.meta["title"]}

    def _results_meta(self) -> dict:
        """What the Results page knows about the analysis shown, besides its tables."""
        r = self.results
        meta = dict(r.meta)
        meta["current"] = bool(r.meta) and r.meta.get("settings") == config.to_dict(self.settings)
        ids = {i.id for i in self.images}  # its images that are not in the experiment: the viewer cannot open them
        meta["outside"] = sum(i not in ids for i in (r.meta or {}).get("images", {}))
        names = {}
        if len(r.cells) and {"path", "image"} <= set(r.cells.columns):
            names = dict(zip(r.cells["path"].astype(str), r.cells["image"].astype(str), strict=True))
        meta["unused"] = [{"path": p, "image": names.get(p, Path(p).stem), "why": why} for p, why in self._unused(r).items()]
        meta["use_all"] = self.use_all
        meta["could_leave"] = len(self._unused(r, always=True)) if self.use_all else 0
        if r.folder:
            meta["run"] = {"name": self._run_name(r.folder), "path": r.folder,
                           "last": Path(r.folder).resolve() == Path(self.results_folder() or ".").resolve()}
        names = [c.name for c in self.conditions]
        if self.other is not None and len(r.cells):
            o = self.other.meta
            suffix = self._other_suffix()
            meta["conditions"] = [n for c in names for n in (c, c + suffix)]
            meta["other"] = {"label": o.get("label"), "name": o.get("title"), "folder": o.get("folder"), "when": o.get("when"),
                             "suffix": suffix, "version": o.get("version"),
                             "differences": self.settings_differences(r.meta.get("settings") or {}, o.get("settings") or {})}
        else:
            meta["conditions"] = names
        return meta

    def results_json(self) -> bytes:
        cells, foci = self._tables()
        tracks, summary = self._track_tables()
        return (f'{{"cells":{cells.to_json(orient="split", index=False) if len(cells) else "null"},'
                f'"foci":{foci.to_json(orient="split", index=False) if len(foci) else "null"},'
                f'"tracks":{tracks.to_json(orient="split", index=False) if len(tracks) else "null"},'
                f'"track_summary":{summary.to_json(orient="split", index=False) if len(summary) else "null"},'
                f'"meta":{json.dumps(self._results_meta())}}}').encode()

    def _results_key(self) -> str:
        """Changes when the tables of the Results page change (another analysis shown or compared, a new one)."""
        r, o = self.results, self.other
        parts = [r.folder, r.meta.get("when"), id(r.cells), len(r.cells), id(r.foci), len(r.foci), list(self._unused(r))]
        if o is not None:
            parts += [o.folder, o.meta.get("when"), id(o.cells), len(o.cells), id(o.foci), len(o.foci), self._other_suffix(),
                      list(self._unused(o))]
        import hashlib
        return hashlib.sha1(json.dumps(parts, default=str).encode()).hexdigest()[:16]

    def results_info(self) -> dict:
        """The Results page asks this first: the key of the tables (it reads them again only when that changed),
        what it knows about the analysis, and the summary of the tracking."""
        _, summary = self._track_tables()
        return {"key": self._results_key(), "meta": self._results_meta(),
                "track_summary": json.loads(summary.to_json(orient="records")) if len(summary) else []}

    def results_tables(self) -> bytes:
        """The cells, foci and tracks of the Results page as columns of numbers (columnar.py): kept until they change."""
        from . import columnar
        key = self._results_key()
        with self.lock:
            cached = getattr(self, "_packed", None)
        if cached is not None and cached[0] == key:
            return cached[1]
        cells, foci = self._tables()
        tracks, _ = self._track_tables()
        blob = columnar.pack({"cells": cells if len(cells) else None, "foci": foci if len(foci) else None,
                              "tracks": tracks if len(tracks) else None})
        with self.lock:
            self._packed = (key, blob)
        return blob

    def _stored_frame(self, folder: str, image_id: str, t: int):
        """The labels of frame t of an image as an analysis (its results folder) stored them: a few kept."""
        cache = self.__dict__.setdefault("_card_frames", OrderedDict())
        path = export.store_path(folder, image_id)
        key = (str(path), t, path.stat().st_mtime if path.is_file() else 0)
        with self.lock:
            if key in cache:
                cache.move_to_end(key)
                return cache[key]
        empty = pd.DataFrame()
        try:
            r = export.load_store(path, t, empty, empty)
        except (OSError, ValueError, KeyError):
            r = None
        with self.lock:
            cache[key] = r
            while len(cache) > 12:
                cache.popitem(last=False)
        return r

    def results_cell(self, q: dict) -> tuple[bytes, int]:
        """A picture (PNG) of one cell of the analysis shown on the Results page, in frame `frame` (1, 2, ...):
        the image around it with its outline, the outlines of its neighbors and its foci, as the analysis found
        them (its results folder), also when the current settings differ. Returns the PNG and the slice shown
        (-1: the max projection).

        display: the channels as the viewer shows them (JSON), else `look`: how the viewer would show this image
        when it opened it ({"mode": "image"|"fa", "picked": {channel: "#rrggbb"}, "kept": contrast of the image
        shown before}). z: "mip", a slice, or "cell" (the middle of the cell in Z). overlays: what the viewer
        shows ({"cells", "foci": [channels with outlines], "markers": [channels], "rings", "ring_size", "coloc", "smooth",
        "opacity"}); the cell itself is always outlined. focus: "channel:number" of the focus to point out (as in the foci
        table); with z = "focus" in its slice."""
        from PIL import Image
        image_id = q.get("path", "")
        try:
            t, cell, size = int(q.get("frame", 1)) - 1, int(q.get("cell", 0)), int(q.get("size", 256))
        except ValueError as e:
            raise ApiError("frame, cell and size must be numbers") from e
        r = self.results
        folder = r.folder or (r.meta or {}).get("folder")
        if not folder:
            raise ApiError("there is no analysis shown")
        im = self.image(image_id)  # an image that is not in the experiment cannot be read (ApiError)
        if not 0 <= t < im.info.frames:
            raise ApiError("outside the image")
        stored = self._stored_frame(folder, image_id, t)
        if stored is None:
            raise ApiError("the outlines of this analysis are not in its results folder (.viewer)", 404)
        H, W = im.info.height, im.info.width
        small = stored.labels.max(0) if stored.labels.ndim == 3 else stored.labels
        ys, xs = np.nonzero(small == cell)
        if not len(ys):
            raise ApiError(f"cell {cell} is not in frame {t + 1}", 404)
        picked = self._card_focus(q.get("focus"), stored, cell)  # (its channel, where it is: Z, Y, X of the analysis)
        want = q.get("z", "mip")
        if want == "focus":
            flat = picked is None or picked[0].labels is None or picked[0].labels.shape[0] == 1  # found in a projection
            want = "cell" if flat else int(picked[1][0])
        z = self._card_z(want, stored, cell, im.info.slices)
        k, oy, ox = stored.binning, stored.offset[1] + stored.border, stored.offset[0] + stored.border
        y0, y1, x0, x1 = ys.min() * k + oy, (ys.max() + 1) * k + oy, xs.min() * k + ox, (xs.max() + 1) * k + ox
        side = max(48, int(1.6 * max(y1 - y0, x1 - x0)))
        cy, cx = (y0 + y1) // 2, (x0 + x1) // 2
        top, left = max(0, min(H - side, cy - side // 2)), max(0, min(W - side, cx - side // 2))
        crop = (slice(top, min(H, top + side)), slice(left, min(W, left + side)))
        planes = [im.plane(t, c, z, 0)[crop] for c in range(im.info.channels)]
        display = self._card_display(q, im, r)
        try:
            o = json.loads(q["overlays"]) if q.get("overlays") else {}
        except ValueError:
            o = {}
        if not isinstance(o, dict):
            o = {}
        show_cells, foci_on, smooth = o.get("cells", True), o.get("foci"), bool(o.get("smooth"))
        cells = export.full_plane(stored, stored.labels, z, H, W)[crop]
        overlays = []
        if show_cells:
            overlays.append({"labels": np.where(cells == cell, 0, cells), "color": (150, 150, 150), "cells": True})
        mine = cells == cell
        if not mine.any():  # not in this slice: its foci are those of the whole cell, seen through the stack
            mine = export.full_plane(stored, stored.labels, None, H, W)[crop] == cell
        for ch in stored.channels:
            if ch.labels is None:
                continue
            if foci_on is not None and ch.channel not in foci_on:
                continue
            foci = export.full_plane(stored, ch.labels, z, H, W)[crop]
            overlays.append({"labels": np.where(mine, foci, 0), "fill": 0.35, "halo": True,
                             "color": export.foci_color(display[ch.channel - 1].get("color") or (255, 255, 255))})
        gone = cell in curation.apply(stored, curation.points(self.removed_table(), image_id, t)).removed
        ran = (r.meta or {}).get("settings") or {}  # of the analysis shown
        stored = replace(stored, foci=self._foci_rows(r, image_id, t))
        both = export.colocalizing_foci(stored) if o.get("coloc") and len(stored.channels) > 1 else {}
        if (any(both.values()) and foci_on and (ran.get("colocalization") or {}).get("method", "overlap") == "overlap"):  # as in the viewer
            try:
                lab = self._overlay_labels(stored, "coloc", {})
                overlays.append({"labels": np.where(mine, export.full_plane(stored, lab, z, H, W)[crop], 0),
                                 "color": (255, 255, 255), "halo": True})
            except ApiError:
                pass  # this analysis has no colocalization
        overlays.append({"labels": (cells == cell).astype(np.int32), "color": (255, 59, 59) if gone else (255, 255, 255), "halo": True,
                         "cells": True, "solid": True})  # red when removed by hand, as in the viewer
        if smooth:
            for ov in overlays:
                ov["outline"] = False
        opacity = self._opacity({"overlays": o})
        rgb = export.render_rgb(planes, display, overlays, opacity)
        # enlarged to twice its size on the screen or more, so that lines and markers are smooth there
        zoom = max(1, -(-2 * size // max(rgb.shape[:2])))
        if zoom > 1:  # sharp pixels and outlines
            rgb = np.repeat(np.repeat(rgb, zoom, 0), zoom, 1)
        picture = Image.fromarray(rgb)
        screen = max(picture.size) / size  # pixels of the picture per pixel of the screen
        if smooth:
            picture = self._smooth_outlines(picture, overlays, zoom, stored.binning, max(1, round(1.3 * screen)), opacity)
        marked = o.get("markers") if isinstance(o.get("markers"), list) else []
        if marked or picked:
            sizes = {f.get("channel"): f.get("size") or 0 for f in ran.get("foci") or []}
            channels = []

            def spot(p):  # the middle of a (binned) pixel, in the picture
                return (p[2] * k + ox + k / 2 - left) * zoom, (p[1] * k + oy + k / 2 - top) * zoom
            for ch in stored.channels:
                if ch.channel not in marked:
                    continue
                kept = np.flatnonzero(ch.kept) if ch.kept.dtype == bool else ch.kept
                pos, use = ch.pos[kept], ch.cell[kept] == cell
                if z is not None and not (ch.labels is not None and ch.labels.shape[0] == 1):
                    use &= np.abs(pos[:, 0] - z) <= 1  # in a slice: the foci in it and next to it, as in the viewer
                at = np.flatnonzero(use)
                channels.append({"points": [spot(pos[i]) for i in at],
                                 "color": export.foci_color(display[ch.channel - 1].get("color") or (255, 255, 255)),
                                 "size": sizes.get(ch.channel, 0) / (im.info.pixel_size or 1),
                                 "colocalizes": [int(i) + 1 in both.get(ch.channel, ()) for i in at]})
            try:
                ring_size = min(4.0, max(0.25, float(o.get("ring_size", 1))))
            except (TypeError, ValueError):
                ring_size = 1.0
            chosen = {"point": spot(picked[1]), "size": sizes.get(picked[0].channel, 0) / (im.info.pixel_size or 1)} if picked else None
            picture = export.draw_markers(picture, channels, zoom / screen, screen, bool(o.get("rings")), ring_size, opacity, chosen)
        import io as _io
        buf = _io.BytesIO()
        picture.save(buf, format="PNG", compress_level=1)
        return buf.getvalue(), -1 if z is None else z

    @staticmethod
    def _card_focus(want, stored, cell: int):
        """(channel result, position Z, Y, X) of the focus "channel:number" of a cell, or None."""
        try:
            channel, number = (int(v) for v in str(want or "").split(":"))
        except ValueError:
            return None
        ch = next((c for c in stored.channels if c.channel == channel), None)
        if ch is None:
            return None
        kept = np.flatnonzero(ch.kept) if ch.kept.dtype == bool else ch.kept
        if not 1 <= number <= len(kept) or ch.cell[kept[number - 1]] != cell:
            return None
        return ch, ch.pos[kept[number - 1]]

    def _foci_rows(self, r, image_id: str, t: int) -> pd.DataFrame:
        """The rows of one frame of an image in the foci table of the results r."""
        f, e = r.foci, self.entry(image_id)
        if not len(f) or not {"image", "folder", "frame", "channel", "focus"} <= set(f.columns):
            return pd.DataFrame({"channel": [], "focus": []})
        return f[(f["image"] == e.name) & (f["folder"] == e.folder) & (f["frame"] == t + 1)]

    @staticmethod
    def _card_z(want, stored, cell: int, slices: int):
        """The slice of the Cell card: None for the max projection; "cell": the slice with most of the cell."""
        if want in (None, "", "mip") or slices <= 1:
            return None
        if want == "cell":  # the middle of the cell in Z (a cell through the whole stack: the middle slice)
            lab = stored.labels
            if lab.ndim == 3 and lab.shape[0] > 1:
                per = (lab == cell).sum(axis=(1, 2)).astype(float)
                if per.sum() > 0:
                    return int(min(slices - 1, round(float((per * np.arange(len(per))).sum() / per.sum()))))
            return slices // 2
        try:
            z = int(want)
        except ValueError as e:
            raise ApiError("z must be 'mip', 'cell' or a slice") from e
        return max(0, min(slices - 1, z))

    def _card_display(self, q: dict, im, r) -> list[dict]:
        """The channels of the Cell card: as the viewer shows them, else as it would show the image on opening."""
        n = im.info.channels
        try:
            display = json.loads(q["display"]) if q.get("display") else None
        except ValueError:
            display = None
        if isinstance(display, list) and len(display) == n:
            return display
        try:
            look = json.loads(q["look"]) if q.get("look") else {}
        except ValueError:
            look = {}
        look = look if isinstance(look, dict) else {}
        s = config.from_dict(r.meta["settings"]) if r.meta.get("settings") else self.settings
        colors = export.default_colours(n, s.image.nuclei_channel, s.image.cell_channel,
                                        im.info.colors if look.get("mode", "image") == "image" else None)
        picked = look.get("picked") if isinstance(look.get("picked"), dict) else {}
        for c in range(n):
            h = picked.get(str(c))
            if isinstance(h, str) and re.fullmatch(r"#[0-9a-fA-F]{6}", h):
                colors[c] = tuple(int(h[i:i + 2], 16) for i in (1, 3, 5))
        display = [{"on": True, "lo": lo, "hi": hi, "color": colors[c]}  # as the viewer shows it at first
                   for c, (lo, hi) in enumerate(im.display_range(c) for c in range(n))]
        kept = look.get("kept")  # the contrast of the image shown before, as the viewer takes it over
        if (isinstance(kept, dict) and kept.get("n") == n and kept.get("dtype") == im.info.dtype
                and kept.get("scale") == im.scale and isinstance(kept.get("ch"), list) and len(kept["ch"]) == n):
            for d, k in zip(display, kept["ch"], strict=True):
                if isinstance(k, dict) and all(isinstance(k.get(a), (int, float)) for a in ("lo", "hi")):
                    d.update(on=bool(k.get("on", True)), lo=k["lo"], hi=k["hi"])
        return display

    @staticmethod
    def _smooth_outlines(picture, overlays: list[dict], zoom: int, binning: int, width: int, opacity: float):
        """The outlines of the overlays as smooth lines on the (enlarged) picture, as the viewer draws them with
        Smooth outlines: the cells as splines, the foci along their pixel edges cut at the corners.
        Returns the picture; width: of the lines, in its pixels."""
        from PIL import Image, ImageDraw
        plain, picture = picture, picture.copy()
        draw = ImageDraw.Draw(picture)
        for ov in overlays:  # the "solid" one is the last
            if ov.get("solid") and opacity < 1:
                picture = Image.blend(plain, picture, opacity)
                draw = ImageDraw.Draw(picture)
            color = tuple(int(v) for v in ov["color"])
            for _, pts in export._contours(ov["labels"]):
                if ov.get("cells"):
                    pts = export.spline_outline(pts, 1.5 * binning)
                xy = [(float(x), float(y)) for x, y in (np.asarray(pts, float) + 0.5) * zoom]
                if len(xy) < 2:
                    continue
                xy.append(xy[0])
                if ov.get("halo"):
                    draw.line(xy, fill=(0, 0, 0), width=width + 2, joint="curve")
                draw.line(xy, fill=color, width=width, joint="curve")
        return picture

    # ---- time-lapse: one row per track (timelapse.py), for the Results page
    def _frame_intervals(self) -> dict | None:
        """Seconds between frames per image (`path`) of the analysis shown and the compared one; None: not known."""
        out = {}
        for r in (self.results, self.other):
            for path, info in ((r.meta.get("images") or {}) if r is not None else {}).items():
                if isinstance(info, dict) and info.get("frame_interval"):
                    out.setdefault(path, info["frame_interval"])
        return out or None

    def _track_tables(self) -> tuple[pd.DataFrame, pd.DataFrame]:
        """The tracks of the analysis shown (with those of the compared one) and their summary per condition;
        empty without a tracked time-lapse. Kept until the tables change."""
        from . import timelapse
        r, o = self.results, self.other
        key = (id(r.cells), len(r.cells), id(o.cells) if o is not None else None, len(o.cells) if o is not None else 0,
               self._other_suffix(), tuple(self._unused(r)), tuple(self._unused(o)) if o is not None else ())
        cache = getattr(self, "_tracks_cache", None)
        if cache is None or cache[0] != key:
            cells, _ = self._tables()
            tracks = pd.DataFrame()
            if len(cells) and "track" in cells and "frame" in cells and cells["frame"].max() > 1:
                tracks = timelapse.track_table(cells, self._frame_intervals())
            cache = (key, tracks, timelapse.track_summary(tracks))
            self._tracks_cache = cache
        return cache[1], cache[2]

    def save_tracks(self, body: dict) -> dict:
        """The track table of the analysis shown as tracks.tsv (or .csv) in its results folder."""
        from . import timelapse
        r = self.results
        if not len(r.cells) or "track" not in r.cells:
            raise ApiError("this analysis has no tracks: switch on Track cells (Time-lapse) and analyze again")
        intervals = {p: i.get("frame_interval") for p, i in (r.meta.get("images") or {}).items()
                     if isinstance(i, dict) and i.get("frame_interval")}
        tracks = timelapse.track_table(r.cells, intervals or None)
        csv = body.get("format") == "csv"
        folder = Path(r.folder) if r.folder else self.output_folder()
        path = folder / ("tracks.csv" if csv else "tracks.tsv")
        tracks.to_csv(path, sep="," if csv else "\t", index=False)
        return {"path": str(path), "tracks": len(tracks)}

    def save_graph_file(self, body: dict) -> dict:
        """A graph of the Results page or its data as a file in the folder 'exported graphs and tables' of the results folder: csv
        (the text), png or svg (as Plotly makes them: a data URL)."""
        import base64
        kind = str(body.get("kind", ""))
        if kind not in ("csv", "png", "svg"):
            raise ApiError("a graph is saved as csv, png or svg")
        path = self._free(self.output_folder("exported graphs and tables"), export.safe_name(str(body.get("name", "graph"))) or "graph", f".{kind}")
        data = str(body.get("data", ""))
        if kind == "csv":
            path.write_text(data, encoding="utf-8", newline="")
            return {"path": str(path)}
        head, _, rest = data.partition(",")
        if not head.startswith("data:image/"):
            raise ApiError("no picture")
        path.write_bytes(base64.b64decode(rest) if head.endswith(";base64") else urllib.parse.unquote(rest).encode("utf-8"))
        return {"path": str(path)}

    def compare(self, body: dict) -> dict:
        cells, foci = self._tables()
        df = foci if body.get("table") == "foci" else cells
        if body.get("table") == "tracks":
            df = self._track_tables()[0]
            if not len(df):
                raise ApiError("this analysis has no tracks")
        elif body.get("table") == "images":
            df = stats.per_image(cells)
        if not len(df):
            raise ApiError("there are no results yet")
        if body.get("table") == "foci" and "folder" not in df:
            raise ApiError("the foci table has no folder column")
        keep = body.get("conditions")
        if keep:
            df = df[df["condition"].isin(keep)]
        if body.get("table") == "foci" and body.get("channel"):
            df = df[df["channel"] == body["channel"]]
        try:
            return stats.compare(df, str(body.get("measure", "")), str(body.get("unit", "cell")))
        except ValueError as e:
            raise ApiError(str(e)) from e

    def output_folder(self, sub: str = "") -> Path:
        folder = self.results.meta.get("folder") or self.results_folder()
        if not folder:
            raise ApiError("there is no results folder: add images on the Experiment page first")
        out = Path(folder) / sub
        out.mkdir(parents=True, exist_ok=True)
        return out

    def save_text(self, body: dict) -> dict:
        """A table made in the window (the data of a graph) as a file in the results folder."""
        name = export.safe_name(Path(str(body.get("name", "table"))).stem) + ".tsv"
        path = self.output_folder() / name
        path.write_text(str(body.get("text", "")), encoding="utf-8")
        return {"path": str(path)}

    def save_view(self, body: dict) -> dict:
        """The picture of the viewer as the user sees it (PNG made in the browser)."""
        import base64
        data = str(body.get("png", ""))
        if not data.startswith("data:image/png;base64,"):
            raise ApiError("no picture")
        path = self._free(self.output_folder("pictures"), export.safe_name(str(body.get("name", "view"))), ".png")
        path.write_bytes(base64.b64decode(data.split(",", 1)[1]))
        return {"path": str(path)}

    @staticmethod
    def _free(folder: Path, stem: str, ext: str) -> Path:
        path, k = folder / f"{stem}{ext}", 2
        while path.exists():
            path, k = folder / f"{stem}_{k}{ext}", k + 1
        return path

    def _overlays(self, r, o: dict, display: list, z, H: int, W: int) -> list[dict]:
        """The outlines the viewer shows (o: cells, foci channels, coloc) as overlays at full resolution."""
        overlays: list[dict] = []
        if r is None:
            return overlays
        zi = z if isinstance(z, int) else None
        if o.get("cells"):
            overlays.append({"labels": export.full_plane(r, r.labels, zi, H, W), "color": (255, 255, 255)})
        for ch in r.channels:
            if ch.channel in (o.get("foci") or []) and ch.labels is not None:
                overlays.append({"labels": export.full_plane(r, ch.labels, zi, H, W), "fill": 0.35, "halo": True,
                                 "color": export.foci_color(display[ch.channel - 1].get("color") or (255, 255, 255))})
        if o.get("coloc"):
            lab = self._overlay_labels(r, "coloc", {})
            overlays.append({"labels": export.full_plane(r, lab, zi, H, W), "color": (255, 255, 255), "halo": True})
        return overlays

    @staticmethod
    def _opacity(body: dict) -> float:
        try:
            return min(1.0, max(0.0, float((body.get("overlays") or {}).get("opacity", 1))))
        except (TypeError, ValueError):
            return 1.0

    def save_figure(self, body: dict) -> dict:
        """A figure panel of what the viewer shows: the image, the deconvolved foci channels (when deconvolved),
        and the image with the outlines and foci; side by side, each with a scale bar, as PNG and as SVG (whose
        titles and scale bar can be edited). Of the selected cell (with a margin around it), else of the visible
        part (box: x0, y0, x1, y1 in image pixels)."""
        image_id = body.get("path", "")
        im = self.image(image_id)
        t, z, _ = self._plane_args({"t": body.get("t", 0), "z": body.get("z", "mip")}, im.info)
        display = body.get("display") or []
        if len(display) != im.info.channels:
            raise ApiError("the display settings do not match the image")
        H, W = im.info.height, im.info.width
        r = self.last_result(image_id, t)
        cell = int(body.get("cell") or 0)
        if cell and r is not None:  # the cell, with a margin of a quarter of its size around it
            lab = export.full_plane(r, r.labels, None, H, W)
            ys, xs = np.nonzero(lab == cell)
            if not len(ys):
                raise ApiError(f"cell {cell} is not in the analysis")
            m = max(8, (ys.max() - ys.min() + xs.max() - xs.min()) // 8)
            box = [xs.min() - m, ys.min() - m, xs.max() + 1 + m, ys.max() + 1 + m]
        else:
            box = body.get("box") or [0, 0, W, H]
        try:
            x0, y0, x1, y1 = (round(float(v)) for v in box)
        except (TypeError, ValueError) as e:
            raise ApiError("box must be four numbers") from e
        x0, y0, x1, y1 = max(0, x0), max(0, y0), min(W, x1), min(H, y1)
        if x1 - x0 < 4 or y1 - y0 < 4:
            raise ApiError("the part to save is too small")
        if (x1 - x0) * (y1 - y0) > 4096 * 4096:
            raise ApiError("the part is too large for a figure: zoom in, or use Save the full image")
        planes = [im.plane(t, c, z, 0) for c in range(im.info.channels)]
        crop = (slice(y0, y1), slice(x0, x1))
        panels = [("Image", export.render_rgb([p[crop] for p in planes], display, []))]
        if r is not None:
            for ch in r.channels:  # the deconvolved foci channels, in their color, with their own contrast
                if ch.deconvolved is None or not display[ch.channel - 1].get("on", True):
                    continue
                small = self._overlay_labels(r, "deconvolved", {"ch": str(ch.channel), "fit": "clip"}, z)
                plane = export.full_plane(r, small, z if isinstance(z, int) else None, H, W)[crop].astype(np.float32)
                inside = plane[plane > 0]
                lo, hi = (np.percentile(inside, [0.5, 99.8]) if inside.size else (0.0, 1.0))
                d = {"lo": float(lo), "hi": float(max(hi, lo + 1)), "color": display[ch.channel - 1].get("color") or [255, 255, 255]}
                panels.append((f"Deconvolved, channel {ch.channel}", export.render_rgb([plane], [d], [])))
            overlays = self._overlays(r, body.get("overlays") or {}, display, z, H, W)
            if overlays:
                for o in overlays:
                    o["labels"] = o["labels"][crop]
                panels.append(("Cells and foci", export.render_rgb([p[crop] for p in planes], display, overlays, self._opacity(body))))
        png, svg = export.figure(panels, im.info.pixel_size if im.info.unit == "µm" else None)
        e = self.entry(image_id)
        name = export.safe_name(f"{e.name}" + (f"_t{t + 1}" if im.info.frames > 1 else "")
                                + (f"_cell{cell}" if cell else "") + "_figure")
        path = self._free(self.output_folder("pictures"), name, ".png")
        path.write_bytes(png)
        path.with_suffix(".svg").write_text(svg, encoding="utf-8")
        return {"path": str(path), "panels": [p[0] for p in panels]}

    def save_rgb(self, body: dict) -> dict:
        """The whole image (one plane) as RGB at full resolution, with the overlays the viewer shows."""
        image_id = body.get("path", "")
        im = self.image(image_id)
        t, z, _ = self._plane_args({"t": body.get("t", 0), "z": body.get("z", "mip")}, im.info)
        display = body.get("display") or []
        if len(display) != im.info.channels:
            raise ApiError("the display settings do not match the image")
        planes = [im.plane(t, c, z, 0) for c in range(im.info.channels)]
        r = self.last_result(image_id, t)
        overlays = self._overlays(r, body.get("overlays") or {}, display, z, im.info.height, im.info.width)
        rgb = export.render_rgb(planes, display, overlays, self._opacity(body))
        name = export.safe_name(f"{self.entry(image_id).name}" + (f"_t{t + 1}" if im.info.frames > 1 else "")
                                + ("" if z is None else f"_{z}" if isinstance(z, str) else f"_z{z + 1}"))
        path = self._free(self.output_folder("pictures"), name, ".tif")
        px = im.info.pixel_size or 1.0
        import tifffile
        tifffile.imwrite(path, rgb, photometric="rgb", compression="zlib", resolution=(1 / px, 1 / px),
                         metadata={"unit": "micron" if im.info.unit == "µm" else im.info.unit}, imagej=True)
        return {"path": str(path), "overlays": r is not None}

    def save_imagej(self, body: dict) -> dict:
        """The shown image as an ImageJ TIFF with the outlines as overlay: all frames of the last batch run
        when it used the current settings, otherwise the frames analyzed in the viewer."""
        image_id = body.get("path", "")
        im = self.image(image_id)
        frames = {}
        for t in range(im.info.frames):
            r = self.stored(image_id, t)
            if r is None:
                r = self.last_result(image_id, t)
            if r is not None:
                frames[t] = r
        if not frames:
            raise ApiError("analyze the image first (Analysis preview), then save it")
        colors = [tuple(round(255 * v) for v in c) for c in (body.get("colors") or [])]
        if len(colors) != im.info.channels:
            s = self.settings
            colors = export.default_colours(im.info.channels, s.image.nuclei_channel, s.image.cell_channel, im.info.colors)
        ranges = body.get("ranges")
        if ranges and len(ranges) == im.info.channels and im.scale != 1.0:
            ranges = [[v / im.scale for v in lohi] for lohi in ranges]
        e = self.entry(image_id)
        path = self.output_folder("images") / f"{export.safe_name(f'{e.condition}_{e.name}')}.zip"
        n = export.write_imagej(path, im.data, im.info, frames, colors, ranges if ranges and len(ranges) == im.info.channels else None)
        return {"path": str(path), "outlines": n, "frames": len(frames), "of": im.info.frames}

    def load_settings(self, body: dict) -> dict:
        path = body.get("path") or body.get("chosen")
        if not path:
            return choose("open-settings", self.results.meta.get("folder") or self.results_folder())
        try:
            s = config.load(Path(path))
        except (OSError, ValueError, TypeError) as e:
            raise ApiError(f"cannot read {path}: {e}") from e
        return {"settings": self.set_settings(config.to_dict(s)), "path": path}

    def save_settings(self, body: dict) -> dict:
        if "settings" in body:
            self.set_settings(body["settings"])
        path = body.get("path") or body.get("chosen")
        if not path:
            return choose("save-settings", self.results.meta.get("folder") or self.results_folder())
        config.save(self.settings, Path(path))
        return {"path": path}

    def open_results_folder(self, body: dict | None = None) -> dict:
        folder = self.results.meta.get("folder") or self.results_folder()
        sub = str((body or {}).get("sub", ""))  # a folder inside it (pictures, images), for a file just saved
        if folder and sub and sub.isidentifier() and (Path(folder) / sub).is_dir():
            folder = str(Path(folder) / sub)
        if not folder or not Path(folder).is_dir():
            raise ApiError("there is no results folder yet")
        if sys.platform == "win32":
            os.startfile(folder)
        else:
            subprocess.Popen(["open" if sys.platform == "darwin" else "xdg-open", folder])
        return {"folder": folder}

    def show_file(self, body: dict) -> dict:
        """Images > Show the file / Open the file, Help > Open the log folder: the file in its folder (selected), or
        opened with the program the computer uses for it. Only an image of the experiment, or the log."""
        if body.get("what") == "log":
            path, opening = home() / report.LOG_NAME, False
        else:
            path, opening = Path(self.entry(str(body.get("id", ""))).path), bool(body.get("open"))
        if not path.exists():
            if body.get("what") == "log" and path.parent.is_dir():
                path = path.parent
            else:
                raise ApiError(f"{path} is not found")
        reveal(path, opening)
        return {"path": str(path)}

    def whats_new(self) -> dict:
        """Help > What's new: the changes of this version (from CHANGELOG.md), in a checkout also those not released."""
        root = Path(__file__).resolve().parents[2]
        for f in (root / "CHANGELOG.md", Path(sys.prefix).parent / "program" / "CHANGELOG.md"):
            if f.is_file():
                break
        else:
            return {"version": __version__, "sections": []}
        parts = re.split(r"^## +(.+)$", f.read_text(encoding="utf-8"), flags=re.MULTILINE)
        sections = [{"title": t.strip(), "text": x.strip()} for t, x in zip(parts[1::2], parts[2::2], strict=False)]
        want = [s for s in sections if s["title"].split()[0] == __version__]
        if (root / ".git").exists():
            want = [s for s in sections if s["title"] == "Unreleased" and s["text"]] + want
        return {"version": __version__, "sections": want[:2]}


def reveal(path: Path, opening: bool = False) -> None:
    """A file in the file manager of the computer (selected, in its folder), or opened with its own program."""
    if opening or path.is_dir():
        if sys.platform == "win32":
            os.startfile(str(path))
        else:
            subprocess.Popen(["open" if sys.platform == "darwin" else "xdg-open", str(path)])
    elif sys.platform == "win32":
        subprocess.Popen(f'explorer /select,"{path}"')
    elif sys.platform == "darwin":
        subprocess.Popen(["open", "-R", str(path)])
    else:
        subprocess.Popen(["xdg-open", str(path.parent)])


def choose(kind: str, start: str = "") -> dict:
    """The answer when the user has to choose a folder or file first: the page shows that dialog of the window
    (util.js: ask for a path) and asks again, with the path as `chosen`."""
    return {"choose": {"kind": kind, "start": start if start and Path(start).exists() else ""}}


def file_types() -> list[dict]:
    """What the dialog for images offers: the types Foci Analyzer reads itself first, then those of Bio-Formats."""
    from .io import EXTENSIONS
    own = [e.lstrip(".") for e in EXTENSIONS if not bioformats.handles(f"x{e}")]
    return [{"name": "Images", "extensions": own},
            {"name": "Bio-Formats files", "extensions": [e.lstrip(".") for e in bioformats.EXTENSIONS]},
            {"name": "All files", "extensions": ["*"]}]


def make_handler(app: App):
    static = resources.files("foci_analyzer") / "static"

    class Handler(BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def log_message(self, *args):  # quiet
            pass

        # ---- answers
        def _send(self, status: int, body: bytes, ctype: str, headers: dict | None = None):
            self.send_response(status)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            for k, v in (headers or {}).items():
                self.send_header(k, str(v))
            self.end_headers()
            self.wfile.write(body)

        def _json(self, data, status: int = 200):
            self._send(status, json.dumps(data).encode(), "application/json")

        def _allowed(self) -> bool:
            host = (self.headers.get("Host") or "").split(":")[0]
            return host in ("127.0.0.1", "localhost") and secrets.compare_digest(
                self.headers.get("X-Token") or "", app.token)

        def _api(self, call):
            if not self._allowed():
                return self._json({"error": "not allowed"}, 403)
            app.last_seen = time.monotonic()  # a window is there (it asks /api/alive every 30 s)
            app.closed = False
            try:
                call()
            except ApiError as e:
                report.note(f"{self.path.split('?')[0]}: {e}")
                self._json({"error": str(e)}, e.status)
            except Exception as e:  # noqa: BLE001  a bug: report it in the window, not as a broken connection
                import traceback
                report.note(f"{self.path.split('?')[0]}: {type(e).__name__}: {e}\n{traceback.format_exc()}")
                self._json({"error": report.explain(e)}, 500)

        def _thumb(self, result):  # a PNG and what it shows
            png, meta = result
            self._send(200, png, "image/png", {"X-Thumb": meta})

        def _picture(self, result):  # a PNG and the slice it shows
            png, z = result
            self._send(200, png, "image/png", {"X-Z": z})

        def _binary(self, result):
            if isinstance(result, tuple):
                body, w, h = result
                return self._send(200, body, "application/octet-stream", {"X-Width": w, "X-Height": h})
            self._send(200, result, "application/octet-stream")

        # ---- requests
        def do_GET(self):
            url = urllib.parse.urlsplit(self.path)
            q = dict(urllib.parse.parse_qsl(url.query))
            if url.path == "/":
                # the page belongs in our window (window.py); /?browser: in a browser all the same (tests, tools)
                ours = "Electron/" in (self.headers.get("User-Agent") or "")
                if not ours and "browser" not in url.query:
                    return self._send(200, window.ELSEWHERE.encode(), "text/html; charset=utf-8")
                page = (static / "app.html").read_text(encoding="utf-8").replace("{{TOKEN}}", app.token)
                page = page.replace("{{FILE_TYPES}}", json.dumps(file_types()))
                # only for the page itself: the starting window also asks for "/", to see whether the program is there
                shown = ours and self.headers.get("Sec-Fetch-Mode") == "navigate"
                page = page.replace("<!--choices-->", window.choices_script(home()) if shown else "")
                if q.get("view") == "results":  # the Results page in a window of its own
                    page = page.replace("/static/app.js", "/static/results-window.js").replace("<title>Foci Analyzer", "<title>Results - Foci Analyzer")
                return self._send(200, page.encode(), "text/html; charset=utf-8")
            if url.path == "/static/plotly.min.js":
                import plotly
                body = (Path(plotly.__file__).parent / "package_data" / "plotly.min.js").read_bytes()
                return self._send(200, body, "text/javascript", {"Cache-Control": "max-age=86400"})
            if url.path.startswith("/static/"):
                name = url.path[len("/static/"):]
                if "/" in name or "\\" in name or name.startswith(".") or not (static / name).is_file():
                    return self._send(404, b"not found", "text/plain")
                ctype = mimetypes.guess_type(name)[0] or "application/octet-stream"
                if name.endswith(".js"):
                    ctype = "text/javascript"
                return self._send(200, (static / name).read_bytes(), ctype)
            gets = {
                "/api/state": lambda: self._json(app.state()),
                "/api/alive": lambda: self._json({}),
                "/api/image/info": lambda: self._json(app.image_info(q.get("path", ""))),
                "/api/image/region": lambda: self._binary(app.region(q)),
                "/api/overlay": lambda: self._binary(app.overlay(q)),
                "/api/candidates": lambda: self._binary(app.candidates(q)),
                "/api/contours": lambda: self._binary(app.contours(q)),
                "/api/kept": lambda: self._json(app.kept_views(q)),
                "/api/analyzed": lambda: self._json(app.analyzed()),
                "/api/cells/removed": lambda: self._json(app.removed_counts(q.get("path", ""))),
                "/api/tracks": lambda: self._json(app.tracks(q.get("path", ""))),
                "/api/ranges": lambda: self._json(app.ranges(q.get("path", ""))),
                "/api/program/install": lambda: self._json(app.install),
                "/api/program": lambda: self._json(app.program_info()),
                "/api/report": lambda: self._send(200, report.build(app, home()).encode("utf-8"), "text/plain; charset=utf-8"),
                "/api/update": lambda: (app.check_updates_soon(), self._json(app.update_info()))[1],
                "/api/activity": lambda: self._json(app.activity()),
                "/api/batch": lambda: self._json(app.progress.to_dict()),
                "/api/results": lambda: self._send(200, app.results_json(), "application/json"),
                "/api/results/info": lambda: self._json(app.results_info()),
                "/api/results/tables": lambda: self._binary(app.results_tables()),
                "/api/results/cell": lambda: self._picture(app.results_cell(q)),
                "/api/thumb": lambda: self._thumb(app.thumb(q)),
                "/api/experiments": lambda: self._json(app.experiments()),
                "/api/experiments/thumb": lambda: self._thumb(app.experiment_thumb(q)),
                "/api/runs": lambda: self._json(app.runs()),
                "/api/whats-new": lambda: self._json(app.whats_new()),
            }
            if url.path in gets:
                return self._api(gets[url.path])
            self._send(404, b"not found", "text/plain")

        def do_POST(self):
            path = urllib.parse.urlsplit(self.path).path
            try:
                body = json.loads(self.rfile.read(int(self.headers.get("Content-Length") or 0)) or b"{}")
            except ValueError:
                return self._json({"error": "the request is not JSON"}, 400)

            def stop():
                app.progress.stop = True
                return app.progress.to_dict()

            posts = {
                "/api/settings": lambda: app.set_settings(body.get("settings", {})),
                "/api/experiment": lambda: app.set_conditions(body.get("conditions", []), body.get("output", ""),
                                                              left_out=body.get("left_out")),
                "/api/experiment/leave-out": lambda: app.leave_out(body),
                "/api/experiments/open": lambda: app.open_experiment(body),
                "/api/experiments/new": lambda: app.new_experiment(),
                "/api/experiments/forget": lambda: app.forget_experiment(body),
                "/api/experiment/rename": lambda: app.rename_experiment(body),
                "/api/results/rename": lambda: app.rename_run(body),
                "/api/results/delete": lambda: app.delete_run(body),
                "/api/results/use-all": lambda: app.set_use_all(body),
                "/api/preview": lambda: app.preview(body),
                "/api/cancel": app.cancel,
                "/api/program": lambda: app.set_program(body),
                "/api/program/install": lambda: app.install_network(body),
                "/api/program/upgrades": lambda: app.check_upgrades(body),
                "/api/program/search": lambda: app.search_envs(body),
                "/api/program/clear-kept": lambda: {"freed": keep.clear()},
                "/api/experiment/find": lambda: experiment.existing(body.get("paths") or []),
                "/api/update/check": lambda: app.check_updates(),
                "/api/update/choice": lambda: app.update_choice(body),
                "/api/update/start": lambda: app.start_update(),
                "/api/cells/toggle": lambda: app.toggle_cell(body),
                "/api/cells/set": lambda: app.set_cells(body),
                "/api/cells/reset": lambda: app.reset_cells(body),
                "/api/cells/restore": lambda: app.restore_cells(body),
                "/api/estimate": lambda: app.estimate(body),
                "/api/estimate/iterations": lambda: app.estimate_iterations(body),
                "/api/batch/start": lambda: app.start_batch(body),
                "/api/batch/check": lambda: app.check_batch(body),
                "/api/batch/stop": stop,
                "/api/stats": lambda: app.compare(body),
                "/api/results/other": lambda: app.compare_with(body),
                "/api/results/run": lambda: app.open_run(body),
                "/api/results/use-settings": lambda: app.use_run_settings(body),
                "/api/results/use-images": lambda: app.use_run_images(body),
                "/api/results/open": lambda: app.open_results_folder(body),
                "/api/show": lambda: app.show_file(body),
                "/api/results/save": lambda: app.save_text(body),
                "/api/results/save-graph": lambda: app.save_graph_file(body),
                "/api/results/save-tracks": lambda: app.save_tracks(body),
                "/api/export/view": lambda: app.save_view(body),
                "/api/export/rgb": lambda: app.save_rgb(body),
                "/api/export/figure": lambda: app.save_figure(body),
                "/api/export/imagej": lambda: app.save_imagej(body),
                "/api/settings/load": lambda: app.load_settings(body),
                "/api/settings/save": lambda: app.save_settings(body),
            }
            if path == "/api/bye":  # a window closes (sendBeacon: no headers of its own, so the key is in the URL)
                host = (self.headers.get("Host") or "").split(":")[0]
                key = dict(urllib.parse.parse_qsl(urllib.parse.urlsplit(self.path).query)).get("token", "")
                if host not in ("127.0.0.1", "localhost") or not secrets.compare_digest(key, app.token):
                    return self._json({"error": "not allowed"}, 403)
                app.last_seen, app.closed = time.monotonic(), True
                return self._send(204, b"", "text/plain")
            if path == "/api/quit":
                def quit_():
                    self._json({"stopped": True})
                    threading.Thread(target=self.server.shutdown, daemon=True).start()
                return self._api(quit_)
            if path in posts:
                return self._api(lambda: self._json(posts[path]()))
            self._send(404, b"not found", "text/plain")

    return Handler


def make_server(port: int = 8770, app: App | None = None, warm: bool = False) -> tuple[ThreadingHTTPServer, App]:
    app = app or App()
    app.warm = warm
    app.warm_up()
    from .cli import LocalServer

    return LocalServer(("127.0.0.1", port), make_handler(app)), app
