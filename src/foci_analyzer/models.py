"""Neural-network back-ends (Cellpose, StarDist, InstanSeg, Spotiflow, Trackastra).

The networks run in a worker process with its own Python (`model_worker.py`), so their heavy packages stay
out of the environment of the window and an existing environment can be used. Which Python:
the setting 'Python of the models', else the environment variable FOCI_ANALYZER_MODELS_PYTHON, else the
`networks-env` next to the environment of Foci Analyzer (`models-env` up to 2.0.0b28: renamed when the program
starts, `migrate_env`), else this Python when it has PyTorch.
"""

from __future__ import annotations

import importlib.util
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from . import shared_arrays

NETWORK_PIXEL = 0.25  # µm: images sampled finer than this are made smaller for the networks

_workers: dict[str, Worker] = {}
_pythons: dict[str, str] = {}  # chosen on the Preferences page: "all" and, per network, another Python
USE_GPU = True  # the Preferences page can make the networks run on the CPU processor
NETWORKS = ("cellpose", "cellpose4", "stardist", "instanseg", "spotiflow", "trackastra")
# The pretrained models offered in the window, per network: (name, description, what it needs). The empty
# name is the default of the method. Cellpose: "cellpose" runs on any version (Cellpose 4 then uses cpsam),
# "cellpose3" needs Cellpose 3, "cellpose4" Cellpose 4; they cannot be installed in one environment.
DOCS = {"stardist": "https://github.com/stardist/stardist#pretrained-models-for-2d",
        "cellpose": "https://cellpose.readthedocs.io/en/latest/models.html",
        "instanseg": "https://github.com/instanseg/instanseg",
        "spotiflow": "https://weigertlab.org/spotiflow/pretrained.html"}
CATALOG = {  # the label starts with the name of the model, as the network calls it
    "stardist": [("", "2D_versatile_fluo: fluorescent nuclei, versatile", "stardist")],
    "cellpose": [("", "Automatic: nuclei, or cyto3 with a cell channel (Cellpose 3); cpsam (Cellpose 4)", "cellpose"),
                 ("nuclei", "nuclei: nuclei (Cellpose 3)", "cellpose3"),
                 ("cyto3", "cyto3: cells, general (Cellpose 3)", "cellpose3"),
                 ("tissuenet_cp3", "tissuenet_cp3: tissue, cells and nuclei (Cellpose 3)", "cellpose3"),
                 ("cpsam_v2", "cpsam_v2: CellposeSAM, any cell or nucleus (Cellpose 4; slow on a large stack in 3D)", "cellpose4"),
                 ("cpdino-vitb", "cpdino-vitb: CellposeDINO ViT-B (Cellpose 4; needs the dinov3 package, see the help)", "cellpose4")],
    "instanseg": [("", "fluorescence_nuclei_and_cells: fluorescent nuclei and cells", "instanseg"),
                  ("brightfield_nuclei", "brightfield_nuclei: nuclei in brightfield (H&E, DAB)", "instanseg")],
    "spotiflow": [("general", "general: spots from many microscopes (2D)", "spotiflow"),
                  ("hybiss", "hybiss: HybISS spots (2D)", "spotiflow"),
                  ("synth_complex", "synth_complex: synthetic spots with aberrations and background (2D)", "spotiflow"),
                  ("fluo_live", "fluo_live: live-cell fluorescence (2D)", "spotiflow"),
                  ("synth_3d", "synth_3d: synthetic 3D spots (3D stacks)", "spotiflow"),
                  ("smfish_3d", "smfish_3d: smFISH in 3D (3D stacks)", "spotiflow")],
}


def network_of(method: str, model: str) -> str:
    """The network (environment) that runs this model: Cellpose 4 models need the Cellpose 4 environment."""
    for name, _, net in CATALOG.get(method, []):
        if name == model:
            return "cellpose" if net == "cellpose3" else net
    return method


DISTS = {"cellpose": "cellpose", "cellpose4": "cellpose", "stardist": "stardist", "instanseg": "instanseg-torch",
         "spotiflow": "spotiflow", "trackastra": "trackastra"}
_asked: dict[tuple, dict] = {}


def _versions_in(py: str) -> dict[str, str]:
    """The versions of the network packages in the environment of this Python: from its package folders (fast),
    else by asking that Python (any layout; without importing the networks, so well under a second)."""
    key = (py, Path(py).stat().st_mtime if Path(py).is_file() else 0)
    if key in _asked:
        return _asked[key]
    found: dict[str, str] = {}
    names = sorted(set(DISTS.values()) | {"torch"})
    for root in {Path(py).parent, Path(py).parent.parent}:
        for site in [root / "Lib" / "site-packages", *root.glob("lib/python3*/site-packages")]:
            for name in names:
                prefix = name.replace("-", "_")
                for d in site.glob(f"{prefix}-*.dist-info"):
                    found[name] = d.name[len(prefix) + 1:-len(".dist-info")]
    if not found and Path(py).is_file():
        code = (f"import importlib.metadata as m, json\nout = {{}}\nfor n in {names!r}:\n    try: out[n] = m.version(n)\n"
                "    except Exception: pass\nprint(json.dumps(out))")
        try:
            r = subprocess.run([py, "-c", code], check=False, env=env_for(py), capture_output=True, text=True, timeout=30,
                               creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            found = json.loads(r.stdout.strip().splitlines()[-1]) if r.returncode == 0 and r.stdout.strip() else {}
        except (OSError, ValueError, subprocess.TimeoutExpired):
            found = {}
    _asked[key] = found
    return found


def _major(version: str | None) -> int:
    try:
        return int(str(version).split(".")[0])
    except ValueError:
        return 0


def _torch_gpu(py: str) -> bool:
    """Whether the PyTorch of this Python is built for a graphics card (on a Mac with Apple Silicon every one is).
    From torch/version.py, without starting that Python: the version number alone does not always say it (a
    conda package has no "+cu124", nor has the CUDA build for Linux)."""
    torch = _versions_in(py).get("torch", "") if py else ""
    if not torch:
        return False
    if sys.platform == "darwin" and platform.machine() == "arm64":
        return True
    for root in (Path(py).parent, Path(py).parent.parent):
        for site in [root / "Lib" / "site-packages", *root.glob("lib/python3*/site-packages")]:
            try:
                text = (site / "torch" / "version.py").read_text(encoding="utf-8", errors="replace")
            except OSError:
                continue
            return bool(re.search(r"^(cuda|hip)\b[^=\n]*=\s*['\"]", text, re.MULTILINE))
    return "+cu" in torch


def gpu_ready() -> dict[str, bool]:
    """Per network whether it will run on the graphics card: a PyTorch built for it, and the graphics card
    switched on (Preferences page). StarDist uses TensorFlow: on the CPU processor on Windows and macOS."""
    return {op: USE_GPU and op != "stardist" and _torch_gpu(python_for(op)) for op in NETWORKS}


def installed() -> dict[str, str | None]:
    """Per network the version in the environment that would run it, or None. "cellpose" is any Cellpose (the
    automatic model), "cellpose3" Cellpose 3 (its named models), "cellpose4" Cellpose 4 (its models)."""
    out: dict[str, str | None] = {}
    for op in NETWORKS:
        py = python_for(op)
        out[op] = _versions_in(py).get(DISTS[op]) if py else None
    if _major(out["cellpose4"]) < 4:
        out["cellpose4"] = None
    out["cellpose3"] = out["cellpose"] if out["cellpose"] and _major(out["cellpose"]) < 4 else None
    return out


def catalog() -> dict:
    """The models for the window. The automatic Cellpose model says what it is on this computer: it runs in the
    Cellpose environment, which is Cellpose 3 with the setup (Nuclei, or cyto3 with a cell channel, the diameter
    estimated by its size model), or a Cellpose 4 of your own (CellposeSAM)."""
    models = {k: [{"name": n, "label": d, "network": net} for n, d, net in v] for k, v in CATALOG.items()}
    try:
        version = installed().get("cellpose")
    except OSError:
        version = None
    if version:
        models["cellpose"][0]["label"] = (
            f"Automatic: cpsam, CellposeSAM (Cellpose {version}; slow on a large stack in 3D)" if _major(version) >= 4 else
            f"Automatic: nuclei, or cyto3 with a cell channel (Cellpose {version}; diameter estimated)")
    return {"models": models, "docs": DOCS}


# The environment of the PyTorch networks next to the program's; called models-env up to 2.0.0b28
NETWORKS_ENV, OLD_NETWORKS_ENV = "networks-env", "models-env"


def migrate_env() -> str:
    """When the program starts (no network runs yet): renames models-env next to the program's environment to
    networks-env; what happened, '' when there was nothing to do. When it fails (a file in use, for example by a
    second Foci Analyzer) the old name stays in use."""
    root = Path(sys.prefix).parent
    old, new = root / OLD_NETWORKS_ENV, root / NETWORKS_ENV
    if not old.exists() or new.exists():
        return ""
    try:
        old.rename(new)
    except OSError as e:
        return f"{OLD_NETWORKS_ENV} stays under its old name ({e})"
    return f"{old} is now called {NETWORKS_ENV}"


def _moved(path: str) -> str:
    """A Python in the networks environment of an installation under its old name, when only the new name is there
    (a setting made before the rename)."""
    p = Path(path)
    if OLD_NETWORKS_ENV not in p.parts or p.exists():
        return path
    i = p.parts.index(OLD_NETWORKS_ENV)
    new = Path(*p.parts[:i], NETWORKS_ENV, *p.parts[i + 1:])
    return str(new) if new.exists() else path


def set_pythons(python: str = "", per_network: dict | None = None) -> None:
    _pythons.clear()
    _pythons["all"] = _moved(str(python or "").strip().strip('"'))
    for name, path in (per_network or {}).items():
        if name in NETWORKS and str(path or "").strip():
            _pythons[name] = _moved(str(path).strip().strip('"'))


def python_for(op: str = "") -> str:
    """The Python that runs this network: its own, the general one, or the networks environment."""
    if op in ("stardist", "cellpose4") and not _pythons.get(op):  # its own environment goes before the general one
        own = default_python(op)
        if f"{op}-env" in own:
            return own
    if op == "cellpose4" and not _pythons.get(op):  # the Cellpose of the user may be Cellpose 4 already
        py = python_for("cellpose")
        if py and _major(_versions_in(py).get("cellpose")) >= 4:
            return py
    if op == "deconvolve":
        # Any PyTorch will do: that of the networks environment installed with Foci Analyzer, or of a network with
        # another environment (Preferences, for example the shared one of a server). The first one built for the
        # graphics card, else the first one there is.
        general = _pythons.get("all") or default_python(op)
        pythons = dict.fromkeys([general, *(python_for(net) for net in NETWORKS)])
        found = [py for py in pythons if py and Path(py).is_file() and _versions_in(py).get("torch")]
        return next((py for py in found if _torch_gpu(py)), found[0] if found else general)
    return _pythons.get(op) or _pythons.get("all") or default_python(op)
_lock = threading.Lock()


def default_python(op: str = "") -> str:
    """The Python that holds the networks, or '' when there is none.

    StarDist has an environment of its own (`stardist-env`): it needs TensorFlow, and the TensorFlow that can
    live next to the other networks is a hundred times slower on Windows.
    """
    env = os.environ.get("FOCI_ANALYZER_MODELS_PYTHON")
    if env and Path(env).is_file():
        return env
    for folder in ([f"{op}-env"] if op in ("stardist", "cellpose4") else []) + [NETWORKS_ENV, OLD_NETWORKS_ENV]:
        for sub in ("Scripts/python.exe", "bin/python"):
            p = Path(sys.prefix).parent / folder / sub
            if p.is_file():
                return str(p)
    return sys.executable if importlib.util.find_spec("torch") else ""


def env_for(python: str) -> dict:
    """The environment variables to run this Python with. A conda environment is used without `conda activate`:
    its library folders are put on PATH as activating would (else PyTorch or numpy may fail to load a DLL)."""
    env = dict(os.environ)
    root = Path(python).parent
    if not (root / "conda-meta").is_dir():
        root = root.parent  # bin/python on macOS and Linux
    if (root / "conda-meta").is_dir():
        if sys.platform == "win32":
            dirs = [root, root / "Library" / "mingw-w64" / "bin", root / "Library" / "usr" / "bin",
                    root / "Library" / "bin", root / "Scripts", root / "bin"]
        else:
            dirs = [root / "bin"]
        env["PATH"] = os.pathsep.join([*map(str, dirs), env.get("PATH", "")])
        env["CONDA_PREFIX"] = str(root)
    return env


WAITING = "waiting for the graphics card"  # another image uses it


class Worker:
    """One running `model_worker.py`; requests go through it one at a time."""

    def __init__(self, python: str, script: str = "model_worker.py"):
        self.python, self.script = python, script
        self.shared = sys.platform == "win32" and script == "model_worker.py"  # images through shared memory, else as files
        self.lock = threading.Lock()
        self.proc: subprocess.Popen | None = None
        self.done: set[str] = set()  # operations that ran in this process: their network is in memory
        clean_old()
        self.dir = tempfile.mkdtemp(prefix=PREFIX)
        self.log = Path(self.dir) / "worker.log"
        self._log_file = None
        self.ended = False  # by stop() (Cancel, or the end of the program), so not a crash

    def ready(self) -> bool:
        """Whether the process runs and did something before (its libraries are loaded)."""
        return bool(self.done) and self.proc is not None and self.proc.poll() is None

    def _start(self) -> None:
        self.ended = False
        script = Path(__file__).with_name(self.script)
        Path(self.dir).mkdir(parents=True, exist_ok=True)  # removed by stop()
        if self._log_file is None or self._log_file.closed:
            self._log_file = self.log.open("ab")
        self.proc = subprocess.Popen(
            [self.python, "-u", str(script)], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
            stderr=self._log_file, text=True, encoding="utf-8",
            env={**env_for(self.python), **({} if USE_GPU else {"CUDA_VISIBLE_DEVICES": "-1", "PYTORCH_ENABLE_MPS_FALLBACK": "1"})},
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))

    def call(self, op: str, arrays: dict | None = None, params: dict | None = None,
             progress=None) -> tuple[dict, dict]:
        """progress(done, total, text): called for the progress lines the process sends before its answer."""
        if progress is not None and self.lock.locked():
            progress(0, 1, WAITING)
        with self.lock:
            if self.proc is None or self.proc.poll() is not None:
                self.done.clear()
                self._start()
            req = {"op": op, "params": params or {}, "out": str(Path(self.dir) / "out.npz")}
            sent, arrays = None, {k: v for k, v in (arrays or {}).items() if v is not None}
            if self.shared:
                req["share"] = True
            if arrays and self.shared:
                sent, req["shared"] = shared_arrays.pack(arrays)
            elif arrays:
                req["in"] = str(Path(self.dir) / "in.npz")
                np.savez(req["in"], **arrays)
            try:
                self.proc.stdin.write(json.dumps(req) + "\n")
                self.proc.stdin.flush()
                line = self.proc.stdout.readline()
                while line.startswith('{"progress"'):
                    if progress is not None:
                        try:
                            m = json.loads(line)
                            progress(*m["progress"], m.get("text", ""))
                        except (ValueError, KeyError, TypeError):
                            pass
                    line = self.proc.stdout.readline()
            except OSError:
                line = ""
            finally:
                del sent  # the other process has answered: this memory can go
                if req.get("in"):  # the image sent: not kept (an image of a few GB each time, in the temporary folder)
                    Path(req["in"]).unlink(missing_ok=True)
            if not line:
                tail = self.log.read_text(encoding="utf-8", errors="replace")[-600:] if self.log.is_file() else ""
                self.proc = None
                what = "stopped" if self.ended else "ended unexpectedly"
                raise ValueError(f"the model process {what} ({self.python}). {tail.strip()}")
            answer = json.loads(line)
            if not answer.get("ok"):
                raise ValueError(_friendly(answer.get("error", "the model failed"), op))
            out = {}
            if answer.get("shared"):
                out = shared_arrays.unpack(answer["shared"])
                try:
                    self.proc.stdin.write('{"op": "read"}\n')  # it can free that memory
                    self.proc.stdin.flush()
                except OSError:
                    pass
            elif Path(req["out"]).is_file():
                with np.load(req["out"]) as f:
                    out = {k: f[k] for k in f.files}
                Path(req["out"]).unlink()
            self.done.add(op)
            return out, answer.get("info", {})

    def stop(self) -> None:
        """End the process and remove its folder (the next call starts a new process)."""
        self.ended = True
        if self.proc and self.proc.poll() is None:
            self.proc.kill()
            try:
                self.proc.wait(5)
            except subprocess.TimeoutExpired:
                pass
        self.proc = None
        if self._log_file is not None:
            self._log_file.close()
        shutil.rmtree(self.dir, ignore_errors=True)


PREFIX = "foci_models_"
_cleaned = False


def clean_old(days: float = 1.0) -> None:
    """Remove the folders of model processes of earlier sessions (versions up to 2.0.0b23 left them all behind, each
    with the last image it got; a crash or a computer that is switched off still can). At every start, once; a
    folder of a running process is kept (its log is open, and it changes with every image)."""
    global _cleaned
    if _cleaned:
        return
    _cleaned = True
    cutoff = time.time() - days * 86400
    try:
        for d in Path(tempfile.gettempdir()).glob(PREFIX + "*"):
            try:
                if d.is_dir() and d.stat().st_mtime < cutoff:
                    shutil.rmtree(d, ignore_errors=True)
            except OSError:
                pass
    except OSError:
        pass


def _friendly(error: str, op: str) -> str:
    if "ModuleNotFoundError" in error or "No module named" in error:
        return f"{op} is not installed in the networks environment ({error.split(':')[-1].strip()})"
    if "dinov3" in error:
        return ("CellposeDINO needs the dinov3 package of Meta in the Cellpose 4 environment, which is not installed with "
                "Foci Analyzer: pip install git+https://github.com/facebookresearch/dinov3 (in that environment)")
    if "out of memory" in error.lower():
        return f"{op}: the graphics card ran out of memory; use XY binning or 2D segmentation"
    return f"{op}: {error}"


def worker(op: str = "", python: str = "") -> Worker:
    python = python or python_for(op)
    if not python:
        raise ValueError("the neural networks are not installed: run 'install.bat' again and choose the networks, or give the Python of "
                         "an environment that has them on the Preferences page")
    if not Path(python).is_file():
        raise ValueError(f"Python of the models not found: {python}")
    with _lock:
        if python not in _workers:
            _workers[python] = Worker(python)
        return _workers[python]


def warm(op: str) -> bool:
    """Whether this network ran before in a model process that is still there (so it is in memory)."""
    with _lock:
        return any(op in w.done and w.proc is not None and w.proc.poll() is None for w in _workers.values())


def stop_all() -> None:
    """End the model processes (when the program stops)."""
    with _lock:
        for w in _workers.values():
            w.stop()
        _workers.clear()


def available() -> dict:
    """What the window shows about the networks (asking the worker itself takes seconds, so not here)."""
    return {"python": default_python()}


def versions(python: str = "") -> dict:
    return worker(python=python).call("ping")[1]


INSTANSEG_PIXEL = 0.5  # µm: the pixel size the InstanSeg models are trained at (both of them)
INSTANSEG_NUCLEUS, INSTANSEG_CELL = 9.0, 15.0  # µm: typical sizes in its training data (tissue)
CELL_RANGE = (5.0, 100.0)  # µm: nuclei and cells are never smaller, rarely larger
CELL_TYPICAL = 25.0  # µm: a typical cell, for a second try when the objects found are outside CELL_RANGE
STARDIST_SIZE = 40.0  # px: the nucleus diameter StarDist is given when it has to be rescaled
STARDIST_RANGE = (16, 120)  # px: nuclei in this range are left at their scale (76 px tested fine, 180 px not)


def _scaled(net: str, method: str, img: np.ndarray, second, params: dict, f: float,
            found: dict | None = None, stop=None, progress=None) -> np.ndarray:
    """Labels of the network for the image scaled by `f` (below 1: smaller), back at the size of `img`.
    found: gets "diameter", the diameter (px of `img`) the network estimated itself, when it did."""
    def note(meta):
        if found is not None and meta.get("diameter"):
            found["diameter"] = float(meta["diameter"]) / (1.0 if abs(f - 1) < 0.05 else f)
    if abs(f - 1) < 0.05:
        out, meta = worker(net).call(method, {"img": np.ascontiguousarray(img), "second": second}, params, progress)
        note(meta)
        return out["labels"]
    zoom = (1, f, f)
    # nearest: else the last row and column are black for some sizes (rounding), and objects there end before the edge
    small = ndi.zoom(img.astype(np.float32), zoom, order=1, mode="nearest")
    small2 = ndi.zoom(second.astype(np.float32), zoom, order=1, mode="nearest") if second is not None else None
    p = {**params, "diameter": params["diameter"] * f, "anisotropy": params["anisotropy"] * f,
         "pixel_size": params["pixel_size"] / f if params.get("pixel_size") else None}
    out, meta = worker(net).call(method, {"img": small, "second": small2}, p, progress)
    note(meta)
    lab = out["labels"]
    if f < 1:
        return enlarge_labels(lab, img.shape[1:], f, stop=stop)
    back = [np.minimum((np.arange(n) * f).astype(np.int64), lab.shape[i + 1] - 1) for i, n in enumerate(img.shape[1:])]
    return lab[:, back[0][:, None], back[1][None, :]]


def enlarge_labels(lab: np.ndarray, shape: tuple, f: float, sigma: float = 1.0, stop=None) -> np.ndarray:
    """Labels (Z, y, x) found in an image made smaller by `f` (below 1), back at the full size `shape` (Y, X).

    Every object is enlarged on its own: its mask is interpolated linearly and cut at half, and where two
    objects meet the pixel goes to the one with the higher value. Enlarging the labels pixel by pixel instead
    would leave steps of 1/f pixels in every outline (4 pixels at 0.065 µm per pixel), so that outlines and
    areas follow those steps instead of the nucleus. An object on the edge of the small image reaches the edge of
    the full one (Remove objects on the image edge looks there)."""
    out = np.zeros((lab.shape[0], *shape), lab.dtype)
    best = np.zeros((lab.shape[0], *shape), np.float32)
    ny, nx = lab.shape[1:]

    def span(lo, hi, n, n_full):
        # the full-size pixels whose center lies within small pixels lo .. hi - 1 (centers at (i + 0.5) f - 0.5); at
        # the image edge also those beyond the center of the last small pixel
        a = 0 if lo == 0 else max(0, int(np.ceil((lo + 0.5) / f - 0.5)))
        b = n_full if hi == n else min(n_full, int(np.floor((hi - 1 + 0.5) / f - 0.5)) + 1)
        return a, b, (np.arange(a, b) + 0.5) * f - 0.5 - lo

    # Slice by slice, with the box of each object in that slice: 2D networks number the nuclei of every slice
    # anew, so one number can stand for nuclei far apart in different slices (boxes over the whole stack took
    # minutes).
    for z in range(lab.shape[0]):
        if stop is not None and stop():
            from .stages import Canceled
            raise Canceled("stopped")
        for i, sl in enumerate(ndi.find_objects(lab[z]), start=1):
            if sl is None:
                continue
            y0, y1 = max(sl[0].start - 3, 0), min(sl[0].stop + 3, ny)
            x0, x1 = max(sl[1].start - 3, 0), min(sl[1].stop + 3, nx)
            Y0, Y1, cy = span(y0, y1, ny, shape[0])
            X0, X1, cx = span(x0, x1, nx, shape[1])
            if Y1 <= Y0 or X1 <= X0:
                continue
            m = (lab[z, y0:y1, x0:x1] == i).astype(np.float32)
            if sigma:
                m = ndi.gaussian_filter(m, sigma, mode="nearest")  # goes on beyond the image edge (elsewhere 0 there)
            v = ndi.map_coordinates(m, np.meshgrid(cy, cx, indexing="ij"), order=1, mode="nearest")
            b = best[z, Y0:Y1, X0:X1]
            take = (v > 0.5) & (v > b)
            b[take] = v[take]
            out[z, Y0:Y1, X0:X1][take] = i
    return out


def _um(px: float, cal) -> str:
    return f"{px * cal.pixel_size:.1f} {cal.unit}" if cal.unit else f"{px:.1f} px"


def typical_diameter(labels: np.ndarray) -> float:
    """The median diameter (px, of a circle with the same area) of the objects, leaving out small debris.

    Measured per slice: 2D networks number the nuclei of every slice anew, so the area of one number over the
    whole stack would add up the nuclei of all slices (34 slices made them look 6 times too large)."""
    labels = labels.reshape(-1, *labels.shape[-2:])
    area = np.concatenate([np.bincount(sl.ravel())[1:] for sl in labels])
    area = area[area > 0]
    if not area.size:
        return 0.0
    area = area[area >= 0.25 * np.percentile(area, 90)]
    return float(2 * np.sqrt(np.median(area) / np.pi))


def segment(img: np.ndarray, second: np.ndarray | None, cal, seg, notes: list[str] | None = None,
            stop=None, progress=None) -> np.ndarray:
    """Labels (Z, Y, X) of `img` from the chosen network; `second` is the nuclei channel next to a cell channel.

    Images sampled finer than NETWORK_PIXEL are made smaller for the network. StarDist is moreover rescaled
    so that nuclei are about STARDIST_SIZE pixels: to the Expected diameter when that is set; otherwise, when
    its nuclei come out outside STARDIST_RANGE, the best of four other scales is kept."""
    d = seg.diameter / cal.pixel_size if seg.diameter > 0 else 0
    params = {"model": seg.model, "diameter": d, "prob": seg.probability, "pixel_size": cal.pixel_size if cal.unit == "µm" else None,
              "nuclei": second is None, "anisotropy": cal.z_spacing / cal.pixel_size}
    if seg.method == "cellpose":  # Cellpose's own thresholds
        params["cellprob"], params["flow"] = seg.cell_probability, seg.flow_threshold
    f = cal.pixel_size / NETWORK_PIXEL if cal.unit == "µm" else 1.0
    f = f if f < 0.8 else 1.0  # only finer images are made smaller
    if seg.method == "instanseg":
        # InstanSeg is trained at 0.5 µm per pixel, on nuclei of about 9 µm and cells of about 15 µm. Given the
        # pixel size, it scales the image itself, but its labels come back enlarged pixel by pixel (jagged
        # outlines). So the image is scaled here (to 0.5 µm, or with an Expected diameter so the objects have
        # that typical size there), the labels enlarged smoothly, and InstanSeg told it is at 0.5 µm already.
        typical = INSTANSEG_CELL if second is not None else INSTANSEG_NUCLEUS
        if d > 0:
            f = (typical / INSTANSEG_PIXEL) / d
        elif cal.unit == "µm":
            f = cal.pixel_size / INSTANSEG_PIXEL
        else:
            f = 1.0
        f = min(f, 8000 / max(img.shape[1:]))
        f = 1.0 if abs(f - 1) < 0.05 else f
        params["pixel_size"] = INSTANSEG_PIXEL * f if (cal.unit == "µm" or d > 0) else None  # what it sees: 0.5 µm
    net = network_of(seg.method, seg.model)
    if seg.method != "stardist":
        found: dict = {}
        lab = _scaled(net, seg.method, img, second, params, f, found, stop, progress)
        if seg.method == "cellpose" and d == 0 and not found.get("diameter") and cal.unit == "µm":
            # Expected diameter auto, and this Cellpose does not estimate it (CellposeSAM, tissuenet): it saw the
            # image as it is. Objects outside CELL_RANGE mean it saw them at a size it does not handle: once more,
            # at the typical size, and the result closest to that is kept.
            seen = typical_diameter(lab) * cal.pixel_size if lab.max() else 0.0
            if not CELL_RANGE[0] <= seen <= CELL_RANGE[1]:
                again = _scaled(net, seg.method, img, second, {**params, "diameter": CELL_TYPICAL / cal.pixel_size}, f,
                                None, stop, progress and (lambda a, b, t: progress(a, b, f"{t} (again at {CELL_TYPICAL:g} µm)")))
                other = typical_diameter(again) * cal.pixel_size if again.max() else 0.0
                if abs(math.log(max(other, 1e-3) / CELL_TYPICAL)) < abs(math.log(max(seen, 1e-3) / CELL_TYPICAL)):
                    if notes is not None:
                        notes.append(f"Expected diameter auto: the objects found first were {seen:.1f} µm (outside "
                                     f"{CELL_RANGE[0]:g}–{CELL_RANGE[1]:g} µm), so the image was segmented again for "
                                     f"objects of about {CELL_TYPICAL:g} µm: {other:.1f} µm. Set the Expected diameter "
                                     "if that is not right")
                    return again
                if notes is not None:
                    notes.append(f"Expected diameter auto: the objects found were {seen:.1f} µm (outside "
                                 f"{CELL_RANGE[0]:g}–{CELL_RANGE[1]:g} µm); segmenting again for objects of about "
                                 f"{CELL_TYPICAL:g} µm gave {other:.1f} µm, further off, so the first result is kept. "
                                 "Check the pixel size, or set the Expected diameter")
                return lab
        if notes is not None and seg.method == "cellpose" and d == 0:  # Expected diameter: auto
            if found.get("diameter"):
                notes.append(f"diameter estimated by Cellpose: {_um(found['diameter'], cal)} (Expected diameter: auto)")
            elif lab.max():
                notes.append(f"median diameter found by Cellpose: {_um(typical_diameter(lab), cal)} (this Cellpose "
                             "does not estimate the diameter first)")
        return lab
    params["diameter"] = 0  # StarDist is rescaled here, not in the model process
    limit = 8000 / max(img.shape[1:])  # never larger than 8000 px
    if d > 0:
        return _scaled(net, seg.method, img, second, params, min(STARDIST_SIZE / d, limit), stop=stop, progress=progress)
    lab = _scaled(net, seg.method, img, second, params, f, stop=stop, progress=progress)
    seen = typical_diameter(lab) * f  # in pixels of the image the network saw

    def score(size):  # in the range first, then closest to STARDIST_SIZE
        return abs(size - STARDIST_SIZE) + (0 if STARDIST_RANGE[0] <= size <= STARDIST_RANGE[1] else 1e6)

    if STARDIST_RANGE[0] <= seen <= STARDIST_RANGE[1]:
        return lab
    # Too small can also mean too large: nuclei far larger than StarDist knows come out as small fragments.
    # So other scales are tried both ways, and the one with nuclei closest to STARDIST_SIZE pixels is kept.
    best = (score(seen), lab)
    for k in (0.25, 0.5, 2.0, 4.0):
        g = min(f * k, limit)
        if g * min(img.shape[1:]) < 64 or abs(g - f) < 0.05 * f:
            continue
        trial = _scaled(net, seg.method, img, second, params, g, stop=stop,
                        progress=progress and (lambda d, n, t, g=g: progress(d, n, f"{t} (another scale: ×{g / f:g})")))
        best = min(best, (score(typical_diameter(trial) * g), trial), key=lambda b: b[0])
    return best[1]


def spots(raw: np.ndarray, cal, fc) -> tuple[np.ndarray, np.ndarray]:
    """Spot positions (n, 3: z, y, x) and probabilities from Spotiflow, most probable first."""
    fwhm = fc.size / cal.pixel_size
    scale = 1.0 if 1.5 <= fwhm <= 5 else min(4.0, max(0.25, 3.0 / fwhm))
    out, _ = worker("spotiflow").call("spotiflow", {"img": np.ascontiguousarray(raw)},
                           {"model": "" if fc.spotiflow_model == "general" else fc.spotiflow_model, "scale": scale, "floor": 0.1})
    return out["pos"].reshape(-1, 3), out["prob"]


def track(labels: list, images: list | None = None, progress=None) -> list | None:
    """Per frame {cell: (track, parent)} from Trackastra, or None to fall back on overlap linking."""
    if images is None:
        return None
    try:
        masks = np.stack([lab.max(0) for lab in labels])
        out, _ = worker("trackastra").call("trackastra", {"imgs": np.stack(images), "masks": masks}, {}, progress)
    except ValueError:
        return None
    frames: list[dict] = [{} for _ in labels]
    for t, cell, trk, parent in out["links"]:
        frames[int(t)][int(cell)] = (int(trk), int(parent))
    return frames
