"""Bio-Formats (Java) for the file types Foci Analyzer has no reader of its own for.

Bio-Formats runs in a process of its own (bioformats_worker.py) with the Python of the environment `bioformats-env`
next to the program environment, which holds JPype, a Java runtime and the Bio-Formats jar. The Preferences page installs
it (`install`); a file that needs it while it is not installed gives `NotInstalled`, which the window turns into a
pointer to the Preferences page.
"""

from __future__ import annotations

import os
import subprocess
import sys
import threading
from pathlib import Path

# File types read through Bio-Formats (the others have readers of their own in io.py). Companion files of a
# multi-file format (.ids next to .ics, the .ets files of a .vsi) are not in the list: Bio-Formats finds them.
EXTENSIONS = (".oib", ".oif", ".oir", ".vsi", ".lsm", ".ics", ".zvi", ".lei", ".lof", ".xlef", ".nd", ".stk", ".sld",
              ".mvd2", ".obf", ".msr", ".pic", ".dm3", ".dm4", ".mrc", ".scn", ".svs", ".ndpi", ".ipl", ".lim",
              ".tf2", ".tf8", ".btf", ".dcimg", ".spe", ".sif", ".cxd", ".vws")

ENV = "bioformats-env"
PACKAGES = ("numpy", "jpype1>=1.5", "cjdk>=0.4")


class NotInstalled(ValueError):
    """The file needs Bio-Formats, which is not installed."""

    def __init__(self, path: str | Path):
        super().__init__(f"{Path(path).suffix} files are read with Bio-Formats, which is not installed: install it on "
                         "the Preferences page (Bio-Formats, about 120 MB)")


def target() -> Path:
    """The folder that holds the program environment (.venv) and the other environments."""
    return Path(sys.prefix).parent


def python() -> str:
    """The Python of the Bio-Formats environment, or '' when it is not there."""
    env = os.environ.get("FOCI_ANALYZER_BIOFORMATS_PYTHON")
    if env and Path(env).is_file():
        return env
    for sub in ("Scripts/python.exe", "bin/python"):
        p = target() / ENV / sub
        if p.is_file():
            return str(p)
    return ""


def installed() -> bool:
    py = python()
    if not py:
        return False
    home = Path(py).parent.parent / "bioformats"
    return home.is_dir() and any(home.glob("bioformats_package-*.jar")) and (home / "java_home.txt").is_file()


def handles(path: str | Path) -> bool:
    return Path(path).suffix.lower() in EXTENSIONS


_lock = threading.Lock()


def _worker():
    from . import models
    py = python()
    with _lock:
        key = f"bioformats:{py}"
        if key not in models._workers:
            models._workers[key] = models.Worker(py, "bioformats_worker.py")
        return models._workers[key]


def _call(op: str, path: str | Path, **params):
    if not installed():
        raise NotInstalled(path)
    try:
        return _worker().call(op, None, {"path": str(Path(path).resolve()), **params})
    except ValueError as e:  # the worker's message without the prefix models.Worker gives it
        raise ValueError(str(e).removeprefix(f"{op}: ")) from None


def list_series(path: str | Path) -> list[str]:
    _, info = _call("series", path)
    names = info.get("names") or [""]
    if len(names) == 1:
        return [""]
    return [n or f"series {i + 1}" for i, n in enumerate(names)]


def read_image(path: str | Path, series: int = 0):
    from . import io
    out, info = _call("read", path, series=series)
    arr = out["img"]
    path = Path(path)
    many = len(list_series(path)) > 1
    name = path.stem + (f" {info.get('name') or f'series {series + 1}'}" if many else "")
    px, z, interval, colors, optics = io.ome_image(info.get("xml", ""), series, arr.shape[1])
    im = io._info(path, name, arr, px, z, series, interval)
    im.colors = colors
    im.optics = optics
    return arr, im


def install(uv: str, say) -> bool:
    """Make the environment and download Java and Bio-Formats into it; `say` gets every line of output."""
    env = target() / ENV
    py = env / ("Scripts/python.exe" if sys.platform == "win32" else "bin/python")
    flags = getattr(subprocess, "CREATE_NO_WINDOW", 0)
    run_env = {**os.environ, "NO_COLOR": "1", "UV_NO_PROGRESS": "1", "VIRTUAL_ENV": ""}
    steps = []
    if not py.is_file():
        steps.append(("The environment...", [uv, "venv", str(env), "--python", "3.12", "--no-project"]))
    steps.append(("JPype (Python and Java together)...", [uv, "pip", "install", "--python", str(py), *PACKAGES]))
    steps.append(("Java and Bio-Formats...", [str(py), "-u", str(Path(__file__).with_name("bioformats_worker.py")), "--setup"]))
    for what, cmd in steps:
        say(what)
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8",
                                errors="replace", env=run_env, creationflags=flags)
        for line in proc.stdout:
            if line.strip():
                say(line.rstrip())
        if proc.wait() != 0:
            return False
    stop()
    return installed()


def stop() -> None:
    from . import models
    with _lock:
        for key in [k for k in models._workers if k.startswith("bioformats:")]:
            models._workers.pop(key).stop()


def version() -> str | None:
    if not installed():
        return None
    try:
        return _worker().call("ping")[1].get("bioformats")
    except ValueError:
        return None

