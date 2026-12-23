"""Finding Python environments that hold the networks, so that they can be shared instead of installed again.

For example on a server: one Foci Analyzer installed with its networks in a shared folder (D:\\FociAnalyzer),
and every user's Foci Analyzer using those networks. Searched are other Foci Analyzer folders, conda
environments, and a folder the user points at. An environment is found by its folder; its python is found in it
(python.exe or Scripts/python.exe on Windows, bin/python elsewhere), and its networks from its package folders
(no Python is started, so a search takes seconds at most).
"""

from __future__ import annotations

import os
import string
import sys
from pathlib import Path

from . import models

# where a Python sits in an environment folder: conda, venv, venv in a project folder
_PYTHONS = (("python.exe", "Scripts/python.exe", ".venv/Scripts/python.exe", "venv/Scripts/python.exe")
            if sys.platform == "win32" else ("bin/python", ".venv/bin/python", "venv/bin/python"))
# the environments a Foci Analyzer installation holds (installer/install.py)
INSTALL_ENVS = (models.NETWORKS_ENV, models.OLD_NETWORKS_ENV, "stardist-env", "cellpose4-env")
APP_FOLDERS = ("FociAnalyzer", "Foci Analyzer", "Foci-Analyzer")
CONDA_ROOTS = (".conda", "miniconda3", "anaconda3", "miniforge3", "mambaforge", "Miniconda3", "Anaconda3", "micromamba")


def python_in(path: str | Path) -> str | None:
    """The Python of an environment: `path` itself when it is a python, else the one in that folder."""
    p = Path(str(path).strip().strip('"'))
    try:
        if p.is_file():
            return str(p) if p.name.lower().startswith("python") else None
        if p.is_dir():
            for rel in _PYTHONS:
                if (p / rel).is_file():
                    return str(p / rel)
    except OSError:
        pass
    return None


def networks_of(python: str) -> dict[str, str]:
    """The networks in the environment of this Python, with their versions: {"cellpose": "3.1.1", ...}.
    Cellpose 4 counts as "cellpose4" (it also runs the automatic Cellpose model)."""
    v: dict[str, str] = {}
    root = Path(python).parent
    roots = {root, root.parent}  # Scripts/python.exe, bin/python
    for r in roots:
        for site in [r / "Lib" / "site-packages", *r.glob("lib/python3*/site-packages")]:
            for name in set(models.DISTS.values()):
                prefix = name.replace("-", "_")
                for d in site.glob(f"{prefix}-*.dist-info"):
                    v[name] = d.name[len(prefix) + 1:-len(".dist-info")]
    out = {}
    for net in ("stardist", "instanseg", "spotiflow", "trackastra"):
        if v.get(models.DISTS[net]):
            out[net] = v[models.DISTS[net]]
    if v.get("cellpose"):
        out["cellpose4" if models._major(v["cellpose"]) >= 4 else "cellpose"] = v["cellpose"]
    return out


def _drives() -> list[Path]:
    if sys.platform != "win32":
        return [Path("/opt"), Path("/srv"), Path("/data"), Path("/usr/local")]
    import ctypes
    try:
        mask = ctypes.windll.kernel32.GetLogicalDrives()
        get_type = ctypes.windll.kernel32.GetDriveTypeW
    except (AttributeError, OSError):
        return [Path("C:/")]
    # fixed disks only (3): network drives can take long to answer
    return [Path(f"{d}:/") for i, d in enumerate(string.ascii_uppercase) if mask >> i & 1 and get_type(f"{d}:\\") == 3]


def _app_folders() -> list[tuple[Path, str]]:
    """Folders where another Foci Analyzer may be installed: (folder, where)."""
    out: list[tuple[Path, str]] = []
    if sys.platform == "win32":
        users = Path(os.environ.get("SYSTEMDRIVE", "C:") + "/Users")
        try:
            for u in users.iterdir():
                out.append((u / "AppData" / "Local" / "FociAnalyzer", f"Foci Analyzer of {u.name}"))
        except OSError:
            pass
        for var in ("PROGRAMFILES", "PROGRAMDATA", "PUBLIC"):
            if os.environ.get(var):
                out += [(Path(os.environ[var]) / a, "Foci Analyzer") for a in APP_FOLDERS]
    else:
        try:
            out += [(h / "FociAnalyzer", f"Foci Analyzer of {h.name}") for h in Path("/home").iterdir()]
        except OSError:
            pass
        out.append((Path.home() / "FociAnalyzer", "Foci Analyzer"))
    for d in _drives():
        out += [(d / a, "Foci Analyzer") for a in APP_FOLDERS]
        out += [(d / "Software" / a, "Foci Analyzer") for a in APP_FOLDERS]
    return out


def _conda_envs() -> list[Path]:
    """Conda (mamba, miniforge) environments of this user and shared ones."""
    found: list[Path] = []
    txt = Path.home() / ".conda" / "environments.txt"  # every environment conda made for this user
    try:
        found += [Path(line.strip()) for line in txt.read_text(encoding="utf-8").splitlines() if line.strip()]
    except OSError:
        pass
    bases = [Path.home()] + ([Path(os.environ["PROGRAMDATA"])] if os.environ.get("PROGRAMDATA") else []) + _drives()
    if os.environ.get("CONDA_PREFIX"):
        found.append(Path(os.environ["CONDA_PREFIX"]))
    for base in bases:
        for root in CONDA_ROOTS:
            try:
                found += [p for p in (base / root / "envs").iterdir() if p.is_dir()]
            except OSError:
                pass
    return found


def _envs_under(folder: Path, depth: int = 2) -> list[Path]:
    """`folder` when it is an environment, else the environments in it (a Foci Analyzer folder, a conda envs
    folder, a folder of projects), down to `depth` levels."""
    if python_in(folder) or depth < 0:
        return [folder] if python_in(folder) else []
    out: list[Path] = []
    try:
        subs = sorted(p for p in folder.iterdir() if p.is_dir() and not p.name.startswith(("$", "__")))
    except OSError:
        return out
    for sub in subs[:200]:
        out += _envs_under(sub, depth - 1)
    return out


def own_envs() -> set[str]:
    """The environments of this Foci Analyzer itself: not offered (they are used anyway)."""
    root = Path(sys.prefix).resolve().parent
    return {str((root / e).resolve()).lower() for e in (*INSTALL_ENVS, ".venv")} | {str(Path(sys.prefix).resolve()).lower()}


def search(folder: str = "") -> list[dict]:
    """Environments with networks: [{"folder", "python", "where", "networks": {network: version}}], those of
    other Foci Analyzer installations first. With `folder`: only in that folder (an environment, or a folder
    holding environments)."""
    if folder:
        places = [(e, "your folder") for e in _envs_under(Path(folder.strip().strip('"')))]
    else:
        places = []
        for app, where in _app_folders():
            places += [(app / e, where) for e in INSTALL_ENVS]
        places += [(e, "conda") for e in _conda_envs()]
    mine, seen, out = own_envs(), set(), []
    for env, where in places:
        try:
            key = str(env.resolve()).lower()
        except OSError:
            continue
        if key in seen or key in mine:
            continue
        seen.add(key)
        py = python_in(env)
        if not py:
            continue
        nets = networks_of(py)
        if nets:
            out.append({"folder": str(env), "python": py, "where": where, "networks": nets})
    return out
