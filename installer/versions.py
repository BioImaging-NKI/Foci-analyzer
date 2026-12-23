"""Which versions to install in the network environments: the newest PyTorch that fits this computer's
graphics card, and upgrades of the networks from the Preferences page. Only the standard library (install.py runs
with nothing else).

PyTorch comes from its own download site, one build per CUDA version (cu126, cu128, ...) or for the CPU processor
(cpu). A build fits when the NVIDIA driver is new enough for its CUDA version and the card is one the build was
made for. The driver need is that of minor-version compatibility (a CUDA 12 build runs on any driver of CUDA 12),
so a few builds that need a feature of a newer driver may still not run: after installing, verify() runs a
convolution on the card, and the installer goes back when it fails.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

WINDOWS, MAC = sys.platform == "win32", sys.platform == "darwin"
PYTORCH = "https://download.pytorch.org/whl/"
PYPI = "https://pypi.org/simple"
TESTED_TORCH = ("2.6.0", "0.21.0", "cu124")  # the versions of the setup up to 2.0.0b12 (torch, torchvision, CUDA)
OLDEST_TORCH = (2, 6)  # older PyTorch is never chosen: the networks were tested from this one on
# PyTorch from this version on is never chosen: 2.16 dropped torch.jit.load, with which InstanSeg loads its model.
# Raise it once the networks have been checked with a newer one (installer/check.py on every system)
TOO_NEW_TORCH = (2, 16)

# The environment of the PyTorch networks was called models-env up to 2.0.0b28: an installation of before is renamed
# (migrate), and where that failed (a file in use) the old name is used.
NETWORKS_ENV, OLD_NETWORKS_ENV = "networks-env", "models-env"

# The environments installed with Foci Analyzer, what may be upgraded in them, and what stays.
# "networks": network -> (the package, the versions an upgrade may choose)
ENVS = {
    NETWORKS_ENV: {"label": "Cellpose 3, InstanSeg, Spotiflow and Trackastra", "torch": True,
                   "networks": {"cellpose": ("cellpose", ">=3,<4"), "instanseg": ("instanseg-torch", ""),
                                "spotiflow": ("spotiflow", ""), "trackastra": ("trackastra", "")}},
    "cellpose4-env": {"label": "Cellpose 4", "torch": True, "networks": {"cellpose4": ("cellpose", ">=4,<5")}},
    # TensorFlow stays: a newer one is a hundred times slower on Windows; StarDist and CSBDeep may move
    "stardist-env": {"label": "StarDist", "torch": False, "networks": {"stardist": ("stardist", "")},
                     "with": ["csbdeep"], "keep": ["tensorflow", "numpy"]},
}


def env_name(name: str) -> str:
    """The name of an environment of ENVS (the old name of the networks environment gives the new one)."""
    return NETWORKS_ENV if name == OLD_NETWORKS_ENV else name


def env_dir(target: Path, name: str) -> Path:
    """The folder of this environment in the installation `target`: the networks environment under its old name
    when it is still there under that name only."""
    name = env_name(name)
    if name == NETWORKS_ENV and (target / OLD_NETWORKS_ENV).exists() and not (target / NETWORKS_ENV).exists():
        return target / OLD_NETWORKS_ENV
    return target / name


def migrate(target: Path) -> str:
    """Renames models-env to networks-env in this installation; what happened ('' when there was nothing to do).
    When that fails (a file in use) the old name stays in use (env_dir)."""
    old, new = target / OLD_NETWORKS_ENV, target / NETWORKS_ENV
    if not old.exists() or new.exists():
        return ""
    try:
        old.rename(new)
    except OSError as e:
        return f"{OLD_NETWORKS_ENV} stays under its old name ({e})"
    return f"{OLD_NETWORKS_ENV} is now called {NETWORKS_ENV}"


def moved(path: str) -> str:
    """A path into the networks environment of an installation under its old name, when only the new name is there."""
    p = Path(path)
    if OLD_NETWORKS_ENV not in p.parts or p.exists():
        return path
    i = p.parts.index(OLD_NETWORKS_ENV)
    new = Path(*p.parts[:i], NETWORKS_ENV, *p.parts[i + 1:])
    return str(new) if new.exists() else path


def _linked(folder: Path) -> bool:
    """Whether a file in this folder has another name too (an environment that uv linked it into)."""
    for dirpath, _, names in os.walk(folder):
        for name in names:
            try:
                if os.stat(os.path.join(dirpath, name)).st_nlink > 1:
                    return True
            except OSError:
                return True  # cannot tell: keep it
    return False


def prune_cache(cache: Path, min_age: float = 600.0) -> tuple[int, int]:
    """Removes the unpacked packages of uv's download cache that no environment uses any more, for example the
    PyTorch of before an upgrade: (bytes freed, packages removed). uv links the files of a package from the cache
    into the environments, so a package of which no file has a second name is used by none; uv downloads it again
    when it is needed. Nothing is removed when no package at all is linked (the cache on another disk: uv copies)
    or when one was unpacked in the last `min_age` seconds (another installation may be busy)."""
    archive = cache / "archive-v0"
    try:
        entries = [e for e in archive.iterdir() if e.is_dir()]
    except OSError:
        return 0, 0
    now = time.time()
    unused = []
    for entry in entries:
        try:
            if now - entry.stat().st_mtime < min_age:
                continue
        except OSError:
            continue
        if not _linked(entry):
            unused.append(entry)
    if len(unused) == len(entries):
        return 0, 0

    def writable(func, path, _exc):  # read-only files (Windows)
        os.chmod(path, 0o666)
        func(path)
    freed = removed = 0
    for entry in unused:
        size = sum(f.stat().st_size for f in entry.rglob("*") if f.is_file())
        try:
            shutil.rmtree(entry, onexc=writable) if sys.version_info >= (3, 12) else shutil.rmtree(entry, onerror=writable)
        except OSError:
            continue
        freed, removed = freed + size, removed + 1
    return freed, removed


SETUP_RECORD = "foci-analyzer-setup.txt"  # in the environment: what the setup installed (uv pip freeze)
BEFORE_RECORD = "foci-analyzer-before-upgrade.txt"


def _version(text: str) -> tuple[int, ...]:
    return tuple(int(x) for x in re.findall(r"\d+", text.split("+")[0])[:3])


def gpu() -> dict | None:
    """The NVIDIA card: driver version, compute capability (None from an old driver that does not say) and name."""
    if MAC:
        return None
    try:
        r = subprocess.run(["nvidia-smi", "--query-gpu=driver_version,compute_cap,name", "--format=csv,noheader"],
                           check=False, capture_output=True, text=True, timeout=20)
    except (OSError, subprocess.TimeoutExpired):
        return None
    if r.returncode or not r.stdout.strip():
        try:  # an old driver without compute_cap: the card is there, its generation unknown
            r = subprocess.run(["nvidia-smi", "--query-gpu=driver_version,name", "--format=csv,noheader"],
                               check=False, capture_output=True, text=True, timeout=20)
        except (OSError, subprocess.TimeoutExpired):
            return None
        if r.returncode or not r.stdout.strip():
            return None
        driver, name = [s.strip() for s in r.stdout.strip().splitlines()[0].split(",", 1)]
        return {"driver": _version(driver), "cc": None, "name": name}
    driver, cc, name = [s.strip() for s in r.stdout.strip().splitlines()[0].split(",", 2)]
    return {"driver": _version(driver), "cc": _version(cc) if re.match(r"\d", cc) else None, "name": name}


def cuda_of(tag: str) -> tuple[int, int] | None:
    """cu128 -> (12, 8); None for cpu and others."""
    m = re.fullmatch(r"cu(\d+)(\d)", tag)
    return (int(m[1]), int(m[2])) if m else None


def fits(tag: str, card: dict | None) -> bool:
    """Whether a PyTorch build runs on this computer: cpu everywhere; a CUDA build with a driver of its CUDA
    version (minor-version compatibility) and made for this generation of card."""
    if tag == "cpu":
        return True
    cuda = cuda_of(tag)
    if not card or not cuda:
        return False
    need = {11: (452, 39) if WINDOWS else (450, 80), 12: (528, 33) if WINDOWS else (525, 60), 13: (580,)}.get(cuda[0])
    if need is None or card["driver"] < need:
        return False
    cc = card["cc"]
    if cc is None:
        return cuda[0] < 13  # an unknown, older card: not the builds that dropped the older ones
    if cc >= (10, 0) and cuda < (12, 8):  # Blackwell (RTX 50): from CUDA 12.8 on
        return False
    if cc < (7, 5) and cuda[0] >= 13:  # CUDA 13 dropped Maxwell, Pascal and Volta
        return False
    return not (cc < (7, 0) and cuda >= (12, 8))  # PyTorch's CUDA 12.8 builds dropped Maxwell and Pascal


def _platform() -> str:
    import platform
    machine = platform.machine().lower()
    if WINDOWS:
        return "win_arm64" if machine in ("arm64", "aarch64") else "win_amd64"
    return r"manylinux[^-]*_" + ("aarch64" if machine in ("arm64", "aarch64") else "x86_64")


def _listing(package: str) -> str:
    with urllib.request.urlopen(PYTORCH + package + "/", timeout=60) as r:
        return r.read().decode("utf-8", "replace")


def wheels(package: str, python: str, listing: str | None = None) -> list[tuple[str, str]]:
    """(version, build tag) of the wheels of `package` on the PyTorch site for this Python ("3.12") and platform."""
    cp = "cp" + python.replace(".", "")
    text = listing if listing is not None else _listing(package)
    pattern = rf"{package}-(\d+\.\d+\.\d+)\+([a-z0-9]+)-{cp}-{cp}-{_platform()}\.whl"
    return sorted(set(re.findall(pattern, text)))


def torch_candidates(python: str, card: dict | None, cpu: bool = False, listing: str | None = None) -> list[tuple[str, str]]:
    """The PyTorch builds that fit, best first: the newest version, and of that the newest CUDA."""
    found = [(v, t) for v, t in wheels("torch", python, listing)
             if OLDEST_TORCH <= _version(v)[:2] < TOO_NEW_TORCH and (t == "cpu" if cpu or not card else t != "cpu" and fits(t, card))]
    return sorted(found, key=lambda vt: (_version(vt[0]), cuda_of(vt[1]) or (0, 0)), reverse=True)


def torchvision_for(torch: str, tag: str, python: str, listing: str | None = None) -> str | None:
    """The torchvision that belongs to this PyTorch (2.6 -> 0.21, 2.9 -> 0.24: the minor version plus 15)."""
    t = _version(torch)
    same = [v for v, g in wheels("torchvision", python, listing) if g == tag and _version(v)[:2] == (0, t[1] + 15)]
    return max(same, key=_version) if same else None


def index_args(tag: str | None) -> list[str]:
    if MAC or not tag:
        return []
    return ["--index-url", PYTORCH + tag, "--extra-index-url", PYPI, "--index-strategy", "unsafe-best-match"]


def tag_of(torch_version: str | None) -> str | None:
    """The build of an installed PyTorch: "2.6.0+cu124" -> cu124; None on a Mac (from PyPI)."""
    if not torch_version or MAC:
        return None
    return torch_version.split("+", 1)[1] if "+" in torch_version else "cpu"


def python_version(python: str) -> str:
    r = subprocess.run([python, "-c", "import sys; print('%d.%d' % sys.version_info[:2])"], check=False,
                       capture_output=True, text=True, timeout=60)
    return r.stdout.strip() or "3.12"


def installed(python: str, names: list[str]) -> dict[str, str]:
    code = (f"import importlib.metadata as m, json\nout = {{}}\nfor n in {names!r}:\n    try: out[n] = m.version(n)\n"
            "    except Exception: pass\nprint(json.dumps(out))")
    r = subprocess.run([python, "-c", code], check=False, capture_output=True, text=True, timeout=120)
    try:
        return {k: v for k, v in json.loads(r.stdout.strip().splitlines()[-1]).items() if v}  # v None: a broken record
    except (ValueError, IndexError):
        return {}


def dry_run(uv: str, python: str, specs: list[str], index: list[str], env: dict, upgrade: list[str] = ()) -> dict | None:
    """What uv would install for these requirements ({package: version}), or None when they do not go together."""
    cmd = [uv, "pip", "install", "--dry-run", "--python", python, *specs, *index]
    for p in upgrade:
        cmd += ["--upgrade-package", p]
    try:
        r = subprocess.run(cmd, check=False, capture_output=True, text=True, encoding="utf-8", errors="replace",
                           timeout=600, env=env)
    except (OSError, subprocess.TimeoutExpired):
        return None
    if r.returncode:
        return None
    return {m[1].lower(): m[2] for m in re.finditer(r"^\s*\+\s*([A-Za-z0-9_.\-]+)==(\S+)", r.stdout + r.stderr, re.MULTILINE)}


def choose_torch(uv: str, python: str, specs: list[str], env: dict, card: dict | None, cpu: bool = False,
                 upgrade: list[str] = (), tries: int = 8) -> tuple[list[str], list[str], dict | None]:
    """The newest PyTorch that fits the card and goes with these other requirements: (requirements with torch and
    torchvision, index options, what uv would install). Without the internet the tested versions."""
    if MAC:
        reqs = [f"torch>={OLDEST_TORCH[0]}.{OLDEST_TORCH[1]},<{TOO_NEW_TORCH[0]}.{TOO_NEW_TORCH[1]}", "torchvision", *specs]
        return reqs, [], dry_run(uv, python, reqs, [], env, ["torch", "torchvision", *upgrade])
    py = python_version(python)
    try:
        torch_list, vision_list = _listing("torch"), _listing("torchvision")
    except OSError:
        torch_list = vision_list = None
    if torch_list:
        for version, tag in torch_candidates(py, card, cpu, torch_list)[:tries]:
            vision = torchvision_for(version, tag, py, vision_list)
            if not vision:
                continue
            reqs = [f"torch=={version}+{tag}", f"torchvision=={vision}+{tag}", *specs]
            got = dry_run(uv, python, reqs, index_args(tag), env, list(upgrade))
            if got is not None:
                return reqs, index_args(tag), got
    return tested_torch(card, cpu, specs)


def shared_torch(uv: str, python: str, specs: list[str], env: dict, others: list[Path], cpu: bool
                 ) -> tuple[list[str], list[str], dict] | None:
    """The PyTorch of another environment of the program, when it goes with these requirements: uv then links the
    same files into both instead of a second copy (about 4 GB with CUDA). Only a build of the same kind (CUDA or
    CPU); None when there is none or it does not fit."""
    for envdir in others:
        py = python_of(envdir)
        if not py.is_file():
            continue
        there = installed(str(py), ["torch", "torchvision"])
        tag = tag_of(there.get("torch"))
        if "torchvision" not in there or tag is None or (tag == "cpu") != cpu:
            continue
        reqs = [f"torch=={there['torch']}", f"torchvision=={there['torchvision']}", *specs]
        got = dry_run(uv, python, reqs, index_args(tag), env)
        if got is not None:
            return reqs, index_args(tag), got
    return None


def tested_torch(card: dict | None, cpu: bool, specs: list[str]) -> tuple[list[str], list[str], None]:
    torch, vision, tag = TESTED_TORCH
    tag = "cpu" if cpu or not card else tag
    return [f"torch=={torch}", f"torchvision=={vision}", *specs], index_args(tag), None


VERIFY = """
import importlib, sys
for name in sys.argv[2:]:
    importlib.import_module(name)
if sys.argv[1] == "cuda":
    import torch
    x = torch.randn(1, 3, 64, 64, device="cuda")
    w = torch.randn(8, 3, 3, 3, device="cuda")
    torch.nn.functional.conv2d(x, w).sum().item()
    torch.cuda.synchronize()
print("ok")
"""


def verify(python: str, imports: list[str], cuda: bool, env: dict) -> str:
    """Empty when the networks import and (cuda) a convolution runs on the graphics card; else what failed."""
    try:
        r = subprocess.run([python, "-c", VERIFY, "cuda" if cuda else "-", *imports], check=False, capture_output=True,
                           text=True, encoding="utf-8", errors="replace", timeout=900, env=env)
    except (OSError, subprocess.TimeoutExpired) as e:
        return str(e)
    if r.returncode == 0 and r.stdout.strip().endswith("ok"):
        return ""
    lines = [s for s in (r.stderr or r.stdout).strip().splitlines() if s.strip()]
    return lines[-1] if lines else f"exit code {r.returncode}"


def clean_broken(envdir: Path) -> list[str]:
    """Remove package records without their METADATA (left by an install that stopped halfway, for example on a
    file in use): uv cannot read them and stops; without them it installs the package again."""
    gone = []
    for site in [envdir / "Lib" / "site-packages", *envdir.glob("lib/python3*/site-packages")]:
        for d in site.glob("*.dist-info"):
            if d.is_dir() and not (d / "METADATA").is_file():
                shutil.rmtree(d, ignore_errors=True)
                gone.append(d.name)
    return gone


def freeze(uv: str, python: str, env: dict) -> str:
    r = subprocess.run([uv, "pip", "freeze", "--python", python], check=False, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", timeout=300, env=env)
    return r.stdout if r.returncode == 0 else ""


def frozen(text: str) -> dict[str, str]:
    return {m[1].lower(): m[2] for m in re.finditer(r"^([A-Za-z0-9_.\-]+)==(\S+)", text, re.MULTILINE)}


def record_setup(uv: str, envdir: Path, env: dict) -> None:
    """Keep what is installed now as the setup's versions (once: the way back of Settings)."""
    rec = envdir / SETUP_RECORD
    if not rec.exists():
        text = freeze(uv, str(python_of(envdir)), env)
        if text:
            rec.write_text(text, encoding="utf-8")


def python_of(envdir: Path) -> Path:
    return envdir / ("Scripts/python.exe" if WINDOWS else "bin/python")


def shown(versions: dict[str, str], packages: list[str]) -> dict[str, str]:
    """The versions that matter to the user, in this order: the networks, then PyTorch."""
    return {p: versions[p] for p in packages if p in versions}


def upgrade_of(envdir: Path) -> tuple[list[str], list[str], list[str], dict[str, str]] | None:
    """For an upgrade of this environment: its networks, the requirements, the packages that may move, and the
    versions installed now. None when it holds none of its networks (or is not there)."""
    spec = ENVS[env_name(envdir.name)]
    py = python_of(envdir)
    if not py.is_file():
        return None
    pkgs = [p for p, _ in spec["networks"].values()]
    now = installed(str(py), [*pkgs, *spec.get("with", []), "torch", "torchvision", *spec.get("keep", [])])
    nets = [n for n, (p, _) in spec["networks"].items() if p in now]
    if not nets:
        return None
    moving = [spec["networks"][n][0] for n in nets] + spec.get("with", [])
    specs = [spec["networks"][n][0] + spec["networks"][n][1] for n in nets] + spec.get("with", [])
    specs += [f"{k}=={now[k]}" for k in spec.get("keep", []) if k in now]
    return nets, specs, moving, now


def plan(uv: str, envdir: Path, env: dict, cpu: bool = False, card: dict | None = None) -> dict | None:
    """The upgrade of one environment: what is there, what an upgrade would install, and whether it differs
    from the setup's versions. None when the environment is not there."""
    spec = ENVS[env_name(envdir.name)]
    py = python_of(envdir)
    what = upgrade_of(envdir)
    if what is None:
        return None
    nets, specs, moving, now = what
    if spec["torch"]:
        cpu = cpu or tag_of(now.get("torch")) == "cpu"
        got = choose_torch(uv, str(py), specs, env, card, cpu, upgrade=moving)[2]
    else:
        got = dry_run(uv, str(py), specs, [], env, moving)
    order = [*[spec["networks"][n][0] for n in nets], *spec.get("with", []), *(["torch"] if spec["torch"] else [])]
    newer = {p: v for p, v in (got or {}).items() if p in order and v != now.get(p) and _version(v) > _version(now.get(p, "0"))}
    setup = frozen((envdir / SETUP_RECORD).read_text(encoding="utf-8")) if (envdir / SETUP_RECORD).is_file() else {}
    back = {p: setup[p] for p in order if p in setup and setup[p] != now.get(p)}
    return {"env": envdir.name, "label": spec["label"], "networks": nets, "now": shown(now, order),
            "upgrade": shown(newer, order), "setup": back, "checked": got is not None}
