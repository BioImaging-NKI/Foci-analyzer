"""The program log and the problem report.

The log (foci-analyzer.log in the home folder) gets everything the program prints, with the time, and the errors
the window was given. It is kept across starts, so a report made after a restart still holds what went wrong;
it is cut back to its last half when it passes 1 MB.

The report is one text file for whoever helps (a person, or an AI assistant): the version, the computer (system,
processor, memory, graphics card and driver), the networks and what they run with, the settings, the kind of
images, and the end of the log and of the logs of the network processes and the installation. The user's
name is left out of paths; image and folder names are not in it (only how many images of which file type).
"""

from __future__ import annotations

import getpass
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import threading
import time
from collections import Counter
from pathlib import Path

LOG_NAME = "foci-analyzer.log"
MAX_LOG = 1_000_000  # bytes; then cut back to the last half
_lock = threading.Lock()
_file = None


class _Tee:
    """A stream (sys.stdout or sys.stderr; None without a console) that also goes into the log, every line
    with the time."""

    def __init__(self, stream, tag: str):
        self.stream, self.tag, self.at_start = stream, tag, True

    def write(self, text: str) -> int:
        if self.stream is not None:
            try:
                self.stream.write(text)
            except (OSError, ValueError, UnicodeError):
                pass
        _write(text, self)
        return len(text)

    def flush(self) -> None:
        if self.stream is not None:
            try:
                self.stream.flush()
            except (OSError, ValueError):
                pass

    def isatty(self) -> bool:
        return bool(self.stream is not None and getattr(self.stream, "isatty", lambda: False)())

    def __getattr__(self, name):  # encoding, fileno, ...
        return getattr(self.stream, name)


def _write(text: str, tee: _Tee | None = None, tag: str = "") -> None:
    if _file is None or not text:
        return
    stamp = time.strftime("%Y-%m-%d %H:%M:%S")
    with _lock:
        try:
            out = []
            for part in text.splitlines(keepends=True):
                if tee is None or tee.at_start:
                    out.append(f"{stamp} {tag or (tee.tag if tee else '')} ".replace("  ", " "))
                out.append(part)
                if tee is not None:
                    tee.at_start = part.endswith("\n")
            if tee is None and not text.endswith("\n"):
                out.append("\n")
            _file.write("".join(out))
            _file.flush()
        except (OSError, ValueError):
            pass


def start_log(home: Path) -> Path:
    """Send what the program prints into the log too (from now on, in this process)."""
    global _file
    home.mkdir(parents=True, exist_ok=True)
    path = home / LOG_NAME
    try:
        if path.is_file() and path.stat().st_size > MAX_LOG:
            data = path.read_bytes()[-MAX_LOG // 2:]
            path.write_bytes(data[data.find(b"\n") + 1:])
        _file = path.open("a", encoding="utf-8", errors="replace")
    except OSError:
        return path
    _write(f"---- Foci Analyzer started (Python {sys.version.split()[0]}, {platform.platform()})", tag="")
    if not isinstance(sys.stdout, _Tee):
        sys.stdout = _Tee(sys.stdout, "")
    if not isinstance(sys.stderr, _Tee):
        sys.stderr = _Tee(sys.stderr, "[stderr]")
    return path


def note(text: str) -> None:
    """An error the window was given (a request that failed)."""
    _write(text, tag="[window]")


HELP = "If it keeps happening, save a problem report (Preferences page) and send it to whoever helps you."


def explain(e: BaseException) -> str:
    """An error as the window says it: what happened, in words, and what to do. The program's own errors
    (ValueError) are written for the user already; the others come from Python or a library, and their own text
    (an IndexError: 'index 2 is out of bounds for axis 0 with size 2') means nothing to most users. The full
    error stays in the log."""
    text = str(e).strip()
    if isinstance(e, MemoryError):  # also numpy's "Unable to allocate 3.2 GiB for an array"
        return ("there is not enough memory (RAM) for this: close other programs, analyze a smaller part "
                "(Visible part only), or set XY binning (Image settings). " + HELP)
    if "out of memory" in text.lower():
        return ("the graphics card ran out of memory: close other programs that use it, analyze a smaller part "
                "(Visible part only), or set XY binning (Image settings). " + HELP)
    if isinstance(e, PermissionError):
        name = Path(e.filename).name if e.filename else "a file"
        return (f"{name} cannot be opened or written: it may be open in another program (for example the table in "
                "Excel), or the folder is read-only. Close it, or choose another results folder, and try again.")
    if isinstance(e, FileNotFoundError):
        return (f"{e.filename or 'a file'} is not there (any more): was it moved or renamed, or is the drive "
                "disconnected? Update the image list on the Experiment page.")
    if isinstance(e, OSError):
        where = f" ({e.filename})" if e.filename else ""
        return f"a file could not be read or written{where}: {e.strerror or text}. " + HELP
    if isinstance(e, ValueError) and text:
        return text
    if isinstance(e, (IndexError, KeyError)):
        what = ("something in the settings does not fit this image; check first the channels (Nuclei channel, "
                "Cell channel and the foci channels) and the number of slices and time points")
    else:
        what = "something went wrong that Foci Analyzer did not expect"
    return f"{what} ({type(e).__name__}: {text or 'no details'}). {HELP}"


# ---------------------------------------------------------------- the computer
def _run(cmd: list[str], timeout: float = 10) -> str:
    try:
        r = subprocess.run(cmd, check=False, capture_output=True, text=True, encoding="utf-8", errors="replace",
                           timeout=timeout, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        return r.stdout.strip()
    except (OSError, subprocess.TimeoutExpired):
        return ""


def processor() -> str:
    if sys.platform == "win32":
        try:
            import winreg
            with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE, r"HARDWARE\DESCRIPTION\System\CentralProcessor\0") as k:
                return str(winreg.QueryValueEx(k, "ProcessorNameString")[0]).strip()
        except OSError:
            pass
    elif sys.platform == "darwin":
        name = _run(["sysctl", "-n", "machdep.cpu.brand_string"])
        if name:
            return name
    else:
        try:
            for line in Path("/proc/cpuinfo").read_text().splitlines():
                if line.startswith("model name"):
                    return line.split(":", 1)[1].strip()
        except OSError:
            pass
    return platform.processor() or platform.machine()


def memory_gb() -> float | None:
    """The memory of the computer (GB)."""
    try:
        if sys.platform == "win32":
            import ctypes

            class MemoryStatus(ctypes.Structure):
                _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                            ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                            ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong),
                            ("ullTotalVirtual", ctypes.c_ulonglong), ("ullAvailVirtual", ctypes.c_ulonglong),
                            ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]
            m = MemoryStatus()
            m.dwLength = ctypes.sizeof(MemoryStatus)
            ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m))
            return round(m.ullTotalPhys / 2**30, 1)
        if sys.platform == "darwin":
            return round(int(_run(["sysctl", "-n", "hw.memsize"]) or 0) / 2**30, 1) or None
        return round(os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES") / 2**30, 1)
    except (OSError, ValueError, AttributeError):
        return None


def graphics_cards() -> list[str]:
    """The NVIDIA cards with their driver, memory and generation (nvidia-smi); on a Mac the graphics chip."""
    smi = shutil.which("nvidia-smi")
    if smi:
        out = _run([smi, "--query-gpu=name,driver_version,memory.total,compute_cap", "--format=csv,noheader"])
        if not out:
            out = _run([smi, "--query-gpu=name,driver_version,memory.total", "--format=csv,noheader"])
        cards = []
        for line in out.splitlines():
            f = [x.strip() for x in line.split(",")]
            if f and f[0]:
                cards.append(f[0] + (f", driver {f[1]}" if len(f) > 1 else "") + (f", {f[2]}" if len(f) > 2 else "")
                             + (f", compute capability {f[3]}" if len(f) > 3 else ""))
        if cards:
            head = _run([smi])
            cuda = re.search(r"CUDA Version:\s*([\d.]+)", head)
            return [c + (f" · the driver supports CUDA up to {cuda.group(1)}" if cuda else "") for c in cards]
    if sys.platform == "darwin":
        chip = _run(["sysctl", "-n", "machdep.cpu.brand_string"])
        return [f"{chip} (graphics chip)"] if chip.startswith("Apple") else []
    if sys.platform == "win32":
        out = _run(["powershell", "-NoProfile", "-Command",
                    "Get-CimInstance Win32_VideoController | ForEach-Object { $_.Name + ' (driver ' + $_.DriverVersion + ')' }"], 20)
        return [line.strip() for line in out.splitlines() if line.strip()]
    return []


# ---------------------------------------------------------------- the report
def _private(text: str) -> str:
    """Paths without the user's name: the home folder becomes ~, the user name <user>."""
    home = str(Path.home())
    for h in {home, home.replace("\\", "/")}:
        text = re.sub(re.escape(h), "~", text, flags=re.IGNORECASE)
    try:
        user = getpass.getuser()
    except Exception:  # noqa: BLE001
        user = ""
    if len(user) > 2:
        text = re.sub(rf"(?<![\w.]){re.escape(user)}(?![\w])", "<user>", text, flags=re.IGNORECASE)
    return text


def _tail(path: Path, chars: int) -> str:
    try:
        text = Path(path).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return ""
    if len(text) <= chars:
        return text.strip()
    text = text[-chars:]
    return "…" + text[text.find("\n") + 1:].strip()


def build(app, home: Path) -> str:
    """The problem report as text (see the top of this file)."""
    from . import __version__, config, models
    from . import build as build_of

    lines: list[str] = []
    add = lines.append
    add(f"# Foci Analyzer problem report, {time.strftime('%Y-%m-%d %H:%M')}")
    add("")
    add("Made with Settings > Problem report. Give it to whoever helps you, or to an AI assistant, with what you did")
    add("and what went wrong. Your name is left out of the paths; image names are not in it.")
    add("")
    add("## Program")
    add(f"- Foci Analyzer {__version__} ({build_of() or 'from source'})")
    add(f"- Python {sys.version.split()[0]} at {sys.executable}")
    add(f"- Settings and log folder: {home}")
    add("")
    add("## Computer")
    add(f"- System: {platform.platform()} ({platform.machine()})")
    add(f"- Processor: {processor()}, {os.cpu_count()} logical processors")
    mem = memory_gb()
    add(f"- Memory: {mem} GB" if mem else "- Memory: unknown")
    try:
        free = shutil.disk_usage(home).free / 2**30
        add(f"- Free disk space (settings folder): {free:.0f} GB")
    except OSError:
        pass
    cards = graphics_cards()
    add("- Graphics: " + ("; ".join(cards) if cards else "no NVIDIA card found (nvidia-smi)"))
    add(f"- Networks may use the graphics card (Settings): {'yes' if models.USE_GPU else 'no'}")
    add("")
    add("## Neural networks")
    try:
        info = app.program_info()
        for n in info["networks"]:
            run = n.get("device") or "?"
            if n.get("device") == "cuda":
                run = f"graphics card {n.get('gpu')} ({n.get('gpu_memory')} GB)"
            built = (f"TensorFlow {n.get('tensorflow')}" if n["name"] == "stardist" else
                     f"PyTorch {n.get('torch')}" + (f", CUDA {n['cuda']}" if n.get("cuda") else ""))
            where = f"Python {n.get('python_version') or '?'} at {n.get('python') or '–'}"
            if n.get("version"):
                add(f"- {n['label']}: {n['version']} · runs on {run} · {built} · {where}")
            else:
                add(f"- {n['label']}: not available · {where}")
            if n.get("error"):
                add(f"  ERROR: {n['error']}")
        add(f"- Environment of the networks (Settings): {info.get('python') or 'the one installed with Foci Analyzer'}")
        if info.get("pythons"):
            add(f"- Own environments per network: {json.dumps({k: v for k, v in info['pythons'].items() if v})}")
        bf = info.get("bioformats") or {}
        add(f"- Bio-Formats: {'installed' if bf.get('installed') else 'not installed'}"
            + (f" ({bf.get('version')})" if bf.get("version") else ""))
        up = info.get("upgrades") or {}
        if up.get("state") == "done":
            for e in up.get("envs", []):
                if e.get("upgrade"):
                    add(f"- Upgrade offered for {e.get('label')}: {e.get('upgrade')} (now {e.get('now')})")
        elif up.get("error"):
            add(f"- Looking for upgrades failed: {up['error']}")
    except Exception as e:  # noqa: BLE001 - the report must come anyway
        add(f"- could not ask the networks: {type(e).__name__}: {e}")
    add("")
    add("## Experiment")
    images = list(getattr(app, "images", []))
    kinds = Counter(Path(im.path).suffix.lower() or "(folder)" for im in images)
    add(f"- {len(getattr(app, 'conditions', []))} conditions, {len(images)} images"
        + (f" ({', '.join(f'{n} {k}' for k, n in kinds.most_common())})" if kinds else ""))
    try:
        b = app.progress.to_dict()
        add(f"- Analyze all images: {'running' if b.get('running') else 'not running'}"
            + (f", {b.get('done')} of {b.get('total')} done" if b.get("total") else "")
            + (f", {len(b.get('errors') or [])} images failed" if b.get("errors") else ""))
        for err in (b.get("errors") or [])[:20]:
            add(f"  - {err}")
    except Exception as e:  # noqa: BLE001 - the report must come anyway
        add(f"- the state of Analyze all images is unknown: {e}")
    add("")
    add("## Settings")
    add("```toml")
    try:
        import tomli_w
        add(tomli_w.dumps(config.to_dict(app.settings)).strip())
    except Exception as e:  # noqa: BLE001
        add(f"# could not write the settings: {e}")
    add("```")
    add("")
    add("## The end of the program log")
    add("```")
    add(_tail(home / LOG_NAME, 40_000) or "(empty)")
    add("```")
    for w in list(getattr(models, "_workers", {}).values()):
        text = _tail(w.log, 8_000)
        if text:
            add("")
            add(f"## The end of the log of the network process ({w.python})")
            add("```")
            add(text)
            add("```")
    target = Path(sys.prefix).parent
    for name in ("install.log", "install-output.log"):
        text = _tail(target / name, 8_000)
        if text:
            add("")
            add(f"## The end of {name} (the installation)")
            add("```")
            add(text)
            add("```")
    return _private("\n".join(lines)) + "\n"
