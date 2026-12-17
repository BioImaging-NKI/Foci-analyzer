"""The window of Foci Analyzer: Electron (a Chromium of its own), which shows the page of the server.

Electron is installed next to the program environment by installer/install.py (folder electron/<version>; the
version and its checksums are in electron/version.json of this package). What the window does itself, the
windows, the menu bar, the dialogs and the notices, is in electron/main.js.
"""

from __future__ import annotations

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

from . import __version__

HERE = Path(__file__).resolve().parent
APP = HERE / "electron"
HANDED_OVER = 87  # main.js: a window of this Foci Analyzer was there already, and has come to the front
MISSING = ("The window of Foci Analyzer (Electron) is not installed or not complete.\n\n"
           "Run the setup of Foci Analyzer again and choose to update it; your settings, experiments and results stay.")
BLOCKED = ("The window of Foci Analyzer could not be opened ({why}).\n\n"
           "Perhaps a security program of this computer blocks it: ask your IT department to allow\n{exe}")


def version() -> str:
    """The Electron version that belongs to this program."""
    return json.loads((APP / "version.json").read_text(encoding="utf-8"))["version"]


def folder() -> Path:
    """Where Electron is installed: next to the program environment, as the network environments."""
    return Path(sys.prefix).resolve().parent / "electron" / version()


def executable_in(folder: Path) -> Path:
    if sys.platform == "win32":
        return folder / "Foci Analyzer.exe"
    if sys.platform == "darwin":
        return folder / "Electron.app" / "Contents" / "MacOS" / "Electron"
    return folder / "electron"


def executable() -> Path | None:
    """The program file of the window, or None when it is not installed. FOCI_ANALYZER_ELECTRON: another one."""
    exe = Path(os.environ["FOCI_ANALYZER_ELECTRON"]) if os.environ.get("FOCI_ANALYZER_ELECTRON") else executable_in(folder())
    return exe if exe.is_file() else None


def needs_no_sandbox() -> bool:
    """Linux: whether Chromium's sandbox cannot work here (Ubuntu from 24.04 and some servers do not allow programs
    of a user to make one, and the other way needs an administrator). The only page shown is our own."""
    if not sys.platform.startswith("linux"):
        return False
    if hasattr(os, "geteuid") and os.geteuid() == 0:
        return True

    def says(file: str, value: str) -> bool:
        try:
            return Path(file).read_text().strip() == value
        except OSError:
            return False
    return (says("/proc/sys/kernel/apparmor_restrict_unprivileged_userns", "1") or says("/proc/sys/user/max_user_namespaces", "0")
            or says("/proc/sys/kernel/unprivileged_userns_clone", "0"))


def command(exe: Path, url: str, home: Path, port: int, replace: bool = False) -> list[str]:
    target = Path(sys.prefix).resolve().parent
    launcher = target / "Foci Analyzer.exe"
    icons = [target / "icons" / "FociAnalyzer.ico"] if sys.platform == "win32" else []
    icon = next((i for i in [*icons, HERE / "static" / "logo.png"] if i.is_file()), None)
    # what the window remembers (its place, the choices in the page): per Foci Analyzer folder and port, so a test
    # window or a second copy on another port is a window of its own
    data = home / ("window" if port == 8770 else f"window-{port}")
    cmd = [str(exe), str(APP), f"--url={url}", f"--data={data}", f"--about=Foci Analyzer {__version__}"]
    if icon:
        cmd.append(f"--icon={icon}")
    if sys.platform == "win32" and launcher.is_file():
        cmd.append(f"--launcher={launcher}")
    if replace:
        cmd.append("--replace")
    if needs_no_sandbox():
        cmd.append("--no-sandbox")
    return cmd + os.environ.get("FOCI_ANALYZER_ELECTRON_ARGS", "").split()  # for tests (--remote-debugging-port=…)


def environment() -> dict:
    """Started from a terminal in VS Code or Positron (Electron programs as well), these are set, and Electron would
    start as Node.js, without a window."""
    return {k: v for k, v in os.environ.items() if k not in ("ELECTRON_RUN_AS_NODE", "NODE_OPTIONS", "ELECTRON_NO_ATTACH_CONSOLE")}


def open_window(url: str, home: Path, port: int, replace: bool = False) -> subprocess.Popen | None:
    """Show the window (the one that is there comes to the front; `replace`: it makes way for a new one). The process
    ends when the user closes the window. None, after a message, when it cannot be opened."""
    exe = executable()
    if exe is None:
        own_copy = not (Path(sys.prefix).resolve().parent / "bin").is_dir()  # a developer's checkout
        message(MISSING + ("\n\nIn a copy of the source code: uv run --no-project --python 3.12 installer/install.py --window-only --target ."
                           if own_copy else ""))
        return None
    flags = subprocess.DETACHED_PROCESS | subprocess.CREATE_NEW_PROCESS_GROUP if sys.platform == "win32" else 0
    try:
        return subprocess.Popen(command(exe, url, home, port, replace), stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                stderr=subprocess.DEVNULL, close_fds=True, creationflags=flags, env=environment(),
                                start_new_session=sys.platform != "win32")
    except OSError as e:
        message(BLOCKED.format(why=e.strerror or e, exe=exe))
        return None


def message(text: str) -> None:
    """A message without our own window (it is what is missing): a box of the system; also in the log."""
    print(text, flush=True)
    if os.environ.get("FOCI_ANALYZER_NO_BOX"):  # tests
        return
    try:
        if sys.platform == "win32":
            import ctypes
            ctypes.windll.user32.MessageBoxW(None, text, "Foci Analyzer", 0x30 | 0x10000)  # warning, to the front
        elif sys.platform == "darwin":
            quoted = text.replace("\\", "\\\\").replace('"', '\\"')
            subprocess.run(["osascript", "-e", f'display alert "Foci Analyzer" message "{quoted}"'], check=False, timeout=600)
        else:
            for cmd in (["zenity", "--error", "--title=Foci Analyzer", f"--text={text}"], ["kdialog", "--error", text], ["xmessage", text]):
                if shutil.which(cmd[0]):
                    subprocess.run(cmd, check=False, timeout=600)
                    break
    except (OSError, subprocess.SubprocessError):
        pass


def remove_old() -> list[str]:
    """After an update: the Electron of an earlier version, once no window uses it any more."""
    place = folder().parent
    if os.environ.get("FOCI_ANALYZER_ELECTRON") or executable() is None or not place.is_dir():
        return []
    gone = []
    for d in place.iterdir():
        if d == folder() or not d.is_dir() or d.name.endswith(".part"):  # .part: being installed
            continue
        try:
            old = d if d.name.endswith(".old") else d.rename(d.with_name(d.name + ".old"))  # fails while it is in use
        except OSError:
            continue
        shutil.rmtree(old, ignore_errors=True)
        gone.append(d.name)
    return gone


# ---- the page in a browser: not the window. Up to 2.0.0b28 the window was one of Edge or Chrome, which kept the
# choices made in the page (the theme, the colors, the graphs added on the Results page). Such a window, still open
# during the update, hands them over once (from the page of the updater, install.py, or the starting page), and
# they go into the new window the first time it opens.
TAKE_CHOICES = """(function(){if(window.fociShell)return;try{const c={};for(let i=0;i<localStorage.length;i++){
const k=localStorage.key(i);if(k.startsWith("fa."))c[k]=localStorage.getItem(k);}
if(Object.keys(c).length)fetch("/window-choices",{method:"POST",body:JSON.stringify(c)}).catch(()=>{});}catch(e){}})();"""
# (a window of Edge or Chrome without tabs, as earlier versions had, closes itself)
ELSEWHERE = """<!doctype html><html><head><meta charset="utf-8"><title>Foci Analyzer (in its own window)</title>
<link rel="icon" href="/static/favicon.png"><style>body{margin:0;min-height:100vh;display:flex;align-items:center;
justify-content:center;background:#14171d;color:#e6e8ee;font:16px/1.5 system-ui,sans-serif}main{max-width:520px;padding:20px;text-align:center}
img{width:96px}p{color:#98a0b3}</style></head><body><main><img src="/static/logo.png" alt=""><h2>Foci Analyzer has a window of its own</h2>
<p>It no longer runs in the browser. You can close this page.</p></main>
<script>if(history.length===1&&matchMedia("(display-mode: standalone)").matches)window.close()</script></body></html>"""
CHOICES_MAX = 4_000_000  # bytes


def choices_file(home: Path) -> Path:
    return home / "window-choices.json"


def keep_choices(home: Path, body: bytes, origin: str, port: int) -> bool:
    """The choices from a browser window of an earlier version: only from our own page, and only once."""
    if origin not in (f"http://127.0.0.1:{port}", f"http://localhost:{port}") or len(body) > CHOICES_MAX or choices_file(home).exists():
        return False
    try:
        got = json.loads(body)
        got = {str(k): v for k, v in got.items() if str(k).startswith("fa.") and isinstance(v, str)}
        home.mkdir(parents=True, exist_ok=True)
        choices_file(home).write_text(json.dumps({"choices": got}), encoding="utf-8")
    except (OSError, ValueError, AttributeError):
        return False
    return True


def choices_script(home: Path) -> str:
    """For the page in the window: the script that takes over those choices, the first time; after that nothing."""
    file = choices_file(home)
    try:
        kept = json.loads(file.read_text(encoding="utf-8")).get("choices") or {}
    except (OSError, ValueError, AttributeError):
        kept = {}
        if file.exists():
            return ""
    else:
        if not kept:
            return ""
    try:  # from now on the window's own choices count
        file.write_text("{}", encoding="utf-8")
    except OSError:
        pass
    if not kept:
        return ""
    data = json.dumps(kept).replace("<", "\\u003c")
    return ("<script>try{for(const[k,v]of Object.entries(" + data + "))if(localStorage.getItem(k)===null)localStorage.setItem(k,v)}"
            "catch(e){}</script>")
