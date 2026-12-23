"""Install Foci Analyzer and the neural networks; the same steps on Windows, macOS and Linux.

Run by the installers (setup.exe on Windows, install.sh on macOS and Linux, install.bat for developers) as
    uv run --no-project --python 3.12 installer/install.py [options]
It needs only the standard library and uv. Without --networks and with a terminal it asks its questions.

Everything goes into one folder (--target): the program environment (.venv), the window (electron/<version>:
Electron, fetched from its releases on GitHub and checked), the network environments
(networks-env, models-env up to 2.0.0b28: PyTorch networks; cellpose4-env: Cellpose 4, which cannot live next to Cellpose 3; stardist-env:
StarDist, which needs TensorFlow), the Python versions and the
download cache. Removing that folder removes the program. The program finds the network environments next
to its own; environments of the user are written to program.json in the user's Foci Analyzer folder.
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import versions  # next to this script (the setup copies it along)

SOURCE = HERE.parent  # the program: pyproject.toml, uv.lock, src
NETWORKS = ("stardist", "cellpose", "cellpose4", "instanseg", "spotiflow", "trackastra")
TORCH_NETWORKS = ("cellpose", "instanseg", "spotiflow", "trackastra")
WINDOWS, MAC = sys.platform == "win32", sys.platform == "darwin"
# versions tested together; a newer TensorFlow is a hundred times slower on Windows. PyTorch: the newest that
# fits the graphics card (versions.py); the networks can be upgraded later from the Preferences page
PACKAGES = {"cellpose": ["cellpose==3.1.1.3"], "instanseg": ["instanseg-torch==0.1.2"],
            "spotiflow": ["spotiflow==0.6.5", "csbdeep"], "trackastra": ["trackastra==0.5.6"]}
CELLPOSE4 = ["cellpose==4.2.1.1"]  # its own environment: Cellpose 3 and 4 cannot be installed together
STARDIST = ["stardist==0.9.2", "csbdeep==0.8.2", "numpy<2", "scikit-image"]
IMPORTS = {"stardist": "stardist", "cellpose": "cellpose", "cellpose4": "cellpose", "instanseg": "instanseg", "spotiflow": "spotiflow",
           "trackastra": "trackastra"}
LOG: Path | None = None
# disk space in GB once installed (measured on Windows; the setup shows the same numbers)
SIZE_PROGRAM = 0.5
SIZE_WINDOW = 0.4
SIZE_TORCH = {"gpu": 4.4, "cpu": 1.0}
SIZE = {"cellpose": 0.1, "instanseg": 0.3, "spotiflow": 0.2, "trackastra": 0.2, "stardist": 1.6, "cellpose4": 0.1}


class Progress:
    """For the Windows setup (--progress FILE): how far the installation is, the current step and the messages,
    in a small text file that the setup window reads every half second. Line 1: per mille done; line 2: the
    step; line 3: the number of messages so far; then the last messages.

    Steps count by their size. Within a step uv tells what it downloads ("Downloading torch (2.4GiB)", then
    "Downloaded torch" when done, as run() writes it); a download in progress is estimated from the time it takes."""

    SPEED = 8e6  # bytes per second assumed for a download in progress, until one finished

    def __init__(self, path: Path | None):
        self.path, self.lines, self.count = path, [], 0
        self.weights, self.step, self.status = [], -1, "Starting"
        self.files: dict[str, float] = {}  # file being downloaded -> bytes
        self.done_bytes = self.total_bytes = 0.0
        self.since, self.speed = time.time(), self.SPEED
        self.final = False
        if path:
            import threading
            threading.Thread(target=self._tick, daemon=True).start()

    def plan(self, weights: list[float]) -> None:
        self.weights = [max(w, 0.01) for w in weights]

    def next(self, status: str) -> None:
        self.step += 1
        self.status = f"Step {self.step + 1} of {len(self.weights)}: {status}"
        self.files.clear()
        self.done_bytes = self.total_bytes = 0.0
        self.since = time.time()
        self.write()

    def line(self, text: str) -> None:
        self.lines.append(text)
        self.count += 1
        del self.lines[:-300]
        m = re.match(r"Downloading (\S+) \(([\d.]+)\s*([KMG])iB\)", text)
        if m:
            size = float(m[2]) * {"K": 2**10, "M": 2**20, "G": 2**30}[m[3]]
            self.files[m[1]] = size
            self.total_bytes += size
            self.since = time.time()
        m = re.match(r"\s+Downloaded (\S+)$", text)
        if m and m[1] in self.files:
            size = self.files.pop(m[1])
            self.done_bytes += size
            seconds = time.time() - self.since
            if size > 50e6 and seconds > 2:
                self.speed = max(self.speed, size / seconds)

    def permille(self) -> int:
        if self.final:
            return 1000
        if not self.weights or self.step < 0:
            return 0
        part = 0.0
        if self.total_bytes:
            busy = sum(self.files.values())
            guess = min(0.95 * busy, (time.time() - self.since) * self.speed)
            part = 0.85 * (self.done_bytes + guess) / self.total_bytes
        if not self.files and self.total_bytes and self.done_bytes >= self.total_bytes:
            part = 0.9  # downloaded; installing
        total = sum(self.weights)
        return int(1000 * (sum(self.weights[:self.step]) + part * self.weights[self.step]) / total)

    def write(self) -> None:
        if not self.path:
            return
        text = "\n".join([str(self.permille()), self.status, str(self.count), *self.lines]) + "\n"
        tmp = self.path.with_suffix(".tmp")
        try:
            tmp.write_text(text, encoding="ascii", errors="replace")
            os.replace(tmp, self.path)
        except OSError:
            pass  # the setup is reading it: next time

    def done(self) -> None:
        self.final, self.status = True, "Ready"
        self.write()

    def _tick(self) -> None:
        while True:
            time.sleep(0.5)
            self.write()


PROGRESS = Progress(None)


def say(text: str) -> None:
    print(text, flush=True)
    for line in text.strip("\n").splitlines() or [""]:
        PROGRESS.line(line)
    if LOG:
        with LOG.open("a", encoding="utf-8") as f:
            f.write(f"{time.strftime('%H:%M:%S')} {text}\n")


def run(uv: str, *args: str, env: dict | None = None) -> None:
    cmd = [uv, *args]
    if LOG:
        with LOG.open("a", encoding="utf-8") as f:
            f.write("$ " + " ".join(cmd) + "\n")
    # uv's messages go through say(): to the console, the log and the setup window
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env={**os.environ, **(env or {})},
                         text=True, encoding="utf-8", errors="replace", bufsize=1)
    for line in p.stdout:
        line = re.sub(r"\x1b\[[0-9;]*m", "", line.rstrip())
        say(re.sub(r"^(\s+)Downloading (\S+)$", r"\1Downloaded \2", line))  # uv's "done" line reads oddly
    if p.wait():
        raise SystemExit(f"\nThis step failed (exit code {p.returncode}): {' '.join(cmd)}\n"
                         "The messages above say why; an internet connection is needed.")


def python_of(env: Path) -> Path:
    return env / ("Scripts/python.exe" if WINDOWS else "bin/python")


def venv(uv: str, path: Path, python: str, env: dict) -> None:
    """An environment, unless it is there already (its python.exe may be in use by a running program). One that
    is only partly there (an uninstall while the program ran) is removed and made again."""
    if path.exists() and not healthy(path):
        say(f"Removing the incomplete environment {path}")
        shutil.rmtree(path, ignore_errors=True)
    if not python_of(path).is_file():
        run(uv, "venv", str(path), "--python", python, "--no-project", env=env)


def healthy(path: Path) -> bool:
    """Whether this environment's Python starts."""
    if not (python_of(path).is_file() and (path / "pyvenv.cfg").is_file()):
        return False
    try:
        return subprocess.run([str(python_of(path)), "-c", "import os, json"], check=False, capture_output=True,
                              timeout=60).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


def nvidia() -> bool:
    if MAC:
        return False
    try:
        return subprocess.run(["nvidia-smi", "-L"], check=False, capture_output=True, timeout=20).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


def python_in(path: str) -> str:
    """The python of an environment folder (conda: python.exe; venv: Scripts/python.exe or bin/python), or `path`
    itself (a python, or empty)."""
    path = versions.moved(path) if path else path  # renamed since (an installation of before 2.0.0b29)
    p = Path(path)
    if path and p.is_dir():
        for rel in ("python.exe", "Scripts/python.exe", ".venv/Scripts/python.exe", "bin/python", ".venv/bin/python"):
            if (p / rel).is_file():
                return str(p / rel)
        raise SystemExit(f"there is no Python in {path}")
    return path


def conda_env(python: str) -> dict:
    """Environment variables for a Python of a conda environment that is not activated (the same as
    models.env_for in the program, which this script cannot import)."""
    env = dict(os.environ)
    root = Path(python).parent
    if not (root / "conda-meta").is_dir():
        root = root.parent
    if (root / "conda-meta").is_dir():
        dirs = ([root, root / "Library" / "mingw-w64" / "bin", root / "Library" / "usr" / "bin", root / "Library" / "bin",
                 root / "Scripts", root / "bin"] if WINDOWS else [root / "bin"])
        env["PATH"] = os.pathsep.join([*map(str, dirs), env.get("PATH", "")])
        env["CONDA_PREFIX"] = str(root)
    return env


def check_python(path: str, network: str) -> str:
    """The version of the network in another environment, or why it cannot be used."""
    if not Path(path).is_file():
        return f"not found: {path}"
    mod = IMPORTS[network]
    dist = "instanseg-torch" if network == "instanseg" else mod
    code = f"import importlib.metadata as m, importlib; importlib.import_module('{mod}'); print(m.version('{dist}'))"
    try:
        r = subprocess.run([path, "-c", code], check=False, capture_output=True, text=True, timeout=300,
                           env=conda_env(path))
    except (OSError, subprocess.TimeoutExpired) as e:
        return f"cannot run it: {e}"
    last = r.stdout.strip().splitlines()[-1:] or ["?"]  # the networks print their own messages first
    return f"version {last[0]}" if r.returncode == 0 else f"{network} is not in this environment"


def ask(args) -> None:
    """The questions, in a terminal, when the installer did not get them as options."""
    print("\nNeural networks (each can be left out; the program works without them, more slowly or with a")
    print("simpler method):")
    print("  StarDist (nuclei; recommended), Cellpose 3 (nuclei or cells, 2D and 3D), Cellpose 4 (the newest")
    print("  Cellpose models, slower), InstanSeg (nuclei or cells), Spotiflow (foci), Trackastra (tracking of cells")
    print("  in time-lapses). Together about 10 GB.")
    a = input("Install all of them? [Y/n/choose] ").strip().lower()
    if a in ("", "y", "yes"):
        args.networks = ",".join(NETWORKS)
    elif a.startswith("c"):
        args.networks = ",".join(n for n in NETWORKS if input(f"  {n}? [Y/n] ").strip().lower() in ("", "y", "yes"))
    else:
        args.networks = "none"
    if input("Use networks from an environment you already have (for example your own Cellpose)? [y/N] ").strip().lower() in ("y", "yes"):
        for n in NETWORKS:
            p = input(f"  python of the environment with {n} (empty = none): ").strip().strip('"')
            if p:
                args.own.append(f"{n}={p}")


def _pe_end(data: bytes) -> int:
    """Where the program part of an .exe ends (what follows is appended data, such as uv's start script)."""
    import struct
    pe = struct.unpack_from("<I", data, 0x3C)[0]
    sections, opt_size = struct.unpack_from("<H", data, pe + 6)[0], struct.unpack_from("<H", data, pe + 20)[0]
    table = pe + 24 + opt_size
    end = max(struct.unpack_from("<II", data, table + 40 * i + 16)[1] + struct.unpack_from("<II", data, table + 40 * i + 16)[0]
              for i in range(sections))
    return end


def version_resource(name: str, version: str, file: str) -> bytes:
    """The version information of a Windows program (VS_VERSIONINFO): what the Task Manager, the taskbar and the
    file's properties call it."""
    import struct

    def node(key: str, value: bytes, words: int, kind: int, kids: bytes = b"") -> bytes:
        body = key.encode("utf-16-le") + b"\0\0"
        for part in (value, kids):  # each on a multiple of four bytes, counted with the six of the head
            if part:
                body += b"\0" * (-(6 + len(body)) % 4) + part
        return struct.pack("<HHH", 6 + len(body), words, kind) + body

    def row(nodes: list[bytes]) -> bytes:
        return b"".join(n + b"\0" * (-len(n) % 4) for n in nodes)

    numbers = ([int(x) for x in re.findall(r"\d+", version)] + [0, 0, 0, 0])[:4]
    high, low = numbers[0] << 16 | numbers[1], numbers[2] << 16 | numbers[3]
    fixed = struct.pack("<13I", 0xFEEF04BD, 0x10000, high, low, high, low, 0x3F, 0, 0x40004, 1, 0, 0, 0)
    strings = {"CompanyName": "Netherlands Cancer Institute", "FileDescription": name, "FileVersion": version,
               "InternalName": name, "OriginalFilename": file, "ProductName": name, "ProductVersion": version}
    table = node("040904b0", b"", 0, 1, row([node(k, v.encode("utf-16-le") + b"\0\0", len(v) + 1, 1) for k, v in strings.items()]))
    return node("VS_VERSION_INFO", fixed, len(fixed), 0, row([
        node("StringFileInfo", b"", 0, 1, row([table])),
        node("VarFileInfo", b"", 0, 1, row([node("Translation", struct.pack("<HH", 0x409, 1200), 4, 0)]))]))


def branded_launcher(src: Path, dst: Path, ico: Path, info: bytes | None = None) -> bool:
    """A copy of uv's launcher `src` with the icon of `ico` (Windows), and the version information `info`. Older uv launchers find their Python and
    script in data appended after the program part: that part is set aside while the icon is replaced, and
    appended again. Newer ones keep it in their resources, which stay (only the icon resources are added).
    Returns False (and leaves a plain copy) when the icon cannot be set."""
    import ctypes
    import struct
    data = src.read_bytes()
    end = _pe_end(data)
    dst.write_bytes(data)
    if not ico.is_file():
        return False
    appended = data[end:] if end < len(data) else b""
    try:
        icon = ico.read_bytes()
        _, kind, count = struct.unpack_from("<HHH", icon, 0)
        if kind != 1:
            return False
        k32 = ctypes.WinDLL("kernel32", use_last_error=True)
        k32.BeginUpdateResourceW.restype = ctypes.c_void_p
        k32.BeginUpdateResourceW.argtypes = [ctypes.c_wchar_p, ctypes.c_bool]
        k32.UpdateResourceW.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_ushort,
                                        ctypes.c_char_p, ctypes.c_uint]
        k32.EndUpdateResourceW.argtypes = [ctypes.c_void_p, ctypes.c_bool]
        dst.write_bytes(data[:end] if appended else data)  # the program part only; the rest is appended below
        h = k32.BeginUpdateResourceW(str(dst), False)
        if not h:
            raise OSError(ctypes.get_last_error())
        group = struct.pack("<HHH", 0, 1, count)
        for i in range(count):
            w, hh, colors, res, planes, bits, size, offset = struct.unpack_from("<BBBBHHII", icon, 6 + 16 * i)
            k32.UpdateResourceW(h, 3, 100 + i, 0, icon[offset:offset + size], size)  # RT_ICON
            group += struct.pack("<BBBBHHIH", w, hh, colors, res, planes, bits, size, 100 + i)
        for name in (1, 101):  # the group icon that Windows shows: the first one, by number
            k32.UpdateResourceW(h, 14, name, 0, group, len(group))  # RT_GROUP_ICON
        if info:
            k32.UpdateResourceW(h, 16, 1, 0x409, info, len(info))  # RT_VERSION
        if not k32.EndUpdateResourceW(h, False):
            raise OSError(ctypes.get_last_error())
        if appended:
            with dst.open("ab") as f:
                f.write(appended)
        return True
    except (OSError, ValueError, AttributeError, struct.error) as e:
        say(f"  (the program icon could not be set: {e})")
        dst.write_bytes(data)
        return False


# ---- the window: Electron (foci_analyzer/window.py starts it)

def electron_platform() -> str:
    """The name of the Electron build for this computer, as in its releases."""
    machine = platform.machine().lower()
    return f"{sys.platform}-{'arm64' if machine in ('arm64', 'aarch64') else 'x64'}"


def unpack(archive: Path, folder: Path) -> None:
    """A zip file with its links and permissions (zipfile itself loses them; macOS needs them)."""
    import stat
    import zipfile
    root = folder.resolve()
    with zipfile.ZipFile(archive) as z:
        for item in z.infolist():
            mode, to = item.external_attr >> 16, folder / item.filename
            if not (folder / Path(item.filename).parent).resolve().is_relative_to(root):
                raise SystemExit(f"the download holds a file outside its folder: {item.filename}")
            if stat.S_ISLNK(mode) and not WINDOWS:
                to.parent.mkdir(parents=True, exist_ok=True)
                to.symlink_to(z.read(item).decode())
                continue
            z.extract(item, folder)
            if mode and not WINDOWS and not item.is_dir():
                to.chmod(mode & 0o777)


def fetch(url: str, to: Path, name: str) -> None:
    """Download a file, with the messages the progress bar follows; a few tries."""
    import urllib.error
    import urllib.request
    for attempt in range(4):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Foci-Analyzer-setup"})
            with urllib.request.urlopen(req, timeout=60) as r, to.open("wb") as f:
                size = int(r.headers.get("Content-Length") or 0)
                if attempt == 0:
                    say(f"Downloading {name} ({size / 2**20:.1f}MiB)")
                shutil.copyfileobj(r, f, 1 << 20)
            if size and to.stat().st_size != size:
                raise OSError("the download is not complete")
            say(f" Downloaded {name}")
            return
        except (OSError, urllib.error.URLError) as e:
            if attempt == 3:
                raise SystemExit(f"{name} could not be downloaded from {url} ({e}); an internet connection is needed.") from e
            say(f"  {name}: {e}; trying again")
            time.sleep(3 * (attempt + 1))


def install_window(target: Path, source: Path) -> Path:
    """Electron in {target}/electron/<version>, unless that version is there; the version and the checksums belong to
    the program (electron/version.json). Complete or not at all: made in a .part folder, renamed at the end. The
    versions of before stay (one may be in use); the program removes them when it runs (window.remove_old)."""
    import hashlib
    want = json.loads((source / "src" / "foci_analyzer" / "electron" / "version.json").read_text(encoding="utf-8"))
    version, here = want["version"], electron_platform()
    folder = target / "electron" / version
    if folder.is_dir():
        say(f"The window is there already (Electron {version})")
        return folder
    if here not in want["sha256"]:
        raise SystemExit(f"there is no window (Electron) for this computer ({here})")
    part = folder.with_name(version + ".part")
    shutil.rmtree(part, ignore_errors=True)
    part.mkdir(parents=True, exist_ok=True)
    archive = folder.with_name(version + ".zip")
    # ELECTRON_MIRROR: another address with the same files, for a network that does not reach GitHub
    place = os.environ.get("ELECTRON_MIRROR") or "https://github.com/electron/electron/releases/download/"
    try:
        fetch(f"{place.rstrip('/')}/v{version}/electron-v{version}-{here}.zip", archive, "electron")
        digest = hashlib.sha256()
        with archive.open("rb") as f:
            while chunk := f.read(1 << 20):
                digest.update(chunk)
        if digest.hexdigest() != want["sha256"][here]:
            raise SystemExit("the downloaded window (Electron) is not the file it should be (wrong checksum): try again later")
        say("  Unpacking the window")
        unpack(archive, part)
        if WINDOWS:  # under the name and with the logo of Foci Analyzer
            info = version_resource("Foci Analyzer", version, "Foci Analyzer.exe")
            branded_launcher(part / "electron.exe", part / "Foci Analyzer.exe", HERE / "FociAnalyzer.ico", info)
            (part / "electron.exe").unlink()
        for attempt in range(30):
            try:
                part.rename(folder)
                break
            except OSError:  # a virus scanner looks at the new files
                if attempt == 29:
                    raise
                time.sleep(1)
    finally:
        archive.unlink(missing_ok=True)
        shutil.rmtree(part, ignore_errors=True)
    say(f"The window: Electron {version} in {folder}")
    return folder


def shortcuts(target: Path, desktop: bool, menu: bool = True) -> None:
    exe = python_of(target / ".venv").parent / ("foci-analyzer-window.exe" if WINDOWS else "foci-analyzer-window")
    icons = target / "icons"  # kept with the program: the folder the installer ran from may be removed later
    icons.mkdir(exist_ok=True)
    for name in ("FociAnalyzer.ico", "FociAnalyzer.icns", "logo-512.png"):
        if (HERE / name).is_file():
            shutil.copy2(HERE / name, icons / name)
    if WINDOWS and exe.is_file():  # "Foci Analyzer.exe" in the program folder, with the logo as its icon
        launcher = target / "Foci Analyzer.exe"
        if branded_launcher(exe, launcher, icons / "FociAnalyzer.ico"):
            say(f"Made {launcher}")
        exe = launcher
        # For its notices Electron makes or rewrites the Start-menu shortcut "Foci Analyzer" itself, pointing at the
        # program of that name one folder above its own (electron\Foci Analyzer.exe), or else at Electron: a copy of
        # the launcher there keeps that shortcut starting Foci Analyzer, also after Electron is updated
        if (target / "electron").is_dir():
            try:
                shutil.copy2(launcher, target / "electron" / "Foci Analyzer.exe")
            except OSError as e:  # in use: started from that shortcut
                say(f"  {target / 'electron' / 'Foci Analyzer.exe'} stays as it is ({e})")
    if not menu:
        return
    if WINDOWS:
        places = ["[Environment]::GetFolderPath('Programs')"] + (["[Environment]::GetFolderPath('Desktop')"] if desktop else [])
        for place in places:
            ps = (f"$s = (New-Object -ComObject WScript.Shell).CreateShortcut([IO.Path]::Combine({place}, 'Foci Analyzer.lnk')); "
                  f"$s.TargetPath = '{exe}'; $s.WorkingDirectory = '{target}'; $s.Description = 'Foci Analyzer'; "
                  f"$s.IconLocation = '{icons / 'FociAnalyzer.ico'}'; $s.Save()")
            subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-Command", ps], check=False)
    elif MAC:  # a small app in ~/Applications that starts the program (made here, so macOS does not block it)
        app = Path.home() / "Applications" / "Foci Analyzer.app" / "Contents"
        (app / "MacOS").mkdir(parents=True, exist_ok=True)
        (app / "Resources").mkdir(exist_ok=True)
        if (icons / "FociAnalyzer.icns").is_file():
            shutil.copy2(icons / "FociAnalyzer.icns", app / "Resources" / "FociAnalyzer.icns")
        start = app / "MacOS" / "Foci Analyzer"
        start.write_text(f'#!/bin/sh\nexec "{exe}"\n', encoding="utf-8")
        start.chmod(0o755)
        (app / "Info.plist").write_text(
            '<?xml version="1.0" encoding="UTF-8"?>\n<plist version="1.0"><dict>'
            "<key>CFBundleName</key><string>Foci Analyzer</string>"
            "<key>CFBundleExecutable</key><string>Foci Analyzer</string>"
            "<key>CFBundleIconFile</key><string>FociAnalyzer</string>"
            "<key>CFBundleIdentifier</key><string>nl.nki.foci-analyzer</string>"
            "<key>CFBundlePackageType</key><string>APPL</string></dict></plist>\n", encoding="utf-8")
        say(f"Made {app.parent}")
    else:
        share = Path(os.environ.get("XDG_DATA_HOME", Path.home() / ".local" / "share"))
        apps = share / "applications"
        apps.mkdir(parents=True, exist_ok=True)
        icon = str(icons / "logo-512.png")
        if (icons / "logo-512.png").is_file():  # in the icon theme too, where every desktop looks for it
            themed = share / "icons" / "hicolor" / "512x512" / "apps"
            themed.mkdir(parents=True, exist_ok=True)
            shutil.copy2(icons / "logo-512.png", themed / "foci-analyzer.png")
            icon = "foci-analyzer"
        (apps / "foci-analyzer.desktop").write_text(
            "[Desktop Entry]\nType=Application\nName=Foci Analyzer\nComment=Foci in nuclei and cells\n"
            f'Exec="{exe}"\nIcon={icon}\nTerminal=false\nCategories=Science;Education;\n'
            "StartupWMClass=Foci Analyzer\n", encoding="utf-8")
        say(f"Made {apps / 'foci-analyzer.desktop'}")


# ---- updating (installer --update, started by the program; see foci_analyzer/updates.py)

UPDATE: dict = {}
APP_ID = "{6C1F7E52-3A0B-4C55-9E4D-F0C1A11A1A11}_is1"  # FociAnalyzer.iss AppId: the entry under Apps
UPDATING_PAGE = """<!doctype html><html><head><meta charset="utf-8"><title>Foci Analyzer (updating)</title>
<style>body{margin:0;min-height:100vh;display:flex;align-items:center;justify-content:center;font:15px system-ui,
sans-serif;background:#f4f5f7;color:#333}@media(prefers-color-scheme:dark){body{background:#1d1f23;color:#ddd}}
main{width:min(640px,92vw)}h2{font-weight:600}.bar{height:10px;border-radius:5px;background:#0002;overflow:hidden}
.bar div{height:100%;width:0;background:#2f7fc8;transition:width .4s}pre{font:12px Consolas,monospace;opacity:.75;
white-space:pre-wrap;max-height:40vh;overflow:auto}</style></head><body><main><h2>Updating Foci Analyzer</h2>
<p id="s">Starting</p><div class="bar"><div id="b"></div></div><pre id="l"></pre>
<p><small>Your settings, experiment and results stay as they are. The window comes back by itself.</small></p>
</main><script>
(function(){if(window.fociShell)return;try{const c={};for(let i=0;i<localStorage.length;i++){const k=localStorage.key(i);
if(k.startsWith("fa."))c[k]=localStorage.getItem(k);}if(Object.keys(c).length)fetch("/window-choices",{method:"POST",
body:JSON.stringify(c)}).catch(()=>{});}catch(e){}})();
function back(){fetch("/",{cache:"no-store"}).then(r=>r.text()).then(t=>{if(t.indexOf("(updating)")<0)
location.reload();else setTimeout(back,1000);}).catch(()=>setTimeout(back,1000));}
(function poll(){fetch("/update-progress",{cache:"no-store"}).then(r=>r.json()).then(p=>{
document.getElementById("s").textContent=p.status;document.getElementById("b").style.width=p.permille/10+"%";
const l=document.getElementById("l");l.textContent=p.lines.join("\\n");l.scrollTop=l.scrollHeight;
setTimeout(poll,700);}).catch(()=>back());})();
</script></body></html>"""


def serve_progress(port: int, home: Path) -> None:
    """While updating, the window's port shows the progress (the window that started the update is
    there). Stopped just before the new version starts on the same port; its window takes the place of this one.
    An update from a version with its window in Edge or Chrome: that window hands over the choices made in it
    (the colors, the graphs on the Results page), for the new window (window.py: keep_choices)."""
    import http.server

    class Handler(http.server.BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def do_GET(self):
            if self.path.startswith("/update-progress"):
                body = json.dumps({"permille": PROGRESS.permille(), "status": PROGRESS.status,
                                   "lines": PROGRESS.lines[-14:]}).encode()
                kind = "application/json"
            elif self.path.startswith("/api/"):
                self.send_response(503)
                self.end_headers()
                return
            else:
                body, kind = UPDATING_PAGE.encode(), "text/html; charset=utf-8"
            self.send_response(200)
            self.send_header("Content-Type", kind)
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def do_POST(self):
            kept, n = home / "window-choices.json", int(self.headers.get("Content-Length") or 0)
            try:
                if (self.path == "/window-choices" and self.headers.get("Origin") == f"http://127.0.0.1:{port}" and 0 < n < 4_000_000
                        and not kept.exists()):
                    got = {k: v for k, v in json.loads(self.rfile.read(n)).items() if k.startswith("fa.") and isinstance(v, str)}
                    home.mkdir(parents=True, exist_ok=True)
                    kept.write_text(json.dumps({"choices": got}), encoding="utf-8")
            except (OSError, ValueError, AttributeError):
                pass  # the new window starts with its defaults
            self.send_response(200)
            self.send_header("Content-Length", "0")
            self.end_headers()

    class Server(http.server.ThreadingHTTPServer):
        allow_reuse_address = not WINDOWS
        daemon_threads = True

    import threading

    def go():
        for _ in range(120):  # the program still has the port until it has stopped
            try:
                UPDATE["server"] = Server(("127.0.0.1", port), Handler)
                break
            except OSError:
                time.sleep(0.5)
        else:
            return
        UPDATE["server"].serve_forever()

    threading.Thread(target=go, daemon=True).start()


def wait_for(pid: int, seconds: float = 120) -> None:
    """Until the program that started the update has stopped (its files are then free)."""
    end = time.time() + seconds
    if WINDOWS:
        import ctypes
        k32 = ctypes.windll.kernel32
        h = k32.OpenProcess(0x00100000, False, pid)  # SYNCHRONIZE
        if h:
            k32.WaitForSingleObject(h, int(seconds * 1000))
            k32.CloseHandle(h)
    else:
        while time.time() < end:
            try:
                os.kill(pid, 0)
            except OSError:
                break
            time.sleep(0.3)
    time.sleep(1.0)  # its network processes stop with it


def program_version(source: Path) -> str:
    text = (source / "src" / "foci_analyzer" / "__init__.py").read_text(encoding="utf-8")
    m = re.search(r'__version__\s*=\s*"([^"]+)"', text)
    return m[1] if m else "?"


def set_windows_version(target: Path, version: str) -> None:
    """The version shown under Apps (the setup wrote it at installation), when that entry is of this installation."""
    if not WINDOWS:
        return
    import winreg
    try:
        with winreg.OpenKey(winreg.HKEY_CURRENT_USER, "Software\\Microsoft\\Windows\\CurrentVersion\\Uninstall\\" + APP_ID,
                            0, winreg.KEY_QUERY_VALUE | winreg.KEY_SET_VALUE) as key:
            if Path(winreg.QueryValueEx(key, "InstallLocation")[0]).resolve() != target.resolve():
                return  # another copy of Foci Analyzer
            winreg.SetValueEx(key, "DisplayVersion", 0, winreg.REG_SZ, version)
    except OSError:
        pass  # installed with install.bat or install.sh


def set_aside(target: Path, names: list[str]) -> list[str]:
    """Rename these folders of the installation to NAME.old (an earlier NAME.old is removed first); all or none."""
    done = []
    for name in names:
        if not (target / name).exists():
            continue
        shutil.rmtree(target / f"{name}.old", ignore_errors=True)
        try:
            (target / name).rename(target / f"{name}.old")
        except OSError as e:
            put_back(target, done)
            raise SystemExit(f"{target / name} is still in use ({e}); close Foci Analyzer and try again") from e
        done.append(name)
    return done


def put_back(target: Path, names: list[str]) -> None:
    """Undo set_aside: the new, unfinished folders go, the old ones come back."""
    for name in names:
        shutil.rmtree(target / name, ignore_errors=True)
        try:
            (target / f"{name}.old").rename(target / name)
        except OSError as e:
            say(f"  {target / name} could not be put back ({e}); install Foci Analyzer again with its setup")


def finish_update(target: Path, ok: bool) -> None:
    """Stop showing the progress and start Foci Analyzer (the new version, or after a failure the one that
    is there), on the same port; its window takes the place of the one that is open."""
    if not ok:
        time.sleep(20)  # time to read what went wrong
    server = UPDATE.get("server")
    if server:
        server.shutdown()
        server.server_close()
    exe = target / "Foci Analyzer.exe" if WINDOWS else python_of(target / ".venv").parent / "foci-analyzer"
    cmd = [str(exe), "--after-update"] + (["--port", str(UPDATE["port"])] if UPDATE.get("port") else [])
    if WINDOWS:
        subprocess.Popen(cmd, cwd=str(target), creationflags=subprocess.DETACHED_PROCESS | subprocess.CREATE_NEW_PROCESS_GROUP,
                         close_fds=True, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    else:
        subprocess.Popen(cmd, cwd=str(target), start_new_session=True, close_fds=True, stdin=subprocess.DEVNULL,
                         stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def tidy_cache(target: Path) -> None:
    """Removes what no environment uses any more from the download cache (an older PyTorch after an upgrade)."""
    freed, removed = versions.prune_cache(target / "cache")
    if removed:
        say(f"The download cache: removed {freed / 1e9:.1f} GB that no environment uses any more ({removed} packages)")


def change_env(args, target: Path, env: dict) -> None:
    """--upgrade ENV: the newest networks (of the same major version) and PyTorch, checked afterwards; when they
    do not work, the versions from before come back. --back ENV: the versions of the setup again."""
    name = versions.env_name(args.upgrade or args.back)
    if name not in versions.ENVS:
        raise SystemExit(f"no such environment: {name} (one of {', '.join(versions.ENVS)})")
    envdir, spec, full = versions.env_dir(target, name), versions.ENVS[name], {**os.environ, **env}
    for broken in versions.clean_broken(envdir):
        say(f"Removed the broken record {broken} (an earlier installation stopped halfway)")
    what = versions.upgrade_of(envdir)
    if what is None:
        raise SystemExit(f"{envdir} holds none of its networks")
    nets, specs, moving, now = what
    py = str(python_of(envdir))
    cuda = spec["torch"] and versions.tag_of(now.get("torch")) not in ("cpu", None)
    versions.record_setup(args.uv, envdir, full)  # an installation of before this version: what is there now

    def restore(record: Path) -> None:
        text = record.read_text(encoding="utf-8")
        run(args.uv, "pip", "sync", "--python", py, str(record),
            *versions.index_args(versions.tag_of(versions.frozen(text).get("torch"))), env=env)

    if args.back:  # the setup's versions of what an upgrade moves; networks added since then stay as they are
        say(f"{spec['label']}: back to the versions of the setup")
        setup = versions.frozen((envdir / versions.SETUP_RECORD).read_text(encoding="utf-8"))
        pins = [f"{k}=={setup[k]}" for k in [*moving, "torch", "torchvision"] if k in setup]
        run(args.uv, "pip", "install", "--python", py, *pins, *versions.index_args(versions.tag_of(setup.get("torch"))),
            env=env)
    else:
        say(f"{spec['label']}: upgrading")
        (envdir / versions.BEFORE_RECORD).write_text(versions.freeze(args.uv, py, full), encoding="utf-8")
        if spec["torch"]:
            card = None if args.device == "cpu" else versions.gpu()
            reqs, index, _ = versions.choose_torch(args.uv, py, specs, full, card, cpu=not cuda, upgrade=moving)
        else:
            reqs, index = specs, []
        try:
            run(args.uv, "pip", "install", "--python", py, *reqs, *index,
                *[a for p in moving for a in ("--upgrade-package", p)], env=env)
        except SystemExit:  # half done (a file in use, the internet gone): what was there before, as far as it goes
            say("The upgrade stopped halfway: the versions from before are put back")
            restore(envdir / versions.BEFORE_RECORD)
            raise
    problem = versions.verify(py, [IMPORTS[n] for n in nets], cuda, full)
    if problem and args.upgrade:
        say(f"The networks do not work with the new versions ({problem}): the versions from before are put back")
        restore(envdir / versions.BEFORE_RECORD)
        raise SystemExit("The upgrade did not work; the versions from before are back.")
    if problem:
        raise SystemExit(f"The check afterwards failed: {problem}")
    got = versions.installed(py, [*moving, "torch"])
    tidy_cache(target)
    say("Ready: " + ", ".join(f"{p} {v}" for p, v in got.items()))


def main(argv: list[str] | None = None) -> None:
    global LOG, PROGRESS
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--target", required=True, help="the folder to install in")
    p.add_argument("--uv", default=os.environ.get("UV") or shutil.which("uv") or "uv", help="the uv to use")
    p.add_argument("--networks", help=f"comma-separated: {','.join(NETWORKS)}; 'all' or 'none'")
    p.add_argument("--own", action="append", default=[], metavar="NETWORK=PYTHON",
                   help="use this network from another environment (its python); may be repeated")
    p.add_argument("--device", choices=["auto", "gpu", "cpu"], default="auto", help="PyTorch for the NVIDIA card or the CPU processor")
    p.add_argument("--home", default=os.environ.get("FOCI_ANALYZER_HOME") or str(Path.home() / ".foci_analyzer"),
                   help="the user's Foci Analyzer folder (for program.json)")
    p.add_argument("--networks-only", action="store_true", help="only install the networks (the program is there already)")
    p.add_argument("--window-only", action="store_true", help="only install the window (Electron), for example in a developer's "
                   "checkout: --target . (the folder that holds .venv)")
    p.add_argument("--shortcut", action="store_true", help="add the program to the start menu / Applications")
    p.add_argument("--desktop", action="store_true", help="also put a shortcut on the desktop (Windows)")
    p.add_argument("--progress", help="a file in which the Windows setup follows the installation")
    p.add_argument("--check-upgrades", action="store_true",
                   help="print (JSON) per network environment in --target what an upgrade would install")
    p.add_argument("--upgrade", metavar="ENV", help="upgrade the networks and PyTorch of this environment in --target "
                   f"({', '.join(versions.ENVS)}); back to the versions before when they do not work")
    p.add_argument("--back", metavar="ENV", help="put the versions of the setup back in this environment")
    p.add_argument("--update", action="store_true", help="update the installation in --target to this version "
                   "(started by the program: copies this program folder there, then starts the new version)")
    p.add_argument("--wait", type=int, help="with --update: the process id of the Foci Analyzer to wait for")
    p.add_argument("--serve", type=int, help="with --update: show the progress on this port (the window's)")
    args = p.parse_args(argv)
    if args.networks is None:
        if sys.stdin.isatty() and not (args.check_upgrades or args.upgrade or args.back or args.window_only):
            ask(args)
        else:
            args.networks = "none"

    target = Path(args.target).resolve()
    target.mkdir(parents=True, exist_ok=True)
    LOG = None if args.window_only else target / "install.log"
    PROGRESS = Progress(Path(args.progress) if args.progress else None)
    if not args.window_only and not args.update and (moved := versions.migrate(target)):
        say(moved)
    own = {}
    for item in args.own:
        name, _, path = item.partition("=")
        if name not in NETWORKS or "=" not in item:  # NETWORK= (empty): no longer the user's own, the installed one
            raise SystemExit(f"--own needs NETWORK=PYTHON with NETWORK one of {', '.join(NETWORKS)}: {item}")
        own[name] = python_in(path.strip().strip('"'))
    wanted = set(NETWORKS) if args.networks == "all" else set() if args.networks in ("none", "") else set(args.networks.split(","))
    if wanted - set(NETWORKS):
        raise SystemExit(f"unknown network(s): {', '.join(sorted(wanted - set(NETWORKS)))}")
    wanted -= {n for n, p in own.items() if p}  # a network from the user's own environment is not installed again
    # Python versions and the download cache inside the program folder: removing the folder removes all.
    # (The cache costs little extra disk space: uv links the files from it into the environments.)
    env = {"UV_PYTHON_INSTALL_DIR": str(target / "python"), "UV_CACHE_DIR": str(target / "cache"),
           "UV_PYTHON_PREFERENCE": "only-managed"}
    if args.check_upgrades:
        card = None if args.device == "cpu" else versions.gpu()
        plans = [versions.plan(args.uv, versions.env_dir(target, name), {**os.environ, **env}, cpu=args.device == "cpu",
                               card=card)
                 for name in versions.ENVS]
        print(json.dumps({"envs": [x for x in plans if x], "gpu": card and card["name"]}))
        return
    if args.upgrade or args.back:
        change_env(args, target, env)
        return
    if args.window_only:
        install_window(target, SOURCE)
        return
    gpu = nvidia() if args.device == "auto" else args.device == "gpu"
    card = versions.gpu() if gpu else None
    torch_size = SIZE_TORCH["gpu" if gpu else "cpu"]
    torch_nets = sorted(wanted & set(TORCH_NETWORKS))
    weights = ([] if args.networks_only else [SIZE_WINDOW, SIZE_PROGRAM]) + (
        [torch_size + sum(SIZE[n] for n in torch_nets)] if torch_nets else []) + (
        [torch_size + SIZE["cellpose4"]] if "cellpose4" in wanted else []) + (
        [SIZE["stardist"]] if "stardist" in wanted else []) + ([0.01] if own else []) + (
        [] if args.networks_only else [0.01])
    PROGRESS.plan(weights)
    steps, step = len(weights), 0

    def next_step(text, short):
        nonlocal step
        step += 1
        PROGRESS.next(short)
        say(f"\n[{step}/{steps}] {text}")

    source = SOURCE
    if args.update:
        UPDATE.update(port=args.serve, target=target)
        if args.serve:
            serve_progress(args.serve, Path(args.home))
        # the window first: without it the new version cannot start, and the one that works is not touched yet
        next_step("The window (Electron)", "The window")
        install_window(target, SOURCE)
        if args.wait:
            PROGRESS.status = "Waiting for Foci Analyzer to close"
            wait_for(args.wait)
        # The version that works stays until the new one is built: its program folder and environment are set
        # aside (an environment cannot be moved afterwards: its programs hold its path) and come back on failure.
        moving = SOURCE != target / "program"
        aside = set_aside(target, ["program", ".venv"] if moving else [".venv"])
        if moving:  # the new version becomes the program folder (the setup's layout)
            shutil.copytree(SOURCE, target / "program", ignore=shutil.ignore_patterns(".git", "__pycache__"))
            source = target / "program"
    else:
        aside = []
    say(f"Foci Analyzer: {'updating' if args.update else 'installing'} in {target} ({platform.system()} {platform.machine()})")
    if not args.networks_only:
        if not args.update:
            next_step("The window (Electron)", "The window")
            install_window(target, source)
        next_step("The program", "Python and the program")
        if (target / ".venv").exists() and not healthy(target / ".venv"):
            say("Removing the incomplete program environment")
            shutil.rmtree(target / ".venv", ignore_errors=True)
        # the program itself is always built again: uv keeps a built package of the same version number, so a
        # newer copy with an unchanged version (a development version) was not installed
        try:
            run(args.uv, "sync", "--project", str(source), "--no-dev", "--frozen", "--no-editable", "--python", "3.12",
                "--reinstall-package", "foci-analyzer", env={**env, "UV_PROJECT_ENVIRONMENT": str(target / ".venv")})
        except BaseException:
            if aside:
                say("The new version could not be installed: the version that was there is put back")
                put_back(target, aside)
            raise
        for name in aside:  # the new version works: the old one can go
            shutil.rmtree(target / f"{name}.old", ignore_errors=True)

    def torch_env(envdir: Path, specs: list[str], nets: list[str]) -> None:
        """An environment with PyTorch (the newest that fits the card) and these networks, checked on the card."""
        venv(args.uv, envdir, "3.12", env)
        py, full = str(python_of(envdir)), {**os.environ, **env}
        for name in versions.clean_broken(envdir):
            say(f"  Removed the broken record {name} (an earlier installation stopped halfway)")
        there = versions.installed(py, ["torch", "torchvision"])
        others = [versions.env_dir(target, n) for n, s in versions.ENVS.items()
                  if s["torch"] and n != versions.env_name(envdir.name)]
        if "torch" in there and "torchvision" in there:  # another network next to those there: their PyTorch stays
            reqs = [f"torch=={there['torch']}", f"torchvision=={there['torchvision']}", *specs]
            index = versions.index_args(versions.tag_of(there["torch"]))
        elif shared := versions.shared_torch(args.uv, py, specs, full, others, cpu=not gpu):
            reqs, index, _ = shared
            say("  The PyTorch of the other networks (installed once, used by both)")
        elif gpu and not card and not MAC:  # the card asked for, but nvidia-smi does not answer: the tested build
            reqs, index, _ = versions.tested_torch({"driver": (0,), "cc": None, "name": ""}, False, specs)
        else:
            say("  Looking for the newest PyTorch that fits " + (f"the {card['name']}" if card else "this computer"))
            reqs, index, _ = versions.choose_torch(args.uv, py, specs, full, card, cpu=not gpu)
        say(f"  {reqs[0]}")
        run(args.uv, "pip", "install", "--python", py, *reqs, *index, env=env)
        cuda = gpu and versions.tag_of(versions.installed(py, ["torch"]).get("torch")) not in ("cpu", None)
        problem = versions.verify(py, [IMPORTS[n] for n in nets], cuda, full)
        tested = versions.tested_torch(card or {"driver": (0,), "cc": None, "name": ""}, not gpu, specs)
        if problem and reqs[0] != tested[0][0]:
            say(f"  This PyTorch does not work here ({problem}); the tested version instead")
            run(args.uv, "pip", "install", "--python", py, *tested[0], *tested[1], env=env)
            problem = versions.verify(py, [IMPORTS[n] for n in nets], cuda, full)
        if problem:
            say(f"  Warning: the check after installing failed ({problem}); the networks may not work"
                + (" on the graphics card" if cuda else ""))
        versions.record_setup(args.uv, envdir, full)

    if torch_nets:
        where = ("the Apple graphics chip (MPS) where it can" if MAC else
                 "the NVIDIA graphics card" if gpu else "the CPU processor (no NVIDIA graphics card found)")
        next_step(f"PyTorch networks ({', '.join(torch_nets)}), running on {where}; this takes a while",
                  "PyTorch and " + ", ".join(n.capitalize() for n in torch_nets))
        torch_env(versions.env_dir(target, versions.NETWORKS_ENV), [pkg for n in torch_nets for pkg in PACKAGES[n]], torch_nets)

    if "cellpose4" in wanted:
        next_step("Cellpose 4 (its own environment); this takes a while", "Cellpose 4")
        torch_env(target / "cellpose4-env", CELLPOSE4, ["cellpose4"])

    if "stardist" in wanted:
        gpu_tf = not WINDOWS and not MAC and nvidia() and args.device != "cpu"
        next_step("StarDist (TensorFlow" + (", NVIDIA graphics card)" if gpu_tf else ", CPU processor)"), "StarDist (TensorFlow)")
        senv = target / "stardist-env"
        venv(args.uv, senv, "3.11", env)
        tf = "tensorflow[and-cuda]==2.15.1" if gpu_tf else "tensorflow==2.15.1"
        run(args.uv, "pip", "install", "--python", str(python_of(senv)), tf, *STARDIST, env=env)
        versions.record_setup(args.uv, senv, {**os.environ, **env})

    if own:
        next_step("Your own environments", "Your own environments")
        home = Path(args.home)
        home.mkdir(parents=True, exist_ok=True)
        pj = home / "program.json"
        try:
            program = json.loads(pj.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            program = {}
        program.setdefault("python", "")
        program.setdefault("pythons", {})
        for name, path in own.items():
            if path:
                say(f"  {name}: {path} -> {check_python(path, name)}")
                program["pythons"][name] = path
            elif program["pythons"].pop(name, None):
                say(f"  {name}: the installed one instead of your own environment")
        pj.write_text(json.dumps(program, indent=1), encoding="utf-8")

    tidy_cache(target)
    if args.networks_only:
        say("\nReady.")
        PROGRESS.done()
        return
    next_step("Shortcuts", "Shortcuts")
    shortcuts(target, args.desktop, menu=args.shortcut)  # on Windows always "Foci Analyzer.exe" with the logo
    exe = target / "Foci Analyzer.exe" if WINDOWS else python_of(target / ".venv").parent / "foci-analyzer"
    if args.update:
        version = program_version(source)
        set_windows_version(target, version)
        say(f"\nUpdated to Foci Analyzer {version}.")
        PROGRESS.done()
        finish_update(target, ok=True)
        return
    say(f"\nReady. Start Foci Analyzer {'from the start menu' if args.shortcut and WINDOWS else 'from Applications' if args.shortcut and MAC else 'from the applications menu' if args.shortcut else 'with'}"
        f"{'' if args.shortcut else ' ' + str(exe)}.")
    PROGRESS.done()


if __name__ == "__main__":
    try:
        main()
    except SystemExit as e:
        if e.code not in (0, None):
            say(str(e.code))
            PROGRESS.status = "The installation did not finish: " + str(e.code).strip().splitlines()[0]
            PROGRESS.write()
            if UPDATE.get("target"):
                finish_update(UPDATE["target"], ok=False)
        raise
