"""Updates: is there a newer version on GitHub, and installing it.

The check asks the GitHub API for the releases of the repository (nothing else is sent) at most every
`CHECK_EVERY` seconds, in the background, and on the Preferences page. The repository also holds the releases of the Fiji macro, so
only releases with the Windows setup attached (`FociAnalyzer-Setup-*.exe`) count.

The update downloads the release's source archive into the installation folder and runs its
`installer/install.py --update` detached, with the networks that are installed now. That script waits until
this program has stopped, shows its progress on the window's port (the browser tab follows it), installs,
and starts the new version. The user's settings, experiment and results are not touched.

Only an installation made by the setup or install.sh can update itself (it has `bin/uv` and the program
folder); a developer's checkout is updated with git.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

from . import __version__

REPOSITORY = "BioImaging-NKI/Foci-analyzer"
ASSET = re.compile(r"FociAnalyzer-Setup-.+\.exe$")
DAY = 24 * 3600
CHECK_EVERY = 6 * 3600  # the background check: at start, and while the program runs


def releases_url() -> str:
    # FOCI_ANALYZER_UPDATE_URL: for tests, a file:// or http:// URL with the same JSON as the GitHub API
    return os.environ.get("FOCI_ANALYZER_UPDATE_URL") or f"https://api.github.com/repos/{REPOSITORY}/releases?per_page=30"


def version_key(text: str) -> tuple:
    """'v1.2.3' -> (1, 2, 3, 4, 0); before a release come, in this order, its development versions, alphas, betas
    and release candidates: '1.2.3.dev4' -> (1, 2, 3, 0, 4), '1.2.3b2' -> (1, 2, 3, 2, 2), '1.2.3rc1' -> (1, 2, 3, 3, 1)."""
    m = re.match(r"v?(\d+)\.(\d+)(?:\.(\d+))?(?:\.?(dev|a|b|rc)(\d*))?", str(text).strip())
    if not m:
        return (0,)
    stage = {"dev": 0, "a": 1, "b": 2, "rc": 3, None: 4}[m[4]]
    return (int(m[1]), int(m[2]), int(m[3] or 0), stage, int(m[5] or 0))


SOURCE = re.compile(r"FociAnalyzer-.+-source\.zip$")


def source_url(tag: str) -> str:
    """The source archive of a release, from github.com itself: the API's zipball counts against its rate limit.
    Releases before 2.0.0b15 have only this one."""
    return f"https://github.com/{REPOSITORY}/archive/refs/tags/{tag}.zip"


def source_asset_url(tag: str) -> str:
    """The same sources, attached to the release by the build (FociAnalyzer-<version>-source.zip): GitHub counts
    the downloads of attached files, so the updates show in the numbers of a release, next to the setups."""
    return f"https://github.com/{REPOSITORY}/releases/download/{tag}/FociAnalyzer-{tag.lstrip('v')}-source.zip"


def latest(timeout: float = 15) -> dict | None:
    """The newest Foci Analyzer release (not a draft, not a pre-release, with the setup attached), or None.

    The GitHub API allows 60 requests an hour per address without logging in, shared by everyone behind the
    same address (an institute's network); when that is used up (403/429), the releases feed of github.com
    itself is read instead."""
    try:
        return _latest_api(timeout)
    except urllib.error.HTTPError as e:
        if e.code not in (403, 429) or os.environ.get("FOCI_ANALYZER_UPDATE_URL"):
            raise
    return _latest_feed(timeout)


def _latest_api(timeout: float) -> dict | None:
    req = urllib.request.Request(releases_url(), headers={"Accept": "application/vnd.github+json",
                                                          "User-Agent": "Foci-Analyzer-update-check"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        found = json.loads(r.read().decode("utf-8"))
    best = None
    for rel in found if isinstance(found, list) else []:
        if rel.get("draft") or rel.get("prerelease"):
            continue
        setup = next((a.get("browser_download_url") for a in rel.get("assets", []) if ASSET.search(a.get("name", ""))), None)
        if not setup:
            continue  # a release of the Fiji macro
        tag = str(rel.get("tag_name", ""))
        attached = next((a.get("browser_download_url") for a in rel.get("assets", []) if SOURCE.search(a.get("name", ""))), None)
        info = {"version": tag.lstrip("v"), "notes": rel.get("body") or "",
                "page": rel.get("html_url", ""), "setup": setup, "source": attached or (source_url(tag) if tag else ""),
                "date": (rel.get("published_at") or "")[:10]}
        if best is None or version_key(info["version"]) > version_key(best["version"]):
            best = info
    return best


def feed_url() -> str:
    return os.environ.get("FOCI_ANALYZER_FEED_URL") or f"https://github.com/{REPOSITORY}/releases.atom"


def _exists(url: str, timeout: float) -> bool:
    if not url.startswith("http"):
        return Path(urllib.request.url2pathname(url.removeprefix("file:"))).is_file()
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "Foci-Analyzer-update-check"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return r.status < 400
    except urllib.error.HTTPError:
        return False


def _notes_text(html_text: str) -> str:
    """The release notes in the feed (HTML) as the Markdown of the release: one '- ' line per item."""
    import html
    t = re.sub(r"<li>", "\0", html_text)
    t = re.sub(r"<(strong|b)>(.*?)</\1>", r"**\2**", t, flags=re.DOTALL)
    t = re.sub(r"<(em|i)>(.*?)</\1>", r"*\2*", t, flags=re.DOTALL)
    t = re.sub(r"<code>(.*?)</code>", r"`\1`", t, flags=re.DOTALL)
    t = re.sub(r"<[^>]+>", "", t)
    head, *items = (" ".join(part.split()) for part in html.unescape(t).split("\0"))
    return "\n".join([head] * bool(head) + [f"- {item}" for item in items if item])


def _latest_feed(timeout: float) -> dict | None:
    """As `latest`, from github.com/…/releases.atom (no rate limit; drafts are not in it). The feed does not say
    which files a release has: the newest release whose setup is there counts."""
    import xml.etree.ElementTree as ET
    req = urllib.request.Request(feed_url(), headers={"User-Agent": "Foci-Analyzer-update-check"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        root = ET.fromstring(r.read())
    ns = {"a": "http://www.w3.org/2005/Atom"}
    found = []
    for entry in root.findall("a:entry", ns):
        link = entry.find("a:link", ns)
        m = re.search(r"/releases/tag/([^/?#]+)$", link.get("href", "") if link is not None else "")
        if not m or version_key(m[1]) == (0,):
            continue
        tag = urllib.request.unquote(m[1])
        found.append({"version": tag.lstrip("v"), "notes": _notes_text(entry.findtext("a:content", "", ns)),
                      "page": link.get("href", ""), "source": source_asset_url(tag),  # else the archive: see start
                      "setup": f"https://github.com/{REPOSITORY}/releases/download/{tag}/FociAnalyzer-Setup-{tag.lstrip('v')}.exe",
                      "date": (entry.findtext("a:updated", "", ns) or "")[:10]})
    for info in sorted(found, key=lambda i: version_key(i["version"]), reverse=True)[:5]:
        if _exists(info["setup"], timeout):
            return info  # else a release of the Fiji macro, or one still being built
    return None


def is_newer(version: str) -> bool:
    return version_key(version) > version_key(__version__)


# ---- installing

def layout() -> dict | None:
    """The installation this program runs from, when it can update itself: its folder, uv and the
    program's launcher. None for a developer's checkout."""
    target = Path(sys.prefix).resolve().parent
    win = sys.platform == "win32"
    uv = target / "bin" / ("uv.exe" if win else "uv")
    if not uv.is_file() or not (target / "python").is_dir():
        return None
    return {"target": target, "uv": uv, "windows": win}


def networks_installed(target: Path, installed: dict, python_for) -> list[str]:
    """The networks installed in this folder (not those of the user's own environments): installed again."""
    names = []
    for op in ("stardist", "cellpose", "cellpose4", "instanseg", "spotiflow", "trackastra"):
        py = python_for(op)
        if installed.get(op) and py and Path(py).resolve().is_relative_to(target):
            names.append(op)
    if "cellpose" in names and not installed.get("cellpose3"):
        names.remove("cellpose")  # that Cellpose is a Cellpose 4 (cellpose4-env): installed as cellpose4
    return names


def download(url: str, dest: Path, progress) -> None:
    req = urllib.request.Request(url, headers={"User-Agent": "Foci-Analyzer-update"})
    with urllib.request.urlopen(req, timeout=60) as r, dest.open("wb") as f:
        total = int(r.headers.get("Content-Length") or 0)
        done = 0
        while chunk := r.read(1 << 16):
            f.write(chunk)
            done += len(chunk)
            progress(done, total)


def start(info: dict, port: int, networks: list[str], progress) -> None:
    """Download and unpack the new version, then hand over to its install.py (detached). The caller stops
    this program right after."""
    where = layout()
    if where is None:
        raise RuntimeError("this Foci Analyzer was not installed with the setup or install.sh; update it with git")
    work = where["target"] / "update"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    archive = work / "source.zip"
    # the sources attached to the release; a release without them (before 2.0.0b15, as the feed cannot tell):
    # GitHub's own archive of its tag
    urls = [info["source"]]
    if info.get("version") and source_url(f"v{info['version']}") not in urls:
        urls.append(source_url(f"v{info['version']}"))
    for k, url in enumerate(urls):
        try:
            download(url, archive, progress)
            break
        except urllib.error.HTTPError as e:
            if e.code != 404 or k == len(urls) - 1:
                raise
    with zipfile.ZipFile(archive) as z:
        z.extractall(work / "source")
    script = next((work / "source").glob("*/installer/install.py"), None) or work / "source" / "installer" / "install.py"
    if not script.is_file():
        raise RuntimeError("the downloaded version has no installer/install.py")
    target = where["target"]
    cmd = [str(where["uv"]), "run", "--no-project", "--python", "3.12", str(script), "--target", str(target),
           "--uv", str(where["uv"]), "--networks", ",".join(networks) or "none", "--update",
           "--wait", str(os.getpid()), "--serve", str(port)]
    if not where["windows"]:
        cmd.append("--shortcut")
    env = {**os.environ, "UV_PYTHON_INSTALL_DIR": str(target / "python"), "UV_CACHE_DIR": str(target / "cache"),
           "UV_NO_PROGRESS": "1", "PYTHONIOENCODING": "utf-8"}
    env.pop("VIRTUAL_ENV", None)
    out = (work / "update-output.log").open("wb")
    if where["windows"]:
        # not DETACHED_PROCESS: without a console, the Python that uv starts opens a console window of its own
        flags = subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW
        subprocess.Popen(cmd, cwd=str(work), env=env, stdout=out, stderr=subprocess.STDOUT,
                         stdin=subprocess.DEVNULL, creationflags=flags, close_fds=True)
    else:
        subprocess.Popen(cmd, cwd=str(work), env=env, stdout=out, stderr=subprocess.STDOUT,
                         stdin=subprocess.DEVNULL, start_new_session=True, close_fds=True)


# ---- what the user chose (in the Foci Analyzer folder, next to program.json)

class Preferences:
    def __init__(self, path: Path):
        self.path = path
        self.data = {"check": True, "last_check": 0, "snooze_until": 0, "skip": "", "latest": None}
        try:
            self.data.update(json.loads(path.read_text(encoding="utf-8")))
        except (OSError, ValueError):
            pass
        self.lock = threading.Lock()

    def save(self) -> None:
        try:
            self.path.parent.mkdir(parents=True, exist_ok=True)
            self.path.write_text(json.dumps(self.data, indent=1), encoding="utf-8")
        except OSError:
            pass

    def due(self) -> bool:
        return bool(self.data["check"]) and time.time() - float(self.data.get("last_check") or 0) > CHECK_EVERY

    def show(self) -> bool:
        """Whether the window should offer the newer version now (not skipped, not snoozed)."""
        new = self.data.get("latest")
        return bool(new and is_newer(new["version"]) and new["version"] != self.data.get("skip")
                    and time.time() >= float(self.data.get("snooze_until") or 0))
