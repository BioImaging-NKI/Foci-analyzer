"""Command line: starts the window in the browser.

The port is taken and the browser opened before the program's packages are loaded (numpy, scipy, ... take
seconds on a slow computer): until then the browser shows a starting page with the logo, which reloads
itself into the window as soon as the program answers.
"""

from __future__ import annotations

import argparse
import importlib
import json
import os
import sys
import threading
import time
import traceback
import urllib.request
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from importlib import resources
from pathlib import Path

from . import __version__


# ---- the window: a browser window of its own (Edge or Chrome as an "app": no tabs, no address bar), or a tab
def _app_browser() -> str | None:
    """Edge or Chrome, for an app window: the default browser when it is one of them, else whichever is there."""
    import shutil
    found: dict[str, str] = {}
    if sys.platform == "win32":
        for env in ("PROGRAMFILES(X86)", "PROGRAMFILES", "LOCALAPPDATA"):
            base = os.environ.get(env)
            if not base:
                continue
            for name, rel in (("edge", "Microsoft/Edge/Application/msedge.exe"),
                              ("chrome", "Google/Chrome/Application/chrome.exe")):
                if name not in found and (Path(base) / rel).is_file():
                    found[name] = str(Path(base) / rel)
        default = ""
        try:
            import winreg
            with winreg.OpenKey(winreg.HKEY_CURRENT_USER, r"Software\Microsoft\Windows\Shell\Associations"
                                r"\UrlAssociations\http\UserChoice") as k:
                default = str(winreg.QueryValueEx(k, "ProgId")[0]).lower()
        except OSError:
            pass
        order = ["chrome", "edge"] if "chrome" in default else ["edge", "chrome"]
    elif sys.platform == "darwin":
        for name, p in (("chrome", "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"),
                        ("edge", "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge"),
                        ("chromium", "/Applications/Chromium.app/Contents/MacOS/Chromium")):
            if Path(p).is_file():
                found[name] = p
        order = ["chrome", "edge", "chromium"]
    else:
        for name, exe in (("chrome", "google-chrome"), ("chrome", "google-chrome-stable"), ("chromium", "chromium"),
                          ("chromium", "chromium-browser"), ("edge", "microsoft-edge")):
            if name not in found and (p := shutil.which(exe)):
                found[name] = p
        order = ["chrome", "chromium", "edge"]
    return next((found[n] for n in order if n in found), None)


# s: the program stops this long after the last window was closed (a window asks every 30 s); for tests shorter
UNUSED_STOP = float(os.environ.get("FOCI_ANALYZER_UNUSED_STOP") or 300)


def own_window_wanted() -> bool:
    """The choice on the Settings page (Program): a window of its own (the default) or a tab."""
    try:
        home = Path(os.environ.get("FOCI_ANALYZER_HOME") or Path.home() / ".foci_analyzer")
        return bool(json.loads((home / "program.json").read_text(encoding="utf-8")).get("window", True))
    except (OSError, ValueError, AttributeError):
        return True


def open_window(url: str) -> None:
    """Show the window: in a browser window of its own when wanted and possible, else in a tab."""
    exe = _app_browser() if own_window_wanted() else None
    if exe:
        import subprocess
        try:
            flags = (getattr(subprocess, "DETACHED_PROCESS", 0) | getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0)
                     if sys.platform == "win32" else 0)
            # ?window: the page sizes the window itself (as high as the screen, the viewer square); a size
            # given here is ignored when the browser remembers one for this window
            subprocess.Popen([exe, f"--app={url}?window"], stdin=subprocess.DEVNULL,
                             stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, close_fds=True,
                             creationflags=flags, start_new_session=sys.platform != "win32")
            return
        except OSError:
            pass
    webbrowser.open(url)

STARTING = """<!doctype html><html><head><meta charset="utf-8"><title>Foci Analyzer (starting)</title>
<link rel="icon" href="/static/favicon.png"><style>
body{margin:0;height:100vh;display:flex;align-items:center;justify-content:center;font:16px system-ui,sans-serif;
background:#f4f5f7;color:#333}@media(prefers-color-scheme:dark){body{background:#1d1f23;color:#ddd}}
div.box{text-align:center}.logo{position:relative;width:168px;height:168px;margin:0 auto}
.logo img{position:absolute;left:27px;top:19px;width:128px;height:128px;animation:p 1.6s ease-in-out infinite}
.logo svg{position:absolute;left:0;top:0;transform:rotate(-90deg)}
.logo circle{fill:none;stroke-width:8}.logo .track{stroke:rgba(127,127,127,.18)}
.logo .ring{stroke:#fff;stroke-linecap:round;transition:stroke-dashoffset .35s linear}
.logo .grad{width:168px;height:168px;background:conic-gradient(from 87deg,#2f9463,#2f80c8 55%,#d81b7a 99%)}
@media(prefers-color-scheme:dark){.logo .grad{background:conic-gradient(from 87deg,#4fb783,#6cb2ee 55%,#ff5ca8 99%)}}
@keyframes p{50%{opacity:.45}}p{margin:14px 0 0}small{opacity:.7}</style></head>
<body data-starting><div class="box"><div class="logo"><svg width="168" height="168"><circle class="track" cx="84" cy="84" r="79"/>
<mask id="m"><circle class="ring" id="ring" cx="84" cy="84" r="79" stroke-dasharray="496.4" stroke-dashoffset="496.4"/></mask>
<foreignObject width="168" height="168" mask="url(#m)"><div xmlns="http://www.w3.org/1999/xhtml" class="grad"></div></foreignObject></svg>
<img src="/static/logo.png" alt=""></div><p>Starting Foci Analyzer&hellip;</p>
<small id="step">The window opens here in a moment.</small></div><script>
// reloads once the answer is no longer this page (the window, or the error); the page must not contain the
// text it looks for, else it reloads itself all the time
(function poll(){fetch("/",{cache:"no-store"}).then(r=>r.text()).then(t=>{
if(t.indexOf("data-starting")<0)location.reload();else setTimeout(poll,400);})
.catch(()=>setTimeout(poll,1000));})();
// the ring around the logo: how far the start is (the steps, timed as at the last start)
(function step(){fetch("/starting.json",{cache:"no-store"}).then(r=>r.json()).then(s=>{
document.getElementById("ring").style.strokeDashoffset=String(496.4*(1-s.fraction));
if(s.text)document.getElementById("step").textContent=s.text+"…";setTimeout(step,150);})
.catch(()=>setTimeout(step,500));})();</script></body></html>"""


class Startup:
    """The steps of a start, timed: the starting page shows how far it is, by the times of the last start."""

    def __init__(self, folder: Path):
        self.file = folder / "startup.json"
        try:
            self.last = [float(x) for x in json.loads(self.file.read_text(encoding="utf-8"))["seconds"]]
        except (OSError, ValueError, KeyError, TypeError):
            self.last = []
        self.seconds: list[float] = []
        self.text, self.t = "", time.perf_counter()

    def next(self, text: str) -> None:
        now = time.perf_counter()
        if self.text:
            self.seconds.append(now - self.t)
        self.text, self.t = text, now

    def fraction(self) -> float:
        n = len(STEPS) + 2  # the packages, then the program itself, then the settings
        plan = self.last if len(self.last) == n else [1.0] * n  # the first start: every step alike
        i = len(self.seconds)
        done = sum(plan[:i]) + (min(time.perf_counter() - self.t, 0.95 * plan[i]) if i < n else 0.0)
        return max(0.02, min(0.98, done / sum(plan)))

    def finish(self) -> None:
        self.next("")
        try:
            self.file.parent.mkdir(parents=True, exist_ok=True)
            self.file.write_text(json.dumps({"seconds": [round(x, 3) for x in self.seconds]}), encoding="utf-8")
        except OSError:
            pass


# the packages, loaded one by one so that the starting page can say what it is doing (the slow part of a start)
STEPS = [("numpy", "Loading the numerical libraries"), ("scipy.ndimage", "Loading the image filters"),
         ("skimage.segmentation", "Loading the image analysis"), ("pandas", "Loading the tables"),
         ("scipy.stats", "Loading the statistics"), ("tifffile", "Loading the image readers")]


class LocalServer(ThreadingHTTPServer):
    # Windows lets a second program take a port that is in use when SO_REUSEADDR is set: two Foci Analyzers
    # (say an installed one and a development one) then both answer on 8770, at random.
    allow_reuse_address = sys.platform != "win32"
    daemon_threads = True


class StartingHandler(BaseHTTPRequestHandler):
    """Answers while the program loads: the starting page, and the logo it shows."""

    error = ""  # set when the program could not start: shown instead of the starting page
    startup: Startup | None = None  # how far the start is (for the ring on the starting page)
    seen = False  # a browser asked for something (after an update: the tab that started it is still open)

    def log_message(self, *args):
        pass

    def do_GET(self):
        StartingHandler.seen = True
        name = self.path.split("?")[0].rsplit("/", 1)[-1]
        if self.path.split("?")[0] == "/starting.json":
            st = StartingHandler.startup
            body = json.dumps({"fraction": round(st.fraction(), 3) if st else 0.02,
                               "text": st.text if st else ""}).encode()
            kind = "application/json"
        elif self.path.startswith("/static/") and name in ("logo.png", "favicon.png"):
            body, kind = (resources.files("foci_analyzer") / "static" / name).read_bytes(), "image/png"
        elif self.path.startswith("/api/"):
            self.send_response(503)
            self.end_headers()
            return
        elif self.error:
            text = self.error.replace("&", "&amp;").replace("<", "&lt;")
            body = (f"<!doctype html><title>Foci Analyzer (error)</title><h3>Foci Analyzer could not start</h3>"
                    f"<pre>{text}</pre>").encode()
            kind = "text/html; charset=utf-8"
        else:
            body, kind = STARTING.encode(), "text/html; charset=utf-8"
        self.send_response(200)
        self.send_header("Content-Type", kind)
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)


def _already_running(url: str) -> bool:
    try:
        with urllib.request.urlopen(url, timeout=2) as r:
            return b"<title>Foci Analyzer" in r.read(600)
    except OSError:
        return False


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="foci-analyzer", description="Foci Analyzer: opens the window in the browser.")
    p.add_argument("--port", type=int, default=8770)
    p.add_argument("--no-browser", action="store_true", help="start the server without opening a browser tab")
    p.add_argument("--home", help="folder for the last settings and experiment (default: ~/.foci_analyzer); "
                   "a separate one gives a test window that leaves your own state alone")
    p.add_argument("--after-update", action="store_true",
                   help="started by an update: open the browser only if no tab is waiting for the window")
    p.add_argument("--version", action="version", version=__version__)
    args = p.parse_args(argv)
    if args.home:
        os.environ["FOCI_ANALYZER_HOME"] = args.home

    url = f"http://127.0.0.1:{args.port}/"
    try:
        httpd = LocalServer(("127.0.0.1", args.port), StartingHandler)
    except OSError as e:
        if _already_running(url):  # started twice: show the window that is there
            if not args.no_browser:
                open_window(url)
            return 0
        print(f"Port {args.port} cannot be used ({e}). Try another one with --port.")
        return 1
    serving = threading.Thread(target=httpd.serve_forever, daemon=True)
    serving.start()
    if not args.no_browser and not args.after_update:
        open_window(url)

    startup = StartingHandler.startup = Startup(Path(os.environ.get("FOCI_ANALYZER_HOME") or Path.home() / ".foci_analyzer"))
    try:
        for module, text in STEPS:
            startup.next(text)
            importlib.import_module(module)
        startup.next("Loading the analysis and the window")
        from . import models
        from .server import App, make_handler

        startup.next("Reading your settings and experiment")
        app = App()
        app.warm = True
        app.port = httpd.server_address[1]
        app.stop_server = httpd.shutdown
        app.warm_up()
        app.check_updates_soon()
    except Exception:  # noqa: BLE001 - shown in the browser: there may be no console
        StartingHandler.error = traceback.format_exc()
        print(StartingHandler.error)
        serving.join(60)  # long enough for the browser to show it
        httpd.shutdown()
        return 1
    startup.finish()
    httpd.RequestHandlerClass = make_handler(app)  # read per request: from now on the window answers
    print(f"Foci Analyzer {__version__} at {url}  (Ctrl+C to stop)")
    if args.after_update and not args.no_browser:
        time.sleep(3)  # the tab that started the update asks every second
        if not StartingHandler.seen:
            open_window(url)
    try:
        while serving.is_alive():  # /api/quit stops serve_forever
            serving.join(0.5)
            if app.unused_for() > UNUSED_STOP:  # every window closed: stop, so nothing keeps running unseen
                print(f"No window for {UNUSED_STOP:.0f} s: Foci Analyzer stops.")
                models.stop_all()
                httpd.shutdown()
    except KeyboardInterrupt:
        httpd.shutdown()
    finally:
        httpd.server_close()
        models.stop_all()
    return 0
