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


# s: the program stops this long after its last window said goodbye on closing (a reload comes back in time)
CLOSED_STOP = float(os.environ.get("FOCI_ANALYZER_CLOSED_STOP") or 60)
# s: and this long after the last word of any window when none said goodbye (the browser crashed). Not shorter:
# a browser freezes a window that was long in the background (sleeping tabs), and then it asks nothing either
UNUSED_STOP = float(os.environ.get("FOCI_ANALYZER_UNUSED_STOP") or 12 * 3600)


def own_window_wanted() -> bool:
    """The choice on the Preferences page (Program): a window of its own (the default) or a tab."""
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
            # ?window: the page sizes the window itself (the starting window small, then as high as the screen
            # with the viewer square); the size here is for the very first time, the browser remembers one later
            subprocess.Popen([exe, f"--app={url}?window", "--window-size=760,500"], stdin=subprocess.DEVNULL,
                             stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, close_fds=True,
                             creationflags=flags, start_new_session=sys.platform != "win32")
            return
        except OSError:
            pass
    webbrowser.open(url)

# The starting window: small, in the middle of the screen (the window is made full size once the program is
# there): a picture of the analysis from left to right (raw, filtered, nuclei, foci; tools/splash), the logo, the
# name and the step in the middle, a progress bar along the bottom. The label positions belong to the strips of that
# picture.
STARTING = """<!doctype html><html><head><meta charset="utf-8"><title>Foci Analyzer (starting)</title>
<link rel="icon" href="/static/favicon.png"><style>
html,body{margin:0;height:100%;overflow:hidden;background:#06080c;color:#eef1f6;font:15px system-ui,sans-serif}
.pic{position:absolute;left:50%;top:50%;width:max(100vw,165.2vh);aspect-ratio:1520/920;transform:translate(-50%,-50%);
background:url(/static/splash.jpg) center/cover;animation:in .8s ease-out}
.pic span{position:absolute;top:6%;transform:translate(-50%,-50%);font-size:10px;font-weight:500;letter-spacing:.1em;
text-transform:uppercase;padding:2px 7px;border-radius:99px;background:rgba(6,8,12,.4);color:rgba(232,236,243,.62);white-space:nowrap}
/* the logo large in the middle, on a dark arch (round above the logo, a rounded rectangle below) that fades out */
.box{position:absolute;inset:0;display:flex;flex-direction:column;align-items:center;justify-content:center;
padding-bottom:10px;text-align:center}
.box::before{content:"";position:absolute;left:50%;top:50%;width:260px;height:300px;transform:translate(-50%,-168px);
border-radius:130px 130px 40px 40px;background:rgba(6,8,12,.9);filter:blur(26px)}
.box>img,.box>div:not(.track){position:relative}.box img{width:136px;height:136px}
h1{margin:14px 0 0;font-size:26px;font-weight:600;letter-spacing:.01em}
h1 small{font-size:12.5px;font-weight:400;opacity:.65;margin-left:4px}p{margin:3px 0 0;font-size:13px;opacity:.8;min-height:1.3em}
/* how far the start is: along the bottom, the colors of the logo over the whole width */
.track{position:absolute;left:0;right:0;bottom:0;height:5px;background:rgba(255,255,255,.1)}
.fill{height:100%;width:2%;background:linear-gradient(90deg,#4fb783,#6cb2ee 55%,#ff5ca8) 0 0/100vw 100%;
transition:width .35s linear}
@keyframes in{from{opacity:0}}</style></head>
<body data-starting><div class="pic"><span style="left:7.1%">Raw</span><span style="left:27.3%">Filtered</span>
<span style="left:53.6%">Nuclei</span><span style="left:83.4%">Foci</span></div>
<div class="box"><img src="/static/logo.png" alt=""><div><h1>Foci Analyzer<small>{version}</small></h1>
<p id="step">Starting&hellip;</p></div><div class="track"><div class="fill" id="fill"></div></div></div><script>
// opened as a window of its own (?window): small, in the middle of the screen; the window sizes itself later
(function(){if(!/[?&]window/.test(location.search))return;try{
var w=760+Math.max(0,outerWidth-innerWidth),h=460+Math.max(0,outerHeight-innerHeight);resizeTo(w,h);
moveTo((screen.availLeft||0)+Math.round((screen.availWidth-w)/2),(screen.availTop||0)+Math.round((screen.availHeight-h)/2));
}catch(e){}})();
// reloads once the answer is no longer this page (the window, or the error); the page must not contain the
// text it looks for, else it reloads itself all the time
(function poll(){fetch("/",{cache:"no-store"}).then(r=>r.text()).then(t=>{
if(t.indexOf("data-starting")<0){document.getElementById("fill").style.width="100%";setTimeout(()=>location.reload(),350);}
else setTimeout(poll,400);})
.catch(()=>setTimeout(poll,1000));})();
// the progress bar: how far the start is (the steps, timed as at the last start)
(function step(){fetch("/starting.json",{cache:"no-store"}).then(r=>r.json()).then(s=>{
document.getElementById("fill").style.width=(100*s.fraction).toFixed(1)+"%";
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
        elif self.path.startswith("/static/") and name in ("logo.png", "favicon.png", "splash.jpg"):
            body = (resources.files("foci_analyzer") / "static" / name).read_bytes()
            kind = "image/jpeg" if name.endswith(".jpg") else "image/png"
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
            body = STARTING.replace("{version}", __version__).encode()
            kind = "text/html; charset=utf-8"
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
    from . import report
    report.start_log(Path(os.environ.get("FOCI_ANALYZER_HOME") or Path.home() / ".foci_analyzer"))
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
            unused = app.unused_for()  # every window closed: stop, so nothing keeps running unseen
            if unused > (CLOSED_STOP if app.closed else UNUSED_STOP):
                print(f"No window for {unused:.0f} s: Foci Analyzer stops.")
                models.stop_all()
                httpd.shutdown()
    except KeyboardInterrupt:
        httpd.shutdown()
    finally:
        httpd.server_close()
        models.stop_all()
    return 0
