"""Command line: starts the program and its window (window.py).

The port is taken and the window opened before the program's packages are loaded (numpy, scipy, ... take
seconds on a slow computer): until then a small starting window shows the logo and how far it is, and makes
way for the window as soon as the program answers.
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
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from importlib import resources
from pathlib import Path

from . import __version__, window

# The program stops when its window (the process it started) has ended. A page shown by another process (the window
# was opened again after it crashed, or the page is open in a browser, as the tools in tools/ do) has no process to
# watch: then this long (s) after its goodbye on closing (a reload comes back in time), or after its last word
CLOSED_STOP = float(os.environ.get("FOCI_ANALYZER_CLOSED_STOP") or 60)
UNUSED_STOP = float(os.environ.get("FOCI_ANALYZER_UNUSED_STOP") or 12 * 3600)


# The starting window: small, without a frame, in the middle of the screen (main.js: openSplash; it makes way for the
# window once the program is there): a picture of the analysis from left to right (raw, filtered, nuclei, foci; tools/splash), the logo, the
# name and the step in the middle, a progress bar along the bottom. The label positions belong to the strips of that
# picture.
STARTING = """<!doctype html><html><head><meta charset="utf-8"><title>Foci Analyzer (starting)</title>
<link rel="icon" href="/static/favicon.png"><style>
html,body{margin:0;height:100%;overflow:hidden;user-select:none;-webkit-app-region:drag;background:#06080c;color:#eef1f6;font:15px system-ui,sans-serif}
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
// once the answer is no longer this page (the window, or the error): the window opens (in a browser: this page
// loads again); the page must not contain the text it looks for, else it does so all the time
(function poll(){fetch("/",{cache:"no-store"}).then(r=>r.text()).then(t=>{
if(t.indexOf("data-starting")<0){document.getElementById("fill").style.width="100%";setTimeout(()=>window.fociShell?fociShell.ready():location.reload(),350);}
else setTimeout(poll,400);})
.catch(()=>setTimeout(poll,1000));})();
// the progress bar: how far the start is (the steps, timed as at the last start)
(function step(){fetch("/starting.json",{cache:"no-store"}).then(r=>r.json()).then(s=>{
document.getElementById("fill").style.width=(100*s.fraction).toFixed(1)+"%";
if(s.text)document.getElementById("step").textContent=s.text+"…";setTimeout(step,150);})
.catch(()=>setTimeout(step,500));})();{choices}</script></body></html>"""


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

    def handle_error(self, request, client_address):
        if not isinstance(sys.exc_info()[1], ConnectionError):  # the window was gone before its answer: nothing wrong
            super().handle_error(request, client_address)


class StartingHandler(BaseHTTPRequestHandler):
    """Answers while the program loads: the starting page, and the logo it shows."""

    error = ""  # set when the program could not start: shown instead of the starting page
    startup: Startup | None = None  # how far the start is (for the ring on the starting page)

    def log_message(self, *args):
        pass

    def do_POST(self):  # the choices of a browser window of an earlier version (window.py)
        n = int(self.headers.get("Content-Length") or 0)
        ok = (self.path == "/window-choices" and 0 < n <= window.CHOICES_MAX
              and window.keep_choices(_home(), self.rfile.read(n), self.headers.get("Origin") or "", self.server.server_address[1]))
        self.send_response(200 if ok else 503)
        self.send_header("Content-Length", "0")
        self.end_headers()

    def do_GET(self):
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
            body = STARTING.replace("{version}", __version__).replace("{choices}", window.TAKE_CHOICES).encode()
            kind = "text/html; charset=utf-8"
        self.send_response(200)
        self.send_header("Content-Type", kind)
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)


def _home() -> Path:
    return Path(os.environ.get("FOCI_ANALYZER_HOME") or Path.home() / ".foci_analyzer")


def _already_running(url: str) -> bool:
    try:
        with urllib.request.urlopen(url, timeout=2) as r:
            return b"<title>Foci Analyzer" in r.read(600)
    except OSError:
        return False


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(prog="foci-analyzer", description="Foci Analyzer: starts the program and its window.")
    p.add_argument("--port", type=int, default=8770)
    p.add_argument("--no-window", "--no-browser", action="store_true",
                   help="start without a window (for tests and tools; /?browser shows the page in a browser)")
    p.add_argument("--home", help="folder for the last settings and experiment (default: ~/.foci_analyzer); "
                   "a separate one gives a test window that leaves your own state alone")
    p.add_argument("--after-update", action="store_true",
                   help="started by an update or the setup (no difference any more)")
    p.add_argument("--version", action="version", version=__version__)
    args = p.parse_args(argv)
    if args.home:
        os.environ["FOCI_ANALYZER_HOME"] = args.home
    home = _home()

    url = f"http://127.0.0.1:{args.port}/"
    try:
        httpd = LocalServer(("127.0.0.1", args.port), StartingHandler)
    except OSError as e:
        if _already_running(url):  # started twice: show the window that is there
            if not args.no_window:
                window.open_window(url, home, args.port)
            return 0
        text = f"Port {args.port} cannot be used ({e}). Try another one with --port."
        print(text) if args.no_window else window.message(text)
        return 1
    from . import report
    report.start_log(home)
    serving = threading.Thread(target=httpd.serve_forever, daemon=True)
    serving.start()
    # the port was free: a window that is still open is of a program that has stopped (an update, the setup), and makes way
    shown = None if args.no_window else window.open_window(url, home, args.port, replace=True)
    if shown is None and not args.no_window:  # no window (the user has been told): nothing to run for
        httpd.shutdown()
        return 1

    startup = StartingHandler.startup = Startup(home)
    try:
        for module, text in STEPS:
            startup.next(text)
            importlib.import_module(module)
        startup.next("Loading the analysis and the window")
        from . import models
        if moved := models.migrate_env():  # before any network runs: models-env -> networks-env
            print(moved)
        from .server import App, make_handler

        startup.next("Reading your settings and experiment")
        app = App()
        app.warm = True
        app.port = httpd.server_address[1]
        app.stop_server = httpd.shutdown
        app.warm_up()
        app.check_updates_soon()
    except Exception:  # noqa: BLE001 - shown in the window: there may be no console
        StartingHandler.error = traceback.format_exc()
        print(StartingHandler.error)
        end = time.monotonic() + (1800 if shown else 60)  # until it has been read and the window closed
        while time.monotonic() < end and (shown is None or shown.poll() is None):
            time.sleep(0.3)
        httpd.shutdown()
        return 1
    startup.finish()
    httpd.RequestHandlerClass = make_handler(app)  # read per request: from now on the window answers
    print(f"Foci Analyzer {__version__} at {url}  (Ctrl+C to stop)")
    if shown:
        threading.Thread(target=window.remove_old, daemon=True).start()
    opened, result = time.monotonic(), 0
    try:
        while serving.is_alive():  # /api/quit stops serve_forever
            serving.join(0.5)
            if shown is not None and shown.poll() is not None:  # the window has ended
                code, shown = shown.returncode, None
                if code == window.HANDED_OVER:
                    pass  # the window of before did not close: it goes on with this program, and says when it closes
                elif app.last_seen is None:  # it ended before it showed the page: blocked, or it cannot start here
                    print(f"The window ended with code {code} after {time.monotonic() - opened:.0f} s")
                    if code:
                        result = 1
                        window.message(window.BLOCKED.format(why=f"it ended with code {code}", exe=window.executable()))
                    app.quit_when_idle = True
                else:
                    app.quit_when_idle = True
            if app.quit_when_idle and not app.busy_without_window():
                print("The window is closed: Foci Analyzer stops.")
                break
            unused = app.unused_for()  # a page without a process of ours: see CLOSED_STOP
            if unused > (CLOSED_STOP if app.closed else UNUSED_STOP):
                print(f"No window for {unused:.0f} s: Foci Analyzer stops.")
                break
    except KeyboardInterrupt:
        pass
    finally:
        httpd.shutdown()
        httpd.server_close()
        models.stop_all()
    return result
