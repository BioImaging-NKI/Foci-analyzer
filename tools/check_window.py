"""Check that the window of an installation (or of this checkout) opens, shows the program, and stops it when closed.

    python tools/check_window.py <python of the installation> [--port 8791]

It starts Foci Analyzer with a folder of its own (nothing of the user is touched), waits for the starting screen and
the window, closes the window and waits for the program to stop. Only the standard library is needed. Used by the
automatic builds on GitHub; on Linux without a screen: xvfb-run python3 tools/check_window.py ...
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path


def pages(port: int) -> list[dict]:
    """The pages of the window, by its debugging port."""
    try:
        with urllib.request.urlopen(f"http://127.0.0.1:{port}/json", timeout=2) as r:
            return [p for p in json.load(r) if p.get("type") == "page"]
    except (OSError, ValueError):
        return []


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("python", help="the python of the program environment (.venv)")
    p.add_argument("--port", type=int, default=8791)
    p.add_argument("--debug-port", type=int, default=9391)
    p.add_argument("--wait", type=float, default=240, help="seconds for the first start (slow after an installation)")
    args = p.parse_args()
    if pages(args.debug_port):
        raise SystemExit(f"port {args.debug_port} is in use: close that window first, or give another --debug-port")
    with tempfile.TemporaryDirectory(prefix="fa-window-", ignore_cleanup_errors=True) as home:
        env = {**os.environ, "FOCI_ANALYZER_NO_BOX": "1", "PYTHONIOENCODING": "utf-8",
               "FOCI_ANALYZER_ELECTRON_ARGS": f"--remote-debugging-port={args.debug_port}"}
        t = time.monotonic()
        log = Path(home) / "check-window.log"
        with log.open("wb") as out:
            proc = subprocess.Popen([os.path.abspath(args.python), "-m", "foci_analyzer", "--port", str(args.port), "--home", home], env=env,
                                    stdout=out, stderr=subprocess.STDOUT)
        try:
            seen = window = None
            while window is None and time.monotonic() - t < args.wait and proc.poll() is None:
                for page in pages(args.debug_port):
                    if seen is None and page["title"]:
                        seen = page["title"]
                        print(f"{time.monotonic() - t:5.1f} s  first: {seen}")
                    if page["title"] == "Foci Analyzer":
                        window = page
                time.sleep(0.2)
            if window is None:
                print(log.read_text(encoding="utf-8", errors="replace"))
                raise SystemExit("the window did not open" + (f" (the program ended with code {proc.returncode})" if proc.poll() is not None else ""))
            print(f"{time.monotonic() - t:5.1f} s  the window shows {window['url']}")
            time.sleep(2)
            urllib.request.urlopen(f"http://127.0.0.1:{args.debug_port}/json/close/{window['id']}", timeout=5).read()
            t = time.monotonic()
            code = proc.wait(timeout=30)
            print(f"{time.monotonic() - t:5.1f} s  after closing the window the program stopped (code {code})")
            return code
        finally:
            if proc.poll() is None:
                proc.kill()


if __name__ == "__main__":
    sys.exit(main())
