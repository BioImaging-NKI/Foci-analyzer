"""Use another version of Electron (the window): writes electron/version.json with the checksums of that release.

    python tools/electron_version.py            the version used now, and the newest one
    python tools/electron_version.py 45.8.1     use this version

Electron brings Chromium along, so a new version now and then also brings its security updates. Afterwards: install it
in the checkout (installer/install.py --window-only --target .), run tools/check_window.py and look at the window.
"""

from __future__ import annotations

import json
import re
import sys
import urllib.request
from pathlib import Path

FILE = Path(__file__).parents[1] / "src" / "foci_analyzer" / "electron" / "version.json"
COMPUTERS = [f"{system}-{machine}" for system in ("win32", "darwin", "linux") for machine in ("x64", "arm64")]
RELEASES = "https://github.com/electron/electron/releases"


def main() -> int:
    if len(sys.argv) < 2:
        now = json.loads(FILE.read_text(encoding="utf-8"))["version"]
        with urllib.request.urlopen(RELEASES + "/latest", timeout=30) as r:  # leads to the newest release (no API: its limit)
            print(f"used: {now}; newest: {r.url.rsplit('/v', 1)[-1]}")
        return 0
    version = sys.argv[1].lstrip("v")
    if not re.fullmatch(r"\d+\.\d+\.\d+", version):
        raise SystemExit("a version as 45.8.1")
    with urllib.request.urlopen(f"{RELEASES}/download/v{version}/SHASUMS256.txt", timeout=30) as r:
        sums = {name.lstrip("*"): digest for digest, name in (line.split() for line in r.read().decode().splitlines() if line.strip())}
    got = {c: sums[f"electron-v{version}-{c}.zip"] for c in COMPUTERS}
    FILE.write_text(json.dumps({"version": version, "sha256": got}, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"{FILE}: Electron {version}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
