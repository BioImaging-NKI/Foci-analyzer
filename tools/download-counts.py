"""How often each release of Foci Analyzer was downloaded, from GitHub's own counts:

- setup: FociAnalyzer-Setup-<version>.exe, a new installation on Windows (or the same one downloaded again);
- update: FociAnalyzer-<version>-source.zip, an installation that updated itself to this version from within the
  program (counted from 2.0.0b16 on: earlier updates downloaded GitHub's source archive, which is not counted).

Double-click download-counts.bat next to this file, or: python tools/download-counts.py
No login is needed. The GitHub API allows 60 questions an hour per address, shared by everyone behind the same
address (an institute's network); with the GitHub CLI logged in (gh auth login), or a token in GH_TOKEN, it uses
that instead.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import urllib.error
import urllib.request

REPOSITORY = "BioImaging-NKI/Foci-analyzer"
SETUP = re.compile(r"FociAnalyzer-Setup-.+\.exe$")
SOURCE = re.compile(r"FociAnalyzer-.+-source\.zip$")


def token() -> str:
    found = os.environ.get("GH_TOKEN") or os.environ.get("GITHUB_TOKEN") or ""
    gh = shutil.which("gh")
    if not found and gh:
        try:
            found = subprocess.run([gh, "auth", "token"], check=False, capture_output=True, text=True, timeout=10).stdout.strip()
        except (OSError, subprocess.SubprocessError):
            found = ""
    return found


def releases() -> list[dict]:
    headers = {"Accept": "application/vnd.github+json", "User-Agent": "Foci-Analyzer-download-counts"}
    if t := token():
        headers["Authorization"] = f"Bearer {t}"
    out, page = [], 1
    while True:
        url = f"https://api.github.com/repos/{REPOSITORY}/releases?per_page=100&page={page}"
        with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=30) as r:
            found = json.loads(r.read().decode("utf-8"))
        out += found
        if len(found) < 100:
            return out
        page += 1


def count(assets: list[dict], pattern: re.Pattern) -> int:
    return sum(a.get("download_count", 0) for a in assets if pattern.search(a.get("name", "")))


def main() -> int:
    try:
        found = releases()
    except urllib.error.HTTPError as e:
        if e.code in (403, 429):
            print("GitHub answers no more questions from this address for now (60 an hour, shared by everyone on the\n"
                  "same network). Try again in an hour, or log in once with the GitHub CLI: gh auth login")
        else:
            print(f"GitHub answered: {e.code} {e.reason}")
        return 1
    except OSError as e:
        print(f"GitHub could not be reached: {e}")
        return 1
    rows = []
    for rel in found:
        assets = rel.get("assets", [])
        if not any(SETUP.search(a.get("name", "")) for a in assets):
            continue  # a release of the Fiji macro
        state = " (draft)" if rel.get("draft") else " (pre-release)" if rel.get("prerelease") else ""
        rows.append((rel.get("tag_name", "") + state, (rel.get("published_at") or rel.get("created_at") or "")[:10],
                     count(assets, SETUP), count(assets, SOURCE)))
    def order(row):  # newest first: 2.0.0b10 after 2.0.0b9
        m = re.match(r"v?(\d+)\.(\d+)(?:\.(\d+))?(?:(a|b|rc)(\d+))?", row[0])
        return (int(m[1]), int(m[2]), int(m[3] or 0), {"a": 1, "b": 2, "rc": 3, None: 4}[m[4]], int(m[5] or 0)) if m else (0,)
    rows.sort(key=order, reverse=True)
    if not rows:
        print("No releases with a setup found.")
        return 0
    width = max(len("Version"), *(len(r[0]) for r in rows))
    print(f"{'Version':<{width}}  {'Date':<10}  {'Setup':>6}  {'Update':>6}")
    for version, date, setups, updates in rows:
        print(f"{version:<{width}}  {date:<10}  {setups:>6}  {updates:>6}")
    print(f"{'Total':<{width}}  {'':<10}  {sum(r[2] for r in rows):>6}  {sum(r[3] for r in rows):>6}")
    print("\nSetup: downloads of the Windows setup (new installations, or the same one downloaded again).\n"
          "Update: installations that updated themselves to that version (counted from 2.0.0b16 on).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
