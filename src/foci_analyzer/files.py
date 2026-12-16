"""Reading and replacing files in a folder that a sync program (surfdrive, OneDrive, Dropbox) or a virus scanner
watches: on Windows these hold a file for a moment after every change, and then it cannot be replaced or opened."""

from __future__ import annotations

import os
import time
from pathlib import Path

WAIT = (0.05, 0.1, 0.2, 0.4, 0.8, 1.5)  # seconds between the tries: 3 s in all


def patiently(do):
    """The result of do(), tried again for 3 seconds while another program holds the file."""
    for pause in WAIT:
        try:
            return do()
        except PermissionError:
            time.sleep(pause)
    return do()


def replace(tmp: str | Path, path: str | Path) -> None:
    """Put the finished file tmp in the place of path."""
    patiently(lambda: os.replace(tmp, path))
