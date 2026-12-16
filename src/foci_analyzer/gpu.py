"""Filters on the graphics card, in the process of the networks (filters_core.py there).

The answer is the same as that of the functions of analysis.py, which ask here first and compute themselves when
this gives None: no PyTorch for a graphics card, the graphics card switched off (Preferences), a small image (then
sending it takes longer), or the graphics card busy with something else (a deconvolution of minutes in Analyze all
images: the processor is free then).
"""

from __future__ import annotations

import multiprocessing
import sys
import time

from . import models
from .stages import Canceled

MIN_VOXELS = 8_000_000
# seconds per million voxels above which the graphics card is too slow to be of use (an old one, or a laptop that saves
# power): the CPU processor of a laptop takes about half of these
SLOW = {"edf": 0.06, "spot": 0.06, "background": 0.04, "multiscale": 1.0}
_failed: dict[str, int] = {}  # kind → how often it went wrong here: twice, and the CPU processor does it from then on


def python() -> str:
    """The Python with a PyTorch for the graphics card, or ''."""
    if not models.USE_GPU:
        return ""
    py = models.python_for("deconvolve")
    return py if py and models._torch_gpu(py) else ""


def run(kind: str, arrays: dict, params: dict, start: bool = False, progress=None) -> dict | None:
    """The arrays a filter gives, or None when it has to be done here. start: also when the process of the networks
    does not run yet (starting it takes 5 to 10 s: only for what takes much longer without it)."""
    if arrays["img"].size < MIN_VOXELS or _failed.get(kind, 0) > 1 or multiprocessing.parent_process() is not None:
        return None
    py = python()
    if not py:
        return None
    try:
        w = models.worker(python=py)
        if w.lock.locked() or not (start or w.ready()):
            return None
        warm, start_time = "filters" in w.done, time.perf_counter()
        out, _ = w.call("filters", arrays, {"kind": kind, **params}, progress)
        if warm and time.perf_counter() - start_time > 0.5 + SLOW[kind] * arrays["img"].size / 1e6:
            _failed[kind] = _failed.get(kind, 0) + 1
        return out
    except ValueError as e:
        if "process stopped" in str(e):  # Cancel
            raise Canceled("stopped") from None
        _failed[kind] = _failed.get(kind, 0) + 1
        print(f"{kind} filter on the graphics card failed, now on the CPU processor: {e}", file=sys.stderr)
        return None
