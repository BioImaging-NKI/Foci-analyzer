"""The analysis as a chain of cached stages.

A stage result is stored under a key made of the stage name, its own settings and the keys of its inputs.
Changing a setting therefore recomputes that stage and what follows, and nothing before it: this is what
makes the preview fast.
"""

from __future__ import annotations

import hashlib
import json
import threading
import time
from collections import OrderedDict
from collections.abc import Callable
from contextlib import contextmanager
from dataclasses import fields, is_dataclass
from functools import cache
from typing import Any

import numpy as np


def stage_key(name: str, params: dict, *inputs: str) -> str:
    text = json.dumps([name, params, list(inputs)], sort_keys=True, default=str)
    return hashlib.sha1(text.encode()).hexdigest()[:16]


class Canceled(ValueError):
    """The user stopped the analysis."""


@cache
def memory() -> float:
    """The memory of the computer in bytes (8 GB when it cannot be told)."""
    from .report import memory_gb
    return (memory_gb() or 8) * 2**30


def held(*things, seen: dict | None = None) -> int:
    """The bytes of the arrays in `things` (arrays, and tuples, lists, dicts and dataclasses of them), each array
    counted once, also when several of them are parts of it."""
    seen = {} if seen is None else seen
    for x in things:
        if isinstance(x, np.ndarray):
            while isinstance(x.base, np.ndarray):
                x = x.base
            seen[id(x)] = x.nbytes
        elif isinstance(x, (tuple, list)):
            held(*x, seen=seen)
        elif isinstance(x, dict):
            held(*x.values(), seen=seen)
        elif is_dataclass(x) and not isinstance(x, type):
            held(*(getattr(x, f.name) for f in fields(x)), seen=seen)
    return sum(seen.values())


class KeyLocks:
    """One at a time per key: the tiles of a view are asked side by side, and the plane they are cut from is made
    once, by the first; the others wait for it. Other keys do not wait."""

    def __init__(self):
        self._lock = threading.Lock()
        self._of: dict = {}

    @contextmanager
    def __call__(self, key):
        with self._lock:
            entry = self._of.setdefault(key, [threading.Lock(), 0])
            entry[1] += 1
        try:
            with entry[0]:
                yield
        finally:
            with self._lock:
                entry[1] -= 1
                if entry[1] == 0:
                    self._of.pop(key, None)


class StageCache:
    """keep: at most this many results; share: and at most this part of the memory of the computer (a large stack
    leaves half a gigabyte per stage; without a limit a few images would fill the memory, and everything would get
    slow). The result of the last stage always stays."""

    def __init__(self, keep: int = 64, share: float = 0.3):
        self.keep, self.share = keep, share
        self._items: OrderedDict[str, Any] = OrderedDict()
        self._lock = threading.Lock()
        self.computed: list[str] = []  # names of the stages that really ran (for tests)
        self.seconds: dict[str, float] = {}  # time spent per stage name
        self.canceled = False  # set to stop the analysis before its next stage
        self.now: tuple | None = None  # the stage being computed: name, note, step, of steps, start time
        self.part: tuple | None = None  # how far that stage is, when it says: (fraction, text)

    def has(self, key: str) -> bool:
        with self._lock:
            return key in self._items

    def get(self, key: str) -> Any:
        """The result of a stage when it is there, else None."""
        with self._lock:
            if key in self._items:
                self._items.move_to_end(key)
                return self._items[key]
            return None

    def report(self, done: float, total: float, text: str = "") -> None:
        """How far the stage being computed is (from a network or the deconvolution), for the status bar."""
        if self.now is not None and total > 0:
            self.part = (min(1.0, max(0.0, done / total)), text)

    def run(self, name: str, params: dict, inputs: tuple[str, ...], compute: Callable[[], Any],
            note: str = "", step: tuple[int, int] = (0, 0)) -> tuple[str, Any]:
        """The key and the result of a stage; `compute` is only called when the result is not there yet.

        `note` (what is being done, for the user) and `step` (number, of how many) are shown in the status
        bar while the stage is computed.
        """
        key = stage_key(name, params, *inputs)
        with self._lock:
            if key in self._items:
                self._items.move_to_end(key)
                return key, self._items[key]
        if self.canceled:
            raise Canceled("stopped")
        start = time.perf_counter()
        before = self.now, self.part  # a stage inside another one: that one goes on after it
        self.now, self.part = (name, note or name, step[0], step[1], time.time()), None
        try:
            value = compute()
        finally:
            self.now, self.part = before
        self.seconds[name] = self.seconds.get(name, 0.0) + time.perf_counter() - start
        with self._lock:
            self._items[key] = value
            self.computed.append(name)
            while len(self._items) > self.keep:
                self._items.popitem(last=False)
            if held(value) > 1e6:
                room = self.share * memory()
                while len(self._items) > 1 and held(*self._items.values()) > room:
                    self._items.popitem(last=False)
        return key, value
