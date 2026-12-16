"""Images from the program to the process of the networks and back through shared memory (Windows): as files they took
seconds for a stack of hundreds of MB. Both sides use this file (models.py, model_worker.py), so it must not import
the rest of the program.

Every array is a named piece of memory; the other process opens it by that name and looks at the same bytes, without
a copy. Windows keeps such a piece as long as an array in one of the two processes uses it.
"""

from __future__ import annotations

import itertools
import mmap
import os
import secrets
import weakref

import numpy as np

_named: dict[int, tuple] = {}  # id of an array made by new() → (a weak reference to it, its name)
_count = itertools.count()


def new(shape, dtype=np.float32) -> np.ndarray:
    """An empty array that the other process can open."""
    dtype = np.dtype(dtype)
    name = f"foci_analyzer_{os.getpid()}_{next(_count)}_{secrets.token_hex(8)}"
    out = np.ndarray(tuple(shape), dtype, mmap.mmap(-1, max(1, int(np.prod(shape)) * dtype.itemsize), tagname=name))
    for k in [k for k, (ref, _) in _named.items() if ref() is None]:
        del _named[k]
    _named[id(out)] = (weakref.ref(out), name)
    return out


def pack(arrays: dict) -> tuple[list, dict]:
    """(The arrays to hold on to until the other side has opened them, what to tell it). Arrays made by new() go as
    they are, others are copied."""
    held, where = [], {}
    for k, v in arrays.items():
        v = np.asarray(v)
        have = _named.get(id(v))
        if not (have and have[0]() is v):
            c = new(v.shape, v.dtype)
            c[...] = v
            v = c
        held.append(v)
        where[k] = [_named[id(v)][1], list(v.shape), v.dtype.str]
    return held, where


def unpack(where: dict) -> dict:
    out = {}
    for k, (name, shape, dtype) in where.items():
        size = max(1, int(np.prod(shape)) * np.dtype(dtype).itemsize)
        out[k] = np.ndarray(tuple(shape), np.dtype(dtype), mmap.mmap(-1, size, tagname=name))
    return out
