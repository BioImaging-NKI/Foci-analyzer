"""Open images for the viewer: planes (a slice or the max projection) at pyramid levels, kept in memory."""

from __future__ import annotations

import threading
from collections import OrderedDict

import numpy as np

from .analysis import edf_once
from .io import ImageInfo, read_image
from .stages import KeyLocks


def downsample(plane: np.ndarray, level: int) -> np.ndarray:
    """Average 2^level × 2^level pixels; a partial block at the right or bottom edge is averaged as it is."""
    f = 1 << level
    if f == 1:
        return plane
    h, w = plane.shape
    H, W = -(-h // f), -(-w // f)
    padded = np.full((H * f, W * f), np.nan, dtype=np.float32)
    padded[:h, :w] = plane
    return np.nanmean(padded.reshape(H, f, W, f), axis=(1, 3))


def to_uint16(plane: np.ndarray) -> np.ndarray:
    if plane.dtype == np.uint16:
        return plane
    if plane.dtype.kind in "ub" and plane.dtype.itemsize <= 2:  # whole numbers that fit
        return plane.astype(np.uint16)
    return np.clip(np.rint(plane), 0, 65535).astype(np.uint16)


class OpenImage:
    def __init__(self, data: np.ndarray, info: ImageInfo):
        self.data, self.info = data, info
        self.scale = 1.0  # display only: brings float or 32-bit values into the 16-bit range of the viewer
        if data.dtype.kind == "f" or data.dtype.itemsize > 2:
            top = float(np.nanmax(data[0]))
            if top > 65535 or (data.dtype.kind == "f" and 0 < top < 256):
                self.scale = 60000.0 / top
        self._planes: dict[tuple, np.ndarray] = {}
        self._making = KeyLocks()

    def has(self, t: int, c: int, z: int | str | None) -> bool:
        """Whether this plane is made already."""
        return (t, c, z, 0) in self._planes

    def plane(self, t: int, c: int, z: int | str | None, level: int = 0, progress=None) -> np.ndarray:
        """Channel c (0-based) of frame t as 16-bit: slice z, the max projection when z is None, or the
        projection "edf" or "sum" (the sum is shown divided by the number of slices, to keep its brightness).
        progress(done, total): for "edf", which takes a few seconds for a large stack."""
        key = (t, c, z, level)
        if key in self._planes:
            return self._planes[key]
        if level:  # every level from the same plane, which is made once
            plane = to_uint16(downsample(self.plane(t, c, z, 0, progress), level))
        else:
            with self._making(key):  # the tiles of a view are asked side by side: the first makes it, the others wait
                if key in self._planes:
                    return self._planes[key]
                stack = self.data[t, c]
                if z is None:
                    full = stack.max(axis=0)
                elif z == "edf":
                    full = edf_once(stack, progress)[0]
                elif z == "sum":
                    full = stack.mean(axis=0, dtype=np.float32)
                else:
                    full = stack[z]
                plane = to_uint16(full * self.scale if self.scale != 1.0 else full)
                self._planes[key] = plane
        self._planes[key] = plane
        return plane

    def display_range(self, c: int) -> tuple[int, int]:
        """A contrast range for channel c: 0.1 and 99.9 percentile of the max projection of the first frame."""
        lo, hi = np.percentile(self.plane(0, c, None, 0), [0.1, 99.9])
        return int(lo), int(max(hi, lo + 1))


class ImageStore:
    """The last few opened images (reading a file again is slower than keeping it)."""

    def __init__(self, keep: int = 3):
        self.keep = keep
        self._open: OrderedDict[str, OpenImage] = OrderedDict()
        self._lock = threading.Lock()

    def has(self, key: str) -> bool:
        with self._lock:
            return key in self._open

    def get(self, key: str, path: str, series: int = 0) -> OpenImage:
        with self._lock:
            if key in self._open:
                self._open.move_to_end(key)
                return self._open[key]
        image = OpenImage(*read_image(path, series))
        with self._lock:
            self._open[key] = image
            while len(self._open) > self.keep:
                self._open.popitem(last=False)
        return image
