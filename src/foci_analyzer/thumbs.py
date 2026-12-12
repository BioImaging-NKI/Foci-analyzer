"""Small pictures of the images, for the Experiment page.

A picture is made once per image (and again when the file changes) and kept in `.thumbs` in the results folder
(or, when that cannot be written, in the program's own cache): per channel the maximum projection over Z, scaled
down and stretched between its own darkest and brightest values (each channel on its own, as Auto does in the
viewer), 8-bit gray. The window colors the channels itself, with the colors the viewer uses, so a change of the
colors needs no new pictures.

A large field with many cells would show each cell as a few pixels: then the picture is a part of the image
around its most cells, wide enough for a cell (about 10 µm) to be some 12 pixels across. Of a time-lapse a few
frames are kept, spread over the whole time, which the window can play.
"""

from __future__ import annotations

import hashlib
import json
import os
import threading
from pathlib import Path

import numpy as np

SIDE = 224  # the longest side of a picture, in pixels
FRAMES = 8  # of a time-lapse at most this many frames
CELL_UM, CELL_PX = 10.0, 12  # a cell of CELL_UM µm should be about CELL_PX pixels in the picture
CROP_PX = 1024  # without a pixel size: images larger than this are shown in part
KIND = 2  # raise when pictures are made differently: the kept ones are then made again
_busy = threading.BoundedSemaphore(2)  # pictures made at the same time (reading files is the slow part)


def _name(image_id: str) -> str:
    return hashlib.sha1(image_id.encode()).hexdigest()[:16]


def stamp(path: str, series: int = 0) -> list:
    """What says the kept picture still fits: the file's size and change time, the series, and how pictures are
    made (KIND)."""
    try:
        st = os.stat(path)
        return [st.st_size, st.st_mtime_ns, series, KIND]
    except OSError:
        return [None, None, series, KIND]


def find(folders: list[Path], image_id: str, path: str, series: int) -> tuple[Path, dict] | None:
    """The kept picture of an image that still fits its file, in the first of `folders` that has it."""
    now = stamp(path, series)
    for d in folders:
        head = d / f"{_name(image_id)}.json"
        try:
            meta = json.loads(head.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if meta.get("stamp") == now and head.with_suffix(".png").is_file():
            return head.with_suffix(".png"), meta
    return None


def crop_box(signal: np.ndarray, side: int) -> tuple[int, int]:
    """Where a square of `side` pixels holds the most signal (an image of the cells, at full size): its top left.
    Looked for on a coarse grid; a little preference for the middle."""
    h, w = signal.shape
    if side >= max(h, w):
        return 0, 0
    f = max(1, min(h, w) // 128)
    small = signal[: h // f * f, : w // f * f].reshape(h // f, f, w // f, f).mean(axis=(1, 3))
    bg = np.median(small)
    top = np.percentile(small, 99.5)
    small = np.clip((small - bg) / max(top - bg, 1e-9), 0, 1)
    s = max(1, side // f)
    sh, sw = min(s, small.shape[0]), min(s, small.shape[1])
    ii = np.pad(small.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
    box = ii[sh:, sw:] - ii[:-sh, sw:] - ii[sh:, :-sw] + ii[:-sh, :-sw]
    gy, gx = np.mgrid[: box.shape[0], : box.shape[1]]
    cy, cx = (box.shape[0] - 1) / 2, (box.shape[1] - 1) / 2
    far = np.hypot((gy - cy) / max(cy, 1), (gx - cx) / max(cx, 1)) / np.sqrt(2)
    score = box * (1 - 0.25 * far)
    y, x = np.unravel_index(int(np.argmax(score)), score.shape)
    return int(min(y * f, max(0, h - side))), int(min(x * f, max(0, w - side)))


def crop_side(info) -> int | None:
    """The side of the part of the image to show, in pixels, or None for the whole image."""
    big = max(info.width, info.height)
    if info.unit == "µm" and info.pixel_size:
        side = round(SIDE / CELL_PX * CELL_UM / info.pixel_size)
        side = max(side, SIDE)
    else:
        side = CROP_PX
    return side if side < big * 0.9 else None


def _resize(plane: np.ndarray, h: int, w: int) -> np.ndarray:
    from PIL import Image
    return np.asarray(Image.fromarray(plane.astype(np.float32), mode="F").resize((w, h), Image.BOX))


def make(data: np.ndarray, info, nuclei_channel: int = 0) -> tuple[np.ndarray, dict]:
    """The picture of an image (T, C, Z, Y, X): rows of 8-bit gray, frame by frame and channel by channel, and
    what it shows."""
    T, C = data.shape[0], data.shape[1]
    frames = sorted({round(k) for k in np.linspace(0, T - 1, min(T, FRAMES))})
    H, W = data.shape[-2:]
    side = crop_side(info)
    y0 = x0 = 0
    if side:
        ch = nuclei_channel - 1 if 0 < nuclei_channel <= C else None
        planes = [data[0, c].max(axis=0).astype(np.float32) for c in ([ch] if ch is not None else range(C))]
        if ch is None:  # every channel counts the same
            planes = [(p - np.median(p)) / max(float(np.percentile(p, 99.5) - np.median(p)), 1e-9) for p in planes]
        y0, x0 = crop_box(np.sum(planes, axis=0), side)
    sh, sw = (min(side, H), min(side, W)) if side else (H, W)
    k = SIDE / max(sh, sw)
    h, w = max(1, round(sh * k)), max(1, round(sw * k))
    out = np.zeros((len(frames), C, h, w), np.float32)
    for i, t in enumerate(frames):
        for c in range(C):
            plane = data[t, c, :, y0:y0 + sh, x0:x0 + sw].max(axis=0)
            out[i, c] = _resize(plane, h, w) if (h, w) != plane.shape else plane
    rows = np.zeros_like(out, dtype=np.uint8)
    for c in range(C):  # one stretch per channel, over all frames kept
        lo, hi = np.percentile(out[:, c], [0.5, 99.8])
        if hi <= lo:
            hi = lo + 1
        rows[:, c] = np.clip((out[:, c] - lo) / (hi - lo) * 255, 0, 255).astype(np.uint8)
    meta = {"w": w, "h": h, "channels": C, "frames": [t + 1 for t in frames], "of_frames": T, "slices": info.slices,
            "size": [W, H], "crop": [x0, y0, sw, sh] if side else None, "colors": info.colors}
    return rows.reshape(-1, w), meta


def save(folder: Path, image_id: str, rows: np.ndarray, meta: dict) -> Path:
    from PIL import Image
    folder.mkdir(parents=True, exist_ok=True)
    png = folder / f"{_name(image_id)}.png"
    tmp = png.with_suffix(f".{os.getpid()}.{threading.get_ident()}.tmp")
    Image.fromarray(rows, mode="L").save(tmp, format="PNG", optimize=True)
    tmp.replace(png)
    png.with_suffix(".json").write_text(json.dumps(meta), encoding="utf-8")
    return png


def get(folders: list[Path], image_id: str, path: str, series: int, nuclei_channel: int, read) -> tuple[Path, dict]:
    """The picture of an image: the kept one, else made now (with `read()`, which gives the pixels and the
    description) and kept in the first of `folders` that can be written."""
    found = find(folders, image_id, path, series)
    if found:
        return found
    with _busy:
        found = find(folders, image_id, path, series)  # made meanwhile by another request
        if found:
            return found
        data, info = read()
        rows, meta = make(data, info, nuclei_channel)
        meta["stamp"] = stamp(path, series)
        err = None
        for d in folders:
            try:
                return save(d, image_id, rows, meta), meta
            except OSError as e:
                err = e
        raise OSError(f"the picture could not be kept: {err}")
