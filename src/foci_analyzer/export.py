"""What the analysis leaves besides the tables: the store the viewer reads back, label images, RGB pictures and
ImageJ TIFFs with overlays.

All label images of an analysis are in the grid the analysis saw: after XY binning and without the removed
border (and, for a preview of the visible part, from its offset). `to_image()` brings coordinates back to
pixels of the image.
"""

from __future__ import annotations

import hashlib
import json
import re
import threading
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from skimage import measure

from . import analysis as an
from . import files
from .pipeline import ChannelResult, FrameResult

NUCLEI, CELLS = (0, 128, 255), (255, 128, 0)
OTHER = [(0, 255, 0), (255, 0, 255), (255, 255, 0), (0, 255, 255), (255, 255, 255)]
META_COLUMNS = ["condition", "image", "folder", "path", "frame"]


def safe_name(text: str) -> str:
    return re.sub(r"[^\w.-]+", "_", text).strip("_") or "image"


FOCI_TINT = 0.5  # foci are drawn this far from their channel color toward white


def default_colours(n_channels: int, nuclei: int, cell: int, image_colors: list | None = None) -> list[tuple[int, int, int]]:
    """The channel colors of the viewer when the user did not choose any: the colors of the image file where it
    has them (`image_colors`, "#rrggbb" or None per channel), else blue for the nuclei, orange for the cells
    and the others by channel number, so a change of the foci channels never changes a color."""
    special = [nuclei - 1, cell - 1]
    order = [c for c in range(n_channels) if c not in special]
    out = []
    for c in range(n_channels):
        given = image_colors[c] if image_colors and c < len(image_colors) else None
        if given:
            out.append(tuple(int(given[i:i + 2], 16) for i in (1, 3, 5)))
        else:
            out.append(NUCLEI if c == nuclei - 1 else CELLS if c == cell - 1 else OTHER[order.index(c) % len(OTHER)])
    return out


def foci_color(color) -> tuple[int, int, int]:
    """A focus sits on the brightest signal of its own channel, which shows in the full channel color: a lighter
    tint of that color stands out from the signal and from the dark background, and still says which channel."""
    return tuple(round(float(v) + (255 - float(v)) * FOCI_TINT) for v in color)


# ---------------------------------------------------------------- the store the viewer reads back
def store_path(folder: str | Path, image_id: str) -> Path:
    return Path(folder) / ".viewer" / (hashlib.sha1(image_id.encode()).hexdigest()[:16] + ".npz")


def _small(a: np.ndarray) -> np.ndarray:
    return a.astype(np.uint16) if a.size and int(a.max()) < 65536 else a.astype(np.int32)


def save_store(path: Path, frames: list[FrameResult]) -> None:
    """Everything the viewer needs to show the result of a batch run again, per frame, compressed."""
    arrays, meta = {}, []
    for t, r in enumerate(frames):
        arrays[f"f{t}_cells"] = _small(r.labels)
        chans = []
        for i, ch in enumerate(r.channels):
            p = f"f{t}_c{i}_"
            arrays[p + "labels"] = _small(ch.labels)
            arrays[p + "pos"], arrays[p + "height"] = ch.pos.astype(np.int32), ch.height.astype(np.float32)
            arrays[p + "cell"], arrays[p + "kept"] = ch.cell.astype(np.int32), np.asarray(ch.kept, np.int64)
            chans.append({k: getattr(ch, k) for k in ("channel", "method", "noise", "threshold", "floor", "height_unit")})
        meta.append({"binning": r.binning, "border": r.border, "remarks": r.remarks, "channels": chans,
                     "cal": [r.cal.pixel_size, r.cal.z_spacing, r.cal.unit]})
    arrays["meta"] = np.frombuffer(json.dumps(meta).encode(), np.uint8)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, **arrays)
    files.replace(tmp, path)


def load_store(path: Path, t: int, cells: pd.DataFrame, foci: pd.DataFrame) -> FrameResult | None:
    """Frame t from the store, with its rows of the result tables; None when it is not there."""
    if not path.is_file():
        return None
    with np.load(path) as f:
        meta = json.loads(bytes(f["meta"]).decode())
        if t >= len(meta):
            return None
        m = meta[t]
        channels = []
        for i, c in enumerate(m["channels"]):
            p = f"f{t}_c{i}_"
            ch = ChannelResult(c["channel"], c["method"], c["noise"], c["threshold"], c["floor"], c["height_unit"],
                               f[p + "pos"].reshape(-1, 3), f[p + "height"], f[p + "cell"])
            ch.kept, ch.labels = f[p + "kept"], f[p + "labels"].astype(np.int32)
            channels.append(ch)
        labels = f[f"f{t}_cells"].astype(np.int32)
    cal = an.Calibration(*m["cal"])
    drop = [c for c in META_COLUMNS if c in cells]
    cells = cells.drop(columns=drop).reset_index(drop=True)
    foci = foci.drop(columns=[c for c in META_COLUMNS if c in foci]).reset_index(drop=True)
    key = "stored|" + hashlib.sha1(f"{path}|{path.stat().st_mtime}|{t}".encode()).hexdigest()[:16]
    return FrameResult(key, cal, m["binning"], m["border"], labels, channels, cells, foci, m["remarks"])


# ---------------------------------------------------------------- label images
def save_labels(folder: Path, base: str, frames: list[FrameResult], tracks: dict | None = None) -> None:
    """The label images of one image as TIFF (T, Z, Y, X): the cells and the foci of every foci channel.

    They are in the grid of the analysis (after binning, without the removed border; the pixel size in the
    file says so). In a tracked time-lapse the cells are numbered by their track, so one cell keeps its number
    over time (`tracks`: per frame {cell: track}); otherwise numbers are per frame, as in the tables.
    """
    folder.mkdir(parents=True, exist_ok=True)
    cal = frames[0].cal
    cells = []
    for t, r in enumerate(frames):
        lab = r.labels
        if tracks and tracks.get(t):
            lut = np.zeros(int(lab.max()) + 1, np.int64)
            for cell, track in tracks[t].items():
                if cell < len(lut):
                    lut[cell] = track
            lab = lut[lab]
        cells.append(lab)
    stacks = {"cells": cells}
    for i, ch in enumerate(frames[0].channels):
        stacks[f"foci_ch{ch.channel}"] = [f.channels[i].labels for f in frames]
    for name, planes in stacks.items():
        depth = max(p.shape[0] for p in planes)
        stack = np.stack([np.broadcast_to(p, (depth, *p.shape[1:])) if p.shape[0] != depth else p for p in planes])
        small = int(stack.max()) < 65536
        tifffile.imwrite(folder / f"{base}_{name}.tif", stack.astype(np.uint16 if small else np.uint32), compression="zlib",
                         imagej=small, resolution=(1 / cal.pixel_size, 1 / cal.pixel_size),
                         metadata={"axes": "TZYX", "spacing": cal.z_spacing, "unit": "micron" if cal.unit == "µm" else cal.unit}
                         if small else None)


# ---------------------------------------------------------------- overlays at full resolution
def full_plane(r: FrameResult, lab: np.ndarray, z: int | None, height: int, width: int) -> np.ndarray:
    """A label image of the analysis as one plane of the image: slice z when the labels are 3D and a slice is
    asked for, otherwise the maximum over Z."""
    small = lab[0] if lab.shape[0] == 1 else (lab[z] if z is not None and z < lab.shape[0] else lab.max(0))
    if r.binning > 1:
        small = np.repeat(np.repeat(small, r.binning, 0), r.binning, 1)
    out = np.zeros((height, width), small.dtype)
    oy, ox = r.offset[1] + r.border, r.offset[0] + r.border
    h, w = min(small.shape[0], height - oy), min(small.shape[1], width - ox)
    out[oy:oy + h, ox:ox + w] = small[:h, :w]
    return out


def edges(lab: np.ndarray) -> np.ndarray:
    """Pixels of a label image that border another label (the outline, one pixel wide, inside the object)."""
    e = np.zeros(lab.shape, bool)
    e[:-1] |= lab[:-1] != lab[1:]
    e[1:] |= lab[1:] != lab[:-1]
    e[:, :-1] |= lab[:, :-1] != lab[:, 1:]
    e[:, 1:] |= lab[:, 1:] != lab[:, :-1]
    return e & (lab > 0)


def render_rgb(planes: list[np.ndarray], display: list[dict], overlays: list[dict], opacity: float = 1.0) -> np.ndarray:
    """An RGB picture (uint8) as the viewer shows it: channels added in their colors with their contrast,
    then overlays: {"labels", "color": (r, g, b), "fill": 0..1, "outline": True, "halo": False}. opacity: of all
    the overlays together, except those with "solid" (drawn last)."""
    h, w = planes[0].shape
    rgb = np.zeros((h, w, 3), np.float32)
    for plane, d in zip(planes, display, strict=True):
        if not d.get("on", True):
            continue
        lo, hi = float(d["lo"]), float(d["hi"])
        v = np.clip((plane.astype(np.float32) - lo) / max(hi - lo, 1.0), 0, 1)
        rgb += v[..., None] * (np.asarray(d["color"], np.float32) / 255)
    rgb = np.clip(rgb, 0, 1)
    plain = rgb.copy() if overlays and opacity < 1 else None
    for o in sorted(overlays, key=lambda o: bool(o.get("solid"))):
        if plain is not None and o.get("solid"):
            rgb, plain = plain + (rgb - plain) * max(0.0, opacity), None
        lab, color = o["labels"], np.asarray(o["color"], np.float32) / 255
        if o.get("fill"):
            m = lab > 0
            rgb[m] = rgb[m] * (1 - o["fill"]) + color * o["fill"]
        if o.get("outline", True):
            e = edges(lab)
            if o.get("halo"):  # a dark edge around the line, so it shows on any color
                halo = ndi.binary_dilation(e, iterations=1) & ~e
                rgb[halo] = 0
            rgb[e] = color
    if plain is not None:
        rgb = plain + (rgb - plain) * max(0.0, opacity)
    return (rgb * 255 + 0.5).astype(np.uint8)


def draw_markers(picture, channels: list[dict], scale: float, screen: float, rings: bool, ring_size: float = 1.0,
                 opacity: float = 1.0, chosen: dict | None = None):
    """The picture (PIL, RGB) with the foci markers as the viewer draws them (viewer.js): dots, or rings around the foci.

    channels: per channel {"points": [(x, y)] in pixels of the picture, "color", "size": foci size in image pixels,
    "colocalizes": [bool] (a white ring around the marker)}. scale: screen pixels per image pixel; screen: pixels of the
    picture per screen pixel. chosen: the selected focus ({"point", "size"}), in a yellow ring outside all others."""
    from PIL import Image, ImageDraw
    fine = 3  # drawn larger and scaled down, for smooth edges
    layer = Image.new("RGBA", (picture.width * fine, picture.height * fine), (0, 0, 0, 0))
    draw, px = ImageDraw.Draw(layer), screen * fine

    def circle(x, y, r, width, color):
        out, inner = (r + width / 2) * px, max(1, round(width * px))
        draw.ellipse([x * fine - out, y * fine - out, x * fine + out, y * fine + out], outline=color, width=inner)

    for ch in channels:
        r = (ring_size * max(4 if scale < 0.5 else 6, 1.5 * (ch["size"] or 4) * scale) if rings
             else max(1.0, min(2.6, 1.3 * scale ** 0.5)))
        color = (*(int(v) for v in ch["color"]), 255)
        for x, y in ch["points"]:
            circle(x, y, r, 3.6 if rings else 1.5, (0, 0, 0, 178))
        for x, y in ch["points"]:
            if rings:
                circle(x, y, r, 2, color)
            else:
                draw.ellipse([x * fine - r * px, y * fine - r * px, x * fine + r * px, y * fine + r * px], fill=color)
        for (x, y), both in zip(ch["points"], ch["colocalizes"], strict=True):
            if both:
                far = r + (4 if rings else 1.3)
                circle(x, y, far, 3.4 if rings else 2.4, (0, 0, 0, 255))
                circle(x, y, far, 1.8 if rings else 1, (255, 255, 255, 255))
    layer = layer.reduce(fine)
    if opacity < 1:
        layer.putalpha(layer.getchannel("A").point(lambda a: round(a * opacity)))
    picture = Image.alpha_composite(picture.convert("RGBA"), layer)
    if chosen:
        layer = Image.new("RGBA", (picture.width * fine, picture.height * fine), (0, 0, 0, 0))
        draw, size = ImageDraw.Draw(layer), 1.5 * (chosen["size"] or 4) * scale
        r = (ring_size * max(4 if scale < 0.5 else 6, size) + 8) if rings else max(8.0, size + 3)
        circle(*chosen["point"], r, 5, (0, 0, 0, 255))
        circle(*chosen["point"], r, 2.6, (255, 212, 0, 255))
        picture = Image.alpha_composite(picture, layer.reduce(fine))
    return picture.convert("RGB")


# ---------------------------------------------------------------- figure panels
def nice_length(width_um: float) -> float:
    """A round length for a scale bar of about a fifth of the width (1, 2 or 5 times a power of ten, in µm)."""
    target = width_um / 5
    if target <= 0:
        return 0.0
    base = 10 ** np.floor(np.log10(target))
    return float(max((m * base for m in (1, 2, 5, 10) if m * base <= target * 1.5), default=base))


def _font(size: int):
    from PIL import ImageFont
    for name in ("arial.ttf", "DejaVuSans.ttf", "Helvetica.ttc", "LiberationSans-Regular.ttf"):
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            continue
    return ImageFont.load_default(size=size)


def figure(panels: list[tuple[str, np.ndarray]], pixel_size: float | None, min_width: int = 360) -> tuple[bytes, str]:
    """Pictures (RGB, all the same size) side by side with a title above each and a scale bar in µm (when the
    pixel size is known), enlarged by a whole factor to at least `min_width` pixels each (pixels stay square
    blocks). Returns the PNG and the same figure as SVG, in which the titles and the scale bar can be edited."""
    import base64
    import io as _io

    from PIL import Image, ImageDraw
    h, w = panels[0][1].shape[:2]
    k = int(min(8, max(1, np.ceil(min_width / w))))
    pw, ph = w * k, h * k
    fs = int(min(28, max(12, round(min(pw, ph) * 0.045))))
    top, gap, margin = round(fs * 1.7), fs, fs
    width, height = len(panels) * pw + (len(panels) - 1) * gap, top + ph
    length = nice_length(w * pixel_size) if pixel_size else 0.0
    bar_px, bar_h = (length / pixel_size * k if length else 0.0), max(3, round(fs * 0.3))
    label = (f"{length:g} µm") if length else ""

    out = Image.new("RGB", (width, height), "white")
    draw, font = ImageDraw.Draw(out), _font(fs)
    svg = [(f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" '
            'font-family="Arial, Helvetica, sans-serif">'), f'<rect width="{width}" height="{height}" fill="white"/>']
    for i, (title, rgb) in enumerate(panels):
        x = i * (pw + gap)
        big = Image.fromarray(np.ascontiguousarray(rgb)).resize((pw, ph), Image.NEAREST)
        out.paste(big, (x, top))
        draw.text((x, top - round(fs * 0.35)), title, fill="black", font=font, anchor="ls")
        buf = _io.BytesIO()
        big.save(buf, "PNG")
        svg.append(f'<image x="{x}" y="{top}" width="{pw}" height="{ph}" '
                   f'href="data:image/png;base64,{base64.b64encode(buf.getvalue()).decode()}"/>')
        svg.append(f'<text x="{x}" y="{top - round(fs * 0.35)}" font-size="{fs}" fill="black">{title}</text>')
        if bar_px >= 4:  # the scale bar in the lower right corner of every panel, its length written on the first
            bx1, by1 = x + pw - margin, top + ph - margin
            bx0, by0 = bx1 - round(bar_px), by1 - bar_h
            draw.rectangle((bx0, by0, bx1 - 1, by1 - 1), fill="white")
            svg.append(f'<rect x="{bx0}" y="{by0}" width="{bx1 - bx0}" height="{bar_h}" fill="white"/>')
            if i == 0:
                draw.text(((bx0 + bx1) / 2, by0 - round(fs * 0.3)), label, fill="white", font=font, anchor="ms")
                svg.append(f'<text x="{(bx0 + bx1) / 2:g}" y="{by0 - round(fs * 0.3)}" font-size="{fs}" fill="white" '
                           f'text-anchor="middle">{label}</text>')
    svg.append("</svg>")
    buf = _io.BytesIO()
    out.save(buf, "PNG")
    return buf.getvalue(), "\n".join(svg) + "\n"


# ---------------------------------------------------------------- ImageJ TIFF with overlays
def _contours(lab2d: np.ndarray, ids: np.ndarray | None = None):
    """Per label: the outer outline of every separate piece (a label can lie in pieces in a plane: a 3D object
    in a projection, a cell cut by the analyzed part) as (n, 2) x, y points in pixel centers of this plane."""
    padded = np.pad(lab2d, 1)  # once, not per object: a frame of background around every object's box
    for i, sl in enumerate(ndi.find_objects(lab2d), start=1):
        if sl is None or (ids is not None and i not in ids):
            continue
        y0, x0 = sl[0].start - 1, sl[1].start - 1
        mask = (padded[sl[0].start:sl[0].stop + 2, sl[1].start:sl[1].stop + 2] == i).astype(np.uint8)
        cs = measure.find_contours(mask, 0.5)
        if len(cs) == 1:  # one piece without holes (nearly all): its only outline
            yield i, np.column_stack([cs[0][:, 1] + x0, cs[0][:, 0] + y0])
            continue
        pieces, n = ndi.label(mask, structure=np.ones((3, 3)))
        for k in range(1, n + 1):
            cs = measure.find_contours((pieces == k).astype(np.uint8), 0.5)
            if cs:
                c = max(cs, key=len)  # the outer one; the others are holes
                yield i, np.column_stack([c[:, 1] + x0, c[:, 0] + y0])


def spline_outline(pts: np.ndarray, sigma: float = 1.5) -> np.ndarray:
    """A closed outline (n, 2) smoothed along its length, in the pixels of the grid the cells were found in (after
    binning), so its steps are one pixel. The outline is resampled every half pixel and smoothed with a Gaussian of
    `sigma` pixels along its length: that rounds the pixel steps off, while no point moves more than about a pixel,
    also at corners and necks (a smoothing spline over the whole outline cut those by 2 to 4 pixels)."""
    from scipy.ndimage import gaussian_filter1d
    p = np.asarray(pts, float)
    if len(p) > 1 and np.allclose(p[0], p[-1]):
        p = p[:-1]
    if len(p) < 6:
        return np.asarray(pts, float)
    closed = np.vstack([p, p[:1]])
    along = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(closed, axis=0).T))])
    perimeter = float(along[-1])
    if not perimeter > 0:
        return np.asarray(pts, float)
    n = max(12, int(perimeter / 0.5))
    u = np.linspace(0, perimeter, n, endpoint=False)
    out = np.column_stack([np.interp(u, along, closed[:, 0]), np.interp(u, along, closed[:, 1])])
    out = gaussian_filter1d(out, sigma / (perimeter / n), axis=0, mode="wrap")

    def area(q):
        return 0.5 * abs(np.dot(q[:, 0], np.roll(q[:, 1], 1)) - np.dot(q[:, 1], np.roll(q[:, 0], 1)))

    a0, a1 = area(p), area(out)
    if a0 > 0 and a1 > 0:  # rounding off the corners shrinks a shape a little: keep the area of the outline
        c = out.mean(0)
        out = c + (out - c) * float(np.clip(np.sqrt(a0 / a1), 0.97, 1.03))
    return out[::3] if len(out) >= 36 else out  # a point every 1.5 pixels is enough to draw it


def frame_rois(r: FrameResult, t: int, frames: int, slices: int, colocalizing: dict | None = None,
               colors: list | None = None) -> list:
    """ImageJ overlay outlines of one frame: the cells (white, as splines) and the foci per channel (in the color
    of their channel, `colors`: 0-255 per channel).

    2D labels (2D segmentation, or foci found on a projection) are shown in every slice; 3D labels slice by
    slice. Positions are 1-based; 0 means all.
    """
    from roifile import ROI_OPTIONS, ImagejRoi
    no_labels = ~(ROI_OPTIONS.OVERLAY_LABELS | ROI_OPTIONS.OVERLAY_NAMES | ROI_OPTIONS.OVERLAY_BACKGROUNDS
                  | ROI_OPTIONS.SHOW_LABELS)
    out = []
    tpos = t + 1 if frames > 1 else 0

    def add(lab, name, color, spline=False):
        for z in range(lab.shape[0]):
            zpos = z + 1 if lab.shape[0] > 1 and slices > 1 else 0
            for i, pts in _contours(lab[z]):
                if spline:
                    pts = spline_outline(pts)
                pts = (pts + 0.5) * r.binning + r.border + np.asarray(r.offset)  # to image pixels (corners)
                roi = ImagejRoi.frompoints(pts, name=name(i))
                roi.position, roi.c_position, roi.z_position, roi.t_position = 0, 0, zpos, tpos  # 0 = all
                roi.stroke_color = bytes((255, *color))  # no ROI group: ImageJ would color by group instead
                roi.options &= no_labels  # no number or name drawn at every outline
                out.append(roi)

    add(r.labels, lambda i: f"cell {i}" + (f" t{t + 1}" if frames > 1 else ""), (255, 255, 255), spline=True)
    for k, ch in enumerate(r.channels):
        if ch.labels is None:
            continue
        with_ = colocalizing.get(ch.channel, set()) if colocalizing else set()
        color = colors[ch.channel - 1] if colors and ch.channel <= len(colors) else OTHER[k % len(OTHER)]
        add(ch.labels, lambda i, c=ch.channel, w=with_: f"ch{c} focus {i}" + (" coloc" if i in w else ""),
            foci_color(color))
    return out


def colocalizing_foci(r: FrameResult) -> dict[int, set]:
    cols = [c for c in r.foci.columns if c.startswith("with_ch")]
    out = {}
    if cols and "channel" in r.foci:
        for ch in r.channels:
            rows = r.foci[r.foci["channel"] == ch.channel]
            hit = rows[cols].fillna(0).astype(float).to_numpy().any(axis=1)
            out[ch.channel] = set(rows["focus"].to_numpy()[hit].tolist())
    return out


def write_imagej(path: Path, data: np.ndarray, info, frames: dict[int, FrameResult], colors: list, ranges=None) -> int:
    """The image (T, C, Z, Y, X) as an ImageJ hyperstack TIFF with the outlines of the analysis as overlay
    (only for the frames in `frames`) and the channel colors. Returns the number of outlines.

    The TIFF itself is not compressed: ImageJ and Fiji drop the overlay of a compressed TIFF. With a `.zip`
    path it goes into a zip file (deflate) instead, which Fiji opens directly with the overlay, at about a
    quarter of the size (both tested with Fiji, 2026-11-17).
    """
    T, Z = data.shape[0], data.shape[2]
    rois = []
    for t, r in sorted(frames.items()):
        rois += frame_rois(r, t, T, Z, colocalizing_foci(r), colors)
    stack = np.ascontiguousarray(data.transpose(0, 2, 1, 3, 4))  # ImageJ order: T, Z, C, Y, X
    if stack.dtype not in (np.uint8, np.uint16, np.float32):
        stack = stack.astype(np.float32)
    luts = []
    for col in colors:
        ramp = np.arange(256, dtype=np.float64) / 255
        luts.append(np.stack([(ramp * c).astype(np.uint8) for c in col]))
    meta = {"axes": "TZCYX", "mode": "composite", "LUTs": luts, "unit": "micron" if info.unit == "µm" else info.unit}
    if Z > 1 and info.z_spacing:
        meta["spacing"] = info.z_spacing
    if T > 1 and info.frame_interval:
        meta["finterval"] = info.frame_interval
    if ranges:
        meta["Ranges"] = tuple(float(v) for lohi in ranges for v in lohi)
    if rois:
        meta["Overlays"] = [roi.tobytes() for roi in rois]
    path.parent.mkdir(parents=True, exist_ok=True)
    px = info.pixel_size or 1.0
    tmp = path.with_suffix(".tmp.tif")
    tifffile.imwrite(tmp, stack, imagej=True, resolution=(1 / px, 1 / px), metadata=meta)
    if path.suffix.lower() == ".zip":  # one TIFF in a zip: Fiji opens it as if it were the TIFF itself
        import zipfile
        tmpzip = path.with_suffix(".tmp.zip")
        with zipfile.ZipFile(tmpzip, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
            z.write(tmp, path.with_suffix(".tif").name)
        tmp.unlink()
        files.replace(tmpzip, path)
    else:
        files.replace(tmp, path)
    return len(rois)


def _psf_optics(row: dict):
    from . import deconvolution
    return deconvolution.Optics(row["microscope"], row["NA"], row["immersion_index"], row["emission_nm"] / 1000,
                                (row["excitation_nm"] or 0) / 1000 if row["microscope"] == "confocal" else 0.0,
                                row["pinhole_AU"] or 1.0 if row["microscope"] == "confocal" else 1.0,
                                row["sample_index"] if row["psf_depth_um"] else 0.0, row["psf_depth_um"])


def save_psfs(folder: Path, rows: list[dict], slices: int) -> str | None:
    """The PSFs the channels of one image were deconvolved with (rows of pipeline.deconvolution_rows), as one ImageJ
    TIFF with a channel per PSF in `folder`, with their parameters in the image info; returns its file name. Images
    with the same PSFs share the file: usually one for an experiment."""
    from . import deconvolution
    rows = [r for r in rows if "decon_id" in r]
    if not rows:
        return None
    px, z = rows[0]["pixel_size_um"], rows[0]["z_spacing_um"]
    chans = {}  # one per channel and optics (a channel deconvolved for the nuclei and the foci alike: once)
    for r in sorted(rows, key=lambda r: r["channel"]):
        o = _psf_optics(r)
        chans.setdefault(json.dumps([r["channel"], deconvolution.optics_key(o)], sort_keys=True), (r, o))
    ident = json.dumps([list(chans), px, z, slices])
    numbers = "-".join(str(r["channel"]) for r, _ in chans.values())
    name = f"PSF ch{numbers} {hashlib.sha1(ident.encode()).hexdigest()[:6]}.tif"
    path = Path(folder) / name
    if not path.is_file():
        kernel = np.stack([deconvolution.psf(o, px, z, slices) for _, o in chans.values()], axis=1)  # Z, C, Y, X
        skip = ("decon_id", "ran_on", "estimated", "for", "psf_file")
        info = "\n\n".join(f"[PSF channel {i + 1}: channel {r['channel']} of the image]\n"
                            + "\n".join(f"{k} = {v}" for k, v in r.items() if k not in skip)
                            + f"\nPSF of Foci Analyzer: {o.describe()}" for i, (r, o) in enumerate(chans.values()))
        info += f"\n\nslices of the image = {slices}"
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(path.name + f".{threading.get_ident()}.tmp")
        tifffile.imwrite(tmp, kernel, imagej=True, resolution=(1 / px, 1 / px),
                         metadata={"axes": "ZCYX", "spacing": z, "unit": "micron", "Info": info,
                                   "Labels": [f"ch{r['channel']} {r['emission_nm']:.0f} nm" for r, _ in chans.values()]
                                   * kernel.shape[0]})
        files.replace(tmp, path)
    return name
