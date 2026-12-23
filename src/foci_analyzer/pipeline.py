"""The analysis of one frame of one image as a chain of cached stages.

prepare → segment → per foci channel: (deconvolve →) filter → candidates → extents → measure → tables per cell
and focus.
A stage only runs again when its own settings or an earlier stage changed, so moving the threshold slider
repeats the extents and measurements only.
"""

from __future__ import annotations

import json
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, field, replace
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi

from . import analysis as an
from . import deconvolution, keep, models
from .config import Settings, image_key, prepare_key, used
from .io import ImageInfo
from .stages import StageCache, stage_key

SPOTS, SPOTS_MIN = 2000, 20  # bright spots that set the contrast of the deconvolved and filtered images (spots)
_SPOTS_MADE: dict = {}  # spots by what the images depend on: made once (0.1 to 0.5 s), not with every threshold


@dataclass
class ChannelResult:
    channel: int  # 1-based
    method: str
    noise: float  # robust SD of the filtered image inside the cells
    threshold: float  # in the units of `height`
    floor: float  # lowest height that is kept as a candidate
    height_unit: str  # "× noise", "filtered" or "probability"
    pos: np.ndarray  # candidates: (n, 3) z, y, x in pixels of the detection image
    height: np.ndarray
    cell: np.ndarray
    kept: np.ndarray = field(default_factory=lambda: np.zeros(0, np.int64))  # candidates that are foci
    labels: np.ndarray | None = None
    table: dict = field(default_factory=dict)
    raw: np.ndarray | None = None  # the image the foci were detected in (a stack or a projection)
    filtered: tuple | None = None  # (filtered image, divisor): filtered / divisor is in the units of `height`
    deconvolved: np.ndarray | None = None  # the deconvolved image (as `raw`), when deconvolved
    detected_on: str = "raw"  # the image the foci were detected in: "deconvolved", "deconvolved, raw heights", "raw"
    # the deconvolved stack when the foci are detected in a projection: the viewer shows its slices (no copy: the
    # stage cache holds it anyway)
    deconvolved_stack: np.ndarray | None = None
    _decon_max: float | None = None
    # what the deconvolved and filtered images depend on (their stage keys): the viewer sets their contrast once per
    # image, not again when only the threshold changes
    view_keys: dict = field(default_factory=dict)
    # the maximum projections of the raw and of the deconvolved stack (Y, X), whatever the foci are detected in: what
    # the contrast in the viewer is made from (its contrast of the raw image is that of the projection as well)
    flat_raw: np.ndarray | None = None
    flat_deconvolved: np.ndarray | None = None
    _spots: dict | None = None

    def spots(self, n: int = SPOTS) -> dict | None:
        """The brightest spots of the raw image (local maxima of its projection, the brightest n) and their values in
        the raw, deconvolved and filtered images (filtered: in the units of `height`), each as 201 quantiles (0, 0.5,
        ..., 100 %). The viewer gives the
        deconvolved and filtered images the contrast at which as many of these spots reach the brightest value shown
        as in the raw image: foci look as bright as there, found yet or not. None when there are too few spots."""
        raw = self.flat_raw if self.flat_raw is not None else self.raw
        key = (self.channel, self.view_keys.get("filtered"), self.view_keys.get("deconvolved"),
               None if raw is None else raw.shape)
        if self._spots is None and key[1:3] != (None, None) and key in _SPOTS_MADE:
            self._spots = _SPOTS_MADE[key]
        if self._spots is None and raw is not None:
            r = np.asarray(raw, np.float32)
            r = r if r.ndim == 2 else r.max(0)
            peak = (ndi.maximum_filter(r, size=5) == r) & (r > np.median(r))
            ys, xs = np.nonzero(peak)
            if len(ys) < SPOTS_MIN:
                self._spots = {}
            else:
                top = np.argsort(r[ys, xs], kind="stable")[-n:]
                ys, xs = ys[top], xs[top]

                def q(v):
                    return np.quantile(v, np.linspace(0, 1, 201)).round(3).tolist()

                def at(img):  # the value at each spot: the brightest within 1 pixel (a peak may move a pixel)
                    return q(ndi.maximum_filter(img, size=3)[ys, xs])
                out = {"raw": q(r[ys, xs])}
                if self.deconvolved is not None:
                    out["deconvolved"] = at(self._flat_deconvolved())
                if self.filtered is not None:
                    F, div = self.filtered
                    # div is a number, or per cell an image (Z or 1, Y, X): divide before the projection
                    out["filtered"] = at(np.max(np.asarray(F, np.float32) / div, axis=0) if np.ndim(div)
                                         else np.asarray(F, np.float32).max(0) / div)
                self._spots = out
            if key[1:3] != (None, None):
                _SPOTS_MADE[key] = self._spots
                while len(_SPOTS_MADE) > 24:
                    _SPOTS_MADE.pop(next(iter(_SPOTS_MADE)))
        return self._spots or None

    def _flat_deconvolved(self) -> np.ndarray:
        if self.flat_deconvolved is None:
            a = self.deconvolved if self.deconvolved_stack is None else self.deconvolved_stack
            self.flat_deconvolved = np.asarray(a, np.float32).max(0)
        return self.flat_deconvolved

    def shown_deconvolved(self, z) -> np.ndarray:
        """The deconvolved image as the viewer shows the raw one: slice z, or the projection "edf", "sum" (the mean,
        as bright as a slice) or the maximum (anything else), as one plane (Y, X). Detected in a projection without
        the stack at hand: that projection."""
        a = self.deconvolved if self.deconvolved_stack is None else self.deconvolved_stack
        if a.shape[0] == 1:
            return a[0]
        if isinstance(z, int):
            return a[z]
        if z == "edf":
            return an.edf_once(a)[0]
        return a.mean(axis=0, dtype=np.float32) if z == "sum" else self._flat_deconvolved()

    def deconvolved_display(self, clip: bool = False) -> tuple[float, float]:
        """(maximum, factor) of the deconvolved image for the viewer: the viewer shows 16-bit images, so an image
        whose peaks go above 65535 is shown scaled down by `factor`, or cut off at 65535 (`clip`) (only for display;
        nothing is measured in it)."""
        if self._decon_max is None:
            self._decon_max = float(self._flat_deconvolved().max())
        m = self._decon_max
        return m, (65535.0 / m if m > 65535 and not clip else 1.0)

    def summary(self) -> dict:
        return {"channel": self.channel, "method": self.method, "noise": self.noise, "threshold": self.threshold,
                "floor": self.floor, "height_unit": self.height_unit, "candidates": len(self.height),
                "foci": len(self.kept), "filtered": self.filtered is not None, "detected_on": self.detected_on,
                # the deconvolved image: its contrast range (0.1 and 99.9 percentile of the maximum projection, as
                # for the raw image: in the stack itself nearly everything is dark) and its maximum (deconvolution
                # puts the light of a focus into its peak, far above the percentile)
                # (as computed; the viewer scales them when it shows the image scaled: see deconvolved_display)
                "deconvolved": None if self.deconvolved is None else
                [*(float(v) for v in np.percentile(self._flat_deconvolved()[::2, ::2], [0.1, 99.9])),
                 self.deconvolved_display()[0]],
                "spots": self.spots(), "view_keys": self.view_keys}


@dataclass
class FrameResult:
    key: str
    cal: an.Calibration
    binning: int
    border: int
    labels: np.ndarray  # nuclei or cells, Z = 1 for 2D segmentation
    channels: list[ChannelResult]
    cells: pd.DataFrame
    foci: pd.DataFrame
    remarks: list[str]
    offset: tuple[int, int] = (0, 0)  # x, y of the analyzed part in the image (preview of the visible part only)
    removed: list[int] = field(default_factory=list)  # cells removed by hand: not in the tables (curation.py)
    grown: np.ndarray | None = None  # the labels grown by the cell border shift `grown_by` (µm), when foci were found
    grown_by: float | None = None
    # the deconvolved foci channels by what they depend on (decon_id), with the remark where they were computed:
    # a part inside this one cuts them from here instead of deconvolving again (server.App.frame)
    decon: dict = field(default_factory=dict)
    found: np.ndarray | None = None  # the nuclei or cells as found, before those of another size or on the edge went
    seg_key: str = ""  # of the segmentation: the same while only foci settings change (the viewer keeps the outlines)
    # what the cells and per foci channel the deconvolved and filtered images depend on in the settings (not in the
    # pixels): a part analyzed with other foci settings shows these of the whole frame around it when they agree
    sigs: dict = field(default_factory=dict)
    # channels that only have images to look at: the nuclei or cell channel deconvolved (Deconvolve before segmenting)
    views: list[ChannelResult] = field(default_factory=list)
    segmented_on: str = ""  # the projection the nuclei or cells were found in, for Image info
    asked: str = ""  # the settings it was made with, and whether only the visible part was asked (server.App.frame)
    boxed: bool = False

    def with_deconvolved(self, other: FrameResult, say: bool = True) -> FrameResult:
        """This result with the deconvolved images of `other` (of the same part of the image). say: with its remarks."""
        there = {c.channel: c for c in [*other.channels, *other.views] if c.deconvolved is not None}
        def head(remark):  # "channel 1 deconvolved: widefield, …": said again by the new one
            return remark.split(" (")[0].split(",")[0]

        new = {head(x) for x in other.remarks}
        channels = []
        for c in self.channels:
            d = there.pop(c.channel, None)
            if d is not None and c.deconvolved is None:
                c = replace(c, deconvolved=d.deconvolved, deconvolved_stack=d.deconvolved_stack, flat_raw=d.flat_raw,
                            flat_deconvolved=d.flat_deconvolved, view_keys=c.view_keys | d.view_keys, _spots=None,
                            _decon_max=None)
            channels.append(c)
        return replace(self, channels=channels, decon=other.decon,
                       views=[*(v for v in self.views if v.channel not in there), *there.values()],
                       remarks=[*(x for x in self.remarks if head(x) not in new), *other.remarks] if say else self.remarks)

    def look(self, channel: int, kind: str) -> ChannelResult | None:
        """The channel that has the image `kind` ("deconvolved" or "filtered") to show, or None."""
        return next((c for c in [*self.channels, *self.views] if c.channel == channel and getattr(c, kind) is not None), None)


DECON_GENERAL = ("deconvolve", "microscope", "iterations", "numerical_aperture", "immersion", "dimension")


def view_signatures(s: Settings) -> dict:
    """What the images the viewer shows of an analysis depend on in the settings (view_signatures of a part and of
    the whole frame agree: the whole frame's cells, deconvolved and filtered images also hold around the part)."""
    def sig(*parts):
        return json.dumps(parts, sort_keys=True, default=str)
    g = asdict(s.foci_general)
    if medium_key(s.foci_general):  # the sample medium only when it is used
        g["deconvolve"] = [g["deconvolve"], *medium_key(s.foci_general)]
    cells = sig(segmentation_key(s), image_key(s.image))
    dec, filt = {}, {}
    for fc in s.foci:
        dec[fc.channel] = sig(prepare_key(s.image), {k: g[k] for k in DECON_GENERAL}, fc.channel, fc.emission,
                               fc.iterations, deconvolution.PSF_RADIUS) if g["deconvolve"] else ""
        filt[fc.channel] = sig(dec[fc.channel], cells, g["dimension"], g["z_elongation"], g["detect_on"],
                               {k: getattr(fc, k) for k in ("method", "size", "size_max", "filter", "threshold_scope")})
    if deconvolves_cells(s):
        for ch in cell_channels(s):
            dec[ch] = dec.get(ch) or sig(prepare_key(s.image), {k: g[k] for k in DECON_GENERAL if k != "iterations"}, ch, "cells",
                                         deconvolution.PSF_RADIUS)
    return {"cells": cells, "deconvolved": dec, "filtered": filt}


def medium_key(general) -> list:
    """The Sample medium settings that are used (none for 'same as immersion'), for keys: those made before the
    setting existed still hold."""
    if deconvolution.sample_index(general) == 0:
        return []
    return [general.medium, general.medium_index if general.medium == "other" else 0, general.coverslip_distance]


def cell_channels(s: Settings) -> list[int]:
    """The channels the nuclei or cells are found in (1-based)."""
    return list(dict.fromkeys(c for c in (s.image.cell_channel, s.image.nuclei_channel) if c))


def entered_z(info: ImageInfo, s: Settings) -> float | None:
    """The Z spacing of the Image settings when this image uses it: a stack with a pixel size but without a Z spacing
    in its file."""
    z = s.image.z_spacing
    return z if z > 0 and info.slices > 1 and info.unit == "µm" and (info.z_spacing is None or info.z_entered) else None


def calibrated(info: ImageInfo, s: Settings) -> ImageInfo:
    """The image information with the Z spacing of the Image settings filled in when the file has none."""
    z = entered_z(info, s)
    return replace(info, z_spacing=z, z_entered=True) if z and (z, True) != (info.z_spacing, info.z_entered) else info


def _prepare(data: np.ndarray, info: ImageInfo, s: Settings):
    """Channels (C, Z, Y, X) after removing the border and binning, with the calibration that then holds."""
    info = calibrated(info, s)
    b, n = s.image.crop_border, s.image.xy_binning
    if b and min(data.shape[-2:]) > 2 * b + 8:
        data = data[..., b:-b, b:-b]
    else:
        b = 0
    if n > 1:
        c, z, h, w = data.shape
        h, w = h // n * n, w // n * n
        data = data[..., :h, :w].reshape(c, z, h // n, n, w // n, n).mean(axis=(3, 5), dtype=np.float32)
    px = (info.pixel_size or 1.0) * n
    cal = an.Calibration(px, info.z_spacing or px, info.unit)
    return data, cal, b


def _read_labels(folder: str, name: str, shape: tuple) -> np.ndarray:
    for ext in (".tif", ".tiff", ".png"):
        for stem in (name, f"{name}_labels", f"{name}__labelmap"):
            p = Path(folder) / f"{stem}{ext}"
            if p.is_file():
                lab = np.squeeze(tifffile.imread(p) if ext != ".png" else _png(p))
                lab = lab[None] if lab.ndim == 2 else lab
                if lab.ndim != 3 or lab.shape[1:] != shape[1:]:
                    raise ValueError(f"the label image {p.name} does not have the size of the image")
                return lab.astype(np.int32)
    raise ValueError(f"no label image for '{name}' in {folder or '(no labels folder set)'}")


def _png(path: Path) -> np.ndarray:
    from skimage import io as skio
    return skio.imread(path)


def channel_problems(n: int, s: Settings, cells: bool = True, foci: bool = True) -> list[str]:
    """What in the settings asks for a channel that an image with n channels does not have, said so that it can
    be fixed: which setting, and what it can be."""
    have = f"this image has only {n} channel{'s' if n != 1 else ''}"
    choose = "choose channel 1" if n == 1 else f"choose a channel from 1 to {n}"
    out = []
    if cells:
        for label, ch in (("Nuclei channel", s.image.nuclei_channel), ("Cell channel", s.image.cell_channel)):
            if ch > n:
                out.append(f"the {label} (Image settings) is {ch}, but {have}: {choose}, or none")
    if foci:
        for i, fc in enumerate(s.foci):
            if not 1 <= fc.channel <= n:
                out.append(f"Foci channel {i + 1} is set to channel {fc.channel}, but {have}: {choose} there"
                           + (f", or remove Foci channel {i + 1}" if len(s.foci) > 1 else ""))
    return out


def _segment(data: np.ndarray, cal: an.Calibration, s: Settings, name: str,
             stop=None, progress=None, flat=None) -> tuple[np.ndarray, list[str]]:
    """The labels of all objects found (of every size, also on the edge), and notes for the user (the diameter Cellpose found itself). flat(channel): the projection to
    segment in 2D (default: the maximum projection)."""
    flat = flat or (lambda c: data[c - 1].max(0)[None])
    seg = s.segmentation
    ch = s.image.cell_channel or s.image.nuclei_channel
    notes: list[str] = []
    if ch == 0:
        notes.append("no nuclei or cell channel (Image settings): the whole image counts as one cell")
        return np.ones((1, *data.shape[-2:]), np.int32), notes  # no cells: the whole image is one
    if ch > data.shape[0]:
        raise ValueError(f"the image has no channel {ch}")
    img = data[ch - 1]
    if seg.dimension == "2D" and img.shape[0] > 1:
        img = flat(ch)
    if seg.method == "threshold":
        labels = an.segment_threshold(img, cal, seg.min_diameter, seg.threshold_factor)
    elif seg.method == "labels from file":
        labels = _read_labels(seg.labels_folder, name, img.shape)
    else:
        # StarDist sees one channel: the cell channel alone (round cells) is fine, a cell channel with the nuclei
        # next to it is for Cellpose and InstanSeg
        if seg.method == "stardist" and s.image.cell_channel and s.image.nuclei_channel:
            raise ValueError("StarDist uses one channel: choose Cellpose or InstanSeg for cells with their nuclei, or set "
                             "the Nuclei channel or the Cell channel to none")
        second = data[s.image.nuclei_channel - 1] if s.image.cell_channel and s.image.nuclei_channel else None
        if second is not None and second.shape[0] != img.shape[0]:
            second = flat(s.image.nuclei_channel)
        found: list[str] = []
        labels = models.segment(img, second, cal, seg, found, stop, progress)
        notes += [f"{'cells' if s.image.cell_channel else 'nuclei'}: {n}" for n in found]
        if seg.method in ("stardist", "instanseg") and labels.shape[0] > 1:
            labels = an.stitch_slices(labels)  # 2D networks: every slice, then linked into 3D objects
    return labels, notes


def decon_id(channel: int, optics, its: int, info: ImageInfo | None = None) -> str:
    """What a deconvolution of a channel depends on (also on disk, see keep.py); a Z spacing entered in the Image
    settings too (one in the file belongs to the image itself)."""
    z = {"z": info.z_spacing} if info is not None and info.z_entered else {}
    return json.dumps({"ch": channel, "optics": deconvolution.optics_key(optics), "it": its} | z, sort_keys=True, default=str)


def wanted_deconvolutions(info: ImageInfo, s: Settings) -> list[tuple[str, int, bool]]:
    """What an analysis with these settings deconvolves: per channel the decon_id, the channel, and whether it is for
    the foci (else only for finding the nuclei or cells)."""
    general = s.foci_general
    info = calibrated(info, s)
    px = (info.pixel_size or 1.0) * s.image.xy_binning
    cal = an.Calibration(px, info.z_spacing or px, info.unit)  # as _prepare gives
    wanted = [(fc.channel, True, fc) for fc in s.foci] if general.deconvolve else []
    if deconvolves_cells(s):
        wanted += [(ch, False, SimpleNamespace(channel=ch, emission=0.0)) for ch in cell_channels(s)]
    out: dict[str, tuple[str, int, bool]] = {}
    for ch, foci, fc in wanted:
        optics, _ = deconvolution.resolve(info, cal, general, fc) if ch <= info.channels else (None, [])
        if optics is None:
            continue
        its = CELL_ITERATIONS[optics.modality] if not foci else deconvolution.iterations_for(
            optics.modality, general.dimension, fc.iterations or general.iterations, cal.pixel_size)
        did = decon_id(ch, optics, its, info)
        out.setdefault(did, (did, ch, foci))
    return list(out.values())


def deconvolution_rows(info: ImageInfo, s: Settings, r: FrameResult | None = None) -> list[dict]:
    """How the channels of an image are deconvolved with these settings, one row per channel, for the table
    deconvolution.tsv: the optics as used (from the settings, the file or estimated: `estimated` says which), the
    sampling and the iterations; with the result `r` of a frame also where it ran. Channels that cannot be
    deconvolved get a row that says why."""
    general = s.foci_general
    info = calibrated(info, s)
    px = (info.pixel_size or 1.0) * s.image.xy_binning
    cal = an.Calibration(px, info.z_spacing or px, info.unit)
    wanted = [(fc.channel, "foci", fc) for fc in s.foci] if general.deconvolve else []
    if deconvolves_cells(s):
        what = "cells" if s.image.cell_channel else "nuclei"
        wanted += [(ch, what, SimpleNamespace(channel=ch, emission=0.0, iterations=0)) for ch in cell_channels(s)]
    rows, seen = [], set()
    for ch, purpose, fc in wanted:
        if ch > info.channels or (ch, purpose) in seen:
            continue
        seen.add((ch, purpose))
        optics, notes = deconvolution.resolve(info, cal, general, fc)
        row = {"channel": ch, "for": purpose}
        if optics is None:
            rows.append(row | {"not_deconvolved": "; ".join(notes).replace("no deconvolution: ", "")})
            continue
        its = CELL_ITERATIONS[optics.modality] if purpose != "foci" else deconvolution.iterations_for(
            optics.modality, general.dimension, fc.iterations or general.iterations, cal.pixel_size)
        did = decon_id(ch, optics, its, info)
        where = (r.decon.get(did) or (None, ""))[1] if r is not None else ""
        rows.append(row | {
            "microscope": optics.modality, "NA": optics.NA, "immersion_index": optics.immersion_index,
            "sample_index": optics.sample_index if optics.mismatched else optics.immersion_index,
            "psf_depth_um": optics.depth if optics.mismatched else 0.0,
            "emission_nm": round(optics.emission * 1000, 1),
            "excitation_nm": round((optics.excitation or optics.emission - 0.03) * 1000, 1) if optics.modality == "confocal" else "",
            "pinhole_AU": optics.pinhole if optics.modality == "confocal" else "",
            "pixel_size_um": round(cal.pixel_size, 5), "z_spacing_um": round(cal.z_spacing, 5),
            "z_spacing_from": "Image settings" if info.z_entered else "file",
            "iterations": its, "method": "Richardson-Lucy", "psf_model": "Richards-Wolf" + (
                " with Gibson-Lanni aberration" if optics.mismatched else ""),
            "psf_radius_um": deconvolution.PSF_RADIUS["widefield" if optics.modality == "widefield" else "confocal"],
            "ran_on": where, "estimated": "; ".join(notes), "decon_id": did})
    return rows


def kept_deconvolutions(data: np.ndarray, info: ImageInfo, s: Settings, look_only: bool = False,
                        only: set | None = None) -> tuple[dict, int] | None:
    """The deconvolved channels of a whole frame (of the foci, and of the nuclei or cells with Deconvolve before
    segmenting) as kept on disk (by an analysis, or a preview of the whole image), by decon_id, with the border removed
    by the preparation; None when one of them is not kept (a nuclei or cell channel may be missing when there are foci
    channels). A part in the viewer is then cut from them instead of being deconvolved again. look_only: only whether
    they are kept (True or None), without reading them. only: those of these decon_ids that are kept, however many."""
    general = s.foci_general
    if not general.deconvolve and not deconvolves_cells(s):
        return None
    if only is None and any(fc.channel > data.shape[0] for fc in s.foci if general.deconvolve):
        return None
    prep, _, border = _prepare(data, info, s)
    found = {}
    for did, ch, foci in wanted_deconvolutions(info, s):
        if only is not None and did not in only:
            continue
        name = keep.key(prep[ch - 1], did)
        kept = keep.has(name) if look_only else keep.get(name)
        if kept:
            found[did] = kept
        elif only is None and (foci or not general.deconvolve):
            return None
    return (True if look_only else (found, border)) if found else None


def _projection(cache: StageCache, key: str, stack: np.ndarray, how: str, what: str, step: tuple[int, int]) -> np.ndarray:
    """`stack` as it is, or as the projection `how`. The extended depth of focus takes a few seconds for a large
    stack: a stage of its own (`what` it is of: for the status bar), made once for the detection and the viewer."""
    if how != "extended depth of focus" or stack.shape[0] == 1:
        return an.project(stack, how)
    return cache.run("project", {"how": how, "of": what}, (key,), lambda: an.project(stack, how, cache.report),
                     f"EDF projection of {what}", step)[1]


def _nothing_found(channel: int, method: str) -> ChannelResult:
    return ChannelResult(channel, method, 0.0, 0.0, 0.0, "", np.zeros((0, 3), np.int64), np.zeros(0, np.float32),
                         np.zeros(0, np.int64))


def _look_at(channel: int, raw: np.ndarray, dstack: np.ndarray, key: str, method: str = "") -> ChannelResult:
    """A channel with only its deconvolved image, to look at."""
    res = _nothing_found(channel, method)
    res.flat_raw, res.flat_deconvolved = raw.max(0), dstack.max(0)
    res.view_keys = {"deconvolved": key}
    res.deconvolved = res.flat_deconvolved[None]
    if dstack.shape[0] > 1:
        res.deconvolved_stack = dstack
    return res


def _decon_key(k_prep: str, ch: int, optics, its: int) -> str:
    return stage_key("deconvolve", {"ch": ch, "optics": deconvolution.optics_key(optics), "it": its}, k_prep)


def _decon_stage(cache: StageCache, k_prep: str, data: np.ndarray, cal: an.Calibration, ch: int, optics, its: int,
                 step: tuple[int, int], known: dict | None = None, info: ImageInfo | None = None) -> tuple[str, np.ndarray, str]:
    """Channel `ch` deconvolved (a stage: the key, the stack, where it ran): from `known` (cut from a larger part),
    kept on disk from before, or computed (and kept when that took a while). One stage for the same channel,
    optics and iterations, whether it is for the foci or for the nuclei."""
    did = decon_id(ch, optics, its, info)

    def run_decon():
        if known and did in known:
            return known[did]
        name = keep.key(data[ch - 1], did)  # kept on disk from before (a restart, another setting, the batch)
        if cache.now and keep.has(name):  # the status bar: read, not deconvolved
            cache.now = (cache.now[0], f"Reading the deconvolution of channel {ch} kept from before", *cache.now[2:])
        kept = keep.get(name)
        if kept is not None:
            return kept
        start = time.perf_counter()
        k = deconvolution.psf(optics, cal.pixel_size, cal.z_spacing, data.shape[1])
        out = deconvolution.deconvolve(data[ch - 1], k, its, stop=lambda: cache.canceled, progress=cache.report)
        if time.perf_counter() - start >= keep.MIN_SECONDS:
            keep.put(name, *out)
        return out

    k_dec, (dstack, where) = cache.run("deconvolve", {"ch": ch, "optics": deconvolution.optics_key(optics), "it": its}, (k_prep,),
                                       run_decon, f"Deconvolving channel {ch}", step)
    return k_dec, dstack, where


def _foci_decon_key(k_prep: str, info: ImageInfo, cal: an.Calibration, general, fc) -> str | None:
    """The key of the deconvolution of a foci channel, as _deconvolved makes it."""
    optics, _ = deconvolution.resolve(info, cal, general, fc)
    return None if optics is None else _decon_key(k_prep, fc.channel, optics, deconvolution.iterations_for(
        optics.modality, general.dimension, fc.iterations or general.iterations, cal.pixel_size))


def _cut_filtered(larger: tuple, rows: slice, cols: slice, stack: np.ndarray, dstack: np.ndarray | None, in_3d: bool) -> tuple:
    """The result of the filter stage for a part, cut from that of a larger part (copies, so that the whole can go).
    stack, dstack: the raw and the deconvolved stack of this part, which are the images to detect in with in_3d."""
    raw, img, F, bg, sigma, multi, Fd = larger

    def cut(a):
        return None if a is None else a[..., rows, cols].copy()
    raw_cut = stack if in_3d else cut(raw)
    img_cut = raw_cut if img is raw else dstack if in_3d and dstack is not None else cut(img)
    if multi is not None:
        sizes, scale, samples, per, smooth, rnd, (step, first) = multi
        a = -(-(cols.start - first) // step) if cols.start > first else 0  # the first sample in this part
        b = -(-(cols.stop - first) // step)
        multi = (sizes, cut(scale), samples[:, :, rows, a:b].copy(), per, cut(smooth), cut(rnd), (step, first + a * step - cols.start))
    return raw_cut, img_cut, cut(F), cut(bg), sigma, multi, cut(Fd)


# Deconvolve before segmenting (Nuclei / cells): enough to take the haze away. More brings out the texture inside the
# nuclei, which breaks up the outlines (in DAPI widefield stacks of 63x clearly at 10, hardly at 5); with fewer (3) the
# image is still smoother than the raw one
CELL_ITERATIONS = {"widefield": 5, "confocal": 5}


def auto_projection(s: Settings, info: ImageInfo) -> tuple[str, str]:
    """What Projection to segment: automatic is for this image, and why."""
    modality = s.foci_general.microscope if s.foci_general.microscope != "from file" else (info.optics or {}).get("modality")
    if s.segmentation.deconvolve:
        return "max projection", "Deconvolve before segmenting is on"
    if info.deconvolved:
        return "max projection", "deconvolved already, by its name"
    if modality == "widefield":
        return "extended depth of focus", "a widefield stack"
    return "max projection", "a confocal stack" if modality == "confocal" else "the file does not say which microscope"


def for_image(s: Settings, info: ImageInfo) -> Settings:
    """The settings as they hold for this image: the automatic projection to segment filled in, and the Z spacing of
    the Image settings left out when the image does not use it (its file gives one, or it is a single plane), so that
    changing it does not analyze such images again."""
    if s.image.z_spacing and not entered_z(info, s):
        s = replace(s, image=replace(s.image, z_spacing=0.0))
    if s.segmentation.projection != "automatic":
        return s
    how = auto_projection(s, info)[0] if info.slices > 1 else "max projection"
    return replace(s, segmentation=replace(s.segmentation, projection=how))


def _segmented_on(asked: Settings, s: Settings, info: ImageInfo, what: str) -> str:
    """For Image info: the projection the nuclei or cells were found in ("": not in one)."""
    seg = s.segmentation
    if info.slices <= 1 or seg.dimension != "2D" or seg.method == "labels from file" or not (s.image.cell_channel or s.image.nuclei_channel):
        return ""
    why = f" (automatic: {auto_projection(asked, info)[1]})" if asked.segmentation.projection == "automatic" else ""
    return f"{what} segmented on the {'EDF' if seg.projection == 'extended depth of focus' else 'max'} projection{why}"


def deconvolves_cells(s: Settings) -> bool:
    """Deconvolve before segmenting is on, and used: not for the extended depth of focus (off_when in config.py), which
    leaves out the haze already; of a deconvolved stack it gave the same nuclei, a little smaller."""
    return bool(used(s.segmentation).get("deconvolve"))


def segmentation_key(s: Settings) -> dict:
    """What the nuclei or cells depend on in Nuclei / cells (the settings the method uses), and with Deconvolve
    before segmenting the optics of the deconvolution (Foci, Advanced, Deconvolution)."""
    out = used(s.segmentation)
    out["deconvolve"] = deconvolves_cells(s)  # on but not used is the same as off
    if out.get("projection") == "max projection":  # as it was before there was a choice
        del out["projection"]
    if deconvolves_cells(s):
        g = s.foci_general
        out["optics"] = [g.microscope, g.numerical_aperture, g.immersion, *medium_key(g), deconvolution.PSF_RADIUS["widefield"]]
        out["iterations"] = CELL_ITERATIONS  # another number in a later version: segmented again
    return out


def finding_key(s: Settings) -> dict:
    """segmentation_key without what only chooses among the objects found (their size, and whether they are on the edge):
    changing those does not segment again. (The threshold method also splits objects by the smallest diameter.)"""
    out = segmentation_key(s)
    for k in ("max_diameter", "exclude_on_edges", *(() if s.segmentation.method == "threshold" else ("min_diameter",))):
        out.pop(k, None)
    return out


def chosen_by(s: Settings) -> str:
    """The sizes the nuclei or cells are chosen by, after finding them."""
    return f"{s.segmentation.min_diameter} {s.segmentation.max_diameter} {s.segmentation.exclude_on_edges}"


class _WithChannels:
    """The channels of an image with some of them replaced (the deconvolved nuclei or cell channel), without copying
    the others: what _segment reads (shape, data[channel])."""

    def __init__(self, data: np.ndarray, replaced: dict[int, np.ndarray]):
        self.data, self.replaced, self.shape = data, replaced, data.shape

    def __getitem__(self, i):
        return self.replaced.get(i, self.data[i]) if isinstance(i, int) else self.data[i]


def _deconvolved_for_cells(cache: StageCache, k_prep: str, data: np.ndarray, info: ImageInfo, cal: an.Calibration,
                           s: Settings, remarks: list[str], step: tuple[int, int], known: dict | None, found: dict,
                           views: list, only_if_there: bool = False):
    """Deconvolve before segmenting (Nuclei / cells): the image to segment, with its nuclei and cell channels
    deconvolved, and the keys of those stages by channel. A channel that cannot be deconvolved stays as it is (why: in
    the remarks). known, found: as in _deconvolved. views: gets the deconvolved channels, to look at.
    only_if_there: nothing is segmented (the cells are known), so nothing is deconvolved for it: only what was
    deconvolved before is taken, for the viewer."""
    replaced, keys = {}, {}
    what = "cells" if s.image.cell_channel else "nuclei"
    for ch in cell_channels(s):
        if ch > data.shape[0]:
            continue
        optics, notes = deconvolution.resolve(info, cal, s.foci_general, SimpleNamespace(channel=ch, emission=0.0))
        if optics is None:
            remarks.append(f"{what}: channel {ch} not deconvolved before segmenting: "
                           + "; ".join(notes).replace("no deconvolution: ", ""))
            continue
        its = CELL_ITERATIONS[optics.modality]
        did = decon_id(ch, optics, its, info)
        if only_if_there and not (known and did in known) and not cache.has(_decon_key(k_prep, ch, optics, its)) \
                and not keep.has(keep.key(data[ch - 1], did)):
            continue
        k_dec, dstack, where = _decon_stage(cache, k_prep, data, cal, ch, optics, its, step, known, info)
        found[did] = (dstack, where)
        replaced[ch - 1], keys[ch] = dstack, k_dec
        views.append(_look_at(ch, data[ch - 1], dstack, k_dec))
        remarks.append(f"{what}: channel {ch} deconvolved before segmenting ({optics.describe()}, {its} iterations, "
                       f"on the {where})")
    return (_WithChannels(data, replaced) if replaced else data), keys


def _deconvolved(cache: StageCache, k_prep: str, data: np.ndarray, info: ImageInfo, cal: an.Calibration, general,
                 fc, remarks: list[str], step: tuple[int, int], known: dict | None = None,
                 found: dict | None = None) -> tuple[str | None, np.ndarray | None, str]:
    """Foci channel `fc` deconvolved, when Deconvolve is on and the image allows it (else why not, in `remarks`):
    the key of the stage, the deconvolved stack (or None), and the image to detect the foci in.
    known: deconvolved stacks of this part cut from a larger part (by decon_id), used instead of deconvolving;
    found: gets the deconvolved stack of this part."""
    if not general.deconvolve:
        return None, None, "raw"
    optics, notes = deconvolution.resolve(info, cal, general, fc)
    on = general.detect_on
    if on == "deconvolved, raw heights" and fc.method != "watershed":
        on = "deconvolved"
        remarks.append(f"channel {fc.channel}: 'deconvolved, raw heights' is for the watershed method; "
                       "the foci are detected in the deconvolved image")
    if optics is None:
        remarks.append(f"channel {fc.channel}: " + "; ".join(notes))
        return None, None, on
    its = deconvolution.iterations_for(optics.modality, general.dimension, fc.iterations or general.iterations,
                                       cal.pixel_size)

    did = decon_id(fc.channel, optics, its, info)
    k_dec, dstack, where = _decon_stage(cache, k_prep, data, cal, fc.channel, optics, its, step, known, info)
    if found is not None:
        found[did] = (dstack, where)
    remarks.append(f"channel {fc.channel} deconvolved: {optics.describe()}, {its} iterations, on the "
                   f"{where}" + (f" ({'; '.join(notes)})" if notes else ""))
    return k_dec, dstack, on


def analyze_frame(cache: StageCache, image_key: str, data: np.ndarray, info: ImageInfo, s: Settings,
                  only_candidates: bool = False, segment_only: bool = False,
                  labels: np.ndarray | None = None, deconvolve_only: bool = False,
                  deconvolved: dict | None = None, labels_by: str = "", around: list | None = None) -> FrameResult:
    """Analyze one frame (`data`: C, Z, Y, X). `image_key` names the pixels (path, change time and frame).

    segment_only: the cells only, without foci (channels and the table of foci empty). labels: the cells as an
    earlier segmentation found them (a part of it, in the coordinates of the prepared image), used instead of
    segmenting again: all objects found, or only those chosen by the sizes in labels_by (chosen_by). deconvolve_only: only the channels deconvolved that the settings ask for (of the foci, and of
    the nuclei or cells with Deconvolve before segmenting), to look at (no cells, no foci); the same stage as in the analysis, which then takes it from the cache. deconvolved: the deconvolved foci channels
    as a deconvolution of a larger part found them (by decon_id, cut to this part), used instead of deconvolving. around: larger parts analyzed before (their
    image_key, and the rows and columns of this part in them): the filtered images are cut from them when they are still in the
    cache, instead of filtering again after zooming in."""
    asked, s = s, for_image(s, info)
    info = calibrated(info, s)
    remarks: list[str] = []
    found: dict = {}
    views: list[ChannelResult] = []
    cells_too = deconvolves_cells(s)
    problems = channel_problems(data.shape[0], s, cells=not deconvolve_only or cells_too, foci=not segment_only)
    if problems:
        raise ValueError("; ".join(problems))
    if info.unit != "µm":
        remarks.append("no pixel size in the file: the sizes in µm in the settings are read as pixels")
    if info.slices > 1 and info.z_spacing is None and info.unit == "µm":
        remarks.append("no Z spacing in the file: taken equal to the pixel size; enter it under Image, Z spacing")
    elif info.z_entered:
        remarks.append(f"no Z spacing in the file: {info.z_spacing:g} µm from the Image settings")
    if s.segmentation.dimension == "3D" and info.slices > 1 and s.foci_general.dimension != "3D":
        # cells in 3D and foci on a projection do not fit together: a projected focus has no slice to be in
        s = replace(s, foci_general=replace(s.foci_general, dimension="3D"))
        remarks.append("the cells are segmented in 3D, so the foci are detected in 3D as well")
    steps = 3 if segment_only else 1 + len(s.foci) + cells_too if deconvolve_only else 2 + 3 * len(s.foci) + (0 if only_candidates else 2)
    k_prep, (data, cal, border) = cache.run("prepare", prepare_key(s.image) | {"k": "p"}, (image_key,),
                                            lambda: _prepare(data, info, s), "Preparing the image", (1, steps))
    if deconvolve_only:
        channels = []
        for n, fc in enumerate(s.foci):
            if fc.channel > data.shape[0]:
                raise ValueError(f"the image has no channel {fc.channel}")
            k_dec, dstack, _ = _deconvolved(cache, k_prep, data, info, cal, s.foci_general, fc, remarks,
                                            (2 + n, steps), deconvolved, found)
            channels.append(_nothing_found(fc.channel, fc.method) if dstack is None
                            else _look_at(fc.channel, data[fc.channel - 1], dstack, k_dec, fc.method))
        if cells_too:
            _deconvolved_for_cells(cache, k_prep, data, info, cal, s, remarks, (steps, steps), deconvolved, found, views)
        empty = pd.DataFrame()
        return FrameResult(f"{k_prep}|deconvolved", cal, s.image.xy_binning, border,
                           np.zeros((1, *data.shape[-2:]), np.int32), channels, empty, empty, remarks, decon=found,
                           views=views)
    seg_params = finding_key(s) | ({"by": labels_by} if labels_by and labels is not None else {}) | {
        "n": s.image.nuclei_channel, "c": s.image.cell_channel}
    what = "cells" if s.image.cell_channel else "nuclei"
    known = labels
    seg_data, k_decs = data, {}  # (that they are deconvolved, and how, is in seg_params)
    if cells_too and not (only_candidates and known is not None):
        seg_data, k_decs = _deconvolved_for_cells(cache, k_prep, data, info, cal, s, remarks, (2, steps), deconvolved, found,
                                                  views, only_if_there=known is not None)

    def flat(ch):  # the projection that is segmented in 2D
        how = s.segmentation.projection
        return seg_data[ch - 1].max(0)[None] if how == "max projection" else _projection(
            cache, k_decs.get(ch, k_prep), seg_data[ch - 1], how, f"channel {ch}" + (", deconvolved" if ch in k_decs else ""), (2, steps))

    k_found, (found_labels, seg_notes) = cache.run(
        "segment", seg_params, (k_prep,),
        lambda: _segment(seg_data, cal, s, info.name, lambda: cache.canceled, cache.report, flat)
        if known is None or not (s.image.cell_channel or s.image.nuclei_channel)
        else (known, []),
        f"Finding the {what} ({s.segmentation.method})" if known is None else f"Taking the {what} found before",
        (2, steps))
    remarks += seg_notes
    sizes = (s.segmentation.min_diameter, s.segmentation.max_diameter, s.segmentation.exclude_on_edges)
    if s.image.cell_channel or s.image.nuclei_channel:
        k_seg, labels = cache.run("choose", {"sizes": sizes}, (k_found,), lambda: an.filter_labels(found_labels, cal, *sizes),
                                  f"Choosing the {what} by size", (2, steps))
    else:  # the whole image is one cell
        k_seg, labels = k_found, found_labels
    n_cells = int(labels.max())
    general = s.foci_general

    if segment_only:
        _, (cells, _) = cache.run("cells", {"pairs": [], "dim": "", "only": True}, (k_seg,),
                                  lambda: _cell_base(data, labels, found_labels, n_cells, cal, [], []),
                                  f"Measuring the {what}", (3, steps))
        cells = cells[cells["area"] > 0].reset_index(drop=True)
        return FrameResult(k_seg, cal, s.image.xy_binning, border, labels, [], cells, pd.DataFrame(), remarks,
                           seg_key=k_seg, decon=found, views=views, found=found_labels,
                           segmented_on=_segmented_on(asked, s, info, what))

    for fc in s.foci:
        if fc.channel > data.shape[0]:
            raise ValueError(f"the image has no channel {fc.channel}")

    # the cells grown by the Cell border shift: the foci count for the cell they lie in. Once for all foci
    # channels (growing a large 3D stack takes tens of seconds), and kept for the dashed outline in the viewer.
    out = an.reach(general)
    _, grown = cache.run("grow", {"out": out}, (k_seg,), lambda: an.expand(labels, cal, out),
                         f"Growing the {what} by the cell border shift", (2, steps))

    def one(n, fc):  # one foci channel; the channels are done at the same time

        multi = fc.method == "multi-scale"

        # deconvolution (an option): the foci are detected in the deconvolved image, or only their positions
        # (heights from the raw image), or in the raw image (Detect foci on image: raw). The intensities are always
        # measured in the raw image.
        k_dec, dstack, on = _deconvolved(cache, k_prep, data, info, cal, general, fc, remarks, (3 + 3 * n, steps),
                                         deconvolved, found)

        # the detection image: the deconvolved image (Detect foci on image: deconvolved), or the raw image; with
        # "deconvolved, raw heights" the positions come from the filtered deconvolved image (Fd), the rest from raw
        if dstack is None:
            on = "raw"

        spotiflow = fc.method == "spotiflow"
        stack = data[fc.channel - 1]

        def flat_decon(step):
            return _projection(cache, k_dec, dstack, general.dimension, f"channel {fc.channel}, deconvolved", step)

        def detect(fc=fc, dstack=dstack, on=on):
            step = (3 + 3 * n, steps)
            raw = _projection(cache, k_prep, stack, general.dimension, f"channel {fc.channel}", step)
            dec = flat_decon(step) if dstack is not None else None
            img = dec if on == "deconvolved" else raw
            sigma = an.sigma_px(fc.size, cal, raw.shape[0], general.z_elongation)
            if spotiflow:  # the network finds the foci in the image itself: nothing is filtered before it
                return raw, img, None, None, sigma, None, None
            if not multi:
                F, bg = an.together(lambda: an.spot_filter(img, sigma, fc.filter), lambda: an.background(raw, sigma))
                Fd = an.spot_filter(dec, sigma, fc.filter) if on == "deconvolved, raw heights" else None
                return raw, img, F, bg, sigma, None, Fd
            # multi-scale: the filter at every size, with samples of the response for the noise per size (inside the
            # cells: found in the next stage, so that other cells do not filter again). `smooth` (the image lightly smoothed, without its background) gives the extents.
            sizes = an.scale_sizes(fc.size, fc.size_max)
            lo = an.sigma_px(sizes[0], cal, raw.shape[0], general.z_elongation)
            hi = an.sigma_px(sizes[-1], cal, raw.shape[0], general.z_elongation)
            (F, scale, rnd, samples, per), bg = an.together(
                lambda: an.multiscale_response(img, sizes, cal, general.z_elongation, sampled,
                                               an.match_z(labels, raw.shape[0]) if per_cell else None),
                lambda: an.background_large(raw, hi))
            # the background of the image the extents are grown in (bg, of the raw image, is for the measurements)
            bg_img = bg if img is raw else an.background_large(img, hi)
            smooth = ndi.gaussian_filter(img.astype(np.float32), tuple(0.5 * x for x in lo)) - bg_img
            return raw, img, F, bg, lo, (sizes, scale, samples, per, smooth, rnd, (sampled, 0)), None

        # the noise per cell needs every voxel of the cells at every size: then this stage follows the segmentation
        per_cell = multi and fc.threshold_scope == "per cell"
        planes = stack.shape[0] if general.dimension == "3D" else 1
        sampled = an.sample_step((planes, *stack.shape[1:]), labels, len(an.scale_sizes(fc.size, fc.size_max))) if multi else 0

        def filter_stage(k_prep, k_dec, sampled):
            return {"ch": fc.channel, "dim": general.dimension, "size": fc.size, "filter": fc.filter,
                    "ze": general.z_elongation, "method": fc.method if multi or spotiflow else "", "decon": k_dec or "",
                    "on": on, **({"size_max": fc.size_max, "per_cell": per_cell, "step": sampled} if multi else {})}, (
                (k_prep, k_seg) if per_cell else (k_prep,)) + ((k_dec,) if k_dec else ())

        def from_larger():
            """The result of this stage cut from that of a larger part (zoomed in), or None."""
            if per_cell:  # the noise of cells that are cut by the edge of this part would differ
                return None
            for image_key_l, rows, cols in around or []:
                k_prep_l = stage_key("prepare", prepare_key(s.image) | {"k": "p"}, image_key_l)
                k_dec_l = _foci_decon_key(k_prep_l, info, cal, general, fc) if k_dec else None
                for st in [2 ** i for i in range(12)] if multi else [0]:
                    params, inputs = filter_stage(k_prep_l, k_dec_l, st)
                    larger = cache.get(stage_key("filter", params, *inputs))
                    if larger is None:
                        continue
                    if multi and st > sampled and np.count_nonzero(labels) * (planes if labels.shape[0] == 1 else 1) < 50_000 * st:
                        continue  # too few samples left for the noise
                    return _cut_filtered(larger, rows, cols, stack, dstack, general.dimension == "3D")
            return None

        params, inputs = filter_stage(k_prep, k_dec, sampled)
        cut = from_larger() if around and not cache.has(stage_key("filter", params, *inputs)) else None
        k_det, (raw, img, F, bg, sigma, multi_data, Fd) = cache.run(
            "filter", params, inputs, detect if cut is None else lambda: cut,
            f"Taking channel {fc.channel} as filtered before" if cut is not None else f"Preparing channel {fc.channel}" if spotiflow else
            f"Filtering channel {fc.channel}" + (" at several sizes" if multi else ""), (3 + 3 * n, steps))

        def candidates(fc=fc, raw=img, F=F, sigma=sigma, multi_data=multi_data, Fd=Fd):
            cellmap = an.match_z(grown, raw.shape[0])
            if multi_data is not None:
                sizes, scale, samples, per, _, rnd, (every, first) = multi_data
                cells = an.match_z(labels, raw.shape[0])
                n_img, n_cell = an.multiscale_noise(samples, every, cells, per, first)
                return (cellmap, *an.multiscale_candidates(F, sigma, sizes, scale, rnd, n_img, n_cell, cells, cellmap, cal,
                                                           general.z_elongation, fc.threshold_scope))
            if spotiflow:
                pos, prob = models.spots(raw, cal, fc)
                inside = cellmap[pos[:, 0], pos[:, 1], pos[:, 2]] > 0
                pos, prob = pos[inside], prob[inside]
                return cellmap, 1.0, 0.0, 0.05, pos, prob, cellmap[pos[:, 0], pos[:, 1], pos[:, 2]]
            unit, noise = an.noise_unit(F, an.match_z(labels, raw.shape[0]), fc.threshold_scope)
            floor = noise if fc.threshold_scope == "fixed value" else 1.0
            S = F if fc.threshold_scope == "fixed value" else F / unit
            if Fd is None:
                pos, height, cell = an.find_candidates(S, sigma, floor, cellmap, True)
            else:  # deconvolved, raw heights: the local maxima of the deconvolved image, their height in the raw one
                unit_d, noise_d = an.noise_unit(Fd, an.match_z(labels, raw.shape[0]), fc.threshold_scope)
                fixed = fc.threshold_scope == "fixed value"
                pos, _, cell = an.find_candidates(Fd if fixed else Fd / unit_d, sigma, noise_d if fixed else 1.0,
                                                  cellmap, True)
                height = ndi.maximum_filter(S, size=3)[pos[:, 0], pos[:, 1], pos[:, 2]].astype(np.float32)
                ok = height >= floor
                order = np.argsort(-height[ok], kind="stable")
                pos, height, cell = pos[ok][order], height[ok][order], cell[ok][order]
            if fc.round_only and len(pos):  # not the edge of a bright nucleus or a streak
                ok = an.roundness_map(raw, sigma)[pos[:, 0], pos[:, 1], pos[:, 2]] >= an.ROUND_MIN
                pos, height, cell = pos[ok], height[ok], cell[ok]
            return cellmap, unit, noise, floor, pos, height, cell

        k_cand, (cellmap, unit, noise, floor, pos, height, cell) = cache.run(
            "candidates", {"scope": fc.threshold_scope, "out": an.reach(general), "method": fc.method,
                           "round": fc.round_only and fc.method == "watershed",
                           "model": fc.spotiflow_model if fc.method == "spotiflow" else ""}, (k_det, k_seg),
            candidates, f"Finding foci in channel {fc.channel}"
            + (" (Spotiflow)" if fc.method == "spotiflow" else ""), (4 + 3 * n, steps))

        if fc.method == "spotiflow":
            threshold, height_unit = fc.probability, "probability"
        elif fc.threshold_scope == "fixed value":
            threshold, height_unit = fc.fixed_threshold or 5 * noise, "filtered"
        else:
            threshold, height_unit = fc.sensitivity, "× noise"
        res = ChannelResult(fc.channel, fc.method, noise, threshold, floor, height_unit, pos, height, cell)
        res.raw, res.flat_raw = raw, stack.max(0)
        res.view_keys = {"filtered": k_det, **({"deconvolved": k_dec} if k_dec else {})}
        if dstack is not None:
            res.deconvolved = img if img is not raw else flat_decon((4 + 3 * n, steps))
            res.detected_on = on
            if dstack.shape[0] > 1 and res.deconvolved.shape[0] == 1:
                res.deconvolved_stack = dstack
        if not spotiflow:  # for the viewer (Filtered): no copy, the cache holds the filtered image anyway
            res.filtered = (F, 1.0 if fc.threshold_scope == "fixed value" else unit)
        if only_candidates:
            return res, None

        def extents(fc=fc, F=F, unit=unit, pos=pos, height=height, cell=cell, cellmap=cellmap, raw=raw, bg=bg,
                    threshold=threshold, multi_data=multi_data):
            if spotiflow:  # how far each focus reaches is found in the filtered image, as for the watershed method
                def outline():
                    F, bg = an.together(lambda: an.spot_filter(img, sigma, fc.filter), lambda: an.background(raw, sigma))
                    return F / an.noise_unit(F, an.match_z(labels, raw.shape[0]), fc.threshold_scope)[1], bg
                _, (S, bg) = cache.run("filter", {"size": fc.size, "filter": fc.filter, "scope": fc.threshold_scope,
                                                  "ze": general.z_elongation, "for": "outlines"}, (k_det, k_seg), outline,
                                       f"Outlining and measuring the foci of channel {fc.channel}", (5 + 3 * n, steps))
            elif multi_data is None:
                S = F / unit
            if multi_data is not None:  # each focus down to half of its own height in the image itself
                S, level, half = multi_data[4], 0.0, True
            elif spotiflow:
                level, half = 1.0, True
            else:
                half = fc.extent == "half maximum"
                level = (threshold / unit if fc.threshold_scope == "fixed value" else threshold) if not half else 0.0
            lab, kept = an.foci_extents(S, pos, height >= threshold, cell, cellmap, level, half, fc.min_size,
                                        fc.max_size)
            table = an.measure_foci(lab, raw, bg, cal)
            table["cell"], table["height"] = cell[kept], height[kept]
            table["cell_signal"] = an.cell_signal(raw, cellmap)  # per cell 0..n: for the intensity fraction in foci
            if multi_data is not None:  # the size at which each focus stood out most
                sizes, scale = multi_data[0], multi_data[1]
                p = pos[kept]
                table["detected_size"] = np.asarray(sizes, float)[scale[p[:, 0], p[:, 1], p[:, 2]]] if len(p) else np.zeros(0)
            return lab, kept, table

        k_ext, (res.labels, res.kept, res.table) = cache.run(
            "extents", {"thr": threshold, "extent": fc.extent, "min": fc.min_size, "max": fc.max_size},
            (k_cand,), extents, f"Outlining and measuring the foci of channel {fc.channel}", (5 + 3 * n, steps))
        return res, k_ext

    if len(s.foci) > 1:
        with ThreadPoolExecutor(len(s.foci), thread_name_prefix="channel") as pool:
            done = list(pool.map(one, range(len(s.foci)), s.foci))
    else:
        done = [one(n, fc) for n, fc in enumerate(s.foci)]
    channels = [d[0] for d in done]
    keys = [k_seg, *(d[1] for d in done if d[1])]

    if only_candidates:
        empty = pd.DataFrame()
        return FrameResult("", cal, s.image.xy_binning, border, labels, channels, empty, empty, remarks,
                           grown=grown, grown_by=out, decon=found, seg_key=k_seg, views=views, found=found_labels,
                       segmented_on=_segmented_on(asked, s, info, what))

    pairs = [c.channel for c in channels] if s.colocalization.enabled else []
    _, base = cache.run("cells", {"pairs": pairs, "dim": general.dimension}, (k_seg,),
                        lambda: _cell_base(data, labels, found_labels, n_cells, cal, channels, pairs),
                        "Measuring the cells", (steps - 1, steps))

    def tables():
        return _tables(data, base, labels, n_cells, cal, channels, s)

    key, (cells, foci) = cache.run("tables", asdict(s.colocalization),
                                   tuple(keys), tables, "Making the tables", (steps, steps))
    remarks = remarks + saturation_notes(foci, data.dtype)
    return FrameResult(key, cal, s.image.xy_binning, border, labels, channels, cells, foci, remarks,
                       grown=grown, grown_by=out, decon=found, seg_key=k_seg, views=views, found=found_labels,
                       segmented_on=_segmented_on(asked, s, info, what))


def saturation_notes(foci: pd.DataFrame, dtype) -> list[str]:
    """Per foci channel of an image: a note when more than a fifth of its foci reach the highest gray value
    (once per image rather than per cell: in 8-bit images that is often almost every cell)."""
    if not np.issubdtype(dtype, np.integer) or not len(foci) or "peak" not in foci:
        return []
    top = np.iinfo(dtype).max
    out = []
    for c, g in foci.groupby("channel"):
        share = float((g["peak"] >= top).mean())
        if share > 0.2:
            out.append(f"saturated foci in channel {int(c)}: {round(100 * share)} % reach the highest gray value "
                       "(the counts are fine, their intensities are not)")
    return out


def _cell_base(data, labels, found, n, cal, channels: list[ChannelResult], pairs: list[int]):
    """What does not depend on the foci: position, size and intensities per cell, Pearson per channel pair. found: all
    objects, also those left out by size or at the edge, which are not background."""
    foot = labels.max(0)
    area = an.per_label(foot, None, n)
    yy, xx = np.nonzero(foot)
    li = foot[yy, xx]
    cells = pd.DataFrame({"cell": np.arange(1, n + 1)})
    k = np.maximum(area[1:], 1)
    cells["x"] = np.bincount(li, weights=xx, minlength=n + 1)[1:] / k * cal.pixel_size
    cells["y"] = np.bincount(li, weights=yy, minlength=n + 1)[1:] / k * cal.pixel_size
    cells["area"] = area[1:] * cal.pixel_size**2
    vox = an.per_label(labels, None, n)[1:]
    if labels.shape[0] > 1:
        cells["volume"] = vox * cal.voxel(labels.shape[0])
    edge = np.zeros(n + 1, bool)
    if foot.min() == 0:  # not when the whole image is the one cell
        edge[np.unique(np.concatenate([foot[0], foot[-1], foot[:, 0], foot[:, -1]]))] = True
    for c in range(data.shape[0]):
        if labels.shape[0] == 1:
            plane = data[c].mean(0, dtype=np.float32)[None] if data.shape[1] > 1 else data[c]
            cells[f"mean_ch{c + 1}"] = an.per_label(labels, plane, n)[1:] / k
            cells[f"background_ch{c + 1}"] = an.outside_level(plane, found)
        else:
            cells[f"mean_ch{c + 1}"] = an.per_label(labels, data[c], n)[1:] / np.maximum(vox, 1)
            cells[f"background_ch{c + 1}"] = an.outside_level(data[c], found)
    by_channel = {c.channel: c for c in channels}
    for a, b in combinations(pairs, 2):
        ra, rb = by_channel[a].raw, by_channel[b].raw
        cells[f"pearson_ch{a}_ch{b}"] = an.pearson_per_cell(ra, rb, an.match_z(labels, ra.shape[0]), n)[1:]
    return cells, edge[1:]


def _tables(data, base, labels, n, cal, channels: list[ChannelResult], s: Settings):
    """The table per cell and the table per focus of one frame."""
    cells = base[0].copy()
    flags = [["on edge"] if e else [] for e in base[1]]
    # size much off the typical cell of this frame (from 5 cells on): two nuclei found as one, or debris
    area = cells["area"].to_numpy()
    if n >= 5:
        med = np.median(area)
        for i in np.flatnonzero(area > 2 * med):
            flags[i].append("much larger than the others (merged?)")
        for i in np.flatnonzero(area < 0.4 * med):
            flags[i].append("much smaller than the others (debris?)")

    parts = []
    for res in channels:
        t, c = res.table, res.channel
        cnt = np.bincount(t["cell"], minlength=n + 1)[1:n + 1]
        cells[f"foci_ch{c}"] = cnt
        for name, col in (("intensity", "integrated"), ("size", "size")):
            cells[f"foci_ch{c}_total_{name}"] = np.bincount(t["cell"], weights=t[col], minlength=n + 1)[1:n + 1]
        cells[f"foci_ch{c}_mean_size"] = np.where(cnt > 0, cells[f"foci_ch{c}_total_size"] / np.maximum(cnt, 1), np.nan)
        cells[f"foci_ch{c}_mean_intensity"] = np.where(cnt > 0, cells[f"foci_ch{c}_total_intensity"] / np.maximum(cnt, 1), np.nan)
        if "cell_signal" in t:  # the intensity fraction in foci: always (costs nothing)
            sig = np.zeros(n + 1)
            got = np.asarray(t["cell_signal"], float)[:n + 1]
            sig[:len(got)] = got
            whole = sig[1:n + 1]
            cells[f"foci_ch{c}_intensity_fraction"] = np.where(whole > 0, cells[f"foci_ch{c}_total_intensity"] / np.maximum(whole, 1e-12), np.nan)
        if n >= 5:  # far more foci than the typical cell: robustly above the rest, and at least twice the median
            med = np.median(cnt)
            mad = 1.4826 * np.median(np.abs(cnt - med))
            for i in np.flatnonzero((cnt > 2 * med) & (cnt > med + 4 * max(mad, 1.0))):
                flags[i].append(f"many foci in channel {c}")
        df = pd.DataFrame({"cell": t["cell"], "channel": c, "focus": np.arange(1, len(t["cell"]) + 1)})
        for col in ("x", "y", "z", "size", "detected_size", "voxels", "mean", "peak", "integrated", "height"):
            if col in t:  # detected_size: multi-scale only
                df[col] = t[col]
        parts.append(df)

    co = s.colocalization
    if co.enabled and len(channels) > 1:
        rng = np.random.default_rng(1)
        for (i, a), (j, b) in combinations(enumerate(channels), 2):
            ta, tb = a.table, b.table
            xyz_a, xyz_b = (np.column_stack([t["x"], t["y"], t["z"]]) for t in (ta, tb))
            with_b, with_a = an.colocalize(a.labels, b.labels, xyz_a, xyz_b, co.method, co.min_overlap,
                                           co.max_distance)
            parts[i][f"with_ch{b.channel}"], parts[j][f"with_ch{a.channel}"] = with_b, with_a
            pair = f"ch{a.channel}_ch{b.channel}"
            both = np.bincount(ta["cell"], weights=with_b, minlength=n + 1)[1:n + 1]
            both_b = np.bincount(tb["cell"], weights=with_a, minlength=n + 1)[1:n + 1]
            na, nb = cells[f"foci_ch{a.channel}"].to_numpy(), cells[f"foci_ch{b.channel}"].to_numpy()
            cells[f"coloc_{pair}"] = both.astype(int)
            cells[f"fraction_ch{a.channel}_with_ch{b.channel}"] = np.where(na > 0, both / np.maximum(na, 1), np.nan)
            cells[f"fraction_ch{b.channel}_with_ch{a.channel}"] = np.where(nb > 0, both_b / np.maximum(nb, 1), np.nan)
            raw_a, raw_b = a.raw, b.raw
            cm = an.match_z(labels, raw_a.shape[0])
            # Manders: share of the foci intensity of one channel that lies inside foci of the other
            for (p, q, rp, tp) in ((a, b, raw_a, ta), (b, a, raw_b, tb)):
                m = p.labels > 0
                cell_of = np.concatenate([[0], tp["cell"]])[p.labels[m]]
                w = rp[m].astype(np.float64)
                tot = np.bincount(cell_of, weights=w, minlength=n + 1)[1:n + 1]
                ins = np.bincount(cell_of, weights=w * (q.labels[m] > 0), minlength=n + 1)[1:n + 1]
                cells[f"manders_ch{p.channel}_in_ch{q.channel}"] = np.where(tot > 0, ins / np.maximum(tot, 1e-12), np.nan)
            if co.chance_repeats > 0:
                cells[f"chance_ch{a.channel}_with_ch{b.channel}"] = _chance(cm, cal, ta, tb, xyz_a, co, n, rng)
                cells[f"chance_ch{b.channel}_with_ch{a.channel}"] = _chance(cm, cal, tb, ta, xyz_b, co, n, rng)
    cells["check"] = ["; ".join(f) for f in flags]
    foci = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    return cells, foci


def _chance(cm, cal, ta, tb, xyz_a, co, n, rng) -> np.ndarray:
    from scipy import ndimage as ndi
    out = np.full(n, np.nan)
    dim3 = cm.shape[0] > 1

    def radius(size):
        return (3 * size / (4 * np.pi)) ** (1 / 3) if dim3 else np.sqrt(size / np.pi)

    rb = float(np.median(radius(tb["size"]))) if len(tb["size"]) else 0.0
    for i, sl in enumerate(ndi.find_objects(cm), start=1):
        ia, nb = np.flatnonzero(ta["cell"] == i), int((tb["cell"] == i).sum())
        if sl is None or ia.size == 0 or nb == 0:
            continue
        z, y, x = np.nonzero(cm[sl] == i)
        vox = np.column_stack([(x + sl[2].start) * cal.pixel_size, (y + sl[1].start) * cal.pixel_size,
                               (z + sl[0].start) * (cal.z_spacing if dim3 else 0)])
        r = np.full(ia.size, co.max_distance) if co.method == "centroid distance" else radius(ta["size"][ia]) + rb
        out[i - 1] = an.chance_colocalization(xyz_a[ia], r, nb, vox, co.chance_repeats, rng)
    return out
