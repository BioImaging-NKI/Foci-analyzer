"""Analyze all images of the experiment and keep the tables.

The results folder holds `cells.csv` (one row per cell and frame), `foci.csv` (one row per focus),
`settings.toml` and `run.json`. Files are written under a temporary name and then renamed, so an interrupted
run never leaves a half-written table.

Per image, the results folder also keeps
- `.parts`: its tables, with what they depend on (the settings, the image file, the cells removed by hand, the
  version). A run takes over an image whose tables still fit, so a run that was stopped or crashed continues where
  it was, and a run with the same settings again is done at once.
- `.segmentation`: its nuclei or cells, with what they depend on (the image file and the settings of Image and
  Segmentation). A run with other foci settings uses them instead of segmenting again.

An analysis has a name and grows: analyzing some images with its settings adds them to it (its tables always hold
all its images, not only the last ones analyzed). The results folder holds the latest analysis; the others are in
`previous analyses/<name>`, each with its tables, settings, run.json and its `.viewer` store, so they can still be
opened, compared and shown in the viewer. Analyzing with other settings either updates the latest analysis (its
images analyzed again) or starts a new one (the latest moves to `previous analyses`); the window asks which.
"""

from __future__ import annotations

import hashlib
import json
import multiprocessing
import os
import re
import shutil
import threading
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__, config, curation, export, files, gpu, models, pipeline, report, tracking
from .experiment import ImageEntry
from .io import read_image
from .stages import StageCache

WORKERS = 0  # images analyzed at the same time; 0 = chosen from the number of CPU processors (Preferences page)


@dataclass
class Progress:
    running: bool = False
    done: int = 0
    total: int = 0
    current: str = ""
    errors: list[str] = field(default_factory=list)
    failed: list[dict] = field(default_factory=list)  # the images of errors: {"image", "problems"}, for the window
    stop: bool = False
    finished: float = 0.0
    reused: int = 0  # images whose tables of an earlier run still fit (taken over, not analyzed)
    started: float = 0.0
    # of the images being analyzed: what they are doing ("frame 3 of 20", "tracking…") and how far they are (0–1)
    steps: dict = field(default_factory=dict)

    def step(self, image: str, text: str, part: float, cache=None) -> None:
        """`cache`: the stage cache of that image, whose stage being computed is shown after the text."""
        old = self.steps.get(image)
        self.steps[image] = (text, max(0.0, min(1.0, part)), cache or (old[2] if old else None))

    @staticmethod
    def _live(text: str, cache) -> str:
        """The text of an image with what it computes now (from its stage cache): "frame 2 of 9 · Deconvolving…"."""
        now = cache.now if cache is not None else None
        if not now:
            return text
        note = now[1]
        if cache.part is not None:
            waits = cache.part[1] == models.WAITING
            note += f" ({models.WAITING})" if waits else f" {round(100 * cache.part[0])}%"
        return f"{text} · {note}" if text else note

    def left(self) -> float | None:
        """Seconds until the run is done, from the time the analyzed images took so far (None before the first
        image, or the first part of a time-lapse, is done)."""
        new = self.done - self.reused + sum(p for _, p, _ in list(self.steps.values()))
        if not self.running or new < 0.05 or not self.started:
            return None
        return max(0.0, (time.time() - self.started) / new * (self.total - self.reused) - (time.time() - self.started))

    def to_dict(self) -> dict:
        steps = list(self.steps.items())
        return {"running": self.running, "done": self.done, "total": self.total, "current": self.current,
                "errors": self.errors, "failed": self.failed, "finished": self.finished, "reused": self.reused, "left": self.left(),
                "part": sum(p for _, (_, p, _) in steps),
                "steps": [f"{name}: {live}" if len(steps) > 1 else live
                          for name, live in ((n, self._live(t, c)) for n, (t, _, c) in steps) if live]}


def _replace(path: Path, write) -> None:
    tmp = path.with_name(path.name + ".tmp")
    write(tmp)
    files.replace(tmp, path)


def _hash(text: str) -> str:
    return hashlib.sha1(text.encode()).hexdigest()[:16]


def _file(entry: ImageEntry) -> list:
    """What says the image file is the same one: path, series, size and change time."""
    try:
        st = os.stat(entry.path)
    except OSError:
        return [entry.path, entry.series, None]
    return [entry.path, entry.series, st.st_size, st.st_mtime_ns]


def _fingerprint(*parts) -> str:
    return _hash(json.dumps([__version__, *parts], sort_keys=True, default=str))


def image_stamp(entry: ImageEntry, removed: pd.DataFrame) -> list[str]:
    """What says that the result of an image is still that of the image as it is: [the file, the cells removed
    from it by hand]. Kept per image in run.json; when one differs, the image is out of date in its analysis."""
    mine = removed[removed["image"] == entry.id][curation.COLUMNS[1:]].astype(float).to_numpy().tolist()
    return [_hash(json.dumps(_file(entry), default=str)), _hash(json.dumps(mine))]


def part_fingerprint(entry: ImageEntry, s: config.Settings, removed: pd.DataFrame, labels: bool, images) -> str:
    """What the tables of an image depend on: when it is the same, an earlier analysis of the image still holds."""
    mine = removed[removed["image"] == entry.id][curation.COLUMNS[1:]].astype(float).to_numpy().tolist()
    return _fingerprint(config.settings_key(s), _file(entry), mine, bool(labels), images or False)


def segmentation_fingerprint(entry: ImageEntry, s: config.Settings, made: str = "") -> str | None:
    """What the nuclei or cells of an image depend on (None: not kept, as labels from files are read anyway): the
    settings of Image and of the chosen method, not the sizes to keep (all objects found are kept). made: as an earlier
    version made it, so that segmentations kept then are still found: "b26" (up to 2.0.0b26, with the sizes) or "b18"
    (up to 2.0.0b18, with all settings of Nuclei / cells, those of other methods too)."""
    if s.segmentation.method == "labels from file" or not (s.image.cell_channel or s.image.nuclei_channel):
        return None
    seg = (config.to_dict(s)["segmentation"] if made == "b18" else pipeline.segmentation_key(s) if made == "b26"
           else {"all sizes": pipeline.finding_key(s)})
    return _fingerprint(config.image_key(s.image), seg, _file(entry), _network(s))


def find_segmentation(folder: str | Path, entry: ImageEntry, s: config.Settings) -> tuple[list, list, str] | None:
    """The kept nuclei or cells of an image that fit these settings, or None: labels per frame, notes per frame, and ""
    when these are all objects found, else (kept by an earlier version) the sizes they were chosen by."""
    if not folder:
        return None
    for made in ("", "b26", "b18"):
        fp = segmentation_fingerprint(entry, s, made)
        found = load_segmentation(folder, entry.id, fp) if fp else None
        if found:
            return *found, pipeline.chosen_by(s) if made else ""
    return None


def _network(s: config.Settings) -> list:
    """The network that segments, with its versions (an upgrade from the Preferences page can change the result)."""
    method = s.segmentation.method
    if method not in ("cellpose", "stardist", "instanseg"):
        return []
    try:
        op = models.network_of(method, s.segmentation.model)
        py = models.python_for(op)
        return [op, py, models._versions_in(py) if py else {}, models.USE_GPU]
    except OSError:
        return [method]


def _part_paths(folder: str | Path, image_id: str) -> tuple[Path, Path, Path]:
    base = Path(folder) / ".parts" / _hash(image_id)
    return base.with_suffix(".json"), base.with_suffix(".cells.tsv"), base.with_suffix(".foci.tsv")


def load_part(folder: str | Path, entry: ImageEntry, fingerprint: str):
    """The tables of an earlier analysis of the image when they still fit (else None)."""
    head, cells_p, foci_p = _part_paths(folder, entry.id)
    try:
        info = json.loads(head.read_text(encoding="utf-8"))
        if info.get("fingerprint") != fingerprint or not export.store_path(folder, entry.id).is_file():
            return None
        cells = pd.read_csv(cells_p, sep="\t")
        try:
            foci = pd.read_csv(foci_p, sep="\t")
        except pd.errors.EmptyDataError:
            foci = pd.DataFrame()
    except (OSError, ValueError, KeyError):
        return None
    for df in (cells, foci):  # the condition may have another name now
        for col, value in (("condition", entry.condition), ("image", entry.name), ("folder", entry.folder)):
            if col in df:
                df[col] = value
    if "path" in cells:
        cells["path"] = entry.id
    return cells, foci, info["meta"]


def save_part(folder: str | Path, entry: ImageEntry, fingerprint: str, cells, foci, meta) -> None:
    head, cells_p, foci_p = _part_paths(folder, entry.id)
    head.parent.mkdir(parents=True, exist_ok=True)
    _replace(cells_p, lambda p: cells.to_csv(p, sep="\t", index=False))
    _replace(foci_p, lambda p: foci.to_csv(p, sep="\t", index=False))
    # the head last: it says the tables are complete
    _replace(head, lambda p: p.write_text(json.dumps({"fingerprint": fingerprint, "image": entry.id, "meta": meta}),
                                          encoding="utf-8"))


def _seg_path(folder: str | Path, image_id: str) -> Path:
    return Path(folder) / ".segmentation" / (_hash(image_id) + ".npz")


def load_segmentation(folder: str | Path, image_id: str, fingerprint: str) -> tuple[list, list] | None:
    """The labels per frame and the notes of an earlier segmentation of the image, when it still fits."""
    try:
        with np.load(_seg_path(folder, image_id)) as f:
            meta = json.loads(bytes(f["meta"]).decode())
            if meta["fingerprint"] != fingerprint:
                return None
            return [f[f"f{t}"].astype(np.int32) for t in range(meta["frames"])], meta["notes"]
    except (OSError, ValueError, KeyError):
        return None


def has_segmentation(folder: str | Path, image_id: str, fingerprint: str) -> bool:
    """Whether a segmentation with this fingerprint is kept (without reading its labels)."""
    try:
        with np.load(_seg_path(folder, image_id)) as f:
            return json.loads(bytes(f["meta"]).decode())["fingerprint"] == fingerprint
    except (OSError, ValueError, KeyError):
        return False


def save_segmentation(folder: str | Path, image_id: str, fingerprint: str, labels: list, notes: list) -> None:
    path = _seg_path(folder, image_id)
    path.parent.mkdir(parents=True, exist_ok=True)
    arrays = {f"f{t}": export._small(lab) for t, lab in enumerate(labels)}
    arrays["meta"] = np.frombuffer(json.dumps({"fingerprint": fingerprint, "frames": len(labels),
                                               "notes": notes}).encode(), np.uint8)
    tmp = path.with_suffix(".tmp.npz")
    np.savez_compressed(tmp, **arrays)
    files.replace(tmp, path)


def analyze_image(entry: ImageEntry, s: config.Settings, compute_lock: threading.Lock | None = None,
                  folder: str | None = None, labels: bool = False, images: bool | str = False, step=None):
    """The tables of one image (all frames), with the columns that say where a row comes from.

    With a results `folder`: the label images and candidates go to its store (`.viewer`), so the viewer can show
    the result later without analyzing again; `labels` also writes label TIFFs, `images` the image as an ImageJ
    TIFF with the outlines as overlay. `step(text, part, cache)`: how far it is, for the progress (a time-lapse takes long).
    """
    step = step or (lambda text, part, cache=None: None)
    cache = StageCache(keep=24)
    step("reading the image", 0.0, cache)  # then the stage being computed is shown (cache.now)
    data, info = read_image(entry.path, entry.series)
    s = pipeline.for_image(s, info)  # the automatic projection filled in
    info = pipeline.calibrated(info, s)  # a Z spacing entered in the Image settings
    step("", 0.0)
    tracked = info.frames > 1 and s.timelapse.tracking != "off"
    share = 0.85 if tracked else 1.0  # of the time: the frames; the rest: tracking
    cells, foci, cell_labels, frames, results = [], [], [], [], []
    ch = s.image.cell_channel or s.image.nuclei_channel
    remark = ""
    removed = curation.load(folder)  # cells removed by hand in the viewer
    seg_print = segmentation_fingerprint(entry, s) if folder else None
    known = find_segmentation(folder, entry, s) if seg_print else None
    if known and len(known[0]) != info.frames:
        known = None
    lab_by = known[2] if known else ""
    segs, seg_notes = [], []
    for t in range(info.frames):
        if info.frames > 1:
            step(f"frame {t + 1} of {info.frames}", share * t / info.frames)
        lab = known[0][t] if known else None
        if compute_lock:
            if compute_lock.locked():  # the viewer is analyzing (Analysis preview): this one waits for it
                step(f"{f'frame {t + 1} of {info.frames} · ' if info.frames > 1 else ''}waiting until the "
                     "viewer is done", share * t / info.frames)
            with compute_lock:
                step(f"frame {t + 1} of {info.frames}" if info.frames > 1 else "", share * t / info.frames)
                r = pipeline.analyze_frame(cache, f"{entry.path}|{t}", data[t], info, s, labels=lab, labels_by=lab_by)
        else:
            r = pipeline.analyze_frame(cache, f"{entry.path}|{t}", data[t], info, s, labels=lab, labels_by=lab_by)
        if known:  # what the segmentation said about itself (the diameter Cellpose found)
            r.remarks[:0] = [n for n in known[1][t] if n not in r.remarks]
        else:
            segs.append(r.found)
            seg_notes.append([n for n in r.remarks if n.startswith(("nuclei: ", "cells: "))])
        r = curation.apply(r, curation.points(removed, entry.id, t))
        for df, out in ((r.cells, cells), (r.foci, foci)):
            df = df.copy()
            df.insert(0, "frame", t + 1)
            out.append(df)
        cell_labels.append(r.labels)
        if folder:
            results.append(r)
        if ch and s.timelapse.tracking == "trackastra":
            frames.append(data[t, ch - 1].max(0))
    cells, foci = pd.concat(cells, ignore_index=True), pd.concat(foci, ignore_index=True)
    if tracked:
        how = "Trackastra" if s.timelapse.tracking == "trackastra" else "overlap"
        step(f"tracking the cells ({how})", share)

        def tracking_step(done, total, text=""):
            step(f"tracking the cells ({how}){': ' + text if text else ''}", share + (1 - share) * done / max(total, 1))
        remark = tracking.add_tracks(cells, foci, cell_labels, s.timelapse, frames or None, tracking_step)
    remark = "; ".join(x for x in [remark, *pipeline.saturation_notes(foci, data.dtype)] if x)
    for df in (cells, foci):
        for i, (col, value) in enumerate((("condition", entry.condition), ("image", entry.name),
                                          ("folder", entry.folder))):
            df.insert(i, col, value)
    cells["path"] = entry.id
    if folder:
        if info.frames > 1:
            step("saving the outlines for the viewer", 1.0)
        if seg_print and not known:
            try:
                save_segmentation(folder, entry.id, seg_print, segs, seg_notes)
            except OSError:
                pass  # only a help for the next run
        export.save_store(export.store_path(folder, entry.id), results)
        base = export.safe_name(f"{entry.condition}_{entry.name}")
        if labels:
            tracks = None
            if "track" in cells and cells["track"].notna().any():
                tracks = {t: dict(zip(g["cell"].astype(int), g["track"].fillna(0).astype(int), strict=True))
                          for t, g in ((f - 1, g) for f, g in cells.groupby("frame"))}
            export.save_labels(Path(folder) / "labels", base, results, tracks)
        if images:
            foci_rows = {t: foci[foci["frame"] == t + 1] for t in range(len(results))}
            for t, rr in enumerate(results):
                rr.foci = foci_rows[t]
            colors = export.default_colours(info.channels, s.image.nuclei_channel, s.image.cell_channel,
                                             info.colors if images != "fa" else None)
            export.write_imagej(Path(folder) / "images" / f"{base}.zip", data, info, dict(enumerate(results)), colors)
    decon = pipeline.deconvolution_rows(info, s, results[0]) if results else []
    if folder and images:
        psf_file = export.save_psfs(Path(folder) / "images", decon, info.slices)
        for row in decon:
            if "decon_id" in row:
                row["psf_file"] = psf_file
    meta = {"unit": info.unit, "pixel_size": r.cal.pixel_size, "frames": info.frames, "slices": info.slices,
            "frame_interval": info.frame_interval, "remark": remark}
    if info.slices > 1:
        meta["z_spacing"] = r.cal.z_spacing
        meta["z_spacing_from"] = ("Image settings" if info.z_entered else "file" if info.z_spacing
                                  else "not known: taken equal to the pixel size")
    if decon:
        meta["deconvolution"] = decon
    return cells, foci, meta


EARLIER = "previous analyses"
RUN_FILES = ("cells.tsv", "foci.tsv", "cells.csv", "foci.csv", "tracks.tsv", "tracks.csv", "deconvolution.tsv",
             "settings.toml", "run.json", ".viewer")
MONTHS = ("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")


def normal_settings(meta: dict) -> dict:
    """meta with its settings as the settings of this version: a setting added since (with its default) does not
    make an analysis made before look as if it had other settings."""
    if isinstance(meta.get("settings"), dict):
        try:
            meta["settings"] = config.to_dict(config.from_dict(meta["settings"]))
        except (ValueError, TypeError, KeyError):
            pass
    return meta


def read_meta(folder: str | Path) -> dict:
    try:
        meta = json.loads((Path(folder) / "run.json").read_text(encoding="utf-8"))
        return normal_settings(meta) if isinstance(meta, dict) else {}
    except (OSError, ValueError):
        return {}


def short_when(when: str | None) -> str:
    """"2026-12-09 14:30" → "9 Dec 14:30" (with the year when it is not this year)."""
    try:
        d, hm = str(when).split(" ")[:2]
        y, m, day = (int(x) for x in d.split("-"))
        return f"{day} {MONTHS[m - 1]}{'' if y == int(time.strftime('%Y')) else f' {y}'} {hm}"
    except (ValueError, IndexError):
        return str(when or "?")


def analysis_name(meta: dict, folder: str | Path | None = None) -> str:
    """The name of an analysis: the one given to it, else (made before 2.0.0b20) its date and time."""
    if meta.get("name"):
        return str(meta["name"])
    if meta.get("when"):
        return short_when(meta.get("created") or meta["when"])
    return Path(folder).name if folder else "analysis"


def folder_name(name: str) -> str:
    """A folder name for an analysis name: without the characters a file name cannot have."""
    out = " ".join(re.sub(r'[<>:"/\\|?*\x00-\x1f]+', " ", name).split()).strip(" .")
    return out[:80] or "analysis"


def _free(dest: Path) -> Path:
    k, base = 2, dest
    while dest.exists():
        dest, k = base.with_name(f"{base.name} ({k})"), k + 1
    return dest


def _move_run(src: Path, dest: Path) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    for name in RUN_FILES:
        if (src / name).exists():
            os.replace(src / name, dest / name)


def archive_previous(folder: str | Path, s: config.Settings | None = None, always: bool = False) -> Path | None:
    """Move the latest analysis in `folder` to `previous analyses/<its name>`: always, or (the default) when it
    used other settings than `s` (with the same settings it grows instead). Returns where it went, or None."""
    folder = Path(folder)
    meta = read_meta(folder)
    if not meta or (not always and s is not None and meta.get("settings") == config.to_dict(s)):
        return None
    if meta.get("name"):
        stem = folder_name(meta["name"])
    else:
        stem = str(meta.get("when") or time.strftime("%Y-%m-%d %H:%M")).replace(":", ".")
    dest = _free(folder / EARLIER / stem)
    _move_run(folder, dest)
    return dest


def activate(folder: str | Path, path: str | Path) -> None:
    """Make a previous analysis (in `previous analyses`) the latest one again, to add images to it: the latest
    analysis takes its place in `previous analyses`."""
    folder, path = Path(folder), Path(path)
    if path.resolve() == folder.resolve():
        return
    if path.parent.resolve() != (folder / EARLIER).resolve() or not (path / "run.json").is_file():
        raise ValueError(f"{path} is not a previous analysis of {folder}")
    archive_previous(folder, always=True)
    _move_run(path, folder)
    try:
        path.rmdir()
    except OSError:
        pass  # other files in it (made by the user): left


def rename(folder: str | Path, path: str | Path, name: str) -> Path:
    """Give an analysis another name (a previous one: its folder too). Returns where it is now."""
    name, path = " ".join(str(name).split()), Path(path)
    if not name:
        raise ValueError("an analysis needs a name")
    meta = read_meta(path)
    if not meta:
        raise ValueError(f"{path} holds no analysis")
    meta["name"] = name
    _replace(path / "run.json", lambda p: p.write_text(json.dumps(meta, indent=1), encoding="utf-8"))
    if path.parent.name == EARLIER and path.resolve() != Path(folder).resolve() and folder_name(name) != path.name:
        dest = _free(path.parent / folder_name(name))
        path.rename(dest)
        return dest
    return path


def delete(folder: str | Path, path: str | Path) -> list[str]:
    """Delete a previous analysis (in `previous analyses` of the results folder `folder`) from the disk: its tables,
    settings, run.json and outlines (.viewer), then its folder. Files of others in that folder are left, with the
    folder; their names are returned. The latest analysis cannot be deleted here."""
    folder, path = Path(folder), Path(path)
    if path.resolve() == folder.resolve():
        raise ValueError("the latest analysis cannot be deleted; only previous analyses can")
    if path.parent.resolve() != (folder / EARLIER).resolve() or not (path / "run.json").is_file():
        raise ValueError(f"{path} is not a previous analysis of {folder}")
    for name in RUN_FILES:
        p = path / name
        if p.is_dir():
            shutil.rmtree(p)
        elif p.exists():
            p.unlink()
    left = sorted(p.name for p in path.iterdir())
    if not left:
        path.rmdir()
        try:
            path.parent.rmdir()  # the last previous analysis: no empty folder `previous analyses`
        except OSError:
            pass
    return left


def new_name(folder: str | Path) -> str:
    """A name for a new analysis: "Analysis n", the first n that is not taken in the results folder."""
    taken = {r["name"].lower() for r in runs(folder)} if folder else set()
    n = len(taken) + 1
    while f"analysis {n}" in taken:
        n += 1
    return f"Analysis {n}"


def runs(folder: str | Path) -> list[dict]:
    """The analyses of the results folder, the latest first, then the previous ones (newest first): path, name,
    when, version, images (how many), ids (which), settings."""
    folder = Path(folder)
    out = []
    for path in [folder, *(folder / EARLIER).glob("*")]:
        meta = read_meta(path)
        if not meta:
            continue
        out.append({"path": str(path), "last": path == folder, "when": meta.get("when"), "version": meta.get("version"),
                    "name": analysis_name(meta, path), "created": meta.get("created") or meta.get("when"),
                    "images": len(meta.get("images") or {}), "ids": list(meta.get("images") or {}),
                    "settings": meta.get("settings") or {},
                    "errors": len(meta.get("failed") or {}) or len(meta.get("errors") or [])})
    out[1 if out and out[0]["last"] else 0:] = sorted(out[1 if out and out[0]["last"] else 0:],
                                                       key=lambda r: str(r["when"] or ""), reverse=True)
    return out


class Results:
    """The tables of a run (the last one, or one opened on the Results page), in memory and in its folder."""

    def __init__(self):
        self.cells, self.foci, self.meta = pd.DataFrame(), pd.DataFrame(), {}
        self.folder: str = ""  # where the tables were read from (an earlier run: its folder in `earlier runs`)

    def load(self, folder: str | Path) -> bool:
        folder = Path(folder)
        try:
            self.meta = normal_settings(json.loads((folder / "run.json").read_text(encoding="utf-8")))
            ext, sep = (".tsv", "\t") if (folder / "cells.tsv").is_file() else (".csv", ",")
            self.cells = pd.read_csv(folder / f"cells{ext}", sep=sep, keep_default_na=True)
            self.cells["check"] = self.cells["check"].astype(object).fillna("") if "check" in self.cells else ""
            try:
                self.foci = pd.read_csv(folder / f"foci{ext}", sep=sep)
            except pd.errors.EmptyDataError:
                self.foci = pd.DataFrame()
        except (OSError, ValueError, KeyError):
            return False
        self.folder = str(folder)
        return True

    def save(self, folder: str | Path, s: config.Settings) -> None:
        folder = Path(folder)
        folder.mkdir(parents=True, exist_ok=True)
        _replace(folder / "cells.tsv", lambda p: self.cells.to_csv(p, sep="\t", index=False))
        _replace(folder / "foci.tsv", lambda p: self.foci.to_csv(p, sep="\t", index=False))
        _replace(folder / "settings.toml", lambda p: config.save(s, p))
        _replace(folder / "run.json", lambda p: p.write_text(json.dumps(self.meta, indent=1), encoding="utf-8"))
        if "track" in self.cells and (self.cells["track"].fillna(0) > 0).any():  # a tracked time-lapse: a row per track
            from . import timelapse
            intervals = {k: i.get("frame_interval") for k, i in (self.meta.get("images") or {}).items()
                         if isinstance(i, dict) and i.get("frame_interval")}
            tracks = timelapse.track_table(self.cells, intervals or None)
            _replace(folder / "tracks.tsv", lambda p: tracks.to_csv(p, sep="\t", index=False))
        decon = deconvolution_table(self.meta, self.cells)
        if len(decon):
            _replace(folder / "deconvolution.tsv", lambda p: decon.to_csv(p, sep="\t", index=False))
        elif (folder / "deconvolution.tsv").is_file():
            (folder / "deconvolution.tsv").unlink(missing_ok=True)  # of an earlier analysis with deconvolution


def deconvolution_table(meta: dict, cells: pd.DataFrame) -> pd.DataFrame:
    """deconvolution.tsv: per image and channel how it was deconvolved (pipeline.deconvolution_rows, kept in
    run.json), with the condition, image and folder of the image as in the cell table."""
    where = {}
    if len(cells) and {"path", "condition", "image", "folder"} <= set(cells.columns):
        first = cells.drop_duplicates("path")
        where = {p: (c, i, f) for p, c, i, f in zip(first["path"], first["condition"], first["image"], first["folder"], strict=True)}
    rows = []
    for image_id, m in (meta.get("images") or {}).items():
        if isinstance(m, dict) and m.get("deconvolution"):
            c, i, f = where.get(image_id, ("", Path(str(image_id)).name, ""))
            rows += [{"condition": c, "image": i, "folder": f, **{k: v for k, v in r.items() if k != "decon_id"},
                      "path": image_id} for r in m["deconvolution"]]
    return pd.DataFrame(rows)


def _merge(old: Results, ids: set, images: list[ImageEntry], experiment: list[ImageEntry] | None):
    """The rows and image notes of the analysis before, of the images not analyzed now, with the conditions of the
    experiment as it is now (an image may have moved to another condition)."""
    cells, foci, meta = old.cells, old.foci, dict((old.meta or {}).get("images") or {})
    if "path" in cells:
        cells = cells[~cells["path"].isin(ids)]
    again = {(e.folder, e.name) for e in images}  # foci have no path: their folder and image name
    if len(foci) and {"folder", "image"} <= set(foci.columns):
        foci = foci[[(f, i) not in again for f, i in zip(foci["folder"], foci["image"], strict=True)]]
    now = {e.id: e for e in experiment or []}
    if len(cells) and "path" in cells and now:
        cells = cells.copy()
        cells["condition"] = [now[p].condition if p in now else c for p, c in zip(cells["path"], cells["condition"], strict=True)]
        by_place = {(now[p].folder, now[p].name): now[p].condition for p in set(cells["path"]) if p in now}
        if len(foci) and by_place:
            foci = foci.copy()
            foci["condition"] = [by_place.get((f, i), c) for f, i, c in zip(foci["folder"], foci["image"], foci["condition"], strict=True)]
    return cells, foci, {k: v for k, v in meta.items() if k not in ids}


def _in_order(df: pd.DataFrame, order: dict, key) -> pd.DataFrame:
    """The rows in the order of the images in the experiment (images that are not in it last), stable."""
    keys = key(df) if len(df) else None
    if keys is None:
        return df
    rank = [order.get(k, len(order)) for k in keys]
    return df.iloc[np.argsort(rank, kind="stable")].reset_index(drop=True)


def run(images: list[ImageEntry], s: config.Settings, folder: str, results: Results, progress: Progress,
        compute_lock: threading.Lock, labels: bool = False, save_images: bool | str = False, how: str = "add",
        name: str = "", experiment: list[ImageEntry] | None = None) -> None:
    """Analyze the images one after another (meant for a thread); an image that fails is reported and skipped.

    how: "add" (the default): the images join the latest analysis when it has these settings (its other images
    stay in it), else that analysis moves to `previous analyses` and a new one starts. "update": the latest
    analysis gets these settings and only the images analyzed now (the window passes all of its images).
    "new": the latest analysis moves to `previous analyses` and a new one starts. name: of a new analysis (or a
    new name). experiment: all images of the experiment, for the order of the rows and the conditions."""
    progress.running, progress.done, progress.total, progress.errors, progress.stop = True, 0, len(images), [], False
    progress.failed, progress.steps = [], {}
    progress.reused, progress.started = 0, time.time()
    cells, foci, per_image, failed = [], [], {}, {}
    try:
        try:
            if how in ("add", "new"):
                archive_previous(folder, s, always=how == "new")
        except OSError as e:
            progress.errors.append(f"the previous analysis could not be moved to '{EARLIER}' (it is replaced): {e}")
        before = Results()
        had = how in ("add", "update") and before.load(folder)
        # with the same settings the analysis grows; "update" keeps only its name (and when it was started)
        grows = had and how == "add" and before.meta.get("settings") == config.to_dict(s)
        # images whose tables of an earlier run (stopped, or with the same settings) still fit are taken over
        done: dict[int, tuple] = {}
        removed = curation.load(folder)
        prints = {i: part_fingerprint(e, s, removed, labels, save_images) for i, e in enumerate(images)}
        for i, entry in enumerate(images):
            part = load_part(folder, entry, prints[i])
            if part is not None:
                done[i] = part
        progress.done = progress.reused = len(done)
        todo = [(i, e) for i, e in enumerate(images) if i not in done]
        progress.started = time.time()
        # Without networks: processes side by side. With networks: threads in this process, so the one model
        # process (and its GPU) is used by one image at a time while the other images read and do their foci.
        # (deconvolution too: it runs in the model process, on the graphics card; and the multi-scale filters, which are
        # much faster there)
        networks = s.segmentation.method in ("cellpose", "stardist", "instanseg") or any(
            f.method == "spotiflow" for f in s.foci) or s.foci_general.deconvolve or pipeline.deconvolves_cells(s) or (
            any(f.method == "multi-scale" for f in s.foci) and bool(gpu.python()))
        workers = min(len(todo), WORKERS or (3 if networks else min(max(1, (os.cpu_count() or 2) // 2), 6)))

        def finished(i, entry, get):
            progress.steps.pop(entry.name, None)
            try:
                done[i] = get()
                try:
                    save_part(folder, entry, prints[i], *done[i])
                except OSError:
                    pass  # only needed to continue a stopped run
            except Exception as e:  # noqa: BLE001  one unreadable image must not stop the run
                why = report.explain(e)
                progress.errors.append(f"{entry.name}: {why}")
                progress.failed.append({"image": entry.name, "problems": why.split("; ")})
                failed[entry.id] = why
                if not isinstance(e, ValueError):  # unexpected: the details in the log, for a problem report
                    import traceback
                    report.note(f"Analyze all images, {entry.name}: {type(e).__name__}: {e}\n"
                                + "".join(traceback.format_exception(e)))
            progress.done += 1
        if not todo:
            pass
        elif workers <= 1:
            for i, entry in todo:
                if progress.stop:
                    break
                progress.current = entry.name
                finished(i, entry, lambda entry=entry: analyze_image(entry, s, compute_lock, folder, labels, save_images,
                                                                    lambda text, part, cache=None, n=entry.name: progress.step(n, text, part, cache)))
        else:
            progress.current = f"{workers} images at a time"
            # new processes are started fresh ("spawn", as on Windows and macOS): on Linux the default "fork"
            # copies this process with its threads (server, thread pools) and the copies can hang for ever
            pool = (ThreadPoolExecutor(workers) if networks
                    else ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")))
            with pool:
                # threads can say how far they are; processes cannot (a function does not go to another process)
                futures = {pool.submit(analyze_image, entry, s, None, folder, labels, save_images,
                                       (lambda text, part, cache=None, n=entry.name: progress.step(n, text, part, cache)) if networks else None): (i, entry)
                           for i, entry in todo}
                for fut in as_completed(futures):
                    finished(*futures[fut], fut.result)
                    if progress.stop:
                        pool.shutdown(wait=False, cancel_futures=True)
                        break
        if progress.stop:
            progress.errors.append("stopped before all images were analyzed: Analyze all images with the same settings "
                                   "continues with the images that are not done")
        for i in sorted(done):
            cells.append(done[i][0])
            foci.append(done[i][1])
            per_image[images[i].id] = {**done[i][2], "stamp": image_stamp(images[i], removed)}
        ids = {e.id for e in images}
        old_failed = {}
        if grows:  # the images of the analysis that were not analyzed now stay in it
            old_cells, old_foci, old_images = _merge(before, ids, images, experiment)
            cells, foci = [old_cells, *cells], [old_foci, *foci]
            per_image = {**old_images, **per_image}
            old_failed = {k: v for k, v in (before.meta.get("failed") or {}).items() if k not in ids}
        if per_image:
            order = {e.id: k for k, e in enumerate(experiment or images)}
            place = {(e.folder, e.name): order[e.id] for e in experiment or images}
            cells = [c for c in cells if len(c.columns)]
            foci = [f for f in foci if len(f.columns)]
            results.cells = _in_order(pd.concat(cells, ignore_index=True), order,
                                      lambda d: d.get("path")) if cells else pd.DataFrame()
            results.foci = _in_order(pd.concat(foci, ignore_index=True), place,
                                     lambda d: list(zip(d["folder"], d["image"], strict=True)) if {"folder", "image"} <= set(d.columns) else None) if foci else pd.DataFrame()
            units = {m["unit"] for m in per_image.values() if isinstance(m, dict) and "unit" in m}
            now = time.strftime("%Y-%m-%d %H:%M")
            old = before.meta if had else {}
            # an analysis made before names (2.0.0b20) keeps the name it is shown with: its date and time
            kept = (old.get("name") or analysis_name(old)) if old else ""
            results.meta = {"name": name or kept, "version": __version__, "when": now,
                            "created": old.get("created") or old.get("when") or now,
                            "folder": str(folder), "settings": config.to_dict(s),
                            "unit": units.pop() if len(units) == 1 else "mixed" if units else "",
                            "images": dict(sorted(per_image.items(), key=lambda kv: order.get(kv[0], len(order)))),
                            "failed": {**old_failed, **failed}, "errors": progress.errors, "reused": progress.reused}
            if not results.meta["name"]:
                results.meta["name"] = new_name(folder)
            try:
                results.save(folder, s)
                results.load(folder)  # as read back later: the tables taken over and the new ones alike
            except OSError as e:
                progress.errors.append(f"the results could not be saved in {folder}: {report.explain(e)}")
    finally:
        progress.running, progress.current, progress.finished, progress.steps = False, "", time.time(), {}
