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

An analysis (a run) with other settings than the analysis in the folder first moves that one to
`previous analyses/<date time>`: its tables, settings, run.json and its `.viewer` store, so it can still be
opened, compared and shown in the viewer.
"""

from __future__ import annotations

import hashlib
import json
import multiprocessing
import os
import threading
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__, config, curation, export, models, pipeline, report, tracking
from .experiment import ImageEntry
from .io import read_image
from .stages import StageCache

WORKERS = 0  # images analyzed at the same time; 0 = chosen from the number of processors (Preferences page)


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

    def step(self, image: str, text: str, part: float) -> None:
        self.steps[image] = (text, max(0.0, min(1.0, part)))

    def left(self) -> float | None:
        """Seconds until the run is done, from the time the analyzed images took so far (None before the first
        image, or the first part of a time-lapse, is done)."""
        new = self.done - self.reused + sum(p for _, p in list(self.steps.values()))
        if not self.running or new < 0.05 or not self.started:
            return None
        return max(0.0, (time.time() - self.started) / new * (self.total - self.reused) - (time.time() - self.started))

    def to_dict(self) -> dict:
        steps = list(self.steps.items())
        return {"running": self.running, "done": self.done, "total": self.total, "current": self.current,
                "errors": self.errors, "failed": self.failed, "finished": self.finished, "reused": self.reused, "left": self.left(),
                "part": sum(p for _, (_, p) in steps),
                "steps": [f"{name}: {text}" if len(steps) > 1 else text for name, (text, _) in steps]}


def _replace(path: Path, write) -> None:
    tmp = path.with_name(path.name + ".tmp")
    write(tmp)
    os.replace(tmp, path)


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


def part_fingerprint(entry: ImageEntry, s: config.Settings, removed: pd.DataFrame, labels: bool, images) -> str:
    """What the tables of an image depend on: when it is the same, an earlier analysis of the image still holds."""
    mine = removed[removed["image"] == entry.id][curation.COLUMNS[1:]].astype(float).to_numpy().tolist()
    return _fingerprint(config.to_dict(s), _file(entry), mine, bool(labels), images or False)


def segmentation_fingerprint(entry: ImageEntry, s: config.Settings, before_b19: bool = False) -> str | None:
    """What the nuclei or cells of an image depend on (None: not kept, as labels from files are read anyway): the
    settings of Image and of the chosen method. before_b19: as made up to 2.0.0b18, with all settings of
    Nuclei / cells (those of other methods too), so that segmentations kept then are still found."""
    if s.segmentation.method == "labels from file" or not (s.image.cell_channel or s.image.nuclei_channel):
        return None
    seg = config.to_dict(s)["segmentation"] if before_b19 else config.used(s.segmentation)
    return _fingerprint(config.to_dict(s)["image"], seg, _file(entry), _network(s))


def find_segmentation(folder: str | Path, entry: ImageEntry, s: config.Settings) -> tuple[list, list] | None:
    """The kept nuclei or cells of an image (labels per frame, notes per frame) that fit these settings, or None."""
    if not folder:
        return None
    for old in (False, True):
        fp = segmentation_fingerprint(entry, s, old)
        found = load_segmentation(folder, entry.id, fp) if fp else None
        if found:
            return found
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
    tmp.replace(path)


def analyze_image(entry: ImageEntry, s: config.Settings, compute_lock: threading.Lock | None = None,
                  folder: str | None = None, labels: bool = False, images: bool | str = False, step=None):
    """The tables of one image (all frames), with the columns that say where a row comes from.

    With a results `folder`: the label images and candidates go to its store (`.viewer`), so the viewer can show
    the result later without analyzing again; `labels` also writes label TIFFs, `images` the image as an ImageJ
    TIFF with the outlines as overlay. `step(text, part)`: how far it is, for the progress (a time-lapse takes long).
    """
    step = step or (lambda text, part: None)
    data, info = read_image(entry.path, entry.series)
    tracked = info.frames > 1 and s.timelapse.tracking != "off"
    share = 0.85 if tracked else 1.0  # of the time: the frames; the rest: tracking
    cache = StageCache(keep=24)
    cells, foci, cell_labels, frames, results = [], [], [], [], []
    ch = s.image.cell_channel or s.image.nuclei_channel
    remark = ""
    removed = curation.load(folder)  # cells removed by hand in the viewer
    seg_print = segmentation_fingerprint(entry, s) if folder else None
    known = find_segmentation(folder, entry, s) if seg_print else None
    if known and len(known[0]) != info.frames:
        known = None
    segs, seg_notes = [], []
    for t in range(info.frames):
        if info.frames > 1:
            step(f"frame {t + 1} of {info.frames}", share * t / info.frames)
        lab = known[0][t] if known else None
        if compute_lock:
            with compute_lock:
                r = pipeline.analyze_frame(cache, f"{entry.path}|{t}", data[t], info, s, labels=lab)
        else:
            r = pipeline.analyze_frame(cache, f"{entry.path}|{t}", data[t], info, s, labels=lab)
        if known:  # what the segmentation said about itself (the diameter Cellpose found)
            r.remarks[:0] = [n for n in known[1][t] if n not in r.remarks]
        else:
            segs.append(r.labels)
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
    meta = {"unit": info.unit, "pixel_size": r.cal.pixel_size, "frames": info.frames, "slices": info.slices,
            "frame_interval": info.frame_interval, "remark": remark}
    return cells, foci, meta


EARLIER = "previous analyses"
RUN_FILES = ("cells.tsv", "foci.tsv", "cells.csv", "foci.csv", "tracks.tsv", "tracks.csv", "settings.toml", "run.json", ".viewer")


def archive_previous(folder: str | Path, s: config.Settings) -> Path | None:
    """Move the run in `folder` to `earlier runs/<date time>` when it used other settings than `s` (a run with the
    same settings continues it instead). Returns where it went, or None."""
    folder = Path(folder)
    try:
        meta = json.loads((folder / "run.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    if meta.get("settings") == config.to_dict(s):
        return None
    stem = str(meta.get("when") or time.strftime("%Y-%m-%d %H:%M")).replace(":", ".")
    dest, k = folder / EARLIER / stem, 2
    while dest.exists():
        dest, k = folder / EARLIER / f"{stem} ({k})", k + 1
    dest.mkdir(parents=True)
    for name in RUN_FILES:
        if (folder / name).exists():
            os.replace(folder / name, dest / name)
    return dest


def runs(folder: str | Path) -> list[dict]:
    """The run in the results folder and its earlier runs, newest first: path, when, version, images, settings."""
    folder = Path(folder)
    out = []
    for path in [folder, *sorted((folder / EARLIER).glob("*"), reverse=True)]:
        try:
            meta = json.loads((path / "run.json").read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        out.append({"path": str(path), "last": path == folder, "when": meta.get("when"), "version": meta.get("version"),
                    "images": len(meta.get("images") or {}), "settings": meta.get("settings") or {},
                    "errors": len(meta.get("errors") or [])})
    return out


class Results:
    """The tables of a run (the last one, or one opened on the Results page), in memory and in its folder."""

    def __init__(self):
        self.cells, self.foci, self.meta = pd.DataFrame(), pd.DataFrame(), {}
        self.folder: str = ""  # where the tables were read from (an earlier run: its folder in `earlier runs`)

    def load(self, folder: str | Path) -> bool:
        folder = Path(folder)
        try:
            self.meta = json.loads((folder / "run.json").read_text(encoding="utf-8"))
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


def run(images: list[ImageEntry], s: config.Settings, folder: str, results: Results, progress: Progress,
        compute_lock: threading.Lock, labels: bool = False, save_images: bool | str = False) -> None:
    """Analyze the images one after another (meant for a thread); an image that fails is reported and skipped."""
    progress.running, progress.done, progress.total, progress.errors, progress.stop = True, 0, len(images), [], False
    progress.failed, progress.steps = [], {}
    progress.reused, progress.started = 0, time.time()
    cells, foci, per_image = [], [], {}
    try:
        try:
            archive_previous(folder, s)
        except OSError as e:
            progress.errors.append(f"the previous analysis could not be moved to '{EARLIER}' (it is replaced): {e}")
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
        # (deconvolution too: it runs in the model process, on the graphics card)
        networks = s.segmentation.method in ("cellpose", "stardist", "instanseg") or any(
            f.method == "spotiflow" for f in s.foci) or s.foci_general.deconvolve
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
                                                                    lambda text, part, n=entry.name: progress.step(n, text, part)))
        else:
            progress.current = f"{workers} images at a time"
            # new processes are started fresh ("spawn", as on Windows and macOS): on Linux the default "fork"
            # copies this process with its threads (server, thread pools) and the copies can hang for ever
            pool = (ThreadPoolExecutor(workers) if networks
                    else ProcessPoolExecutor(workers, mp_context=multiprocessing.get_context("spawn")))
            with pool:
                # threads can say how far they are; processes cannot (a function does not go to another process)
                futures = {pool.submit(analyze_image, entry, s, None, folder, labels, save_images,
                                       (lambda text, part, n=entry.name: progress.step(n, text, part)) if networks else None): (i, entry)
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
            per_image[images[i].id] = done[i][2]
        if cells:
            results.cells = pd.concat(cells, ignore_index=True)
            results.foci = pd.concat(foci, ignore_index=True)
            units = {m["unit"] for m in per_image.values()}
            results.meta = {"version": __version__, "when": time.strftime("%Y-%m-%d %H:%M"), "folder": str(folder),
                            "settings": config.to_dict(s), "unit": units.pop() if len(units) == 1 else "mixed",
                            "images": per_image, "errors": progress.errors, "reused": progress.reused}
            try:
                results.save(folder, s)
                results.load(folder)  # as read back later: the tables taken over and the new ones alike
            except OSError as e:
                progress.errors.append(f"the results could not be saved in {folder}: {report.explain(e)}")
    finally:
        progress.running, progress.current, progress.finished, progress.steps = False, "", time.time(), {}
