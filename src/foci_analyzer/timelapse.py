"""Time-lapse results per track: one row per tracked cell, and a summary of the tracking per condition.

A track is one cell followed over the frames (`track` in cells.tsv; 0 = not tracked). A track that splits off
from another one has that track as `parent`: a division. Trackastra ends the mother track at a division and
starts two daughters; overlap tracking lets the mother go on as one daughter and starts the other. Either way
the division is at the first frame of the daughter that has the parent.

Times are in frames; when the time between frames is known (in seconds, as in run.json) the same times are also
given in minutes.
"""

from __future__ import annotations

import re
from collections.abc import Mapping

import numpy as np
import pandas as pd

BASE = ["condition", "folder", "image", "path", "track", "parent", "first_frame", "last_frame", "frames", "whole",
        "appears", "disappears", "divides", "daughters", "division_frame", "area_mean"]


def foci_channels(cells: pd.DataFrame) -> list[int]:
    """The foci channels with a count per cell (columns foci_chN)."""
    return [int(m.group(1)) for c in cells.columns if (m := re.fullmatch(r"foci_ch(\d+)", str(c)))]


def _image_keys(df: pd.DataFrame) -> list[str]:
    """The columns that tell the images apart; with the condition, as a compared analysis repeats the images."""
    return [c for c in ("condition", "folder", "image", "path") if c in df.columns]


def _interval(frame_interval, path) -> float:
    """Minutes between frames of the image at `path`, or NaN when not known."""
    s = frame_interval.get(path) if isinstance(frame_interval, Mapping) else frame_interval
    try:
        s = float(s)
    except (TypeError, ValueError):
        return np.nan
    return s / 60 if s > 0 else np.nan


def _half_after_peak(v: np.ndarray, f: np.ndarray, peak_at: int) -> float:
    """Frames from the peak until the value is at most half the peak; NaN when it does not drop that far."""
    peak = v[peak_at]
    if not peak > 0:
        return np.nan
    later = np.nonzero(v[peak_at + 1:] <= peak / 2)[0]
    return float(f[peak_at + 1 + later[0]] - f[peak_at]) if len(later) else np.nan


def track_table(cells: pd.DataFrame, frame_interval: float | Mapping[str, float | None] | None = None) -> pd.DataFrame:
    """One row per track of a tracked time-lapse.

    cells: the cell table (cells.tsv) with the columns `frame`, `track` and `parent`. frame_interval: the time
    between frames in seconds, for all images or per image (`path` → seconds, as `images` in run.json); with it
    the times are also given in minutes. Cells without a track (0 or empty) are left out; no tracks: an empty
    table with the columns.

    Columns: condition, folder, image, path; track, parent (the track it divided from, 0: none); first_frame,
    last_frame, frames (the number of frames it is in); whole (it is in the first and the last frame of its
    image); appears (it starts after the first frame without a parent); disappears (it ends before the last
    frame without dividing); divides, daughters (the number of tracks that split off from it), division_frame
    (the first frame of its first daughter); area_mean. Per foci channel N: foci_chN_first, _last, _mean, _peak,
    _peak_frame (the first frame with the peak), _frames_to_peak (from the start of the track),
    _frames_to_half (from the peak until the count is at most half the peak; empty when it does not drop that
    far or the peak is 0), _before_division (the count in the frame before its first division). With a frame
    interval: minutes (the time from the first to the last frame), foci_chN_minutes_to_peak and
    foci_chN_minutes_to_half.
    """
    channels = foci_channels(cells)
    timed = frame_interval is not None
    per_ch = [f"foci_ch{n}_{k}" for n in channels for k in ("first", "last", "mean", "peak", "peak_frame",
                                                                 "frames_to_peak", "frames_to_half", "before_division")]
    timed_cols = (["minutes"] + [f"foci_ch{n}_minutes_to_{k}" for n in channels for k in ("peak", "half")]) if timed else []
    if "track" not in cells or "frame" not in cells or not len(cells):
        return pd.DataFrame(columns=BASE + per_ch + timed_cols)
    keys = _image_keys(cells)
    all_frames = cells.groupby(keys, sort=False, dropna=False)["frame"].agg(["min", "max"])
    track = pd.to_numeric(cells["track"], errors="coerce").fillna(0)
    df = cells[track > 0].assign(track=track[track > 0].astype(int))
    df = df.assign(parent=pd.to_numeric(df["parent"], errors="coerce").fillna(0).astype(int) if "parent" in df else 0)
    df = df.sort_values([*keys, "track", "frame"], kind="stable")
    rows, counts = [], {}
    for key, g in df.groupby([*keys, "track"], sort=False, dropna=False):
        key = key if isinstance(key, tuple) else (key,)
        f = g["frame"].to_numpy(int)
        lo, hi = all_frames.loc[key[:-1] if len(keys) > 1 else key[0]]
        row = dict(zip([*keys, "track"], key, strict=True))
        row.update(parent=int(g["parent"].max()), first_frame=int(f[0]), last_frame=int(f[-1]), frames=len(f),
                   whole=bool(f[0] == lo and f[-1] == hi), area_mean=float(g["area"].mean()) if "area" in g else np.nan,
                   _lo=int(lo), _hi=int(hi))
        for n in channels:
            v = pd.to_numeric(g[f"foci_ch{n}"], errors="coerce").to_numpy(float)
            ok = np.isfinite(v)
            c = f"foci_ch{n}_"
            if not ok.any():
                row.update({c + k: np.nan for k in ("first", "last", "mean", "peak", "peak_frame", "frames_to_peak", "frames_to_half")})
                continue
            vv, ff = v[ok], f[ok]
            at = int(np.argmax(vv))
            row.update({c + "first": vv[0], c + "last": vv[-1], c + "mean": float(vv.mean()), c + "peak": vv[at],
                        c + "peak_frame": int(ff[at]), c + "frames_to_peak": float(ff[at] - ff[0]) if vv[at] > 0 else np.nan,
                        c + "frames_to_half": _half_after_peak(vv, ff, at)})
        counts[tuple(key)] = (f, {n: pd.to_numeric(g[f"foci_ch{n}"], errors="coerce").to_numpy(float) for n in channels})
        rows.append(row)
    if not rows:
        return pd.DataFrame(columns=BASE + per_ch + timed_cols)
    out = pd.DataFrame(rows)
    # the daughters of each track: the tracks with it as parent, in the same image
    img = [*keys]
    kids = out[out["parent"] > 0].groupby([*img, "parent"], sort=False, dropna=False)["first_frame"].agg(["size", "min"])
    kids.index = kids.index.set_names([*img, "track"])
    out = out.join(kids, on=[*img, "track"])
    out["daughters"] = out["size"].fillna(0).astype(int)
    out["divides"] = out["daughters"] > 0
    out["division_frame"] = out["min"]
    out = out.drop(columns=["size", "min"])
    out["appears"] = (out["first_frame"] > out["_lo"]) & (out["parent"] == 0)
    out["disappears"] = (out["last_frame"] < out["_hi"]) & ~out["divides"]
    for n in channels:
        before = []
        for r in out.itertuples(index=False):
            d = r.division_frame
            if not np.isfinite(d):
                before.append(np.nan)
                continue
            f, v = counts[(*(getattr(r, k) for k in img), r.track)]
            v = v[n]
            j = np.nonzero((f < d) & np.isfinite(v))[0]
            before.append(float(v[j[-1]]) if len(j) else np.nan)
        out[f"foci_ch{n}_before_division"] = before
    if timed:
        minutes = np.array([_interval(frame_interval, p) for p in (out["path"] if "path" in out else [None] * len(out))])
        out["minutes"] = (out["last_frame"] - out["first_frame"]) * minutes
        for n in channels:
            out[f"foci_ch{n}_minutes_to_peak"] = out[f"foci_ch{n}_frames_to_peak"] * minutes
            out[f"foci_ch{n}_minutes_to_half"] = out[f"foci_ch{n}_frames_to_half"] * minutes
    out = out.drop(columns=["_lo", "_hi"])
    return out[[c for c in BASE + per_ch + timed_cols if c in out.columns]]


def track_summary(tracks: pd.DataFrame) -> pd.DataFrame:
    """The tracking per condition: images, tracks, whole tracks (in all frames of their image) and their share,
    the median track length in frames, divisions (counted once per mother and frame), and the tracks that appear
    (start later without a parent) or disappear (end early without dividing)."""
    cols = ["condition", "images", "tracks", "whole", "whole_share", "median_frames", "divisions", "appear", "disappear"]
    if not len(tracks):
        return pd.DataFrame(columns=cols)
    img = [c for c in ("folder", "image", "path") if c in tracks.columns]
    rows = []
    for cond, g in tracks.groupby("condition", sort=False):
        kids = g[g["parent"] > 0]
        rows.append({"condition": cond, "images": int(g[img].drop_duplicates().shape[0]) if img else 1,
                     "tracks": len(g), "whole": int(g["whole"].sum()), "whole_share": float(g["whole"].mean()),
                     "median_frames": float(g["frames"].median()),
                     "divisions": int(kids[[*img, "parent", "first_frame"]].drop_duplicates().shape[0]),
                     "appear": int(g["appears"].sum()), "disappear": int(g["disappears"].sum())})
    return pd.DataFrame(rows, columns=cols)
