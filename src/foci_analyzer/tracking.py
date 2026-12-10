"""Following cells over the frames of a time-lapse.

`overlap`: a cell continues the track of the cell in the previous frame that it overlaps most. When several
cells claim the same earlier cell, it is a division only when the two largest each have at least
DIVISION_SHARE of the area of that cell: both then start new tracks with `parent` set to its track, and its
track ends there (as Trackastra does). Otherwise (a small piece split off by the segmentation, for example)
the cell with the largest overlap keeps the track and the others start new tracks without a parent.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

DIVISION_SHARE = 0.25  # of the area of the cell before: each daughter at least this much


def link_overlap(labels: list[np.ndarray]) -> list[dict[int, tuple[int, int]]]:
    """Per frame: cell number → (track, parent track or 0)."""
    out, next_track, prev, prev_map = [], 1, None, {}
    for lab in labels:
        foot = lab.max(0)
        n = int(foot.max())
        area = np.bincount(foot.ravel(), minlength=n + 1)
        current: dict[int, tuple[int, int]] = {}
        claims: dict[int, tuple[int, int]] = {}  # cell → (earlier cell, overlap)
        followers: dict[int, list[tuple[int, int]]] = {}  # earlier cell → [(overlap, cell)], largest first
        if prev is not None and n and prev.shape == foot.shape:
            m = (foot > 0) & (prev > 0)
            base = int(prev.max()) + 1
            pairs, count = np.unique(foot[m].astype(np.int64) * base + prev[m], return_counts=True)
            for pair, k in zip(pairs, count, strict=True):
                cell, before = divmod(int(pair), base)
                if k > claims.get(cell, (0, 0))[1]:
                    claims[cell] = (before, int(k))
            for cell, (before, k) in claims.items():
                followers.setdefault(before, []).append((k, cell))
            for f in followers.values():
                f.sort(reverse=True)
        prev_area = np.bincount(prev.ravel()) if prev is not None else None
        for cell in range(1, n + 1):
            before = claims.get(cell, (0, 0))[0]
            if not before:
                current[cell] = (next_track, 0)
                next_track += 1
                continue
            f = followers[before]
            mother = prev_map[before][0]
            two = [c for _, c in f[:2]]
            divides = len(f) >= 2 and all(area[c] >= DIVISION_SHARE * prev_area[before] for c in two)
            if divides and cell in two:
                current[cell] = (next_track, mother)  # a daughter: a new track, from the mother's
                next_track += 1
            elif not divides and f[0][1] == cell:
                current[cell] = prev_map[before]  # the same cell: its track goes on
            else:
                current[cell] = (next_track, 0)  # a piece split off, or a third cell: a new track of its own
                next_track += 1
        out.append(current)
        prev, prev_map = foot, current
    return out


def add_tracks(cells: pd.DataFrame, foci: pd.DataFrame, labels: list[np.ndarray], settings,
               images: list[np.ndarray] | None = None, progress=None) -> str:
    """Add the columns `track` and `parent` to the cell table and `track` to the foci table.

    Returns a remark when Trackastra was asked for but could not be used. `progress(done, total, text)`: how far
    Trackastra is.
    """
    links, remark = None, ""
    if settings.tracking == "trackastra":
        from . import models
        links = models.track(labels, images, progress)
        if links is None:
            remark = "Trackastra could not be used; cells were followed by overlap"
    if links is None:
        links = link_overlap(labels)
    track = {(t + 1, cell): v for t, frame in enumerate(links) for cell, v in frame.items()}
    keys = list(zip(cells["frame"], cells["cell"], strict=True))
    cells["track"] = [track.get(k, (0, 0))[0] for k in keys]
    cells["parent"] = [track.get(k, (0, 0))[1] for k in keys]
    if len(foci):
        foci["track"] = [track.get(k, (0, 0))[0] for k in zip(foci["frame"], foci["cell"], strict=True)]
    return remark
