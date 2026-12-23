"""An experiment: conditions, each with one or more folders (or single files) of images."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from fnmatch import fnmatch
from pathlib import Path

from .io import EXTENSIONS, list_series


@dataclass
class Condition:
    name: str
    folders: list[str] = field(default_factory=list)  # folders, or image files
    pattern: str = "*"  # file-name pattern, without the extension
    recursive: bool = False
    removed: list[str] = field(default_factory=list)  # ids of images in its folders taken out of the experiment
    order: list[str] = field(default_factory=list)  # ids of its images in the order chosen (dragged); new ones after them


@dataclass
class ImageEntry:
    path: str
    name: str
    condition: str
    folder: str
    series: int = 0
    id: str = ""  # what the window uses to name the image: the path, with the series for files with several

    def to_dict(self) -> dict:
        return asdict(self)


def conditions_from_dicts(items: list[dict]) -> list[Condition]:
    out, seen = [], set()
    for d in items:
        name = str(d.get("name", "")).strip()
        if not name:
            raise ValueError("a condition needs a name")
        if name in seen:
            raise ValueError(f"two conditions are called '{name}'")
        seen.add(name)
        folders = [str(f).strip().strip('"') for f in d.get("folders", []) if str(f).strip()]
        removed = [str(i) for i in d.get("removed") or []]
        order = [str(i) for i in d.get("order") or []]
        out.append(Condition(name, folders, str(d.get("pattern") or "*"), bool(d.get("recursive", False)), removed, order))
    return out


def existing(paths: list[str]) -> dict:
    """Paths dropped or pasted (Explorer: Copy as path): those that are there ("folders": which of them are folders),
    and those that are not."""
    found, missing = [], []
    for p in paths:
        q = str(p).strip().strip('"').strip()
        if q:
            (found if Path(q).exists() else missing).append(q)
    return {"found": found, "missing": missing, "folders": [p for p in found if Path(p).is_dir()]}


def scan(conditions: list[Condition]) -> tuple[list[ImageEntry], list[str]]:
    """The images of all conditions, and remarks about folders that could not be used."""
    images, remarks, seen = [], [], {}
    unreadable: dict[str, bool] = {}
    told: set[tuple[str, str]] = set()
    for cond in conditions:
        start = len(images)
        for folder in cond.folders:
            root = Path(folder)
            if root.is_file():
                found = [root] if root.suffix.lower() in EXTENSIONS else []
                if not found:
                    remarks.append(f"{cond.name}: not an image that can be read: {folder}")
            elif not root.is_dir():
                remarks.append(f"{cond.name}: folder not found: {folder}")
                continue
            else:
                files = root.rglob("*") if cond.recursive else root.iterdir()
                found = sorted(p for p in files if p.is_file() and p.suffix.lower() in EXTENSIONS
                               and (fnmatch(p.stem, cond.pattern) or fnmatch(p.name, cond.pattern)))  # with or without the extension
                if not found:
                    remarks.append(f"{cond.name}: no images in {folder}")
            for p in found:
                key = str(p.resolve()).lower()
                if unreadable.get(key):
                    continue
                try:
                    series = list_series(p)
                except Exception as e:  # noqa: BLE001  a file that cannot be opened is a remark, not a failure
                    remarks.append(f"{p.name} cannot be read: {e}")
                    unreadable[key] = True
                    continue
                many = len(series) > 1
                ids = [f"{p}::{i}" if many else str(p) for i in range(len(series))]
                for i, s in enumerate(series):
                    if ids[i] in cond.removed:
                        continue
                    k = f"{key}::{i}"  # an image (a series of a file) belongs to one condition: the first that has it
                    if k in seen:
                        if seen[k] != cond.name and (key, cond.name) not in told:
                            told.add((key, cond.name))
                            remarks.append(f"{p.name} is in both '{seen[k]}' and '{cond.name}'; kept in the first")
                        continue
                    seen[k] = cond.name
                    images.append(ImageEntry(str(p), f"{p.stem} · {s}" if many else p.stem, cond.name, str(p.parent),
                                             i, ids[i]))
        if cond.order:  # the order chosen; images that came since keep their place after those
            rank, last = {i: n for n, i in enumerate(cond.order)}, len(cond.order)
            mine = sorted(enumerate(images[start:]), key=lambda ne: (rank.get(ne[1].id, last), ne[0]))
            images[start:] = [e for _, e in mine]
    return images, remarks
