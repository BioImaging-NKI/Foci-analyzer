"""The experiments opened before, for the start screen of the Experiment page.

An experiment lives in its results folder (experiment.json: its name, conditions, images left out, settings and
the list of its images), so a colleague who opens that folder gets it too. The program keeps a short list of the
experiments it opened (`experiments.json` in its home folder), with a copy of each experiment for those whose
results folder does not exist yet (nothing analyzed) or cannot be reached (a drive that is not connected).
"""

from __future__ import annotations

import json
import time
from pathlib import Path

from . import batch

FILE = "experiments.json"
KEEP = 40  # experiments remembered
COVER = 4  # pictures on an experiment's card


def key(folder: str | Path) -> str:
    """How a results folder is known in the list (case and slashes as Windows sees them)."""
    try:
        return str(Path(folder).resolve())
    except OSError:
        return str(Path(folder))


def same(a: str | Path, b: str | Path) -> bool:
    return bool(a) and bool(b) and key(a).lower() == key(b).lower()


def default_name(results: str | Path) -> str:
    """The name of an experiment that was not named: its results folder's name, or (for the usual names such as
    Foci_Analyzer_results and results) the name of the folder that holds it."""
    p = Path(results)
    if not p.name:
        return "Experiment"
    return p.parent.name or p.name if "result" in p.name.lower() else p.name


def load(home: Path) -> list[dict]:
    try:
        items = json.loads((home / FILE).read_text(encoding="utf-8")).get("experiments", [])
        return [x for x in items if isinstance(x, dict) and x.get("results")]
    except (OSError, ValueError, AttributeError):
        return []


def _save(home: Path, items: list[dict]) -> None:
    home.mkdir(parents=True, exist_ok=True)
    batch._replace(home / FILE, lambda p: p.write_text(json.dumps({"experiments": items[:KEEP]}, indent=1),
                                                       encoding="utf-8"))


def remember(home: Path, results: str, state: dict, before: str = "") -> None:
    """Put an experiment at the top of the list (with a copy of it). before: the results folder it had until now
    (another folder chosen): that entry goes, unless its folder holds an experiment of its own."""
    items = [x for x in load(home) if not same(x["results"], results)]
    if before and not same(before, results) and not (Path(before) / "experiment.json").is_file():
        items = [x for x in items if not same(x["results"], before)]
    items.insert(0, {"results": key(results), "opened": time.strftime("%Y-%m-%d %H:%M"), "state": state})
    try:
        _save(home, items)
    except OSError:
        pass  # the list is a convenience


def forget(home: Path, results: str) -> None:
    _save(home, [x for x in load(home) if not same(x["results"], results)])


def stored(home: Path, results: str) -> dict | None:
    """The experiment of a results folder: its experiment.json, else the copy in the list."""
    try:
        state = json.loads((Path(results) / "experiment.json").read_text(encoding="utf-8"))
        if isinstance(state, dict) and isinstance(state.get("conditions"), list):
            return state
    except (OSError, ValueError):
        pass
    for x in load(home):
        if same(x["results"], results) and isinstance(x.get("state"), dict):
            return x["state"]
    return None


def card(entry: dict) -> dict:
    """What the start screen shows of an experiment: its name, conditions with their numbers of images, the latest
    analysis (name, how many of the experiment's images it holds, when), and a few images for pictures."""
    results = entry["results"]
    found = Path(results).is_dir()
    state = (stored_here(results) if found else None) or entry.get("state") or {}
    ids = [str(i) for i in state.get("images") or []]
    out = set(state.get("left_out") or [])
    counts = state.get("counts") or {}
    meta = batch.read_meta(results) if found else {}
    latest = None
    if meta:
        had = set(meta.get("images") or {})
        used = [i for i in ids if i not in out]
        latest = {"name": batch.analysis_name(meta, results), "when": meta.get("when"),
                  "images": sum(i in had for i in used) if used else len(had), "of": len(used) or len(had)}
    earlier = sum(1 for p in (Path(results) / batch.EARLIER).glob("*") if (p / "run.json").is_file()) if found else 0
    return {"results": results, "found": found, "opened": entry.get("opened"),
            "name": state.get("name") or default_name(results),
            "conditions": [{"name": c.get("name", ""), "images": counts.get(c.get("name", ""))}
                           for c in state.get("conditions") or [] if isinstance(c, dict)],
            "images": len(ids) if ids else None, "left_out": len(out & set(ids)),
            "latest": latest, "analyses": earlier + bool(meta), "cover": cover(state)}


def stored_here(results: str) -> dict | None:
    try:
        state = json.loads((Path(results) / "experiment.json").read_text(encoding="utf-8"))
        return state if isinstance(state, dict) else None
    except (OSError, ValueError):
        return None


def cover(state: dict) -> list[str]:
    """A few images of the experiment for its card: the first of each condition, then the next ones."""
    by: dict[str, list[str]] = {}
    for i, c in zip(state.get("images") or [], state.get("image_conditions") or [], strict=False):
        if i not in set(state.get("left_out") or []):
            by.setdefault(str(c), []).append(str(i))
    out: list[str] = []
    rank = 0
    while len(out) < COVER and any(rank < len(v) for v in by.values()):
        out += [v[rank] for v in by.values() if rank < len(v)][: COVER - len(out)]
        rank += 1
    return out
