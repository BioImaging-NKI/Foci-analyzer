"""Analyses that grow, named analyses, images left out, image states, pictures and the kept-deconvolution folder."""

import json
import os
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pytest
import tifffile

from foci_analyzer import batch, config, keep, models, thumbs
from foci_analyzer.io import ImageInfo
from test_analysis import PX, ZS, settings, synthetic


def _app(tmp_path, monkeypatch, names=("one", "two", "three")):
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path / "home"))
    # in threads: starting processes takes 2 s per run (test_analysis.test_batch_writes_tables uses real ones)
    monkeypatch.setattr(batch, "ProcessPoolExecutor", lambda n, mp_context: ThreadPoolExecutor(n))
    from foci_analyzer.server import App
    data, _, _ = synthetic()
    for n in names:
        tifffile.imwrite(tmp_path / f"{n}.tif", data.transpose(1, 0, 2, 3), imagej=True,
                         metadata={"axes": "ZCYX", "spacing": ZS, "unit": "micron"}, resolution=(1 / PX, 1 / PX))
    app = App()
    app.set_conditions([{"name": "c", "folders": [str(tmp_path / f"{n}.tif") for n in names], "pattern": "*", "recursive": False}])
    app.set_settings(config.to_dict(settings()))
    return app


def _analyze(app, **body):
    app.start_batch(body)
    for _ in range(600):
        if not app.progress.running:
            break
        time.sleep(0.05)
    assert not app.progress.running and not app.progress.errors, app.progress.errors


def _images(app):
    return sorted(app.results.cells["image"].unique())


def test_an_analysis_grows_and_keeps_its_name(tmp_path, monkeypatch):
    app = _app(tmp_path, monkeypatch)
    ids = [i.id for i in app.images]
    _analyze(app, images=ids[:1])
    assert _images(app) == ["one"] and app.results.meta["name"] == "Analysis 1"
    _analyze(app, images=ids[2:])  # the same settings: added, "one" stays
    assert _images(app) == ["one", "three"]
    assert list(app.results.meta["images"]) == [ids[0], ids[2]]  # in the order of the experiment
    assert app.results.meta["name"] == "Analysis 1"
    assert app.check_batch({"images": ids[1:2]})["plan"]["same"] is True
    folder = Path(app.results_folder())
    assert not (folder / batch.EARLIER).exists()
    assert json.loads((folder / "experiment.json").read_text(encoding="utf-8"))["conditions"][0]["name"] == "c"
    # the tables on disk hold both images too
    back = batch.Results()
    assert back.load(folder) and sorted(back.cells["image"].unique()) == ["one", "three"]
    assert sorted(back.foci["image"].unique()) == ["one", "three"]


def test_other_settings_update_new_or_switch(tmp_path, monkeypatch):
    app = _app(tmp_path, monkeypatch)
    ids = [i.id for i in app.images]
    first = config.to_dict(settings())
    _analyze(app, images=ids[:2])
    app.set_settings(config.to_dict(settings(sensitivity=30.0)))
    plan = app.check_batch({"images": ids[2:]})["plan"]
    assert not plan["same"] and plan["latest"]["name"] == "Analysis 1" and plan["latest"]["update"] == 3
    assert any("sensitivity: 8.0 → 30.0" in d for d in plan["latest"]["differences"]) and plan["match"] is None
    # update: all its images again, with the new settings, under its name
    _analyze(app, images=ids[2:], how="update")
    assert _images(app) == ["one", "three", "two"] and app.results.meta["name"] == "Analysis 1"
    assert app.results.meta["settings"]["foci"][0]["sensitivity"] == 30.0
    assert not (Path(app.results_folder()) / batch.EARLIER).exists()
    # new: the latest moves to previous analyses under its name
    app.set_settings(first)
    _analyze(app, images=ids[:1], how="new", name="Narrow")
    assert _images(app) == ["one"] and app.results.meta["name"] == "Narrow"
    assert (Path(app.results_folder()) / batch.EARLIER / "Analysis 1" / "run.json").is_file()
    # back to the settings of "Analysis 1": it is offered, and the images join it
    app.set_settings(config.to_dict(settings(sensitivity=30.0)))
    plan = app.check_batch({"images": ids[:1]})["plan"]
    assert plan["match"]["name"] == "Analysis 1"
    _analyze(app, images=ids[:1], how="switch", path=plan["match"]["path"])
    assert app.results.meta["name"] == "Analysis 1" and _images(app) == ["one", "three", "two"]
    assert (Path(app.results_folder()) / batch.EARLIER / "Narrow" / "run.json").is_file()
    runs = app.runs()["runs"]
    assert [r["name"] for r in runs] == ["Analysis 1", "Narrow"] and runs[0]["current"]
    # renamed: a previous one gets a folder of its new name
    r = app.rename_run({"path": runs[1]["path"], "name": "Narrow / old"})
    assert r["name"] == "Narrow / old" and Path(r["path"]).name == "Narrow old"
    assert batch.read_meta(r["path"])["name"] == "Narrow / old"
    # deleted: shown and compared before, then gone from the disk; the latest is shown again and cannot be deleted
    from foci_analyzer.server import ApiError
    app.open_run({"path": r["path"]})
    app.compare_with({"path": app.results_folder()})
    with pytest.raises(ApiError):
        app.delete_run({"path": app.results_folder()})
    gone = app.delete_run({"path": r["path"]})
    assert gone == {"name": "Narrow / old", "left": []}
    assert not Path(r["path"]).exists() and not (Path(app.results_folder()) / batch.EARLIER).exists()
    assert [x["name"] for x in app.runs()["runs"]] == ["Analysis 1"] and app.results.meta["name"] == "Analysis 1"
    assert (Path(app.results_folder()) / "cells.tsv").is_file()


def test_left_out_images_and_states(tmp_path, monkeypatch):
    app = _app(tmp_path, monkeypatch)
    ids = [i.id for i in app.images]
    _analyze(app)
    st = app.analyzed()["states"]
    assert {v["state"] for v in st.values()} == {"done"} and st[ids[0]]["cells"] == 2 and st[ids[0]]["foci"]["ch2"] == 4.5
    app.leave_out({"ids": [ids[1]], "out": True})
    assert app.experiment_state()["left_out"] == [ids[1]]
    meta = json.loads(app.results_json())["meta"]
    assert [u["image"] for u in meta["unused"]] == ["two"] and meta["unused"][0]["why"] == "left out"
    cells = json.loads(app.results_json())["cells"]
    col = cells["columns"].index("image")
    assert sorted({row[col] for row in cells["data"]}) == ["one", "three"]
    app.set_use_all({"on": True})
    assert json.loads(app.results_json())["meta"]["could_leave"] == 1
    app.set_use_all({"on": False})
    assert app.analyzed()["states"][ids[1]]["out"] is True
    assert app.batch_plan(app._asked(None))["asked"] == 2  # left out: not analyzed
    # the file changes: out of date; a cell removed by hand too
    os.utime(app.images[2].path, (time.time() + 10, time.time() + 10))
    assert app.analyzed()["states"][ids[2]]["state"] == "changed"
    import pandas as pd

    from foci_analyzer import curation
    curation.save(app.results_folder(), pd.DataFrame([{"image": ids[0], "frame": 1, "x": 45, "y": 40, "z": -1}]))
    app._removed = None
    s0 = app.analyzed()["states"][ids[0]]
    assert s0["state"] == "changed" and "removed" in s0["why"]
    # the settings changed: "other"
    app.set_settings(config.to_dict(settings(sensitivity=30.0)))
    assert app.analyzed()["states"][ids[1]]["state"] == "other"
    # saved for the next start
    saved = json.loads((tmp_path / "home" / "last_experiment.json").read_text(encoding="utf-8"))
    assert saved["left_out"] == [ids[1]]


def test_failed_image_is_kept_in_the_analysis(tmp_path, monkeypatch):
    app = _app(tmp_path, monkeypatch, names=("one", "two"))
    Path(app.images[1].path).write_bytes(b"not a tiff")
    app.start_batch({})
    while app.progress.running:
        time.sleep(0.05)
    st = app.analyzed()["states"]
    assert st[app.images[0].id]["state"] == "done" and st[app.images[1].id]["state"] == "failed"
    assert st[app.images[1].id]["why"]


def test_thumbnails(tmp_path, monkeypatch):
    data, info, _ = synthetic()
    rows, meta = thumbs.make(data[None], info, 1)
    assert meta["channels"] == 3 and meta["frames"] == [1] and meta["crop"] is None and rows.dtype == np.uint8
    assert rows.shape == (3 * meta["h"], meta["w"]) and max(meta["w"], meta["h"]) == thumbs.SIDE
    # a large field: a part with the cells, wide enough for them
    big = ImageInfo("x", "x", 1, 1, 1, 4000, 4000, "uint16", 0.1, None, "µm")
    side = thumbs.crop_side(big)
    assert side == round(thumbs.SIDE / thumbs.CELL_PX * thumbs.CELL_UM / 0.1)
    sig = np.zeros((4000, 4000), np.float32)
    sig[3000:3400, 500:900] = 1
    y, x = thumbs.crop_box(sig, side)
    assert y <= 3000 and y + side >= 3400 and x <= 500 and x + side >= 900
    # a time-lapse: frames spread over the whole time
    tl = np.repeat(data[None], 20, axis=0)
    _, m = thumbs.make(tl, info, 1)
    assert m["frames"][0] == 1 and m["frames"][-1] == 20 and len(m["frames"]) == thumbs.FRAMES
    # kept, and made again when the file changes
    app = _app(tmp_path, monkeypatch, names=("one",))
    png, head = app.thumb({"path": app.images[0].id, "look": json.dumps({"mode": "fa", "picked": {"1": "#ff0000"}})})
    head = json.loads(head)
    assert png[:4] == b"\x89PNG" and head["colors"][1] == "#ff0000" and len(head["colors"]) == 3
    kept = list((Path(app.results_folder()) / ".thumbs").glob("*.png"))
    assert len(kept) == 1
    reads = []
    thumbs.get([kept[0].parent], app.images[0].id, app.images[0].path, 0, 1, lambda: reads.append(1))
    assert not reads


def test_kept_deconvolutions_folder_and_size(tmp_path, monkeypatch):
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path / "home"))
    monkeypatch.delenv("FOCI_ANALYZER_CACHE_DIR", raising=False)
    monkeypatch.delenv("FOCI_ANALYZER_CACHE_GB", raising=False)
    monkeypatch.setattr(keep.shutil, "disk_usage", lambda d: type("U", (), {"free": 10**12})())  # also on a full disk
    monkeypatch.setattr(models, "python_for", lambda op: "")  # the networks of this computer are not asked
    from foci_analyzer.server import App
    app = App()
    keep.put("abc", np.ones((2, 8, 8), np.float32), "here")
    assert keep.get("abc") is not None
    other = tmp_path / "big disk" / "kept"
    p = app.set_program({"cache_dir": str(other), "cache_gb": 2})
    for _ in range(100):
        if not app.moving["running"]:
            break
        time.sleep(0.05)
    assert keep.folder() == other and keep.limit() == 2e9 and keep.get("abc") is not None
    assert (other / "abc.npy").is_file() and not (keep.default_folder() / "abc.npy").exists()
    assert p["kept"]["own_folder"] and p["kept"]["gb"] == 2
    app.set_program({"cache_dir": "", "move": False, "cache_gb": None})  # back to the defaults
    assert keep.folder() == keep.default_folder() and keep.limit() == 10e9
    assert "FOCI_ANALYZER_CACHE_DIR" not in os.environ
    from foci_analyzer.server import ApiError
    with pytest.raises(ApiError):
        app.set_program({"cache_gb": "lots"})
    again = App()  # kept for the next start
    assert again.program["cache_gb"] is None and not again.program["cache_dir"]
