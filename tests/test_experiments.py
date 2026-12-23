"""Experiments as things: remembered, named, opened again (start screen), and the analysis cards' numbers."""

import json
from pathlib import Path

import pytest

from foci_analyzer import config, recent
from test_analyses import _analyze, _app


def test_default_name():
    assert recent.default_name(Path("D:/data/p53 IRF3/Foci_Analyzer_results")) == "p53 IRF3"
    assert recent.default_name(Path("D:/data/p53/results")) == "p53"
    assert recent.default_name(Path("D:/data/organoids 4 Gy")) == "organoids 4 Gy"


def test_cover_takes_the_first_image_of_each_condition():
    state = {"images": ["a1", "a2", "a3", "b1", "c1", "c2"], "image_conditions": ["A", "A", "A", "B", "C", "C"],
             "left_out": ["a1"]}
    assert recent.cover(state) == ["a2", "b1", "c1", "a3"]


def test_an_experiment_is_remembered_and_opened_again(tmp_path, monkeypatch):
    from foci_analyzer.server import ApiError
    app = _app(tmp_path, monkeypatch)
    first = app.results_folder()
    ids = [i.id for i in app.images]
    assert app.experiment_state()["name"] == tmp_path.name and not app.experiment_state()["named"]
    _analyze(app, images=ids[:1])
    app.rename_experiment({"name": "  Foci   test "})
    assert app.experiment_state()["name"] == "Foci test"
    own = config.to_dict(app.settings)
    own["foci"][0]["sensitivity"] = 11.0  # tried after the analysis, not analyzed: comes back with the experiment
    app.set_settings(own)

    [card] = app.experiments()["experiments"]
    assert card["name"] == "Foci test" and card["found"] and card["images"] == 3
    assert card["latest"]["name"] == "Analysis 1" and (card["latest"]["images"], card["latest"]["of"]) == (1, 3)
    assert card["conditions"] == [{"name": "c", "images": 3}] and card["cover"] == ids
    assert app.experiments()["current"] == recent.key(first)
    png, meta = app.experiment_thumb({"results": first, "id": ids[0]})
    assert png[:4] == b"\x89PNG" and json.loads(meta)["channels"] == 3
    with pytest.raises(ApiError):
        app.experiment_thumb({"results": first, "id": str(tmp_path / "elsewhere.tif")})

    # a new experiment: empty; the first stays in the list
    state = app.new_experiment()
    assert state["images"] == [] and state["name"] == "" and not len(app.results.cells)
    assert len(app.experiments()["experiments"]) == 1
    other = tmp_path / "b"
    other.mkdir()
    (other / "x.tif").write_bytes((tmp_path / "one.tif").read_bytes())
    app.set_conditions([{"name": "d", "folders": [str(other)], "pattern": "*", "recursive": False}])
    app.set_settings(config.to_dict(config.Settings()))
    assert [x["name"] for x in app.experiments()["experiments"]] == ["b", "Foci test"]  # not analyzed: listed still

    out = app.open_experiment({"results": first})
    assert out["opened"] == "Foci test" and [c["name"] for c in out["conditions"]] == ["c"]
    assert out["settings"]["foci"][0]["sensitivity"] == 11.0
    assert sorted(app.results.cells["image"].unique()) == ["one"]
    # and back: the second one, which has no results folder yet, from the list's copy
    out = app.open_experiment({"results": str(other / "Foci_Analyzer_results")})
    assert [c["name"] for c in out["conditions"]] == ["d"] and len(out["images"]) == 1
    assert out["settings"] == config.to_dict(config.Settings()) and not len(app.results.cells)

    app.forget_experiment({"results": first})
    assert [x["name"] for x in app.experiments()["experiments"]] == ["b"]


def test_a_results_folder_of_an_older_version_opens_its_analysis(tmp_path, monkeypatch):
    app = _app(tmp_path, monkeypatch)
    _analyze(app)
    folder = Path(app.results_folder())
    (folder / "experiment.json").unlink()
    (Path(app.results_folder()).parent / "home" / recent.FILE).unlink()
    app.new_experiment()
    out = app.open_experiment({"results": str(folder)})
    assert len(out["images"]) == 3 and [c["name"] for c in out["conditions"]] == ["c"]
    assert (folder / "experiment.json").is_file()  # from now on it has one


def test_another_results_folder_for_a_new_experiment_replaces_its_entry(tmp_path, monkeypatch):
    app = _app(tmp_path, monkeypatch)
    before = app.results_folder()
    assert [x["results"] for x in recent.load(tmp_path / "home")] == [recent.key(before)]
    app.set_conditions(app._conditions(), str(tmp_path / "elsewhere"))
    assert [x["results"] for x in recent.load(tmp_path / "home")] == [recent.key(tmp_path / "elsewhere")]


def test_analysis_cards(tmp_path, monkeypatch):
    app = _app(tmp_path, monkeypatch)
    ids = [i.id for i in app.images]
    _analyze(app, images=ids[:2])
    s = config.to_dict(app.settings)
    s["foci"][0]["sensitivity"] = 12.0
    app.set_settings(s)
    _analyze(app, images=ids[2:], how="new", name="Strict")
    app.leave_out({"ids": ids[1:2]})
    latest, first = app.runs()["runs"]
    assert latest["name"] == "Strict" and latest["shown"] and latest["differences"] == []
    assert latest["conditions"] == [{"name": "c", "images": 1, "of": 2}] and latest["missing"] == [ids[0]]
    assert first["conditions"] == [{"name": "c", "images": 1, "of": 2}] and first["missing"] == [ids[2]]
    assert any("sensitivity: 8.0 → 12.0" in d for d in first["differences"])  # its settings → those shown
    assert latest["summary"] == "threshold 2D · foci 3D in channels 2, 3"
    # its settings, without showing it
    assert app.use_run_settings({"path": first["path"]})["foci"][0]["sensitivity"] == 8.0
    assert app.results.meta["name"] == "Strict"


def test_an_analysis_from_before_names_keeps_its_date_when_it_grows(tmp_path, monkeypatch):
    import time

    from foci_analyzer import batch
    app = _app(tmp_path, monkeypatch)
    ids = [i.id for i in app.images]
    _analyze(app, images=ids[:1])
    run = Path(app.results_folder()) / "run.json"
    meta = json.loads(run.read_text(encoding="utf-8"))
    when = time.strftime("%Y") + "-12-01 10:00"
    meta.pop("name"), meta.pop("created")
    meta["when"] = when
    run.write_text(json.dumps(meta), encoding="utf-8")
    app.results.load(app.results_folder())
    _analyze(app, images=ids[1:2])
    assert app.results.meta["name"] == batch.short_when(when) and len(app.results.meta["images"]) == 2


def test_the_experiment_of_an_older_version_joins_the_list(tmp_path, monkeypatch):
    app = _app(tmp_path, monkeypatch)
    (tmp_path / "home" / recent.FILE).unlink()  # as after an update from 2.0.0b19: only last_experiment.json
    from foci_analyzer.server import App
    again = App()
    assert [x["name"] for x in again.experiments()["experiments"]] == [tmp_path.name]
    assert again.experiments()["current"] == recent.key(app.results_folder())


def test_the_cell_card_draws_the_foci_as_the_viewer_does(tmp_path, monkeypatch):
    import io

    import numpy as np
    from PIL import Image

    from foci_analyzer import export
    from test_analysis import ZS
    app = _app(tmp_path, monkeypatch)
    image = app.images[0].id
    _analyze(app, images=[image])
    drawn, real = [], export.draw_markers
    monkeypatch.setattr(export, "draw_markers", lambda p, ch, *a: (drawn.append((ch, *a)), real(p, ch, *a))[1])
    rows = app.results.foci[app.results.foci["frame"] == 1]
    cell = int(rows["cell"].mode()[0])
    rows = rows[rows["cell"] == cell]

    def card(**o):
        q = {"path": image, "frame": "1", "cell": str(cell), "overlays": json.dumps({"cells": True, "foci": [], "coloc": True, **o})}
        return np.asarray(Image.open(io.BytesIO(app.results_cell(q)[0])).convert("RGB")).astype(int)
    none = card()
    assert not drawn and max(none.shape) >= 2 * 256  # large enough for smooth lines on the screen
    dots = card(markers=[2, 3])
    channels = drawn[-1][0]
    assert [len(c["points"]) for c in channels] == [int((rows["channel"] == c).sum()) for c in (2, 3)]
    with_ = [c for c in rows.columns if c.startswith("with_ch")]
    assert sum(sum(c["colocalizes"]) for c in channels) == int(rows[with_].fillna(0).astype(float).any(axis=1).sum())
    rings = card(markers=[2, 3], rings=True, ring_size=2)
    changed = [(abs(a - none).max(axis=2) > 20).sum() for a in (dots, rings)]
    assert 0 < changed[0] < changed[1]
    soft = card(markers=[2, 3], rings=True, ring_size=2, opacity=0.3)
    assert 0 < abs(soft - none).sum() < 0.5 * abs(rings - none).sum()
    assert (card(foci=[2, 3], smooth=True, opacity=0.5) != none).any()
    # one focus of the table pointed out, also with the markers off, and in its slice
    row = rows.iloc[0]
    q = {"path": image, "frame": "1", "cell": str(cell), "focus": f"{row['channel']}:{row['focus']}",
         "overlays": json.dumps({"cells": True, "foci": [], "markers": []})}
    ring = np.asarray(Image.open(io.BytesIO(app.results_cell(q)[0])).convert("RGB")).astype(int)
    assert (np.abs(ring - (255, 212, 0)).max(axis=2) < 30).sum() > 50
    assert abs(app.results_cell({**q, "z": "focus"})[1] - row["z"] / ZS) < 1.5
    assert app._card_focus("2:99999", app._stored_frame(app.results.folder, image, 0), cell) is None
    # removed by hand: red in the card, and the viewer keeps the white rings of the other cells
    r = app.last_result(image, 0) or app.frame(image, 0)
    app.preview({"path": image, "settings": config.to_dict(app.settings)})
    ask = {"path": image, "t": "0", "ch": "2"}
    before = np.frombuffer(app.candidates(ask), "<f4").reshape(-1, 6)
    assert (before[:, 5] == 2).any()
    k = r.binning
    y, x = (v[len(v) // 2] for v in np.nonzero(r.labels.max(0) == cell))
    app.set_cells({"path": image, "t": 0, "points": [[float(x * k + r.border), float(y * k + r.border), -1]], "remove": True})
    after = np.frombuffer(app.candidates(ask), "<f4").reshape(-1, 6)
    others = before[:, 4] != cell
    assert (after[others, 5] == before[others, 5]).all() and not (after[~others, 5] == 2).any()
    red = card() - none
    assert (red[..., 0] - red[..., 1] > 100).any()


def test_images_removed_from_a_folder_stay_out(tmp_path):
    """An image found in a folder and removed on the Experiment page is listed in its condition and not scanned;
    the condition keeps it after it is saved and read back."""
    import numpy as np
    import tifffile

    from foci_analyzer import experiment
    for name in ("a", "b"):
        tifffile.imwrite(tmp_path / f"{name}.tif", np.zeros((8, 8), np.uint16))
    removed = str(tmp_path / "b.tif")
    conds = experiment.conditions_from_dicts([{"name": "c", "folders": [str(tmp_path)], "removed": [removed]}])
    images, _ = experiment.scan(conds)
    assert [i.name for i in images] == ["a"]
    again = experiment.conditions_from_dicts([vars(c) for c in conds])
    assert again[0].removed == [removed]
    assert [i.name for i in experiment.scan(experiment.conditions_from_dicts([{"name": "c", "folders": [str(tmp_path)]}]))[0]] == ["a", "b"]


def test_the_order_chosen_is_kept(tmp_path):
    """Pictures dragged to another place: the condition keeps their order; images that came since go after them."""
    import numpy as np
    import tifffile

    from foci_analyzer import experiment
    for name in ("a", "b", "c"):
        tifffile.imwrite(tmp_path / f"{name}.tif", np.zeros((8, 8), np.uint16))
    order = [str(tmp_path / "c.tif"), str(tmp_path / "a.tif")]
    conds = experiment.conditions_from_dicts([{"name": "x", "folders": [str(tmp_path)], "order": order}])
    assert [i.name for i in experiment.scan(conds)[0]] == ["c", "a", "b"]
    assert experiment.conditions_from_dicts([vars(c) for c in conds])[0].order == order


def test_an_image_moved_from_a_folder_to_another_condition(tmp_path):
    """Moved by dragging: removed in the condition of its folder, added as a file to the other; it belongs to the
    other one only, whichever comes first."""
    import numpy as np
    import tifffile

    from foci_analyzer import experiment
    for name in ("a", "b"):
        tifffile.imwrite(tmp_path / f"{name}.tif", np.zeros((8, 8), np.uint16))
    b = str(tmp_path / "b.tif")
    for first in (True, False):
        conds = [{"name": "folder", "folders": [str(tmp_path)], "removed": [b]}, {"name": "other", "folders": [b]}]
        images, remarks = experiment.scan(experiment.conditions_from_dicts(conds if first else conds[::-1]))
        assert sorted((i.condition, i.name) for i in images) == [("folder", "a"), ("other", "b")] and not remarks
