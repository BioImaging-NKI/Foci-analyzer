"""Tests of the analysis on a made-up image with known nuclei and foci."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import tifffile

from foci_analyzer import analysis as an
from foci_analyzer import batch, config, pipeline, stats, tracking
from foci_analyzer.experiment import ImageEntry
from foci_analyzer.io import ImageInfo
from foci_analyzer.stages import StageCache

PX, ZS = 0.2, 0.6


def synthetic(seed=0, slices=5, shift=0.0):
    """Two nuclei (channel 1) with 6 and 3 foci in channel 2; channel 3 has the same foci, moved by `shift` px."""
    rng = np.random.default_rng(seed)
    z, y, x = np.mgrid[:slices, :128, :160].astype(np.float32)
    nuclei = np.zeros((slices, 128, 160), np.float32)
    for cy, cx in ((40, 45), (85, 110)):
        nuclei += 800 * (((y - cy) / 26) ** 2 + ((x - cx) / 30) ** 2 < 1)
    spots = [(2, 30, 35), (2, 45, 60), (1, 52, 38), (3, 28, 52), (2, 40, 30), (2, 55, 55), (2, 80, 100), (1, 95, 120), (3, 90, 105)]

    def foci(dx):
        out = np.zeros_like(nuclei)
        for sz, sy, sx in spots:
            out += 600 * np.exp(-(((y - sy) ** 2 + (x - sx - dx) ** 2) / (2 * 1.2**2) + (z - (sz if slices > 1 else 0)) ** 2 / (2 * 0.8**2)))
        return out

    data = np.stack([nuclei, 60 * (nuclei > 0) + foci(0), 60 * (nuclei > 0) + foci(shift)])
    data = rng.poisson(data + 20).astype(np.uint16)
    info = ImageInfo("x.tif", "x", 1, 3, slices, 128, 160, "uint16", PX, ZS if slices > 1 else None, "µm")
    return data, info, spots


def settings(**foci):
    s = config.Settings()
    s.segmentation.exclude_on_edges, s.segmentation.method = False, "threshold"
    s.foci = [config.FociChannelSettings(channel=2, **foci), config.FociChannelSettings(channel=3, **foci)]
    return s


@pytest.mark.parametrize("dimension", ["3D", "max projection", "extended depth of focus", "sum projection"])
@pytest.mark.parametrize("flt", ["DoG", "LoG", "wavelet"])
def test_finds_the_foci(dimension, flt):
    data, info, spots = synthetic()
    s = settings(filter=flt)
    s.foci_general.dimension = dimension
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    assert len(r.cells) == 2
    assert sorted(r.cells["foci_ch2"]) == [3, 6]
    f = r.foci[r.foci.channel == 2]
    for _, sy, sx in spots:  # every focus within a pixel of where it was put
        assert np.min(np.hypot(f.x / PX - sx, f.y / PX - sy)) < 1.0
    assert (r.cells["fraction_ch2_with_ch3"] == 1).all()
    assert (r.cells["pearson_ch2_ch3"] > 0.5).all()


def test_colocalization_ends_when_foci_are_apart():
    data, info, _ = synthetic(shift=9.0)
    s = settings()
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    assert (r.cells["fraction_ch2_with_ch3"] == 0).all()
    s.colocalization.method, s.colocalization.max_distance = "centroid distance", 2.5
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    assert (r.cells["fraction_ch2_with_ch3"] == 1).all()  # 9 px = 1.8 µm is inside 2.5 µm
    s.colocalization.chance_repeats = 20
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    assert r.cells["chance_ch2_with_ch3"].between(0, 1).all()


def test_threshold_change_repeats_only_the_last_stages():
    data, info, _ = synthetic()
    s, cache = settings(), StageCache()
    pipeline.analyze_frame(cache, "k", data, info, s)
    cache.computed.clear()
    s.foci[0].sensitivity = 12.0
    pipeline.analyze_frame(cache, "k", data, info, s)
    assert cache.computed == ["extents", "tables"]
    cache.computed.clear()
    s.foci[1].size = 0.7
    pipeline.analyze_frame(cache, "k", data, info, s)
    assert "segment" not in cache.computed and cache.computed.count("filter") == 1


def test_half_maximum_extent_does_not_depend_on_the_threshold():
    data, info, _ = synthetic()
    sizes = []
    for thr in (6.0, 15.0):
        r = pipeline.analyze_frame(StageCache(), "k", data, info, settings(sensitivity=thr))
        sizes.append(r.foci[r.foci.channel == 2]["size"].sum())
    assert sizes[0] == pytest.approx(sizes[1], rel=0.05)
    t = [pipeline.analyze_frame(StageCache(), "k", data, info, settings(sensitivity=thr, extent="threshold"))
         .foci["size"].sum() for thr in (6.0, 15.0)]
    assert t[0] > 1.2 * t[1]


def test_scopes_binning_and_border():
    data, info, _ = synthetic()
    for scope in ("per cell", "fixed value"):
        r = pipeline.analyze_frame(StageCache(), "k", data, info, settings(threshold_scope=scope))
        assert r.cells["foci_ch2"].sum() in (9, 10)  # a fixed default of 5 x noise may let one more through
    s = settings(size=0.6)
    s.image.xy_binning, s.image.crop_border = 2, 4
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    assert r.cal.pixel_size == pytest.approx(2 * PX) and r.labels.shape[-1] == (160 - 8) // 2
    assert r.cells["foci_ch2"].sum() >= 7


def test_no_cells_and_labels_from_file(tmp_path):
    data, info, _ = synthetic(slices=1)
    s = settings()
    s.image.nuclei_channel = 0
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    assert len(r.cells) == 1 and r.cells["foci_ch2"][0] >= 9 and r.cells["check"][0] == ""
    lab = np.zeros((128, 160), np.uint16)
    lab[10:70, 10:80] = 7
    tifffile.imwrite(tmp_path / "x.tif", lab)
    s = settings()
    s.segmentation.method, s.segmentation.labels_folder = "labels from file", str(tmp_path)
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    assert len(r.cells) == 1 and r.cells["foci_ch2"][0] >= 6


def test_expand_and_filter_labels():
    cal = an.Calibration(PX, ZS, "µm")
    lab = np.zeros((1, 60, 60), np.int32)
    lab[0, 20:30, 20:30] = 1
    lab[0, 0:4, 0:4] = 2
    grown = an.expand(lab, cal, 1.0)
    assert grown[0, 17, 25] == 1 and grown[0, 10, 25] == 0
    assert (an.expand(lab, cal, np.inf) > 0).all()
    kept = an.filter_labels(lab, cal, 1.5, 50, True)
    assert kept.max() == 1 and kept[0, 25, 25] == 1 and kept[0, 1, 1] == 0


def test_holm_and_compare():
    assert stats.holm([0.01, 0.04, 0.03]) == pytest.approx([0.03, 0.06, 0.06])
    rng = np.random.default_rng(0)
    rows = [{"condition": c, "folder": f"{c}{e}", "image": f"im{i}", "foci": v}
            for c, mu in (("a", 5), ("b", 9), ("c", 5)) for e in range(3) for i in range(2)
            for v in rng.poisson(mu, 15)]
    df = pd.DataFrame(rows)
    out = stats.compare(df, "foci", "folder")
    assert [s["n"] for s in out["summary"]] == [3, 3, 3] and out["test"] == "Welch t-test"
    p = {(x["a"], x["b"]): x["p_holm"] for x in out["pairs"]}
    assert p[("a", "b")] < 0.05 and p[("a", "c")] > 0.05
    assert stats.compare(df, "foci", "cell")["summary"][0]["n"] == 90
    with pytest.raises(ValueError, match="not a number"):
        stats.compare(df, "image", "cell")


def test_overlap_tracking():
    a = np.zeros((1, 40, 40), np.int32)
    a[0, 5:15, 5:15], a[0, 25:35, 25:35] = 1, 2
    b = np.zeros_like(a)
    b[0, 26:36, 26:36], b[0, 6:11, 6:16], b[0, 11:16, 6:16] = 1, 2, 3  # moved; the other one split in two
    links = tracking.link_overlap([a, b])
    assert links[0] == {1: (1, 0), 2: (2, 0)}
    assert links[1][1] == (2, 0)
    # two halves: a division; both are new tracks from track 1, which ends
    assert {links[1][2], links[1][3]} == {(3, 1), (4, 1)}
    # a small piece split off (the segmentation): no division; the large part keeps the track
    c = np.zeros_like(a)
    c[0, 5:14, 5:15], c[0, 14:16, 5:8] = 1, 2
    links = tracking.link_overlap([a, c])
    assert links[1][1] == (1, 0) and links[1][2] == (3, 0)


def test_batch_writes_tables(tmp_path):
    data, _, _ = synthetic()
    for name in ("one", "two"):
        tifffile.imwrite(tmp_path / f"{name}.tif", data.transpose(1, 0, 2, 3), imagej=True, metadata={
            "axes": "ZCYX", "spacing": ZS, "unit": "micron"}, resolution=(1 / PX, 1 / PX))
    images = [ImageEntry(str(tmp_path / f"{n}.tif"), n, "cond", str(tmp_path), 0, str(tmp_path / f"{n}.tif"))
              for n in ("one", "two")]
    import threading
    results, progress = batch.Results(), batch.Progress()
    batch.run(images, settings(), str(tmp_path / "out"), results, progress, threading.Lock(), labels=True, save_images=True)
    assert not progress.errors and progress.done == 2
    assert (tmp_path / "out" / "cells.tsv").is_file() and not (tmp_path / "out" / "cells.csv").exists()
    import zipfile
    with zipfile.ZipFile(tmp_path / "out" / "images" / "cond_one.zip") as z:  # for Fiji: one TIFF in a zip
        assert z.namelist() == ["cond_one.tif"]
        z.extractall(tmp_path / "unzipped")
    with tifffile.TiffFile(tmp_path / "unzipped" / "cond_one.tif") as tf:  # the image + outlines
        assert tf.series[0].shape == (5, 3, 128, 160) and len(tf.imagej_metadata["Overlays"]) >= 2 + 18
        assert tf.pages[0].compression == 1  # Fiji drops the overlay of a compressed file
    from foci_analyzer import export  # the store the viewer reads back gives the same result
    c, f = results.cells, results.foci
    back = export.load_store(export.store_path(tmp_path / "out", images[0].id), 0, c[c["path"] == images[0].id],
                             f[f["image"] == "one"])
    assert int(back.labels.max()) == 2 and [len(ch.kept) for ch in back.channels] == [9, 9] and len(back.cells) == 2
    saved = tifffile.imread(tmp_path / "out" / "labels" / "cond_one_foci_ch2.tif")
    assert saved.shape == (5, 128, 160) and saved.max() == 9
    assert tifffile.imread(tmp_path / "out" / "labels" / "cond_one_cells.tif").max() == 2
    assert len(results.cells) == 4 and results.cells["foci_ch2"].sum() == 18
    again = batch.Results()
    assert again.load(tmp_path / "out") and len(again.foci) == len(results.foci)
    assert again.meta["settings"] == config.to_dict(settings())


def test_preview_overlays_parts_and_cancel(tmp_path, monkeypatch):
    """The window's side of an analysis: preview, overlays of every kind, a part of the image, cancel."""
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path / "home"))
    from foci_analyzer.server import ApiError, App
    data, _, _ = synthetic()
    path = tmp_path / "one.tif"
    tifffile.imwrite(path, data.transpose(1, 0, 2, 3), imagej=True, metadata={"axes": "ZCYX", "spacing": ZS, "unit": "micron"},
                     resolution=(1 / PX, 1 / PX))
    app = App()
    app.set_conditions([{"name": "c", "folders": [str(path)], "pattern": "*", "recursive": False}])
    image = app.images[0].id
    with pytest.raises(ApiError):  # an overlay never starts an analysis itself
        app.overlay({"path": image, "kind": "cells"})
    s = config.to_dict(settings())
    s["colocalization"]["enabled"] = True
    p = app.preview({"path": image, "settings": s})
    assert p["cells"] == 2 and [c["foci"] for c in p["channels"]] == [9, 9] and p["part"] is None
    assert {(c["a"], c["b"]): c["with"] for c in p["coloc"]} == {(2, 3): 9, (3, 2): 9}
    assert all(c["chance"] is not None and c["chance"] < 0.5 for c in p["coloc"])
    for kind, extra in (("cells", {}), ("foci", {"ch": "2"}), ("coloc", {}), ("overlap", {}), ("value", {"col": "foci_ch2"})):
        raw, w, h = app.overlay({"path": image, "kind": kind, "z": "mip", **extra})
        plane = np.frombuffer(raw, "<u2").reshape(h, w)
        assert (w, h) == (160, 128) and plane.any(), kind
        if kind == "value":  # the cell with 6 foci is the top of the color scale, the one with 3 the bottom
            assert set(np.unique(plane)) == {0, 1, 65535}
    cand = np.frombuffer(app.candidates({"path": image, "ch": "2"}), "<f4").reshape(-1, 6)
    assert (cand[:, 5] == 2).sum() == 9  # every focus colocalizes
    # smooth outlines: one polygon per cell, [label, n, x1, y1, ...]
    poly = np.frombuffer(app.contours({"path": image, "kind": "cells", "z": "mip"}), "<f4")
    labels, k = [], 0
    while k < len(poly):
        labels.append(int(poly[k])); k += 2 + 2 * int(poly[k + 1])
    assert labels == [1, 2]
    # a cell removed by hand leaves the tables with its foci, is remembered in the results folder, and comes back
    _, y, x = (np.argwhere(app.shown(image, 0).labels == 1).mean(0) + 0.5).astype(int)
    q = app.toggle_cell({"path": image, "x": x, "y": y, "z": -1})
    assert q["toggled"] == "removed" and q["cells"] == 1 and q["removed"] == [1] and sum(c["foci"] for c in q["channels"]) < 18
    assert (Path(app.results_folder()) / "removed_cells.tsv").is_file()
    assert app.preview({"path": image, "settings": s})["removed"] == [1]  # analyzed again: still removed
    assert app.toggle_cell({"path": image, "x": x, "y": y, "z": -1})["cells"] == 2
    # only the left half: one nucleus, and everything is placed where it is in the whole image
    part = app.preview({"path": image, "settings": s, "box": [0, 0, 80, 128]})
    assert part["cells"] == 1 and part["offset"] == [0, 0] and part["part"][2:] == [80, 128]
    right = app.preview({"path": image, "settings": s, "box": [72, 0, 160, 128]})
    assert right["cells"] == 1 and right["offset"] == [72, 0]
    cand = np.frombuffer(app.candidates({"path": image, "ch": "2"}), "<f4").reshape(-1, 6)
    assert cand[cand[:, 5] > 0, 0].min() > 90  # x of the foci of the right nucleus, in image pixels
    assert app.cancel() == {"stopped": True}
    s["foci"][0]["size"] = 0.7  # something new to compute: it is stopped before it starts
    app.set_settings(s)
    app.cache.canceled = True
    with pytest.raises(ApiError, match="stopped"):
        app.frame(image, 0)
    assert app.preview({"path": image, "settings": s})["cells"] == 2  # a new request clears the stop


def test_stitch_slices():
    z0 = np.zeros((3, 20, 20), np.int32)
    z0[0, 2:8, 2:8], z0[1, 3:9, 3:9], z0[2, 3:9, 3:9] = 1, 2, 5  # one object, numbered differently per slice
    z0[0, 12:18, 12:18] = 2  # an object in the first slice only
    z0[2, 12:18, 2:8] = 1  # a new object in the last slice
    out = an.stitch_slices(z0)
    assert out[0, 5, 5] == out[1, 5, 5] == out[2, 5, 5] == 1
    assert len({out[0, 15, 15], out[2, 15, 5], 1}) == 3 and out.max() == 3
    apart = np.zeros((2, 20, 20), np.int32)
    apart[0, 0:5, 0:5], apart[1, 4:9, 4:9] = 1, 1  # barely touching: two objects
    assert an.stitch_slices(apart).max() == 2
    cap = np.zeros((2, 20, 20), np.int32)
    cap[0, 2:18, 2:18], cap[1, 8:12, 8:12] = 1, 1  # a small cap on a large section: one object
    assert an.stitch_slices(cap).max() == 1
    split = np.zeros((2, 20, 20), np.int32)
    split[0, 2:18, 2:18], split[1, 2:18, 2:9], split[1, 2:18, 11:18] = 1, 1, 2  # split in the second slice
    assert an.stitch_slices(split).max() == 1


def test_wavelet_counts_like_dog():
    data, info, _ = synthetic(seed=3)
    counts = {}
    for flt in ("DoG", "wavelet"):
        r = pipeline.analyze_frame(StageCache(), "w", data, info, settings(filter=flt))
        counts[flt] = [len(c.kept) for c in r.channels]
    assert counts["wavelet"] == counts["DoG"] == [9, 9]


def test_batch_continues_and_keeps_the_segmentation(tmp_path, monkeypatch):
    """A run takes over the images whose tables still fit (a stopped run continues), and with other foci settings
    it uses the nuclei of before instead of segmenting again."""
    import threading
    data, _, _ = synthetic()
    images = []
    for name in ("one", "two"):
        tifffile.imwrite(tmp_path / f"{name}.tif", data.transpose(1, 0, 2, 3), imagej=True, metadata={
            "axes": "ZCYX", "spacing": ZS, "unit": "micron"}, resolution=(1 / PX, 1 / PX))
        images.append(ImageEntry(str(tmp_path / f"{name}.tif"), name, "cond", str(tmp_path), 0, str(tmp_path / f"{name}.tif")))
    out = str(tmp_path / "out")
    first, progress = batch.Results(), batch.Progress()
    batch.run(images[:1], settings(), out, first, progress, threading.Lock())  # as if stopped after one image
    assert progress.reused == 0 and progress.done == 1

    segmented = []
    monkeypatch.setattr(batch, "WORKERS", 1)  # in this process, where _segment is watched
    real = pipeline._segment
    monkeypatch.setattr(pipeline, "_segment", lambda *a, **k: (segmented.append(1), real(*a, **k))[1])
    results, progress = batch.Results(), batch.Progress()
    batch.run(images, settings(), out, results, progress, threading.Lock())
    assert progress.reused == 1 and progress.done == 2 and not progress.errors
    assert len(segmented) == 1  # the second image only
    assert len(results.cells) == 4 and results.cells["foci_ch2"].sum() == 18
    assert list(results.cells["image"]) == ["one", "one", "two", "two"]

    segmented.clear()  # other foci settings: foci again, the nuclei of before
    other = settings(sensitivity=12.0)
    again, progress = batch.Results(), batch.Progress()
    batch.run(images, other, out, again, progress, threading.Lock())
    assert progress.reused == 0 and not segmented and not progress.errors
    assert list(again.cells["area"]) == list(results.cells["area"])

    s = settings(sensitivity=12.0)  # other nuclei settings: segmented again
    s.segmentation.min_diameter = 5.0
    batch.run(images, s, out, batch.Results(), batch.Progress(), threading.Lock())
    assert len(segmented) == 2

    from foci_analyzer import curation  # a cell removed by hand: that image is analyzed again
    curation.save(out, pd.DataFrame([{"image": images[0].id, "frame": 1, "x": 45, "y": 40, "z": -1}]))
    progress = batch.Progress()
    batch.run(images, s, out, batch.Results(), progress, threading.Lock())
    assert progress.reused == 1


def _app_with_image(tmp_path, monkeypatch, name="one"):
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path / "home"))
    from foci_analyzer.server import App
    data, _, _ = synthetic()
    path = tmp_path / f"{name}.tif"
    tifffile.imwrite(path, data.transpose(1, 0, 2, 3), imagej=True, metadata={"axes": "ZCYX", "spacing": ZS, "unit": "micron"},
                     resolution=(1 / PX, 1 / PX))
    app = App()
    app.set_conditions([{"name": "c", "folders": [str(path)], "pattern": "*", "recursive": False}])
    return app, app.images[0].id


def test_check_before_a_run(tmp_path, monkeypatch):
    app, _ = _app_with_image(tmp_path, monkeypatch)
    s = config.to_dict(settings())
    assert app.check_batch({"settings": s})["warnings"] == []
    s["foci"][1]["channel"] = 4  # the image has 3 channels
    s["foci_general"]["deconvolve"] = True  # a TIFF does not say which microscope
    s["segmentation"]["method"] = "labels from file"
    w = app.check_batch({"settings": s})["warnings"]
    assert any("labels folder" in x for x in w)
    assert any("one has 3 channels, the settings use channel 4" in x for x in w)
    assert any("cannot be deconvolved" in x and "widefield or confocal" in x for x in w)


def test_compare_with_another_run(tmp_path, monkeypatch):
    import threading
    app, _ = _app_with_image(tmp_path, monkeypatch)
    first = str(tmp_path / "first")
    batch.run(app.images, settings(), first, batch.Results(), batch.Progress(), threading.Lock())
    s = settings(sensitivity=30.0)  # fewer foci
    app.set_settings(config.to_dict(s))
    batch.run(app.images, s, app.results_folder(), app.results, app.progress, threading.Lock())
    import json
    assert app.compare_with({"path": first}) == {"other": "analysis “Analysis 1”"}
    r = json.loads(app.results_json())
    assert r["meta"]["conditions"] == ["c", "c · Analysis 1 (first)"]
    assert any("sensitivity: 8.0 → 30.0" in d for d in r["meta"]["other"]["differences"])
    cond = r["cells"]["columns"].index("condition")
    assert sorted({row[cond] for row in r["cells"]["data"]}) == ["c", "c · Analysis 1 (first)"]
    st = app.compare({"table": "cells", "measure": "foci_ch2", "unit": "cell"})
    assert {x["condition"] for x in st["summary"]} == {"c", "c · Analysis 1 (first)"}
    from foci_analyzer.server import ApiError
    with pytest.raises(ApiError, match="itself"):
        app.compare_with({"path": app.results_folder()})
    assert app.compare_with({"clear": True}) == {"other": None}
    assert json.loads(app.results_json())["meta"]["conditions"] == ["c"]


def test_figure_panels(tmp_path, monkeypatch):
    app, image = _app_with_image(tmp_path, monkeypatch)
    s = config.to_dict(settings())
    app.preview({"path": image, "settings": s})
    display = [{"on": True, "lo": 0, "hi": 900, "color": c} for c in ([0, 0, 255], [0, 255, 0], [255, 0, 255])]
    r = app.save_figure({"path": image, "z": "mip", "display": display, "cell": 1,
                         "overlays": {"cells": True, "foci": [2, 3]}})
    assert r["panels"] == ["Image", "Cells and foci"]
    from PIL import Image
    png = Image.open(r["path"])
    assert png.width > 2 * 360 and png.mode == "RGB"
    svg = Path(r["path"]).with_suffix(".svg").read_text(encoding="utf-8")
    assert svg.count("<image") == 2 and "Cells and foci" in svg and " µm</text>" in svg
    from foci_analyzer import export
    assert [export.nice_length(w) for w in (25.6, 100, 7)] == [5.0, 20.0, 2.0]


def test_opacity_of_the_overlays_in_pictures():
    from foci_analyzer import export
    plane, lab = np.full((20, 20), 100, np.uint16), np.zeros((20, 20), np.int32)
    lab[5:15, 5:15] = 1
    show, over = [{"lo": 0, "hi": 200, "color": (0, 0, 255)}], [{"labels": lab, "color": (255, 255, 255), "halo": True, "fill": 0.35}]
    none, full, half = (export.render_rgb([plane], show, o, a).astype(int) for o, a in (([], 1.0), (over, 1.0), (over, 0.5)))
    assert abs(half - (none + full) / 2).max() <= 1 and (full != none).any()


def test_the_viewer_hears_the_colocalization_method_of_the_analysis_shown(tmp_path, monkeypatch):
    app, image = _app_with_image(tmp_path, monkeypatch)
    s = config.to_dict(settings())
    s["colocalization"]["method"] = "centroid distance"
    assert app.preview({"path": image, "settings": s})["coloc_method"] == "centroid distance"
    s["colocalization"]["method"] = "overlap"
    app.set_settings(s)  # changed, not analyzed again: the foci shown still colocalize by their distance
    assert app._payload(app.last_result(image, 0), False)["coloc_method"] == "centroid distance"


def test_earlier_runs_are_kept_and_can_be_opened(tmp_path, monkeypatch):
    import threading
    app, image = _app_with_image(tmp_path, monkeypatch)
    folder = Path(app.results_folder())
    first, second = settings(), settings(sensitivity=30.0)
    app.set_settings(config.to_dict(first))
    batch.run(app.images, first, str(folder), app.results, app.progress, threading.Lock())
    batch.run(app.images, first, str(folder), app.results, app.progress, threading.Lock())  # the same: continued
    assert not (folder / batch.EARLIER).exists()
    app.set_settings(config.to_dict(second))
    batch.run(app.images, second, str(folder), app.results, app.progress, threading.Lock())
    earlier = list((folder / batch.EARLIER).iterdir())
    assert len(earlier) == 1 and (earlier[0] / "run.json").is_file() and (earlier[0] / ".viewer").is_dir()
    runs = app.runs()["runs"]
    assert [r["last"] for r in runs] == [True, False] and runs[0]["shown"]
    assert any("sensitivity: 8.0 → 30.0" in d for d in runs[1]["differences"])  # its value → the last run's
    assert [r["name"] for r in runs] == ["Analysis 2", "Analysis 1"]
    assert earlier[0].name == "Analysis 1"
    assert app.stored(image, 0) is not None  # the last run, with its settings
    # the earlier run, with its settings: its tables, and the viewer shows its outlines and foci
    r = app.open_run({"path": runs[1]["path"], "settings": True})
    assert r["settings"] == config.to_dict(first)
    shown = app.stored(image, 0)
    assert shown is not None and sum(len(ch.kept) for ch in shown.channels) == 18
    from foci_analyzer import export
    store = export.store_path(app.results.folder, image)
    store.rename(store.with_suffix(".aside"))
    assert app.stored(image, 0) is None  # the tables have the image, its outlines are gone: not shown, no error
    store.with_suffix(".aside").rename(store)
    import json
    meta = json.loads(app.results_json())["meta"]
    assert meta["current"] and not meta["run"]["last"]
    # another results folder: its last run (none yet)
    app.set_conditions([{"name": "c", "folders": [str(tmp_path / "one.tif")], "pattern": "*", "recursive": False}],
                       str(tmp_path / "elsewhere"))
    assert not len(app.results.cells) and app.runs()["runs"] == []
