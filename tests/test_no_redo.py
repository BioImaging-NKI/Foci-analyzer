"""Changing a foci setting repeats only what depends on it: not the segmentation (also not after a restart: the
results folder keeps it), not the deconvolution (kept on disk), and a part analyzed after the change shows the
cells and images of the whole frame around it."""

import numpy as np
import pytest
import tifffile

from foci_analyzer import config, keep, pipeline
from foci_analyzer.stages import StageCache
from test_analysis import PX, ZS, settings, synthetic


def test_settings_of_another_method_or_the_nuclei_channel_repeat_nothing():
    data, info, _ = synthetic()
    s = settings()
    cache = StageCache()
    pipeline.analyze_frame(cache, "k", data, info, s)
    cache.computed.clear()
    s.segmentation.flow_threshold = 1.2  # Cellpose only: the threshold method does not use it
    s.segmentation.probability = 0.3  # StarDist and InstanSeg only
    pipeline.analyze_frame(cache, "k", data, info, s)
    assert cache.computed == []
    s.foci_general.outside_distance = 1.0  # the cell border shift: no new segmentation or filtering
    pipeline.analyze_frame(cache, "k", data, info, s)
    assert "segment" not in cache.computed and "filter" not in cache.computed and "prepare" not in cache.computed
    assert "grow" in cache.computed and "candidates" in cache.computed


def test_used_settings():
    s = config.Settings()
    s.segmentation.method = "stardist"
    u = config.used(s.segmentation)
    assert "probability" in u and "flow_threshold" not in u and "threshold_factor" not in u
    s.segmentation.method = "cellpose"
    assert "flow_threshold" in config.used(s.segmentation)


def test_deconvolution_kept_on_disk(tmp_path, monkeypatch):
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path))
    monkeypatch.setattr(keep.shutil, "disk_usage", lambda d: type("U", (), {"free": 10**12})())  # also on a full disk
    rng = np.random.default_rng(1)
    stack = rng.integers(0, 1000, (4, 40, 50)).astype(np.uint16)
    name = keep.key(stack, "optics")
    assert keep.get(name) is None
    keep.put(name, stack.astype(np.float32) * 2, "CPU processor")
    arr, where = keep.get(name)
    assert np.array_equal(arr, stack * 2.0) and where.startswith("CPU processor")
    assert keep.key(stack, "other optics") != name and keep.key(stack[:, 1:], "optics") != name
    monkeypatch.setenv("FOCI_ANALYZER_CACHE_GB", "0")
    assert keep.get(name) is None


def _image(tmp_path):
    data, _, _ = synthetic()
    big = np.zeros((3, 5, 256, 320), data.dtype) + 20
    big[:, :, :128, :160], big[:, :, 128:, 160:] = data, data  # four nuclei, two on each side
    path = tmp_path / "one.tif"
    tifffile.imwrite(path, big.transpose(1, 0, 2, 3), imagej=True, metadata={"axes": "ZCYX", "spacing": ZS, "unit": "micron"},
                     resolution=(1 / PX, 1 / PX))
    return path


def test_kept_cells_and_the_whole_frame_around_a_part(tmp_path, monkeypatch):
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path / "home"))
    from foci_analyzer.server import App
    path = _image(tmp_path)
    app = App()
    app.set_conditions([{"name": "c", "folders": [str(path)], "pattern": "*", "recursive": False}], str(tmp_path / "out"))
    image = app.images[0].id
    s = config.to_dict(settings())
    p = app.preview({"path": image, "settings": s})
    assert p["cells"] == 4 and p["part"] is None
    # the segmentation of the whole image went to the results folder (in the background)
    for _ in range(100):
        if list((tmp_path / "out" / ".segmentation").glob("*.npz")):
            break
        import time
        time.sleep(0.05)
    assert list((tmp_path / "out" / ".segmentation").glob("*.npz"))
    # after a restart, another cell border shift: the nuclei come from the results folder
    app2 = App()
    app2.set_conditions([{"name": "c", "folders": [str(path)], "pattern": "*", "recursive": False}], str(tmp_path / "out"))
    s["foci_general"]["outside_distance"] = 1.0
    def no(*a, **k):
        raise AssertionError("segmented again")
    monkeypatch.setattr(pipeline, "_segment", no)
    p2 = app2.preview({"path": image, "settings": s})
    assert p2["cells"] == 4
    # now only the top left part, with yet another border shift: the cells around it stay in the overlay
    s["foci_general"]["outside_distance"] = 0.5
    p3 = app2.preview({"path": image, "settings": s, "box": [0, 0, 150, 120]})
    assert p3["part"] is not None
    raw, w, h = app2.overlay({"path": image, "kind": "cells", "z": "mip"})
    plane = np.frombuffer(raw, "<u2").reshape(h, w)
    assert plane[:120, :150].any() and plane[140:, 170:].any()  # inside the part, and the cells of the whole frame
    poly = np.frombuffer(app2.contours({"path": image, "kind": "cells", "z": "mip"}), "<f4")
    ids, k = [], 0
    while k < len(poly):
        ids.append(int(poly[k])); k += 2 + 2 * int(poly[k + 1])
    assert any(i < App.AROUND for i in ids) and any(i >= App.AROUND for i in ids)
    raw, w, h = app2.overlay({"path": image, "kind": "foci", "ch": "2", "z": "mip"})
    foci = np.frombuffer(raw, "<u2").reshape(h, w)
    assert foci[:120, :150].any() and not foci[140:, 170:].any()  # the foci only in the part: they follow the change


def _app(tmp_path, monkeypatch, log):
    """The program with a deconvolution and a network that only say that they ran."""
    from foci_analyzer import analysis as an
    from foci_analyzer import deconvolution, models
    from foci_analyzer.server import App
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path / "home"))
    monkeypatch.setattr(deconvolution, "deconvolve",
                        lambda img, *a, **k: (log.append("deconvolve"), (img.astype(np.float32) * 2, "here"))[1])
    monkeypatch.setattr(models, "segment", lambda img, second, cal, *a: (log.append("network"), an.segment_threshold(img, cal, 1.0))[1])
    app = App()
    app.warm = False
    app.set_conditions([{"name": "c", "folders": [str(_image(tmp_path))], "pattern": "*", "recursive": False}], str(tmp_path / "out"))
    s = settings()
    s.segmentation.method, s.segmentation.deconvolve = "stardist", True
    s.foci_general.deconvolve, s.foci_general.microscope = True, "widefield"
    return app, app.images[0].id, config.to_dict(s)


def test_zooming_in_never_deconvolves_again(tmp_path, monkeypatch):
    """The nuclei were deconvolved alone (Segment nuclei): the foci channels deconvolved after that were not remembered,
    so every other zoom, and every Estimate there, deconvolved them again."""
    log = []
    app, image, s = _app(tmp_path, monkeypatch, log)
    part, inside = [10, 10, 290, 240], [30, 30, 250, 200]
    app.preview({"path": image, "settings": s, "box": part, "segment": True})
    assert log == ["deconvolve", "network"]  # the nuclei only
    app.preview({"path": image, "settings": s, "box": part})
    assert log == ["deconvolve", "network", "deconvolve", "deconvolve"]
    log.clear()
    app.preview({"path": image, "settings": s, "box": inside})
    s["foci"][0]["size"] = 0.4  # as Estimate does
    app.preview({"path": image, "settings": s, "box": [40, 40, 240, 190]})
    app.preview({"path": image, "settings": s, "box": part})
    assert log == []


def test_estimate_after_segment_nuclei_uses_the_deconvolved_image(tmp_path, monkeypatch):
    """With no foci channel analyzed yet it took the raw image: a threshold for another image than the foci are found in."""
    from foci_analyzer import analysis as an
    log, seen = [], []
    app, image, s = _app(tmp_path, monkeypatch, log)
    monkeypatch.setattr(an, "estimate_foci", lambda stack, *a: seen.append(stack.copy()) or {})
    ask, part = {"path": image, "t": 0, "index": 0}, [10, 10, 290, 240]
    for box in (part, None):
        app.preview({"path": image, "settings": s, "box": box, "segment": True})
        shown = app.last_result(image, 0)
        app.estimate(ask)
        assert app.last_result(image, 0).key == shown.key  # the viewer keeps what it shows
        log.clear()
        app.cancel()  # a Cancel before does not stop it
        app.estimate(ask)
        app.preview({"path": image, "settings": s, "box": box})
        assert "network" not in log and log.count("deconvolve") <= 1  # at most the other foci channel
        app.estimate(ask)
        assert np.array_equal(seen[-1], seen[-2]) and np.array_equal(seen[-1], seen[-3])
    s["foci_general"]["deconvolve"] = False
    app.preview({"path": image, "settings": s, "segment": True})
    app.estimate(ask)
    assert np.allclose(seen[-1] * 2, seen[-2])  # the raw image; the deconvolution of this test doubles it


def test_the_size_of_the_nuclei_only_chooses(tmp_path, monkeypatch):
    log = []
    app, image, s = _app(tmp_path, monkeypatch, log)
    s["foci"][0]["method"] = "multi-scale"
    n = app.preview({"path": image, "settings": s})["cells"]
    for key, value in (("min_diameter", 1.5), ("max_diameter", 40.0), ("exclude_on_edges", True)):
        log.clear()
        app.cache.computed.clear()
        was, s["segmentation"][key] = s["segmentation"][key], value
        app.preview({"path": image, "settings": s})
        assert log == [] and "filter" not in app.cache.computed and "segment" not in app.cache.computed
        s["segmentation"][key] = was
    s["segmentation"]["min_diameter"] = 500.0  # none left, and all of them back
    assert app.preview({"path": image, "settings": s})["cells"] == 0
    s["segmentation"]["min_diameter"] = 3.0
    assert app.preview({"path": image, "settings": s})["cells"] == n > 0
    assert log == []


def test_segmentations_kept_by_an_earlier_version_are_found(tmp_path, monkeypatch):
    from foci_analyzer import batch
    log = []
    app, image, s = _app(tmp_path, monkeypatch, log)
    app.preview({"path": image, "settings": s})
    entry, now = app.entry(image), config.from_dict(s)
    labels = app.last[(image, 0)].labels
    folder = tmp_path / "older"
    batch.save_segmentation(folder, image, batch.segmentation_fingerprint(entry, now, "b26"), [labels], [[]])
    found = batch.find_segmentation(folder, entry, now)
    assert np.array_equal(found[0][0], labels) and found[2] == pipeline.chosen_by(now)
    now.segmentation.min_diameter = 2.0  # the smaller ones are not in there
    assert batch.find_segmentation(folder, entry, now) is None


@pytest.mark.parametrize("decon", [True, False])
@pytest.mark.parametrize("binning", [1, 2])
@pytest.mark.parametrize("method, dimension", [("watershed", "3D"), ("watershed", "extended depth of focus"), ("multi-scale", "3D"),
                                               ("multi-scale", "max projection")])
def test_zooming_in_never_filters_again(tmp_path, monkeypatch, method, dimension, binning, decon):
    """Every zoom was a new image for the filters: they ran again on the smaller part."""
    from foci_analyzer import analysis as an
    log = []
    app, image, s = _app(tmp_path, monkeypatch, log)
    for name in ("spot_filter", "multiscale_response", "background", "background_large", "edf"):
        real = getattr(an, name)
        monkeypatch.setattr(an, name, lambda *a, real=real, name=name, **k: (log.append(name), real(*a, **k))[1])
    s["image"]["xy_binning"], s["foci_general"]["dimension"], s["foci_general"]["deconvolve"] = binning, dimension, decon
    for f in s["foci"]:
        f["method"] = method
        if method == "multi-scale":
            f["threshold_scope"], f["size_max"] = "per image", 0.8
    app.preview({"path": image, "settings": s, "box": [10, 10, 291, 241]})
    outer = app.last_result(image, 0)
    assert {"spot_filter", "multiscale_response"} & set(log)
    for box in ([23, 31, 251, 201], [41, 43, 240, 190]):  # the second one out of the first one, or of the whole
        log.clear()
        app.preview({"path": image, "settings": s, "box": box})
        assert log == []
        r = app.last_result(image, 0)
        x, y = ((r.offset[i] - outer.offset[i]) // binning for i in (0, 1))
        h, w = r.labels.shape[1:]
        for a, b in zip(r.channels, outer.channels):
            assert a.filtered[0].shape[1:] == (h, w)
            assert np.array_equal(a.filtered[0], b.filtered[0][:, y:y + h, x:x + w])
            assert np.array_equal(a.raw, b.raw[:, y:y + h, x:x + w])
            assert len(a.pos) and 0.5 < a.noise / b.noise < 2
    s["foci"][0]["size"] = 0.65
    app.preview({"path": image, "settings": s, "box": [41, 43, 240, 190]})
    assert {"spot_filter", "multiscale_response"} & set(log)  # another foci size: filtered


def test_the_noise_samples_of_a_cut_part_are_those_of_its_own_columns():
    img = np.arange(2 * 5 * 40, dtype=np.float32).reshape(2, 5, 40)
    for step in (1, 4):
        cut = (img, img, img, img, (1, 1, 1), ([0.3], img, img[None, :, :, ::step], None, img, img, (step, 0)), None)
        for start in (0, 3, 4, 9):
            stack = img[:, 1:4, start:33]
            *_, multi, _ = pipeline._cut_filtered(cut, slice(1, 4), slice(start, 33), stack, None, True)
            at, first = multi[6]
            assert np.array_equal(multi[2][0], stack[:, :, first::at])
            cut2 = (stack, stack, stack, stack, (1, 1, 1), multi, None)  # zoomed in once more
            *_, again, _ = pipeline._cut_filtered(cut2, slice(0, 2), slice(2, 20), stack[:, 0:2, 2:20], None, True)
            assert np.array_equal(again[2][0], stack[:, 0:2, 2:20][:, :, again[6][1]::step])


def test_estimate_zoomed_in_uses_enough_nuclei(tmp_path, monkeypatch):
    """Zoomed in on a nucleus at the edge of the part, none is in it: 'no nuclei were found', with nuclei drawn."""
    from foci_analyzer import analysis as an
    log, seen = [], []
    app, image, s = _app(tmp_path, monkeypatch, log)
    monkeypatch.setattr(an, "estimate_foci", lambda stack, labels, *a: seen.append((stack.shape, labels)) or {})
    ask = {"path": image, "t": 0, "index": 0}
    n = app.preview({"path": image, "settings": s})["cells"]
    log.clear()
    app.preview({"path": image, "settings": s, "box": [0, 0, 40, 40]})
    r = app.estimate(ask)
    assert r["part"] is False and r["zoomed"] is True and log == []  # all known: nothing is computed again
    assert seen[-1][0][1:] == app.image(image).data.shape[-2:] and len(np.unique(seen[-1][1])) - 1 == n
    # nothing known of the whole: the part grows, here to the whole image (it has fewer than 10 nuclei)
    (tmp_path / "2").mkdir()
    app2, image, s = _app(tmp_path / "2", monkeypatch, log)
    ask["path"] = image
    app2.preview({"path": image, "settings": s, "box": [0, 0, 40, 40]})
    shown = app2.last_result(image, 0)
    assert app2.estimate(ask)["part"] is False and len(np.unique(seen[-1][1])) - 1 == n
    assert app2.last_result(image, 0) is shown  # the viewer keeps what it shows
    monkeypatch.setattr(an, "ENOUGH_CELLS", 1)  # enough with one: stops before the whole image
    (tmp_path / "3").mkdir()
    app3, image, s = _app(tmp_path / "3", monkeypatch, log)
    ask["path"] = image
    app3.preview({"path": image, "settings": s, "box": [0, 0, 40, 40]})
    assert app3.estimate(ask)["part"] is True and 1 <= len(np.unique(seen[-1][1])) - 1 < n


def test_z_spacing_entered_for_files_without_one():
    """The Z spacing of the Image settings is for stacks whose file has none; images with their own are not analyzed
    again when it changes, and the keys of before the setting existed still hold."""
    from dataclasses import replace

    from foci_analyzer.deconvolution import Optics
    data, info, _ = synthetic()
    s = settings()
    assert "z_spacing" not in config.prepare_key(s.image) and "z_spacing" not in config.image_key(s.image)
    cache = StageCache()
    pipeline.analyze_frame(cache, "k", data, info, s)
    cache.computed.clear()
    s.image.z_spacing = 0.7
    r = pipeline.analyze_frame(cache, "k", data, info, s)
    assert cache.computed == [] and r.cal.z_spacing == info.z_spacing
    bare = replace(info, z_spacing=None)
    r = pipeline.analyze_frame(cache, "b", data, bare, s)
    assert r.cal.z_spacing == 0.7 and any("0.7 µm from the Image settings" in x for x in r.remarks)
    optics = Optics("widefield", 1.4, 1.518, 0.52)
    assert pipeline.decon_id(2, optics, 20, pipeline.calibrated(bare, s)) != pipeline.decon_id(2, optics, 20, info)
    assert pipeline.decon_id(2, optics, 20, info) == pipeline.decon_id(2, optics, 20)  # kept deconvolutions still found
    s.image.z_spacing = 0.0
    r = pipeline.analyze_frame(cache, "b", data, bare, s)
    assert r.cal.z_spacing == r.cal.pixel_size and any("enter it under Image" in x for x in r.remarks)
