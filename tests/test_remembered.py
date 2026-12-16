"""Going back to an image shows what it had (its cells, foci and deconvolution), without doing anything again; the
deconvolved nuclei can be looked at; the projection for the segmentation; Spotiflow without a filter first."""

import numpy as np
import pytest

from foci_analyzer import analysis as an
from foci_analyzer import config, pipeline
from foci_analyzer.stages import StageCache, held
from test_analysis import settings, synthetic
from test_no_redo import _image


@pytest.fixture
def app(tmp_path, monkeypatch):
    from foci_analyzer.server import App
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path / "home"))
    monkeypatch.setattr("foci_analyzer.deconvolution._torch_python", lambda: "")
    one = _image(tmp_path)
    two = tmp_path / "two.tif"
    two.write_bytes(one.read_bytes())
    app = App()
    app.warm = False
    app.set_conditions([{"name": "c", "folders": [str(one), str(two)], "pattern": "*", "recursive": False}], str(tmp_path / "out"))
    return app


def _decon(s):
    s.foci_general.deconvolve, s.foci_general.microscope, s.foci_general.iterations = True, "widefield", 2
    return s


def test_back_to_an_image_shows_its_result(app):
    a, b = (i.id for i in app.images)
    s = config.to_dict(_decon(settings()))
    app.set_settings(s)
    assert app.preview({"path": a, "remembered": True}) == {"remembered": False}
    first = app.preview({"path": a, "settings": s})
    app.preview({"path": b, "settings": s})
    app.cache.computed.clear()
    back = app.preview({"path": a, "remembered": True})
    assert back["remembered"] and back["current"] and back["cells"] == first["cells"] == 4
    assert [c["foci"] for c in back["channels"]] == [c["foci"] for c in first["channels"]]
    assert app.cache.computed == []
    app.preview({"path": a, "settings": s})  # and an analysis with these settings has nothing to do either
    assert app.cache.computed == []
    s["foci"][0]["sensitivity"] = 12
    app.set_settings(s)
    assert app.preview({"path": a, "remembered": True})["current"] is False  # the window analyzes it again


def test_deconvolving_keeps_the_cells_and_foci_that_are_there(app):
    a = app.images[0].id
    s = config.to_dict(_decon(settings()))
    app.set_settings(s)
    first = app.preview({"path": a, "settings": s})
    after = app.preview({"path": a, "settings": s, "deconvolve": True})
    assert after["cells"] == first["cells"] == 4
    assert [c["foci"] for c in after["channels"]] == [c["foci"] for c in first["channels"]]
    said = [r.split(" (")[0] for r in after["remarks"] if "deconvolved:" in r]
    assert len(said) == len(set(said)) == len(s["foci"])  # each channel once


@pytest.mark.parametrize("foci_too", [False, True])
def test_the_deconvolved_nuclei_can_be_seen(foci_too):
    from foci_analyzer import server
    data, info, _ = synthetic()
    s = settings()
    s.foci_general.microscope = "widefield"
    s.segmentation.deconvolve, s.foci_general.deconvolve = True, foci_too
    cache = StageCache()
    r = pipeline.analyze_frame(cache, "k", data, info, s)
    assert [v.channel for v in r.views] == [s.image.nuclei_channel]
    z = data.shape[1] // 2
    shown = server.App._overlay_labels(r, "deconvolved", {"ch": str(s.image.nuclei_channel)}, z)
    raw = data[s.image.nuclei_channel - 1, z]
    assert shown.shape == (1, *raw.shape) and not np.array_equal(shown[0], raw)
    assert np.corrcoef(shown.ravel(), raw.ravel())[0, 1] > 0.7
    if not foci_too:
        with pytest.raises(server.ApiError):
            server.App._overlay_labels(r, "deconvolved", {"ch": str(s.foci[0].channel)}, z)


def test_projection_to_segment():
    data, info, _ = synthetic()
    s = settings()
    old = pipeline.segmentation_key(s)
    assert "projection" not in old  # segmentations kept by earlier versions stay valid
    cache = StageCache()
    r = pipeline.analyze_frame(cache, "k", data, info, s, segment_only=True)
    assert len(r.cells) == 2 and cache.computed.count("segment") == 1
    s.segmentation.projection = "extended depth of focus"
    assert pipeline.segmentation_key(s) != old
    r = pipeline.analyze_frame(cache, "k", data, info, s, segment_only=True)
    assert len(r.cells) == 2 and cache.computed.count("segment") == 2 and "project" in cache.computed


def test_spotiflow_gets_the_image_without_a_filter_first(monkeypatch):
    from foci_analyzer import models
    data, info, _ = synthetic()
    s = settings()
    s.foci = s.foci[:1]  # the other channel is filtered, at the same time
    s.foci[0].method = "spotiflow"
    order = []
    real = an.spot_filter
    monkeypatch.setattr(an, "spot_filter", lambda *a: (order.append("filter"), real(*a))[1])

    def spots(raw, cal, fc):
        order.append("spotiflow")
        assert np.array_equal(raw, an.project(data[s.foci[0].channel - 1], s.foci_general.dimension))
        return np.array([[0, 40, 40]] if raw.shape[0] == 1 else [[2, 40, 40]], int), np.array([0.9])
    monkeypatch.setattr(models, "spots", spots)
    pipeline.analyze_frame(StageCache(), "k", data, info, s)
    assert order[0] == "spotiflow"


def test_threshold_slider_goes_further_with_deconvolution():
    fields = {f["key"]: f for f in config.schema()["sections"]["foci"]} if "sections" in config.schema() else None
    text = str(config.schema())
    assert "slider_max" in text and (fields is None or fields["sensitivity"]["slider_max"] == [50, 100])
    s = config.to_dict(config.Settings())
    s["foci"][0]["sensitivity"] = 180
    assert config.from_dict(s).foci[0].sensitivity == 180


def test_the_cache_stays_within_its_share_of_the_memory(monkeypatch):
    monkeypatch.setattr("foci_analyzer.stages.memory", lambda: 11_000_000)
    cache = StageCache(share=0.3)
    for n in range(6):
        cache.run("x", {"n": n}, (), lambda: np.zeros(1_100_000, np.uint8))
    assert held(*cache._items.values()) <= 3_300_000
    cache.run("big", {}, (), lambda: np.zeros(9_000_000, np.uint8))
    n = len(cache.computed)
    cache.run("big", {}, (), lambda: np.zeros(9_000_000, np.uint8))
    assert len(cache.computed) == n  # the last one always stays


def test_edf_is_made_once_per_stack(monkeypatch):
    rng = np.random.default_rng(0)
    stack = rng.integers(0, 900, (5, 60, 70)).astype(np.uint16)
    n = []
    real = an.edf
    monkeypatch.setattr(an, "edf", lambda *a: (n.append(1), real(*a))[1])
    a = an.edf_once(stack)
    assert an.edf_once(stack) is a and an.edf_once(stack[:]) is a and len(n) == 1
    assert not np.array_equal(an.edf_once(stack[:, ::-1]), a) and len(n) == 2


@pytest.mark.parametrize("method", ["DoG", "LoG", "wavelet"])
def test_filters_in_strips_are_those_of_the_whole_image(monkeypatch, method):
    img = np.random.default_rng(2).normal(100, 10, (6, 640, 300)).astype(np.float32)
    sigma = (0.8, 1.6, 1.6)
    strips = an.spot_filter(img, sigma, method)
    monkeypatch.setattr(an, "_by_rows", lambda shape, margin, job, progress=None: job(0, shape[1], 0, shape[1]))
    assert np.array_equal(strips, an.spot_filter(img, sigma, method))
