"""Deconvolution: the PSF model and Richardson-Lucy (numpy; the PyTorch path runs the same code)."""

import dataclasses

import numpy as np
import pytest

from foci_analyzer import deconvolution as dv
from foci_analyzer import deconvolution_core as core

WF = dv.Optics("widefield", 1.4, 1.518, 0.52)
CONF = dv.Optics("confocal", 1.4, 1.518, 0.52, 0.488, 1.0)


def fwhm_lateral(p):
    z, y, x = np.unravel_index(np.argmax(p), p.shape)
    return int((p[z, y] >= p[z, y, x] / 2).sum())


def test_psf_shape_and_symmetry():
    p = dv.psf(WF, 0.1, 0.3, 10)
    assert p.shape == (19, 101, 101)
    assert p.dtype == np.float32
    assert abs(float(p.sum()) - 1) < 1e-5
    assert np.unravel_index(np.argmax(p), p.shape) == (9, 50, 50)
    assert np.allclose(p, p[:, ::-1, :], atol=1e-7) and np.allclose(p, p[:, :, ::-1], atol=1e-7)
    assert np.allclose(p, p[::-1], atol=1e-7)  # no aberration: symmetric about focus
    assert dv.psf(WF, 0.1, 0.3, 1).shape == (1, 101, 101)


def test_psf_widths():
    # lateral FWHM of a widefield PSF at NA 1.4, 520 nm is about 0.51 λ / NA = 190 nm
    p = dv.psf(WF, 0.02, 0.1, 5)
    assert 7 <= fwhm_lateral(p) <= 11
    c = dv.psf(CONF, 0.02, 0.1, 5)
    assert fwhm_lateral(c) < fwhm_lateral(p)
    # the confocal PSF is confined in Z, the widefield one is not
    wf, cf = dv.psf(WF, 0.1, 0.5, 8), dv.psf(dv.Optics("confocal", 1.4, 1.518, 0.52, 0.488, 1.0), 0.1, 0.5, 8)
    assert cf.sum(axis=(1, 2))[0] < 0.5 * wf.sum(axis=(1, 2))[0]


def test_iterations():
    assert dv.iterations_for("widefield", "max projection") == 40
    assert dv.iterations_for("widefield", "3D") == 20
    assert dv.iterations_for("widefield", "3D", pixel_size=0.103) == 40  # finely sampled: more detail to recover
    assert dv.iterations_for("widefield", "3D", pixel_size=0.16) == 20
    assert dv.iterations_for("confocal", "3D") == 5
    assert dv.iterations_for("confocal", "max projection", 12) == 12


def test_fast_len():
    assert core.fast_len(97) == 98 and core.fast_len(1) == 1 and core.fast_len(1024) == 1024


def test_deconvolution_sharpens_and_keeps_light():
    rng = np.random.default_rng(1)
    k = dv.psf(WF, 0.1, 0.3, 12)
    obj = np.zeros((12, 96, 96), np.float32)
    pts = [(6, 30, 30), (5, 60, 40), (7, 45, 70)]
    for p in pts:
        obj[p] = 30000.0
    # the image: the object convolved with the PSF (direct sum: the PSF center at its middle)
    from scipy.signal import fftconvolve
    img = fftconvolve(obj, k, mode="same") + 100.0
    img = rng.poisson(img).astype(np.float32)
    # Richardson-Lucy from a flat start gathers the light of an isolated point slowly on a background: at 80
    # iterations most of it (with 3000 photons, still little; the fixed iterations were chosen with this behaviour)
    out = core.deconvolve(img, k, 80, 100.0, core.NumpyBackend())
    assert out.shape == img.shape and out.dtype == np.float32
    for p in pts:
        assert out[p] > 0.6 * 30000  # the light of each point is pulled back together
        z, y, x = p
        local = out[z - 1:z + 2, y - 3:y + 4, x - 3:x + 4]
        assert np.unravel_index(np.argmax(local), local.shape) == (1, 3, 3)
    # the light near the points is what was put in (within 15 %)
    near = np.zeros(img.shape, bool)
    for z, y, x in pts:
        near[:, y - 6:y + 7, x - 6:x + 7] = True
    assert out[near].sum() == pytest.approx(3 * 30000, rel=0.15)


def test_tiles_agree_with_one_block():
    rng = np.random.default_rng(2)
    k = dv.psf(WF, 0.15, 0.5, 6)
    img = rng.poisson(200 + 50 * rng.random((6, 150, 170))).astype(np.float32)
    bg = dv.background(img)
    one = core.deconvolve(img, k, 10, bg, core.NumpyBackend())
    tiled = core.deconvolve(img, k, 10, bg, core.NumpyBackend(), max_voxels=2**17)
    assert np.abs(tiled - one).mean() < 0.02 * one.mean()


def test_engine_numpy():
    img = np.random.default_rng(3).poisson(150.0, (4, 40, 40)).astype(np.float32)
    out, where = dv.deconvolve(img, dv.psf(CONF, 0.1, 0.4, 4), 5, engine="numpy")
    assert where == "CPU processor" and out.shape == img.shape and np.isfinite(out).all()
    # a flat image stays flat on average: the mean minus the background
    assert out.mean() == pytest.approx(img.mean() - dv.background(img), rel=0.05)


# ---------------------------------------------------------------- in the pipeline
def _synthetic():
    from test_analysis import synthetic
    return synthetic(slices=7)


@pytest.mark.parametrize("dimension", ["3D", "max projection"])
@pytest.mark.parametrize("method", ["watershed", "multi-scale"])
def test_pipeline_with_deconvolution(dimension, method, monkeypatch):
    """On the CPU processor, also on a computer with a models environment next to this one."""
    from foci_analyzer import pipeline
    from foci_analyzer.stages import StageCache
    from test_analysis import PX, settings
    monkeypatch.setattr(dv, "_torch_python", lambda: "")
    data, info, spots = _synthetic()
    s = settings(method=method)
    s.foci_general.dimension = dimension
    s.foci_general.deconvolve, s.foci_general.microscope = True, "widefield"
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    notes = " ".join(r.remarks)
    assert "channel 2 deconvolved: widefield" in notes and "on the CPU processor" in notes
    assert "estimated" in notes  # the synthetic image has no optics: NA and emission are estimated
    assert r.channels[0].deconvolved is not None and r.channels[0].detected_on == "deconvolved"
    assert sorted(r.cells["foci_ch2"]) == [3, 6]
    f = r.foci[r.foci.channel == 2]
    for _, sy, sx in spots:
        assert np.min(np.hypot(f.x / PX - sx, f.y / PX - sy)) < 1.0
    # the intensities are those of the raw image
    plain = settings(method=method)
    plain.foci_general.dimension = dimension
    r0 = pipeline.analyze_frame(StageCache(), "k", data, info, plain)
    f0 = r0.foci[r0.foci.channel == 2]
    assert f["peak"].max() == f0["peak"].max()


def test_pipeline_no_deconvolution_without_stack_or_microscope():
    from foci_analyzer import pipeline
    from foci_analyzer.stages import StageCache
    from test_analysis import settings, synthetic
    data, info, _ = synthetic(slices=1)
    s = settings()
    s.foci_general.deconvolve = True
    s.foci_general.microscope = "confocal"
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    assert any("it needs a stack" in m for m in r.remarks)
    data, info, _ = _synthetic()
    s.foci_general.microscope = "from file"
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    assert any("choose it under Foci" in m for m in r.remarks)
    assert sorted(r.cells["foci_ch2"]) == [3, 6]


def test_resolve_from_file_and_estimates():
    from foci_analyzer import analysis as an
    from foci_analyzer import config
    from foci_analyzer.io import ImageInfo
    info = ImageInfo("x.czi", "x", 1, 2, 10, 64, 64, "uint16", 0.1, 0.3, "µm")
    info.optics = {"modality": "confocal", "NA": 1.4, "immersion_index": 1.518, "objective": None,
                   "excitation": [405, 640], "emission": [450, 670], "pinhole": [1.0, 0.8]}
    g = config.FociGeneralSettings()
    fc = config.FociChannelSettings(channel=2)
    cal = an.Calibration(0.1, 0.3, "µm")
    o, notes = dv.resolve(info, cal, g, fc)
    assert o == dv.Optics("confocal", 1.4, 1.518, 0.67, 0.64, 0.8) and notes == []
    fc.emission = 600
    g.immersion, g.numerical_aperture = "water", 1.4  # an NA above the index of water is lowered
    o, notes = dv.resolve(info, cal, g, fc)
    assert o.emission == 0.6 and o.immersion_index == 1.333 and o.NA < 1.333 and notes
    info.optics, info.colors = None, [None, "#ff00ff"]
    g = config.FociGeneralSettings(microscope="widefield")
    o, notes = dv.resolve(info, cal, g, config.FociChannelSettings(channel=2))
    assert o.NA == 1.4 and o.immersion_index == 1.518 and o.emission == pytest.approx(0.67)
    assert any("NA 1.40 assumed" in n for n in notes)
    coarse = dataclasses.replace(cal, pixel_size=0.65)  # not from the pixel size: a camera can bin
    assert dv.resolve(info, coarse, g, config.FociChannelSettings(channel=2))[0].NA == 1.4
    assert dv.wavelength_of_color("#00ff00") == 520 and dv.wavelength_of_color("#808080") is None


def test_viewer_gets_the_deconvolved_image(monkeypatch):
    monkeypatch.setattr(dv, "_torch_python", lambda: "")  # no wait for a network process to start
    from foci_analyzer import pipeline, server
    from foci_analyzer.stages import StageCache
    from test_analysis import settings
    data, info, _ = _synthetic()
    s = settings()
    s.foci_general.dimension = "max projection"
    s.foci_general.deconvolve, s.foci_general.microscope, s.foci_general.iterations = True, "widefield", 5
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    summary = r.channels[0].summary()
    lo, hi, top = summary["deconvolved"]
    assert top >= hi
    assert 0 <= lo < hi
    img = server.App._overlay_labels(r, "deconvolved", {"ch": "2"})
    assert img.dtype == np.uint16 and img.shape == (1, *data.shape[-2:])
    # found in a projection: a slice shows that slice of the deconvolved stack, the projection the projection
    ch = r.channels[0]
    assert ch.deconvolved.shape[0] == 1 and ch.deconvolved_stack.shape == data.shape[1:]
    f = ch.deconvolved_display()[1]
    for z in (0, data.shape[1] // 2):
        one = server.App._overlay_labels(r, "deconvolved", {"ch": "2"}, z)
        assert np.array_equal(one[0], np.clip(np.rint(ch.deconvolved_stack[z] * f), 0, 65535).astype(np.uint16))
    mip = server.App._overlay_labels(r, "deconvolved", {"ch": "2"}, None)
    assert np.array_equal(mip, img)
    assert not server.App._flat(r, "deconvolved", {"ch": "2"}) and server.App._flat(r, "filtered", {"ch": "2"})
    plain = settings()
    r0 = pipeline.analyze_frame(StageCache(), "k", data, info, plain)
    assert r0.channels[0].summary()["deconvolved"] is None
    with pytest.raises(server.ApiError):
        server.App._overlay_labels(r0, "deconvolved", {"ch": "2"})


def test_foci_outlines_of_a_deconvolution_only_are_empty():
    """Deconvolve image (no foci yet) with Smooth outlines on: the foci outlines are empty, not an error."""
    from foci_analyzer import pipeline, server
    from foci_analyzer.stages import StageCache
    from test_analysis import settings
    data, info, _ = _synthetic()
    s = settings()
    s.foci_general.deconvolve, s.foci_general.microscope = True, "widefield"
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s, deconvolve_only=True)
    assert r.channels[0].labels is None
    small = server.App._small(r, "foci", {"ch": "2"}, 0)
    assert small.shape == data.shape[-2:] and not small.any()


def test_deconvolved_above_16_bit_is_scaled_for_display():
    from foci_analyzer import server
    from foci_analyzer.pipeline import ChannelResult
    d = np.full((3, 20, 20), 1000.0, np.float32)
    d[1, 10, 10] = 200000.0  # a peak above the 16-bit range
    ch = ChannelResult(2, "watershed", 1.0, 8.0, 1.0, "× noise", np.zeros((0, 3)), np.zeros(0), np.zeros(0),
                       deconvolved=d)
    _, hi, top = ch.summary()["deconvolved"]
    assert top == 200000 and hi < top  # the true maximum: the viewer scales or clips
    r = type("R", (), {"channels": [ch], "look": lambda self, channel, kind: ch})()
    img = server.App._overlay_labels(r, "deconvolved", {"ch": "2"}, 1)
    assert img.shape == (1, 20, 20) and img.max() == 65535
    assert img[0, 0, 0] == round(1000 * 65535 / 200000)  # everything scaled by the same factor
    clipped = server.App._overlay_labels(r, "deconvolved", {"ch": "2", "fit": "clip"}, 1)
    assert clipped[0, 0, 0] == 1000 and clipped.max() == 65535  # as it is, the peak cut off
    ch.deconvolved = d / 10  # fits: shown as it is
    ch._decon_max = ch.flat_deconvolved = None
    assert server.App._overlay_labels(r, "deconvolved", {"ch": "2"}, 1)[0, 0, 0] == 100


@pytest.mark.parametrize("on", ["deconvolved", "deconvolved, raw heights", "raw"])
def test_detect_on(on):
    from foci_analyzer import pipeline
    from foci_analyzer.stages import StageCache
    from test_analysis import settings
    data, info, _ = _synthetic()
    s = settings()
    s.foci_general.dimension = "3D"
    s.foci_general.deconvolve, s.foci_general.microscope, s.foci_general.detect_on = True, "widefield", on
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    ch = r.channels[0]
    assert ch.detected_on == on and ch.deconvolved is not None
    assert sorted(r.cells["foci_ch2"]) == [3, 6]
    plain = settings()
    plain.foci_general.dimension = "3D"
    r0 = pipeline.analyze_frame(StageCache(), "k", data, info, plain)
    same_filter = np.array_equal(ch.filtered[0], r0.channels[0].filtered[0])
    assert same_filter == (on != "deconvolved")  # the Filtered view shows the image the threshold applies to
    if on == "raw":  # as without deconvolution
        assert np.array_equal(ch.pos, r0.channels[0].pos)


def test_cancel_stops_and_does_not_fall_back(monkeypatch):
    from foci_analyzer import deconvolution, models
    from foci_analyzer.stages import Canceled
    img = np.random.default_rng(0).poisson(100, (5, 40, 40)).astype(np.float32)
    k = np.ones((3, 5, 5), np.float32)
    with pytest.raises(Canceled):  # on the CPU processor: stopped within an iteration
        deconvolution.deconvolve(img, k, 50, engine="numpy", stop=lambda: True)

    class Stopped:  # the models process was ended by Cancel
        def call(self, *a, **k):
            raise ValueError("the model process stopped (python). ")

    monkeypatch.setattr(deconvolution, "_torch_python", lambda: "python")
    monkeypatch.setattr(models, "worker", lambda python="": Stopped())
    monkeypatch.setattr(deconvolution.core, "deconvolve", lambda *a, **k: pytest.fail("fell back to the CPU processor"))
    with pytest.raises(Canceled):
        deconvolution.deconvolve(img, k, 50)


def test_a_crash_of_the_models_process_is_not_a_cancel(monkeypatch):
    """PyTorch can crash: the deconvolution then goes on without it, instead of stopping as if canceled."""
    import subprocess
    import sys

    from foci_analyzer import models

    class Crashing(models.Worker):
        def _start(self):
            super()._start()
            self.proc.kill()
            self.proc.wait()
            self.proc = subprocess.Popen([sys.executable, "-c", "import os, sys; sys.stdin.readline(); os._exit(5)"],
                                         stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)

    w = Crashing(sys.executable)
    monkeypatch.setattr(dv, "_torch_python", lambda: sys.executable)
    monkeypatch.setattr(models, "worker", lambda python="": w)
    img = np.random.default_rng(0).poisson(100, (5, 40, 40)).astype(np.float32)
    out, where = dv.deconvolve(img, np.ones((3, 5, 5), np.float32) / 75, 2)
    assert where == "CPU processor" and out.shape == img.shape
    w.stop()


def test_deconvolve_only_for_viewing():
    """The Deconvolved view needs no cells or foci: only the deconvolution runs, and the analysis afterwards takes
    it from the cache."""
    from foci_analyzer import pipeline
    from foci_analyzer.stages import StageCache
    from test_analysis import settings
    data, info, _ = _synthetic()
    s = settings()
    s.foci_general.dimension = "max projection"
    s.foci_general.deconvolve, s.foci_general.microscope = True, "widefield"
    cache = StageCache()
    r = pipeline.analyze_frame(cache, "k", data, info, s, deconvolve_only=True)
    assert set(cache.computed) == {"prepare", "deconvolve"}  # no segmentation, no foci
    n = cache.computed.count("deconvolve")
    assert r.key.endswith("|deconvolved") and r.labels.max() == 0 and len(r.foci) == 0
    ch = r.channels[0]
    assert ch.deconvolved is not None and ch.deconvolved_stack is not None and len(ch.height) == 0
    assert ch.summary()["deconvolved"] is not None
    pipeline.analyze_frame(cache, "k", data, info, s)
    assert cache.computed.count("deconvolve") == n and "segment" in cache.computed


def test_part_inside_a_deconvolved_part_is_cut_out():
    """Zoomed in after deconvolving (the visible part only): the part is cut from the deconvolution there was,
    and an analysis of it does not deconvolve again."""
    import threading
    from collections import OrderedDict

    from foci_analyzer import pipeline
    from foci_analyzer.server import App
    from foci_analyzer.stages import StageCache
    from test_analysis import settings
    data, info, _ = _synthetic()
    s = settings()
    s.foci_general.dimension = "max projection"
    s.foci_general.deconvolve, s.foci_general.microscope = True, "widefield"
    whole = pipeline.analyze_frame(StageCache(), "k", data, info, s, deconvolve_only=True)
    assert len(whole.decon) == len(s.foci)
    app = object.__new__(App)
    app.lock, app._decs = threading.Lock(), OrderedDict()
    key = ("img", 0, "settings")
    app._remember_decon(key, whole.decon, whole.border, 0, 0)
    x0, y0, x1, y1 = 11, 21, 101, 91
    cut, corner = app._known_decon(key, set(whole.decon), x0, y0, x1, y1, s, moveable=True)
    assert corner == (11, 21) and whole.border == 0 and cut.keys() == whole.decon.keys()
    for d, (stack, _) in cut.items():
        assert np.array_equal(stack, whole.decon[d][0][:, y0:y1, x0:x1])
    cache = StageCache()
    r = pipeline.analyze_frame(cache, "k|part", data[:, :, y0:y1, x0:x1], info, s, deconvolved=cut)
    for d, (stack, _) in r.decon.items():
        assert np.array_equal(stack, cut[d][0])  # taken, not deconvolved again
    assert app._known_decon(key, set(whole.decon), 0, 0, 400, 400, s, moveable=True)[0] == {}  # larger: deconvolve again
    assert app._known_decon(("img", 0, "other"), set(whole.decon), x0, y0, x1, y1, s, moveable=True)[0] == {}


def _camera_stack(photons_peak=400.0, gain=2.0, offset=100.0, seed=1):
    """A widefield stack of blurred spots, as a camera sees it: Poisson photons times the gain, plus the offset."""
    rng = np.random.default_rng(seed)
    obj = np.zeros((12, 96, 96), np.float32)
    for _ in range(40):
        obj[rng.integers(3, 9), rng.integers(4, 92), rng.integers(4, 92)] = photons_peak * 8
    obj += 20.0  # the nucleus
    k = dv.psf(WF, 0.1, 0.3, 12)
    from scipy.signal import fftconvolve
    blurred = np.clip(fftconvolve(obj, k / k.sum(), mode="same"), 0, None)
    return (rng.poisson(blurred) * gain + offset).astype(np.float32), k


def test_noise_model():
    img, _ = _camera_stack()
    gain, offset = core.noise_model(img)
    assert 1.6 < gain < 2.4 and 80 < offset < 120
    with pytest.raises(ValueError):
        core.noise_model(np.full((4, 64, 64), 100.0, np.float32))  # no noise at all


def test_best_iterations_brighter_takes_more():
    dim, _ = _camera_stack(photons_peak=40.0)
    bright, k = _camera_stack(photons_peak=4000.0)
    a = core.best_iterations(dim, k, core.NumpyBackend(), max_iterations=120, patience=15)
    b = core.best_iterations(bright, k, core.NumpyBackend(), max_iterations=120, patience=15)
    assert 1 <= a["best"] < b["best"]
    assert len(a["curve"]) <= 120 and a["curve"][a["best"] - 1] == min(a["curve"])
    assert dv.signal_parts(bright, 4096, 5) == [(0, 0)]  # a small image: all of it


def test_estimate_iterations_is_of_typical_areas(monkeypatch):
    """The brightest area alone gave twice as many iterations as most nuclei needed."""
    img = np.full((3, 320, 320), 10.0, np.float32)
    for k, level in enumerate((9000, 400, 300, 200, 100)):  # five areas with signal, 20 without
        img[:, 64 * k:64 * k + 64, 64:128] = level
    parts = dv.signal_parts(img, 64, 5)
    assert parts == [(64 * k, 64) for k in range(5)]
    assert dv.signal_parts(img, 64, 3)[0][1] == 64
    monkeypatch.setattr(dv, "_torch_python", lambda: "")
    monkeypatch.setattr(dv, "ESTIMATE_PARTS", {"numpy": (5, 64)})
    def one(part, *a):
        if part.max() == 100:
            raise ValueError("too few pixels to measure the noise")
        return {9000: 90, 400: 40, 300: 30, 200: 20}[int(part.max())], 100, "here"
    monkeypatch.setattr(dv, "_best_iterations", one)
    r = dv.estimate_iterations(img, np.ones((1, 1, 1)))
    assert r["areas"] == [20, 30, 40, 90] and r["best"] == 30


def test_estimate_iterations_in_the_window(tmp_path, monkeypatch):
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path / "home"))
    monkeypatch.setattr(dv, "_torch_python", lambda: "")
    import tifffile

    from foci_analyzer import config
    from foci_analyzer.server import ApiError, App
    img, _ = _camera_stack(photons_peak=400.0)
    data = np.stack([img, img])  # C, Z, Y, X
    path = tmp_path / "stack.tif"
    tifffile.imwrite(path, data.transpose(1, 0, 2, 3).astype(np.uint16), imagej=True,
                     metadata={"axes": "ZCYX", "spacing": 0.3, "unit": "micron"}, resolution=(10, 10))
    app = App()
    app.set_conditions([{"name": "c", "folders": [str(path)], "pattern": "*", "recursive": False}])
    s = config.to_dict(app.settings)
    s["image"]["nuclei_channel"] = 1
    s["foci"] = [dict(s["foci"][0], channel=2)]
    s["foci_general"].update(deconvolve=True, microscope="widefield")
    app.settings = config.from_dict(s)
    r = app.estimate_iterations({"path": app.images[0].id, "t": 0})
    assert 5 <= r["iterations"] <= 200 and r["iterations"] % 5 == 0
    assert r["channels"][0]["channel"] == 2 and r["channels"][0]["where"] == "CPU processor"
    assert r["coarse"] is None  # 0.1 µm pixels, 0.3 µm slices: fine for NA 1.4
    s["foci_general"]["microscope"] = "from file"  # a TIFF does not say
    app.settings = config.from_dict(s)
    with pytest.raises(ApiError, match="widefield or confocal"):
        app.estimate_iterations({"path": app.images[0].id, "t": 0})
    # a foci channel that the image does not have: said in words, not as an IndexError
    s["foci_general"]["microscope"] = "widefield"
    s["foci"] = [dict(s["foci"][0], channel=3)]
    app.settings = config.from_dict(s)
    with pytest.raises(ApiError, match="Foci channel 1 is set to channel 3, but this image has only 2 channels: "
                                       "choose a channel from 1 to 2"):
        app.estimate_iterations({"path": app.images[0].id, "t": 0})


def test_coarse_sampling():
    """Pixels or slices more than twice what deconvolution needs (Nyquist) are said, with what it needs."""
    oil = dv.Optics("widefield", 1.4, 1.518, 0.52)
    assert dv.coarse_sampling(oil, 0.1, 0.3) is None
    words = dv.coarse_sampling(oil, 0.24, 0.76, na_estimated=True)
    assert words.startswith("pixels of 0.24 µm and slices 0.76 µm apart are coarse for deconvolution")
    assert "ideally about 0.09 and 0.28 µm at NA 1.40, assumed" in words
    assert dv.coarse_sampling(oil, 0.1, 0.8).startswith("slices 0.80 µm apart are")
    assert dv.coarse_sampling(dv.Optics("widefield", 0.8, 1.0, 0.52), 0.24, 0.76) is None  # a dry 0.8 needs less


def test_iterations_per_channel():
    """A foci channel's own Iterations overrules the general one, and a change of it deconvolves only that channel."""
    from foci_analyzer import pipeline
    from foci_analyzer.stages import StageCache
    from test_analysis import settings
    data, info, _ = _synthetic()
    s = settings()
    s.foci_general.dimension = "max projection"
    s.foci_general.deconvolve, s.foci_general.microscope, s.foci_general.iterations = True, "widefield", 6
    cache = StageCache()
    r = pipeline.analyze_frame(cache, "k", data, info, s, deconvolve_only=True)
    assert "6 iterations" in " ".join(r.remarks)
    n = cache.computed.count("deconvolve")
    s.foci[0].iterations = 4
    r = pipeline.analyze_frame(cache, "k", data, info, s, deconvolve_only=True)
    assert "4 iterations" in " ".join(r.remarks) and cache.computed.count("deconvolve") == n + 1
    s.foci_general.iterations = 9  # only the channels without a number of their own are deconvolved again
    pipeline.analyze_frame(cache, "k", data, info, s, deconvolve_only=True)
    assert cache.computed.count("deconvolve") == n + 1 + (len(s.foci) - 1)
    sig = pipeline.view_signatures(s)["deconvolved"][s.foci[0].channel]
    s.foci[0].iterations = 5
    assert pipeline.view_signatures(s)["deconvolved"][s.foci[0].channel] != sig


def test_estimate_per_channel_when_the_channels_differ(tmp_path, monkeypatch):
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path / "home"))
    import tifffile

    from foci_analyzer import config
    from foci_analyzer.server import App
    img, _ = _camera_stack(photons_peak=400.0)
    path = tmp_path / "stack.tif"
    tifffile.imwrite(path, np.stack([img, img, img]).transpose(1, 0, 2, 3).astype(np.uint16), imagej=True,
                     metadata={"axes": "ZCYX", "spacing": 0.3, "unit": "micron"}, resolution=(10, 10))
    app = App()
    app.set_conditions([{"name": "c", "folders": [str(path)], "pattern": "*", "recursive": False}])
    s = config.to_dict(app.settings)
    s["image"]["nuclei_channel"] = 1
    s["foci"] = [dict(s["foci"][0], channel=2), dict(s["foci"][0], channel=3)]
    s["foci_general"].update(deconvolve=True, microscope="widefield")
    app.settings = config.from_dict(s)
    calls = iter([42, 14, 42, 38])
    monkeypatch.setattr(dv, "estimate_iterations", lambda stack, k: {"best": next(calls), "stopped_at": 200, "where": "CPU processor"})
    r = app.estimate_iterations({"path": app.images[0].id, "t": 0})
    assert r["per_channel"] and [c["iterations"] for c in r["channels"]] == [40, 15] and r["iterations"] == 30
    # close together: one number for all
    r = app.estimate_iterations({"path": app.images[0].id, "t": 0})
    assert not r["per_channel"] and r["iterations"] == 40


def test_analyses_from_before_a_new_setting_keep_their_settings(tmp_path):
    """A setting added in a later version (with its default) does not make an analysis look as if it had other
    settings."""
    import json

    from foci_analyzer import batch, config
    s = config.to_dict(config.Settings())
    old = json.loads(json.dumps(s))
    for fc in old["foci"]:
        fc.pop("iterations")  # as written by 2.0.0b21
    (tmp_path / "run.json").write_text(json.dumps({"settings": old}), encoding="utf-8")
    assert batch.read_meta(tmp_path)["settings"] == s


def test_part_after_an_analysis_is_cut_from_the_kept_deconvolution(tmp_path, monkeypatch):
    """After Analyze all images (the whole frame deconvolved and kept on disk), a visible part in the viewer is cut
    from that deconvolution instead of being deconvolved again, also after a restart."""
    import threading
    from collections import OrderedDict

    from foci_analyzer import keep, pipeline
    from foci_analyzer.server import App
    from foci_analyzer.stages import StageCache
    from test_analysis import settings
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path))
    monkeypatch.setattr(keep, "MIN_SECONDS", 0.0)
    monkeypatch.setattr(keep.shutil, "disk_usage", lambda d: type("U", (), {"free": 10**12})())  # also on a full disk
    data, info, _ = _synthetic()
    s = settings()
    s.foci_general.dimension = "max projection"
    s.foci_general.deconvolve, s.foci_general.microscope = True, "widefield"
    assert pipeline.kept_deconvolutions(data, info, s, look_only=True) is None  # key R: not there yet
    whole = pipeline.analyze_frame(StageCache(), "k", data, info, s, deconvolve_only=True)  # as the batch does
    assert pipeline.kept_deconvolutions(data, info, s, look_only=True) is True  # key R: there, on disk
    kept = pipeline.kept_deconvolutions(data, info, s)
    assert kept is not None and kept[0].keys() == whole.decon.keys()
    for d, (stack, _) in kept[0].items():
        assert np.array_equal(stack, whole.decon[d][0])
    monkeypatch.setattr(dv, "deconvolve", lambda *a, **k: pytest.fail("deconvolved again"))
    app = object.__new__(App)
    app.lock, app._decs = threading.Lock(), OrderedDict()
    key = ("img", 0, "settings")
    app._remember_decon(key, *kept, 0, 0)
    cut, corner = app._known_decon(key, set(whole.decon), 11, 21, 101, 91, s, moveable=True)
    assert corner == (11, 21)
    r = pipeline.analyze_frame(StageCache(), "k|part", data[:, :, 21:91, 11:101], info, s, deconvolved=cut)
    assert r.decon.keys() == whole.decon.keys()
    s.foci_general.iterations = 7  # other settings: not kept
    assert pipeline.kept_deconvolutions(data, info, s) is None


def test_sample_medium():
    """A sample medium with another refractive index than the immersion makes the PSF longer, lopsided and focused
    deeper (oil into water); the same index changes nothing, also not the keys of deconvolutions kept before."""
    oil = dv.Optics("widefield", 1.4, 1.518, 0.6)
    same = dataclasses.replace(oil, sample_index=1.518, depth=5.0)
    assert not same.mismatched and dv.optics_key(same) == dv.optics_key(oil) and "sample_index" not in dv.optics_key(oil)
    assert np.array_equal(dv.psf(same, 0.1, 0.3, 15), dv.psf(oil, 0.1, 0.3, 15))
    water = dataclasses.replace(oil, sample_index=1.333, depth=5.0)
    assert water.mismatched and "sample medium n 1.333 at 5.0 µm deep" in water.describe()
    assert 0.5 < dv.focal_shift(water) < 2.5 and dv.focal_shift(oil) == 0
    p, q = dv.psf(oil, 0.1, 0.3, 15), dv.psf(water, 0.1, 0.3, 15)
    c = p.shape[0] // 2
    assert np.argmax(q.max(axis=(1, 2))) == c  # centered on its brightest plane
    assert q[c].max() < 0.8 * p[c].max()  # spread out
    deeper, higher = q[c + 1:].max(axis=(1, 2)), q[:c].max(axis=(1, 2))[::-1]
    assert np.abs(deeper - higher).max() > 0.2 * deeper.max()  # lopsided: rings on the deep side, a smooth tail above
    # the settings: the medium, and the depth of the middle of the stack above the coverslip
    from types import SimpleNamespace

    from foci_analyzer import analysis as an
    from foci_analyzer import config
    g = config.FociGeneralSettings(deconvolve=True, microscope="widefield", medium="ProLong Glass (1.52)")
    info = SimpleNamespace(slices=11, z_spacing=1.0, optics={}, colors=None)
    fc = SimpleNamespace(channel=1, emission=600.0)
    optics, _ = dv.resolve(info, an.Calibration(0.1, 1.0, "µm"), g, fc)
    assert optics.sample_index == 1.52 and optics.depth == 5.0
    g.medium, g.medium_index, g.coverslip_distance = "other", 1.40, 20.0
    optics, _ = dv.resolve(info, an.Calibration(0.1, 1.0, "µm"), g, fc)
    assert optics.sample_index == 1.40 and optics.depth == 25.0


def test_deconvolution_table_and_psf(tmp_path):
    """An analysis says per image and channel how it was deconvolved (deconvolution.tsv), and with Save images
    writes the PSFs as one TIFF with a channel each; images with the same PSFs share it."""
    import threading

    import pandas as pd
    import tifffile

    from foci_analyzer import batch, config
    from foci_analyzer.experiment import ImageEntry
    img, _ = _camera_stack()
    data = np.stack([img, img]).transpose(1, 0, 2, 3).astype(np.uint16)  # Z, C, Y, X
    for name in ("a", "b"):
        tifffile.imwrite(tmp_path / f"{name}.tif", data, imagej=True, resolution=(10, 10),
                         metadata={"axes": "ZCYX", "spacing": 0.3, "unit": "micron"})
    s = config.Settings()
    s.image.nuclei_channel = 0
    s.foci = [config.FociChannelSettings(channel=2), config.FociChannelSettings(channel=1)]
    s.foci_general.deconvolve, s.foci_general.microscope, s.foci_general.iterations = True, "widefield", 3
    s.foci_general.medium = "Vectashield (1.45)"
    out = tmp_path / "out"
    per_image, cells = {}, []
    for name in ("a", "b"):
        e = ImageEntry(str(tmp_path / f"{name}.tif"), name, "c", str(tmp_path), id=str(tmp_path / f"{name}.tif"))
        c, _, meta = batch.analyze_image(e, s, threading.Lock(), str(out), False, True)
        per_image[e.id], cells = meta, [*cells, c]
    row, row1 = per_image[e.id]["deconvolution"]
    assert row["channel"] == 2 and row["sample_index"] == 1.45 and row["psf_depth_um"] == 1.65 and row["iterations"] == 3
    assert row["z_spacing_from"] == "file" and "emission 520 nm assumed" in row["estimated"]
    assert per_image[e.id]["z_spacing"] == 0.3
    psfs = list((out / "images").glob("PSF *.tif"))
    assert [p.name for p in psfs] == [row["psf_file"]] == [row1["psf_file"]] and psfs[0].name.startswith("PSF ch1-2 ")
    with tifffile.TiffFile(psfs[0]) as f:
        k, md = f.asarray(), f.imagej_metadata
        assert k.shape[:2] == (2 * 12 - 1, 2) and abs(k[:, 1].sum() - 1) < 1e-3 and md["spacing"] == 0.3
        assert "sample_index = 1.45" in md["Info"] and "PSF channel 2: channel 2 of the image" in md["Info"]
        assert md["Labels"][:2] == ["ch1 520 nm", "ch2 520 nm"]
    r = batch.Results()
    r.cells, r.meta = pd.concat(cells), {"images": per_image}
    r.save(out, s)
    table = pd.read_csv(out / "deconvolution.tsv", sep="\t")
    assert list(table["image"]) == ["a", "a", "b", "b"] and list(table.columns[:4]) == ["condition", "image", "folder", "channel"]
