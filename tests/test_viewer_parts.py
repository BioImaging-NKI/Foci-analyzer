"""Segmenting only, reusing a segmentation for a part of the image, and the outlines of the cells."""

import threading
from collections import OrderedDict
from dataclasses import replace

import numpy as np
import pytest

from foci_analyzer import analysis as an
from foci_analyzer import export, pipeline
from foci_analyzer.server import App
from foci_analyzer.stages import StageCache
from test_analysis import settings, synthetic


def test_segment_only_then_estimate():
    data, info, _ = synthetic()
    s = settings()
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s, segment_only=True)
    assert r.channels == [] and r.foci.empty and len(r.cells) == 2 and r.labels.max() == 2
    prepared, cal, _ = pipeline._prepare(data, info, s)
    est = an.estimate_foci(prepared[1], r.labels, cal, s.foci_general, s.foci[0])
    assert est["size"] > 0 and est["foci"] >= 6


@pytest.mark.parametrize("how", ["deconvolved", "none found"])
def test_estimate_without_cells_says_what_to_do(how):
    """Estimate after Deconvolve image (no cells yet), or when the segmentation found nothing: what to press."""
    from foci_analyzer.server import ApiError
    data, info, _ = synthetic()
    s = settings()
    s.foci_general.deconvolve, s.foci_general.microscope = True, "widefield"
    if how == "deconvolved":
        r = pipeline.analyze_frame(StageCache(), "k", data, info, s, deconvolve_only=True)
    else:
        r = pipeline.analyze_frame(StageCache(), "k", data, info, s, segment_only=True)
        r.labels = np.zeros_like(r.labels)
    app = object.__new__(App)
    app.lock, app.settings, app.shown = threading.Lock(), s, lambda image_id, t: r
    with pytest.raises(ApiError, match="press Segment nuclei"):
        app.estimate({"path": "x", "t": 0, "index": 0})


def test_channels_the_image_does_not_have():
    data, info, _ = synthetic()  # 3 channels
    s = settings()
    bad = replace(s, image=replace(s.image, nuclei_channel=5), foci=[replace(s.foci[0], channel=4), s.foci[1]])
    with pytest.raises(ValueError, match=r"Nuclei channel \(Image settings\) is 5, but this image has only 3 channels"):
        pipeline.analyze_frame(StageCache(), "k", data, info, bad)
    problems = pipeline.channel_problems(3, bad)
    assert len(problems) == 2
    assert problems[1] == ("Foci channel 1 is set to channel 4, but this image has only 3 channels: choose a channel "
                           "from 1 to 3 there, or remove Foci channel 1")
    # segmenting only does not need the foci channels; showing the deconvolution not the nuclei channel
    assert pipeline.channel_problems(3, bad, foci=False) == problems[:1]
    assert pipeline.channel_problems(3, bad, cells=False) == problems[1:]


def test_given_labels_are_used():
    data, info, _ = synthetic()
    s = settings()
    known = np.zeros((1, 128, 160), np.int32)
    known[0, 20:60, 20:70] = 7
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s, labels=known)
    assert r.labels.max() == 1 and (r.labels > 0).sum() == 40 * 50  # numbered again, the rest as found


def fake_app():
    app = object.__new__(App)
    app.lock, app._segs = threading.Lock(), OrderedDict()
    return app


def test_part_inside_a_segmented_part_is_cut_out():
    data, info, _ = synthetic()
    s = settings()
    s.image.xy_binning = 2
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    app = fake_app()
    key = ("img", 0, "settings")
    app._segs[key + (0, 0)] = (r.found, r.border, r.binning, "")
    lab, (x0, y0), _ = app._known_cells(key, 11, 21, 151, 121, info, s)  # an odd corner: moved to an even one
    assert (x0, y0) == (10, 20)
    assert lab.shape[1:] == ((121 - 20) // 2, (151 - 10) // 2)
    assert np.array_equal(lab, r.found[:, 10:10 + lab.shape[1], 5:5 + lab.shape[2]])
    none, corner, _ = app._known_cells(key, 100, 100, 400, 300, info, s)  # not inside: segment again
    assert none is None and corner == (100, 100)
    assert app._known_cells(("img", 0, "other settings"), 11, 21, 151, 121, info, s)[0] is None


def test_every_piece_of_a_cell_has_an_outline():
    lab = np.zeros((40, 40), np.int32)
    lab[5:15, 5:15] = 3
    lab[25:35, 20:30] = 3  # the same cell, in two pieces
    lab[18:22, 2:6] = 4
    found = [i for i, _ in export._contours(lab)]
    assert sorted(found) == [3, 3, 4]


def test_spline_rounds_off_the_pixel_steps_but_keeps_the_shape():
    yy, xx = np.mgrid[:120, :120]
    lab = ((yy - 59.5) ** 2 + (xx - 59.5) ** 2 < 48**2).astype(np.int32)
    lab[50:70, 100:] = 0  # a dent, which the outline must follow
    (_, pts), = list(export._contours(lab))
    smooth = export.spline_outline(pts)
    from scipy.spatial import cKDTree
    assert cKDTree(pts).query(smooth)[0].max() < 1.2  # no corner cut off: within about a pixel everywhere
    assert cKDTree(smooth).query(pts)[0].max() < 1.2  # and no part of the outline left out

    def turning(p):  # total turning angle in full turns: 1 for a smooth convex outline, more for steps and dents
        d = np.diff(np.vstack([p, p[:1]]), axis=0)
        a = np.arctan2(d[:, 1], d[:, 0])
        return np.abs((np.diff(np.r_[a, a[:1]]) + np.pi) % (2 * np.pi) - np.pi).sum() / (2 * np.pi)

    assert turning(pts) > 5 and turning(smooth) < 2.3  # the dent adds one turn of its own corners

    def area(p):
        return 0.5 * abs(np.dot(p[:, 0], np.roll(p[:, 1], 1)) - np.dot(p[:, 1], np.roll(p[:, 0], 1)))

    assert abs(area(smooth) / area(pts) - 1) < 0.03


def test_stardist_on_a_cell_channel(monkeypatch):
    """StarDist sees one channel: a cell channel alone (round cells) is segmented, a cell channel with the
    nuclei next to it is refused, with what to do."""
    from foci_analyzer import models
    data, info, _ = synthetic()
    seen = []

    def fake(img, second, cal, seg, notes=None, stop=None, progress=None):
        seen.append(second)
        lab = np.zeros(img.shape, np.int32)
        lab[:, 20:60, 20:70] = 1
        return lab
    monkeypatch.setattr(models, "segment", fake)
    s = settings()
    s = replace(s, image=replace(s.image, nuclei_channel=0, cell_channel=1),
                segmentation=replace(s.segmentation, method="stardist"))
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s, segment_only=True)
    assert r.labels.max() == 1 and seen == [None]
    both = replace(s, image=replace(s.image, nuclei_channel=1, cell_channel=2))
    with pytest.raises(ValueError, match="StarDist uses one channel.*set the Nuclei channel or the Cell channel to none"):
        pipeline.analyze_frame(StageCache(), "k2", data, info, both, segment_only=True)


def test_bright_spots_for_the_contrast():
    """The brightest spots of the raw image, with their values in the deconvolved and filtered images (as quantiles),
    made once per image (by the keys of the stages), and nothing for an image without spots."""
    import numpy as np

    from foci_analyzer import pipeline as pl
    rng = np.random.default_rng(1)
    raw = rng.normal(100, 5, (1, 256, 256)).astype(np.float32)
    ys, xs = rng.integers(10, 246, 200), rng.integers(10, 246, 200)
    raw[0, ys, xs] += rng.uniform(50, 500, 200)
    res = pl.ChannelResult(2, "watershed", 1.0, 8.0, 1.0, "× noise", np.zeros((0, 3)), np.zeros(0), np.zeros(0))
    res.raw, res.deconvolved, res.filtered = raw, raw * 4, (raw - 100, 2.0)
    res.view_keys = {"filtered": "f1", "deconvolved": "d1"}
    sp = res.spots()
    assert set(sp) == {"raw", "deconvolved", "filtered"} and all(len(v) == 201 for v in sp.values())
    assert sp["raw"] == sorted(sp["raw"]) and sp["deconvolved"][-1] == pytest.approx(4 * sp["raw"][-1], rel=1e-3)
    again = pl.ChannelResult(2, "watershed", 1.0, 9.0, 1.0, "× noise", np.zeros((0, 3)), np.zeros(0), np.zeros(0))
    again.raw, again.view_keys = np.zeros_like(raw), res.view_keys  # the same images (other threshold): not made again
    assert again.spots() is sp
    flat = pl.ChannelResult(3, "watershed", 1.0, 8.0, 1.0, "× noise", np.zeros((0, 3)), np.zeros(0), np.zeros(0))
    flat.raw = np.zeros((1, 64, 64), np.float32)
    assert flat.spots() is None
    # the noise per cell: the divisor is an image (1, Y, X), also for a stack
    per = pl.ChannelResult(4, "multi-scale", 1.0, 8.0, 1.0, "× noise", np.zeros((0, 3)), np.zeros(0), np.zeros(0))
    stack = np.repeat(raw, 3, axis=0)
    per.raw, per.filtered = stack, (stack - 100, np.full((1, 256, 256), 2.0, np.float32))
    assert per.spots()["filtered"] == pytest.approx(sp["filtered"], rel=1e-3)


def test_contours_fast_path_gives_the_same_outlines():
    """The outlines along the pixels: one piece without holes takes a shortcut; pieces and holes the full way. Both
    as the full way gives them for every object."""
    import numpy as np
    from scipy import ndimage as ndi
    from skimage import measure

    from foci_analyzer import export

    lab = np.zeros((40, 40), np.int32)
    lab[2:9, 3:12] = 1  # one piece
    lab[12:16, 2:6] = 2  # two pieces of one label
    lab[12:16, 9:13] = 2
    lab[20:32, 20:32] = 3  # with a hole
    lab[24:27, 24:27] = 0
    lab[0:3, 37:40] = 4  # at the edge, next to another
    lab[3:6, 37:40] = 5

    def reference(lab2d):
        for i, sl in enumerate(ndi.find_objects(lab2d), start=1):
            if sl is None:
                continue
            y0, x0 = sl[0].start - 1, sl[1].start - 1
            pieces, n = ndi.label(np.pad(lab2d[sl] == i, 1), structure=np.ones((3, 3)))
            for k in range(1, n + 1):
                cs = measure.find_contours((pieces == k).astype(np.uint8), 0.5)
                if cs:
                    c = max(cs, key=len)
                    yield i, np.column_stack([c[:, 1] + x0, c[:, 0] + y0])

    got, want = list(export._contours(lab)), list(reference(lab))
    assert [i for i, _ in got] == [i for i, _ in want] == [1, 2, 2, 3, 4, 5]
    for (_, a), (_, b) in zip(got, want):
        np.testing.assert_array_equal(a, b)
