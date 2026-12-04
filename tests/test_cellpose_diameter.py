"""Cellpose with Expected diameter auto: the diameter it estimated is shown (as a remark of the image)."""

import numpy as np

from foci_analyzer import analysis as an
from foci_analyzer import models
from foci_analyzer.config import Settings


class FakeWorker:
    """The model process: a disk of radius 10 px at the scale it is given; reports `diameter` (px of its input)."""

    def __init__(self, diameter):
        self.diameter, self.seen = diameter, []

    def call(self, op, arrays, params):
        img = arrays["img"]
        self.seen.append(img.shape)
        yy, xx = np.indices(img.shape[1:])
        lab = ((yy - img.shape[1] / 2) ** 2 + (xx - img.shape[2] / 2) ** 2 < 10 ** 2).astype(np.int32)[None]
        return {"labels": np.repeat(lab, img.shape[0], 0)}, {"model": "nuclei", "diameter": self.diameter}


def _seg(diameter=0.0):
    s = Settings()
    s.segmentation.method, s.segmentation.diameter = "cellpose", diameter
    return s.segmentation


def test_estimated_diameter_in_micrometers(monkeypatch):
    w = FakeWorker(diameter=30.0)
    monkeypatch.setattr(models, "worker", lambda *a, **k: w)
    cal = an.Calibration(0.05, 0.5, "µm")  # finer than the network pixel: made smaller first
    notes: list[str] = []
    models.segment(np.ones((1, 200, 200), np.float32), None, cal, _seg(), notes)
    f = w.seen[0][1] / 200  # the scale the network saw
    assert f < 1
    assert notes == [f"diameter estimated by Cellpose: {30.0 / f * 0.05:.1f} µm (Expected diameter: auto)"]


def test_no_note_with_an_expected_diameter(monkeypatch):
    monkeypatch.setattr(models, "worker", lambda *a, **k: FakeWorker(diameter=None))
    notes: list[str] = []
    models.segment(np.ones((1, 100, 100), np.float32), None, an.Calibration(0.5, 0.5, "µm"), _seg(8.0), notes)
    assert notes == []


def test_cellpose_without_its_own_estimate(monkeypatch):
    """Cellpose 4 does not estimate a diameter: the median diameter of what it found is shown."""
    monkeypatch.setattr(models, "worker", lambda *a, **k: FakeWorker(diameter=None))
    notes: list[str] = []
    models.segment(np.ones((1, 100, 100), np.float32), None, an.Calibration(0.5, 0.5, "µm"), _seg(), notes)
    assert len(notes) == 1 and notes[0].startswith("median diameter found by Cellpose: ")
    d = float(notes[0].split(": ")[1].split()[0])
    assert abs(d - 20 * 0.5) < 1.0
