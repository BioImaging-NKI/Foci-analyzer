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


def test_labels_enlarged_smoothly():
    """Labels found in an image made smaller come back without the steps of the small grid."""
    import numpy as np

    from foci_analyzer.models import enlarge_labels
    f = 0.25
    Y, X = np.mgrid[:400, :400]
    small = np.zeros((1, 100, 100), np.int32)
    yy, xx = np.mgrid[:100, :100]
    small[0][(yy - 50) ** 2 + (xx - 35) ** 2 < 25 ** 2] = 1
    small[0][((yy - 50) ** 2 + (xx - 70) ** 2 < 15 ** 2) & (small[0] == 0)] = 2
    big = enlarge_labels(small, (400, 400), f)
    assert set(np.unique(big)) == {0, 1, 2}
    r = np.hypot(Y - 201.5, X - 141.5)  # the disk of 1 at full size (pixel centers)
    area = (big[0] == 1).sum()
    assert abs(area - np.pi * 100 ** 2) / (np.pi * 100 ** 2) < 0.02
    edge = (big[0] == 1) & ~np.pad((big[0] == 1)[1:-1, 1:-1] & (big[0] == 1)[:-2, 1:-1] & (big[0] == 1)[2:, 1:-1]
                                   & (big[0] == 1)[1:-1, :-2] & (big[0] == 1)[1:-1, 2:], 1)
    left = edge & (X < 120)  # away from where it touches 2
    assert np.abs(r[left] - 100).max() < 3  # pixel by pixel: steps of 4 pixels
