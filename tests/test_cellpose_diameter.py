"""Cellpose with Expected diameter auto: the diameter it estimated is shown (as a remark of the image)."""

import numpy as np
import pytest

from foci_analyzer import analysis as an
from foci_analyzer import models
from foci_analyzer.config import Settings


class FakeWorker:
    """The model process: a disk of radius 10 px at the scale it is given; reports `diameter` (px of its input)."""

    def __init__(self, diameter):
        self.diameter, self.seen = diameter, []

    def call(self, op, arrays, params, progress=None):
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


@pytest.mark.parametrize("f", [0.206, 0.413, 0.5, 0.77])
def test_labels_on_the_image_edge_stay_on_it(f):
    """Enlarged labels reach the edge of the image where the small ones do, on all four sides, so that Remove objects
    on the image edge removes them; those one small pixel from the edge do not."""
    from foci_analyzer import analysis as an
    from foci_analyzer.models import enlarge_labels
    shape = (503, 611)
    ny, nx = (round(n * f) for n in shape)
    r = 40 * f  # 80 pixels at full size
    yy, xx = np.mgrid[:ny, :nx]
    small = np.zeros((1, ny, nx), np.int32)
    for i, (y, x) in enumerate([(0, nx / 2), (ny - 1, nx / 2), (ny / 2, 0), (ny / 2, nx - 1), (ny / 2, nx / 2)], 1):
        small[0][(yy - y) ** 2 + (xx - x) ** 2 < r ** 2] = i
    big = enlarge_labels(small, shape, f)[0]
    assert (big[0] == 1).any() and (big[-1] == 2).any() and (big[:, 0] == 3).any() and (big[:, -1] == 4).any()
    kept = an.filter_labels(big[None], an.Calibration(0.1, 0.1, "µm"), 0, 0, True)[0]
    assert kept.max() == 1 and np.array_equal(kept > 0, big == 5)
    small[:, [0, -1]] = small[:, :, [0, -1]] = 0  # the same objects, just free of the edge
    big = enlarge_labels(small, shape, f)
    assert an.filter_labels(big, an.Calibration(0.1, 0.1, "µm"), 0, 0, True).max() == 5


def test_the_network_sees_the_image_up_to_its_edge(monkeypatch):
    """The image made smaller for a network has no black last row and column (2048 pixels of 0.103 µm had)."""
    seen = []

    class Worker:
        def call(self, op, arrays, params, progress=None):
            seen.extend([arrays["img"], arrays["second"]])
            return {"labels": np.ones(arrays["img"].shape, np.int32)}, {}

    monkeypatch.setattr(models, "worker", lambda *a, **k: Worker())
    img = np.full((1, 2048, 2048), 100, np.uint16)
    params = {"diameter": 0, "anisotropy": 1.0, "pixel_size": None}
    lab = models._scaled("cellpose", "cellpose", img, img, params, 0.10317460317460317 / models.NETWORK_PIXEL)
    assert len(seen) == 2 and all(x.shape[1] < 2048 and x.min() > 99 for x in seen)
    assert lab.min() == 1  # and the labels cover all of the image


def test_labels_enlarged_per_slice():
    """2D networks number the nuclei of every slice anew: one number in far-apart places in different slices
    must not make one box over the whole stack (that took minutes), and Cancel stops the enlarging."""
    import time

    import numpy as np
    import pytest

    from foci_analyzer.models import enlarge_labels
    from foci_analyzer.stages import Canceled
    Z, n = 30, 400
    small = np.zeros((Z, n, n), np.int32)
    yy, xx = np.mgrid[:n, :n]
    for z in range(Z):  # number 1 in a corner that moves round, number 2 opposite
        a, b = (40, 360) if z % 2 else (360, 40)
        small[z][(yy - a) ** 2 + (xx - b) ** 2 < 20 ** 2] = 1
        small[z][(yy - b) ** 2 + (xx - a) ** 2 < 20 ** 2] = 2
    t = time.perf_counter()
    big = enlarge_labels(small, (2 * n, 2 * n), 0.5)
    assert time.perf_counter() - t < 5
    for z in (0, 1):  # every slice as if enlarged on its own
        assert np.array_equal(big[z], enlarge_labels(small[z:z + 1], (2 * n, 2 * n), 0.5)[0])
    with pytest.raises(Canceled):
        enlarge_labels(small, (2 * n, 2 * n), 0.5, stop=lambda: True)


def test_typical_diameter_per_slice():
    """Nuclei numbered anew in every slice: the diameter is that of one nucleus, not of all slices added up."""
    import numpy as np

    from foci_analyzer.models import typical_diameter
    lab = np.zeros((34, 200, 200), np.int32)
    yy, xx = np.mgrid[:200, :200]
    for z in range(34):
        lab[z][(yy - 50) ** 2 + (xx - 50) ** 2 < 20 ** 2] = 1
        lab[z][(yy - 140) ** 2 + (xx - 140) ** 2 < 20 ** 2] = 2
    assert abs(typical_diameter(lab) - 40) < 1


class SizeWorker:
    """CellposeSAM as seen from here: without a diameter it breaks the cells into bits of 2 px; with one, it finds
    cells of that diameter. It estimates nothing itself."""

    def __init__(self):
        self.diameters = []

    def call(self, op, arrays, params, progress=None):
        img = arrays["img"]
        self.diameters.append(params.get("diameter"))
        r = params["diameter"] / 2 if params.get("diameter") else 1.0
        yy, xx = np.indices(img.shape[1:])
        lab = ((yy - img.shape[1] / 2) ** 2 + (xx - img.shape[2] / 2) ** 2 < r ** 2).astype(np.int32)[None]
        return {"labels": np.repeat(lab, img.shape[0], 0)}, {"model": "cpsam", "diameter": None}


def test_auto_diameter_tries_again_at_the_typical_size(monkeypatch):
    """Expected diameter auto with a Cellpose that does not estimate it: objects outside 5 to 100 µm mean it saw
    the cells at a size it does not handle, so it segments again for cells of 25 µm, and says so."""
    w = SizeWorker()
    monkeypatch.setattr(models, "worker", lambda *a, **k: w)
    notes: list[str] = []
    lab = models.segment(np.ones((1, 200, 200), np.float32), None, an.Calibration(0.5, 0.5, "µm"), _seg(), notes)
    assert w.diameters == [0, 25.0 / 0.5]  # first as it is, then cells of 25 µm (50 px)
    assert abs(models.typical_diameter(lab) * 0.5 - 25) < 1.5
    assert len(notes) == 1 and "outside 5–100 µm" in notes[0] and "segmented again for objects of about 25 µm" in notes[0]


def test_auto_diameter_in_the_range_is_kept(monkeypatch):
    monkeypatch.setattr(models, "worker", lambda *a, **k: FakeWorker(diameter=None))  # 20 px at 0.5 µm: 10 µm
    notes: list[str] = []
    models.segment(np.ones((1, 100, 100), np.float32), None, an.Calibration(0.5, 0.5, "µm"), _seg(), notes)
    assert len(notes) == 1 and notes[0].startswith("median diameter found by Cellpose: ")  # no second try


def test_instanseg_gets_its_pixel_size(monkeypatch):
    """InstanSeg is trained at 0.5 µm per pixel: the image is scaled to that here (its own enlarging of the labels
    is pixel by pixel), and it is told it is there; with an Expected diameter, scaled so the nuclei are 9 µm."""
    w = FakeWorker(diameter=None)
    calls = []
    orig = w.call
    monkeypatch.setattr(w, "call", lambda op, arrays, params, progress=None: calls.append(params) or orig(op, arrays, params, progress))
    monkeypatch.setattr(models, "worker", lambda *a, **k: w)
    s = Settings()
    s.segmentation.method = "instanseg"
    models.segment(np.ones((1, 400, 400), np.float32), None, an.Calibration(0.1, 0.3, "µm"), s.segmentation)
    assert w.seen[-1][1:] == (80, 80) and calls[-1]["pixel_size"] == 0.5  # 0.1 µm -> 0.5 µm: 5 times smaller
    s.segmentation.diameter = 18.0  # nuclei of 18 µm: half the size, so they look like 9 µm nuclei at 0.5 µm
    models.segment(np.ones((1, 400, 400), np.float32), None, an.Calibration(0.1, 0.3, "µm"), s.segmentation)
    assert w.seen[-1][1:] == (40, 40) and abs(calls[-1]["pixel_size"] - 0.5) < 1e-9
