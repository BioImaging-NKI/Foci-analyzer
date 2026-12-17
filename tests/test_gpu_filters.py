"""The filters on the graphics card give what the CPU processor gives; and when they are used."""
from functools import lru_cache

import numpy as np
import pytest

from foci_analyzer import analysis as an
from foci_analyzer import gpu, models

CAL = an.Calibration(0.1, 0.25, "µm")


@lru_cache  # the same for every test that asks for it, and never changed
def _image(shape=(9, 331, 402), seed=3):
    rng = np.random.default_rng(seed)
    z, y, x = np.indices(shape, np.float32)
    img = 200 + 600 * np.exp(-((y - 150) ** 2 + (x - 180) ** 2) / 9000)
    for _ in range(60):
        c = rng.uniform((0, 5, 5), np.array(shape) - (1, 5, 5))
        s = rng.uniform(1.2, 5)
        part = (slice(None), *(slice(max(0, int(v - 6 * s)), int(v + 6 * s) + 2) for v in c[1:]))  # nothing of it further away
        img[part] += rng.uniform(300, 2500) * np.exp(
            -((z[part] - c[0]) ** 2 / 4 + ((y[part] - c[1]) ** 2 + (x[part] - c[2]) ** 2) / (2 * s * s)))
    img = rng.poisson(img).astype(np.uint16)
    img.flags.writeable = False
    return img


def _cells(shape):
    cells = np.zeros(shape, np.int32)
    cells[:, 40:160, 60:200] = 1
    cells[:, 200:320, 210:380] = 3  # 2 is not there
    return cells


@pytest.fixture
def both(monkeypatch):
    """f() on the CPU processor and on the graphics card."""
    if not gpu.python():
        pytest.skip("no PyTorch for a graphics card")
    try:
        _, info = models.worker(python=gpu.python()).call("ping")
    except ValueError as e:
        pytest.skip(str(e))
    if info.get("device") in (None, "cpu"):
        pytest.skip("no graphics card")
    monkeypatch.setattr(gpu, "MIN_VOXELS", 1)
    monkeypatch.setattr(gpu, "_failed", {})
    used = []
    real = gpu.run

    def run(f):
        monkeypatch.setattr(gpu, "run", lambda *a, **k: None)
        here = f()

        def counted(*a, **k):
            out = real(*a, **k)
            used.append(out is not None)
            return out
        monkeypatch.setattr(gpu, "run", counted)
        there = f()
        assert used and all(used), "the graphics card was not used"
        return here, there
    return run


def _same(a, b, rel=2e-5):
    assert a.shape == b.shape and a.dtype == b.dtype
    assert float(np.abs(a - b).max()) <= rel * float(np.abs(a).max())


@pytest.mark.parametrize("method", ["DoG", "LoG", "wavelet"])
@pytest.mark.parametrize("slices", [1, 9])
def test_spot_filters(both, method, slices):
    img = _image()[:slices]
    sigma = an.sigma_px(0.4, CAL, slices, 2.0)
    _same(*both(lambda: an.spot_filter(img, sigma, method)))


@pytest.mark.parametrize("slices", [8, 9])  # the median of an even number of slices is between two of them
def test_extended_depth_of_focus(both, slices):
    img = _image()[:slices]
    a, b = both(lambda: an.edf(img))
    assert (a != b).mean() < 1e-3  # at most a tie here and there


def test_backgrounds(both):
    img = _image()
    _same(*both(lambda: an.background(img, (1.0, 2.0, 2.0))))
    _same(*both(lambda: an.background_large(img, (1.0, 9.0, 9.0))))


@pytest.mark.parametrize("per_cell", [False, True])
def test_multi_scale(both, per_cell):
    img, sizes = _image(), [0.3, 0.6, 1.2, 2.4]
    a, b = both(lambda: an.multiscale_filter(img, sizes, CAL, 2.0, _cells(img.shape), per_cell))
    same = a[1] == b[1]
    assert same.mean() > 0.999  # where two sizes answer equally strongly either may be taken
    _same(np.where(same, a[0], 0), np.where(same, b[0], 0))
    spots = same & (a[0] > 20)  # roundness means something on a spot only
    assert np.abs(a[2] - b[2])[spots].max() < 3e-2
    assert np.allclose(a[3], b[3], rtol=1e-4) and np.allclose(a[4], b[4], rtol=1e-3)


def test_small_images_and_a_busy_card_stay_on_the_processor(monkeypatch):
    asked = []
    monkeypatch.setattr(gpu, "_failed", {})
    monkeypatch.setattr(gpu, "python", lambda: "py")
    img = {"img": np.zeros((1, 2000, 4100), np.uint16)}

    class W:
        ok, busy, done = True, False, set()
        lock = type("L", (), {"locked": lambda self: W.busy})()

        def ready(self):
            return W.ok

        def call(self, *a):
            asked.append(a)
            return {"img": 1}, {}
    monkeypatch.setattr(models, "worker", lambda python: W())
    assert gpu.run("spot", {"img": np.zeros((1, 100, 100))}, {}) is None
    assert gpu.run("spot", img, {}) == {"img": 1}
    W.busy = True  # a deconvolution of another image runs there
    assert gpu.run("spot", img, {}) is None
    W.busy = W.ok = False  # the process does not run yet: only for what is worth waiting for
    assert gpu.run("spot", img, {}) is None and gpu.run("multiscale", img, {}, start=True) == {"img": 1}
    assert len(asked) == 2


def test_what_fails_twice_stays_on_the_processor(monkeypatch):
    class W:
        lock = type("L", (), {"locked": lambda self: False})()
        n, done = 0, set()

        def ready(self):
            return True

        def call(self, *a):
            W.n += 1
            raise ValueError("out of memory")
    monkeypatch.setattr(gpu, "python", lambda: "py")
    monkeypatch.setattr(models, "worker", lambda python: W())
    monkeypatch.setattr(gpu, "_failed", {})
    img = {"img": np.zeros((1, 3000, 3000), np.uint16)}
    assert [gpu.run("edf", img, {}) for _ in range(4)] == [None] * 4 and W.n == 2


def test_noise_of_multi_scale_does_not_depend_on_the_number_of_cores(monkeypatch):
    """The noise came from strips, also from those without cells: more cores, another noise."""
    from concurrent.futures import ThreadPoolExecutor
    img = _image((5, 700, 700))
    cells = np.zeros(img.shape, np.int32)
    cells[:, 300:400, 300:400] = 1
    out = []
    for n in (2, 7):
        with ThreadPoolExecutor(n) as pool:
            monkeypatch.setattr(an, "_strips", pool)
            out.append(an.multiscale_filter(img, [0.3, 0.6], CAL, 2.0, cells, False)[3])
    assert np.array_equal(*out)
