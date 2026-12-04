"""The foci size estimate on foci on top of the haze of a nucleus (a widefield image)."""

import numpy as np
from scipy import ndimage as ndi

from foci_analyzer import analysis as an
from foci_analyzer.config import FociChannelSettings, Settings


def test_size_of_foci_on_haze():
    rng = np.random.default_rng(1)
    px, fwhm = 0.1, 0.35
    cal = an.Calibration(px, 0.3, "µm")
    Y, X = np.mgrid[:600, :600]
    haze = 100 + 1500 * np.exp(-((Y - 300.0) ** 2 + (X - 300.0) ** 2) / (2 * 140.0**2))
    haze += ndi.gaussian_filter(rng.normal(0, 230, (600, 600)), 8) * 8  # texture of the nucleus
    sig = fwhm / 2.355 / px
    spots = np.zeros((600, 600))
    for (y, x), a in zip(rng.uniform(80, 520, (90, 2)), rng.uniform(300, 900, 90)):
        spots += a * np.exp(-((Y - y) ** 2 + (X - x) ** 2) / (2 * sig**2))
    img = rng.poisson(np.maximum(haze + spots, 0)).astype(np.float32)[None]
    labels = ((Y - 300) ** 2 + (X - 300) ** 2 < 260**2).astype(np.int32)[None]
    s = Settings()
    s.foci_general.dimension = "max projection"
    e = an.estimate_foci(img, labels, cal, s.foci_general, FociChannelSettings())
    assert abs(e["size"] - fwhm) <= 0.05  # the minimum within 2 µm as background made it about 0.5
