"""The background of each channel in the cell table: outside all nuclei, also those left out."""
import numpy as np
import pytest

from foci_analyzer import analysis as an
from foci_analyzer import pipeline
from foci_analyzer.stages import StageCache
from test_analysis import settings, synthetic


def test_the_median_outside_all_objects():
    values = np.full((1, 40, 40), 100.0)
    objects = np.zeros((1, 40, 40), np.int32)
    objects[0, :, 5:] = 1  # most of the image
    values[objects > 0] = 900.0
    assert an.outside_level(values, objects) == 100
    assert an.outside_level(np.arange(1, 1601.0).reshape(1, 40, 40), np.ones((1, 40, 40), np.int32)) == pytest.approx(17, abs=1)  # full: 1st percentile


def test_a_large_image_is_thinned_out():
    rng = np.random.default_rng(0)
    values = rng.poisson(200, (2, 3000, 2500)).astype(np.uint16)
    objects = np.zeros(values.shape, np.int32)
    objects[:, 500:900, 500:900] = 1
    assert an.outside_level(values, objects) == pytest.approx(200, abs=1)


@pytest.mark.parametrize("three", [False, True])
def test_the_column_per_channel(three):
    data, info, _ = synthetic()  # 20 gray values everywhere, 60 more in the nuclei of channels 2 and 3
    s = settings()
    s.segmentation.dimension = "3D" if three else "2D"
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    for c in (1, 2, 3):
        assert r.cells[f"background_ch{c}"].nunique() == 1
        assert r.cells[f"background_ch{c}"].iloc[0] == pytest.approx(20, abs=1.5)
        assert (r.cells[f"mean_ch{c}"] > r.cells[f"background_ch{c}"] + 50).all()


def test_nuclei_left_out_are_not_background():
    labels = np.zeros((1, 60, 60), np.int32)
    labels[0, 40:55, 40:55] = 1
    found = labels.copy()
    found[0, :38] = 2  # most of the image, at the edge: left out, and bright
    data = np.where(found > 0, 500, 30).astype(np.uint16)[None]
    cells, _ = pipeline._cell_base(data, labels, found, 1, an.Calibration(0.1, 1.0, "µm"), [], [])
    assert cells["background_ch1"][0] == 30 and cells["mean_ch1"][0] == 500
