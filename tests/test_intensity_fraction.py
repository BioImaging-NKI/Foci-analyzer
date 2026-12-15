"""The intensity fraction in foci: a column per foci channel, always."""
import numpy as np

from foci_analyzer import analysis as an
from foci_analyzer import pipeline
from foci_analyzer.stages import StageCache
from test_analysis import settings, synthetic


def test_cell_signal_is_above_the_background_outside():
    raw = np.full((1, 20, 20), 100.0)
    raw[0, 5:15, 5:15] = 150.0
    cellmap = np.zeros((1, 20, 20), np.int32)
    cellmap[0, 5:15, 5:15] = 1
    assert an.cell_signal(raw, cellmap)[1] == 100 * 50.0


def test_intensity_fraction_column():
    data, info, _ = synthetic()
    s = settings()
    s.foci_general.dimension = "max projection"
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s)
    f = r.cells["foci_ch2_intensity_fraction"]
    assert ((f > 0) & (f < 1)).all()  # every nucleus has foci, and also signal outside them
