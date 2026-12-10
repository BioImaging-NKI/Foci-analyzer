"""Time-lapse: the progress per frame of Analyze all images, and the cells colored per track in the viewer."""
from types import SimpleNamespace

import numpy as np
import pandas as pd

from foci_analyzer import batch
from foci_analyzer.server import App


def test_progress_says_the_frame_and_counts_it():
    p = batch.Progress(running=True, total=2, started=1.0)
    p.step("a", "frame 3 of 20", 0.1)
    d = p.to_dict()
    assert d["steps"] == ["frame 3 of 20"] and abs(d["part"] - 0.1) < 1e-9
    p.step("b", "tracking the cells (overlap)", 2.0)  # kept between 0 and 1
    d = p.to_dict()
    assert d["steps"] == ["a: frame 3 of 20", "b: tracking the cells (overlap)"] and abs(d["part"] - 1.1) < 1e-9
    assert d["left"] is not None  # an estimate already before the first image is done


def test_cells_colored_per_track():
    labels = np.array([[[0, 1, 1, 2]]])
    r = SimpleNamespace(labels=labels, cells=pd.DataFrame({"cell": [1, 2], "track": [7, 0]}))
    assert App._overlay_labels(r, "cells", {"by": "track"}).tolist() == [[[0, 7, 7, 0]]]
    assert App._overlay_labels(r, "cells", {}).tolist() == labels.tolist()
