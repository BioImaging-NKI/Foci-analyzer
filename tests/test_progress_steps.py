"""The progress of Analyze all images says what an image is doing, also a single image (not only a time-lapse)."""
import threading

from foci_analyzer.batch import Progress
from foci_analyzer.stages import StageCache


def test_progress_shows_the_stage_being_computed():
    p, cache = Progress(running=True, total=1), StageCache()
    p.step("a.tif", "reading the image", 0.0, cache)
    assert p.to_dict()["steps"] == ["reading the image"]
    p.step("a.tif", "", 0.0)  # read: the stage being computed is shown, from the cache kept from before
    assert p.to_dict()["steps"] == []
    seen = {}

    def compute():
        cache.report(1, 4)
        seen["steps"] = p.to_dict()["steps"]
        return 1
    cache.run("deconvolve", {}, ("a",), compute, note="Deconvolving channel 2")
    assert seen["steps"] == ["Deconvolving channel 2 25%"]
    p.step("b.tif", "frame 2 of 9", 0.1)
    assert p.to_dict()["steps"] == ["b.tif: frame 2 of 9"]  # a.tif computes nothing now


def test_a_single_image_waits_visibly_for_the_viewer(tmp_path, monkeypatch):
    import numpy as np

    from foci_analyzer import batch, config, pipeline
    lock, said = threading.Lock(), []
    info = type("I", (), {"frames": 1, "slices": 1})()
    monkeypatch.setattr(batch, "read_image", lambda path, series: (np.zeros((1, 1, 1, 8, 8)), info))

    def frame(*a, **k):
        raise RuntimeError("stop here")
    monkeypatch.setattr(pipeline, "analyze_frame", frame)
    entry = batch.ImageEntry(path=str(tmp_path / "a.tif"), condition="c", name="a", folder="f")
    lock.acquire()  # the viewer is analyzing
    threading.Timer(0.2, lock.release).start()
    try:
        batch.analyze_image(entry, config.Settings(), lock, None, step=lambda text, part, cache=None: said.append(text))
    except RuntimeError:
        pass
    assert said[0] == "reading the image" and any("waiting until the viewer is done" in t for t in said)
