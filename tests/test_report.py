"""The program log and the problem report."""

import sys
from pathlib import Path

from foci_analyzer import report


def test_log_keeps_what_is_printed_and_the_errors(tmp_path, monkeypatch):
    monkeypatch.setattr(sys, "stdout", sys.stdout)
    monkeypatch.setattr(sys, "stderr", sys.stderr)
    monkeypatch.setattr(report, "_file", None)
    path = report.start_log(tmp_path)
    print("hello from the program")
    print("a warning", file=sys.stderr)
    report.note("/api/preview: no such image")
    text = path.read_text(encoding="utf-8")
    assert "Foci Analyzer started" in text and "hello from the program" in text
    assert "[stderr] a warning" in text and "[window] /api/preview: no such image" in text
    report._file.close()
    monkeypatch.setattr(report, "_file", None)


def test_log_is_cut_back(tmp_path, monkeypatch):
    monkeypatch.setattr(sys, "stdout", sys.stdout)
    monkeypatch.setattr(sys, "stderr", sys.stderr)
    monkeypatch.setattr(report, "_file", None)
    (tmp_path / report.LOG_NAME).write_text("x" * 100 + "\n" + ("old line\n" * 200_000), encoding="utf-8")
    path = report.start_log(tmp_path)
    report._file.close()
    monkeypatch.setattr(report, "_file", None)
    assert path.stat().st_size < report.MAX_LOG
    assert not path.read_text(encoding="utf-8").startswith("x")


def test_private_paths():
    home = str(Path.home())
    assert report._private(f"python at {home}/envs/x") == "python at ~/envs/x"
    assert report._private(home.replace("\\", "/") + "/a") == "~/a"


def test_errors_in_words():
    import numpy as np
    try:
        np.zeros((2, 3))[2]
    except IndexError as e:
        text = report.explain(e)
    assert text.startswith("something in the settings does not fit this image; check first the channels")
    assert "IndexError: index 2 is out of bounds" in text and "problem report" in text
    assert report.explain(ValueError("the image has no channel 4")) == "the image has no channel 4"
    assert "open in another program" in report.explain(PermissionError(13, "Permission denied", "C:/r/cells.tsv"))
    assert report.explain(PermissionError(13, "Permission denied", "C:/r/cells.tsv")).startswith("cells.tsv cannot")
    assert "not enough memory" in report.explain(MemoryError())
    assert "graphics card ran out of memory" in report.explain(RuntimeError("CUDA out of memory. Tried to allocate"))
    assert report.explain(ZeroDivisionError("division by zero")).startswith("something went wrong that Foci Analyzer")


def test_report_of_the_window(tmp_path, monkeypatch):
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path / "home"))
    from foci_analyzer.server import App
    app = App()
    monkeypatch.setattr(app, "program_info", lambda: {"networks": [
        {"name": "cellpose", "label": "Cellpose 3", "version": "3.1.1.3", "device": "cuda", "gpu": "RTX", "gpu_memory": 12,
         "torch": "2.14.1+cu126", "cuda": "12.6", "python_version": "3.12.8", "python": "x/python.exe", "error": None},
        {"name": "stardist", "label": "StarDist", "version": None, "error": "No module named 'stardist'"}],
        "python": "", "pythons": {}, "bioformats": {"installed": False}, "upgrades": {}})
    text = report.build(app, tmp_path / "home")
    assert "Foci Analyzer problem report" in text and "## Computer" in text
    assert "Cellpose 3: 3.1.1.3 · runs on graphics card RTX (12 GB) · PyTorch 2.14.1+cu126, CUDA 12.6" in text
    assert "ERROR: No module named 'stardist'" in text
    assert "[foci_general]" in text  # the settings
