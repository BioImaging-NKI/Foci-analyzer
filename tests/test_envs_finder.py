"""Sharing the networks of another environment (envs.py), and dropped files found on the disk (finder.py)."""

import os
import sys
from pathlib import Path

from foci_analyzer import envs, finder


def _env(root: Path, packages: dict[str, str], conda: bool = True) -> Path:
    """A fake environment: a python and the package folders of the networks."""
    win = sys.platform == "win32"
    py = root / ("python.exe" if conda and win else "Scripts/python.exe" if win else "bin/python")
    py.parent.mkdir(parents=True, exist_ok=True)
    py.write_bytes(b"")
    site = root / "Lib" / "site-packages" if win else root / "lib" / "python3.12" / "site-packages"
    for name, version in packages.items():
        (site / f"{name.replace('-', '_')}-{version}.dist-info").mkdir(parents=True)
    return py


def test_python_in_a_folder(tmp_path):
    py = _env(tmp_path / "cp", {"cellpose": "3.1.1"})
    assert envs.python_in(tmp_path / "cp") == str(py)
    assert envs.python_in(py) == str(py)
    assert envs.python_in(tmp_path) is None


def test_networks_of_an_environment(tmp_path):
    py = _env(tmp_path / "models-env", {"cellpose": "3.1.1.3", "instanseg-torch": "0.1.2", "spotiflow": "0.6.5"}, conda=False)
    assert envs.networks_of(py) == {"cellpose": "3.1.1.3", "instanseg": "0.1.2", "spotiflow": "0.6.5"}
    py4 = _env(tmp_path / "cellpose4-env", {"cellpose": "4.0.6"}, conda=False)
    assert envs.networks_of(py4) == {"cellpose4": "4.0.6"}


def test_search_in_a_folder_of_environments(tmp_path):
    """A Foci Analyzer folder (or any folder of environments): its environments with networks."""
    app = tmp_path / "FociAnalyzer"
    _env(app / "models-env", {"cellpose": "3.1.1", "trackastra": "0.5.6"}, conda=False)
    _env(app / "stardist-env", {"stardist": "0.9.2"}, conda=False)
    _env(app / "empty-env", {}, conda=False)
    found = envs.search(str(app))
    assert {Path(f["folder"]).name: f["networks"] for f in found} == {
        "models-env": {"cellpose": "3.1.1", "trackastra": "0.5.6"}, "stardist-env": {"stardist": "0.9.2"}}
    assert all(f["where"] == "your folder" for f in found)


def test_settings_take_a_folder(tmp_path, monkeypatch):
    from foci_analyzer import server
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path / "home"))
    py = _env(tmp_path / "cp", {"cellpose": "3.1.1"})
    app = server.App.__new__(server.App)
    app.program = {"pythons": {}, "gpu": True, "workers": 0, "window": True}
    monkeypatch.setattr(server.App, "_apply_program", lambda self: None)
    monkeypatch.setattr(server.App, "program_info", lambda self: self.program)
    app._warming = set()
    out = app.set_program({"pythons": {"cellpose": str(tmp_path / "cp")}})
    assert out["pythons"]["cellpose"] == str(py)
    try:
        app.set_program({"pythons": {"cellpose": str(tmp_path)}})
        raise AssertionError("a folder without a Python")
    except server.ApiError as e:
        assert "no Python" in str(e)


def test_one_environment_for_all_becomes_one_per_network(tmp_path, monkeypatch):
    """Environment of the networks (earlier versions): each network it holds gets it as its own; StarDist keeps
    its own installed environment, a network it does not hold the installed one."""
    from foci_analyzer import models, server
    py = str(_env(tmp_path / "mine", {"cellpose": "3.1.1", "stardist": "0.9.2", "spotiflow": "0.6.5"}))
    monkeypatch.setattr(models, "default_python", lambda op="": f"C:/FA/{op}-env/python.exe" if op == "stardist" else "")
    pythons = {"spotiflow": "C:/other/python.exe"}
    assert server._general_to_own(py, pythons)
    assert pythons == {"cellpose": py, "spotiflow": "C:/other/python.exe"}
    assert not server._general_to_own("", pythons)


def test_deconvolution_follows_a_pytorch_network_set_in_preferences(tmp_path, monkeypatch):
    """Without a models environment of its own, the deconvolution runs in the PyTorch environment of a network
    set in Preferences (on the graphics card), not on the CPU processor."""
    from foci_analyzer import models
    shared = str(_env(tmp_path / "shared", {"cellpose": "3.1.1", "torch": "2.6.0"}))
    tf_only = str(_env(tmp_path / "sd", {"stardist": "0.9.2"}))
    monkeypatch.setattr(models, "default_python", lambda op="": "")
    try:
        models.set_pythons("", {"stardist": tf_only, "cellpose": shared})
        assert models.python_for("deconvolve") == shared
        models.set_pythons("", {"stardist": tf_only})
        assert models.python_for("deconvolve") == ""  # no PyTorch anywhere: the CPU processor
    finally:
        models.set_pythons("", {})


def test_deconvolution_takes_a_pytorch_built_for_the_graphics_card(tmp_path, monkeypatch):
    """All PyTorch environments are looked at, the installed one too; one built for the graphics card goes first."""
    from foci_analyzer import models
    monkeypatch.setattr(models.sys, "platform", "win32" if sys.platform == "win32" else "linux")  # on a Mac every PyTorch can

    def env(name, packages, cuda):
        py = _env(tmp_path / name, packages)
        site = next((tmp_path / name).rglob("site-packages"))
        (site / "torch").mkdir()
        # as PyTorch writes it; the version number does not say what it is built for
        (site / "torch" / "version.py").write_text(
            f"from typing import Optional\n__version__ = '2.9.0'\ncuda: Optional[str] = {cuda!r}\nhip: Optional[str] = None\n")
        return str(py)

    cpu = env("cpu", {"instanseg-torch": "0.1.1", "torch": "2.9.0"}, None)
    gpu = env("gpu", {"spotiflow": "0.6.5", "torch": "2.9.0"}, "12.9")
    installed = env("installed", {"cellpose": "3.1.1", "torch": "2.9.0"}, None)
    try:
        monkeypatch.setattr(models, "default_python", lambda op="": "")
        models.set_pythons("", {"instanseg": cpu, "spotiflow": gpu})
        assert models.python_for("deconvolve") == gpu  # not the first one
        ready = models.gpu_ready()
        assert ready["spotiflow"] and not ready["instanseg"]
        models.set_pythons("", {"instanseg": cpu})
        assert models.python_for("deconvolve") == cpu  # only one for the CPU processor: that one
        monkeypatch.setattr(models, "default_python", lambda op="": installed)
        models.set_pythons("", {"spotiflow": gpu})
        assert models.python_for("deconvolve") == gpu  # also before the installed one
        models.set_pythons("", {"instanseg": cpu})
        assert models.python_for("deconvolve") == installed
    finally:
        models.set_pythons("", {})


def test_dropped_files_found_by_name_and_size(tmp_path, monkeypatch):
    monkeypatch.setattr(Path, "home", lambda: tmp_path / "nobody")
    data = tmp_path / "data"
    (data / "exp1").mkdir(parents=True)
    (data / "exp2" / "day2").mkdir(parents=True)
    (data / "exp1" / "a.czi").write_bytes(b"x" * 10)
    (data / "exp2" / "day2" / "b.czi").write_bytes(b"y" * 20)
    (data / "exp2" / "day2" / "same.tif").write_bytes(b"z" * 5)
    (data / "exp1" / "same.tif").write_bytes(b"z" * 5)
    (data / "exp2" / "other.tif").write_bytes(b"q" * 7)
    hints = [str(data / "exp1" / "a.czi")]  # the experiment has an image of exp1: exp1 and data are looked in
    r = finder.find([{"name": "b.czi", "size": 20}, {"name": "other.tif", "size": 99}, {"name": "same.tif", "size": 5},
                     {"name": "gone.tif", "size": 1}, {"name": "day2", "dir": True}], hints, tmp_path / "home")
    assert sorted(r["found"]) == sorted([str(data / "exp2" / "day2" / "b.czi"), str(data / "exp2" / "day2")])
    assert sorted(r["missing"]) == ["gone.tif", "other.tif"]  # other.tif: the size does not match
    assert set(r["ambiguous"]) == {"same.tif"}


def test_recent_folders_are_searched(tmp_path, monkeypatch):
    monkeypatch.setattr(Path, "home", lambda: tmp_path / "nobody")
    far = tmp_path / "far" / "away"
    far.mkdir(parents=True)
    (far / "c.lif").write_bytes(b"c" * 3)
    home = tmp_path / "home"
    assert finder.find([{"name": "c.lif", "size": 3}], [], home)["missing"] == ["c.lif"]
    finder.remember(home, [str(far / "c.lif")])  # chosen once in the dialog
    assert finder.find([{"name": "c.lif", "size": 3}], [], home)["found"] == [str(far / "c.lif")]


def test_pasted_paths(tmp_path):
    (tmp_path / "x.tif").write_bytes(b"")
    r = finder.existing([f'"{tmp_path / "x.tif"}"', str(tmp_path / "nope.tif"), ""])
    assert r == {"found": [str(tmp_path / "x.tif")], "missing": [str(tmp_path / "nope.tif")]}


def test_dropped_files_found_in_the_open_file_windows(tmp_path, monkeypatch):
    """What is selected in an Explorer / Finder window, or in the folder it shows, wins: also far from the
    experiment, and also when a file of the same name is near it."""
    monkeypatch.setattr(Path, "home", lambda: tmp_path / "nobody")
    share = tmp_path / "share" / "lab" / "2026"
    (share / "plate1").mkdir(parents=True)
    (share / "plate1" / "a.czi").write_bytes(b"a" * 4)
    (share / "b.czi").write_bytes(b"b" * 6)
    near = tmp_path / "near"
    near.mkdir()
    (near / "b.czi").write_bytes(b"b" * 6)  # the same name and size near the experiment
    files = [{"name": "a.czi", "size": 4}, {"name": "b.czi", "size": 6}, {"name": "plate1", "dir": True}]
    before = finder.find(files, [str(near / "x.tif")], tmp_path / "home")  # without the windows
    assert "a.czi" in before["missing"] and set(before["ambiguous"]) == {"b.czi"}
    shown = {"folders": [str(share)], "selected": [str(share / "plate1" / "a.czi"), str(share / "plate1") + os.sep]}
    r = finder.find(files, [str(near / "x.tif")], tmp_path / "home", shown)
    assert sorted(r["found"]) == sorted([str(share / "plate1" / "a.czi"), str(share / "b.czi"), str(share / "plate1")])
    assert r["missing"] == [] and r["ambiguous"] == {}


def test_file_windows_never_fail(monkeypatch):
    def broken(*a, **k):
        raise OSError("no shell")
    monkeypatch.setattr(finder.subprocess, "run", broken)
    assert finder.file_windows() == {"folders": [], "selected": []}
