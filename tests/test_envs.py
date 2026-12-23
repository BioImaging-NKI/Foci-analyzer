"""Sharing the networks of another environment (envs.py)."""

import sys
from pathlib import Path

from foci_analyzer import envs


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
    py = _env(tmp_path / "networks-env", {"cellpose": "3.1.1.3", "instanseg-torch": "0.1.2", "spotiflow": "0.6.5"}, conda=False)
    assert envs.networks_of(py) == {"cellpose": "3.1.1.3", "instanseg": "0.1.2", "spotiflow": "0.6.5"}
    py4 = _env(tmp_path / "cellpose4-env", {"cellpose": "4.0.6"}, conda=False)
    assert envs.networks_of(py4) == {"cellpose4": "4.0.6"}


def test_search_in_a_folder_of_environments(tmp_path):
    """A Foci Analyzer folder (or any folder of environments): its environments with networks."""
    app = tmp_path / "FociAnalyzer"
    _env(app / "networks-env", {"cellpose": "3.1.1", "trackastra": "0.5.6"}, conda=False)
    _env(app / "stardist-env", {"stardist": "0.9.2"}, conda=False)
    _env(app / "empty-env", {}, conda=False)
    found = envs.search(str(app))
    assert {Path(f["folder"]).name: f["networks"] for f in found} == {
        "networks-env": {"cellpose": "3.1.1", "trackastra": "0.5.6"}, "stardist-env": {"stardist": "0.9.2"}}
    assert all(f["where"] == "your folder" for f in found)


def test_settings_take_a_folder(tmp_path, monkeypatch):
    from foci_analyzer import server
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path / "home"))
    py = _env(tmp_path / "cp", {"cellpose": "3.1.1"})
    app = server.App.__new__(server.App)
    app.program = {"pythons": {}, "gpu": True, "workers": 0}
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
