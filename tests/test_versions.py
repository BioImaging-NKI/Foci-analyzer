"""The choice of PyTorch build for the graphics card (installer/versions.py), without the internet."""
import importlib.util
import sys
from pathlib import Path

import pytest

spec = importlib.util.spec_from_file_location("versions", Path(__file__).parents[1] / "installer" / "versions.py")
versions = importlib.util.module_from_spec(spec)
spec.loader.exec_module(versions)

PLAT = "win_amd64" if sys.platform == "win32" else "manylinux_2_28_x86_64"
TORCH = "\n".join(f'<a href="x">torch-{v}+{t}-cp312-cp312-{PLAT}.whl</a>' for v, t in [
    ("2.5.1", "cu124"), ("2.6.0", "cu124"), ("2.6.0", "cu118"), ("2.6.0", "cpu"), ("2.9.1", "cu126"), ("2.9.1", "cu128"),
    ("2.9.1", "cu130"), ("2.15.0", "cu132"), ("2.15.0", "cpu"), ("2.16.0", "cu132"), ("2.16.0", "cpu")])
VISION = "\n".join(f'<a href="x">torchvision-{v}+{t}-cp312-cp312-{PLAT}.whl</a>' for v, t in [
    ("0.21.0", "cu124"), ("0.24.0", "cu128"), ("0.24.1", "cu128"), ("0.24.1", "cu126")])


def card(driver, cc):
    return {"driver": driver, "cc": cc, "name": "test card"}


@pytest.mark.skipif(sys.platform == "darwin", reason="no CUDA builds on a Mac")
@pytest.mark.parametrize(("gpu", "best"), [
    (card((551, 78), (8, 6)), ("2.9.1", "cu128")),   # an RTX 3060 with a driver of early 2024: CUDA 12, not 13
    (card((590, 0), (8, 6)), ("2.15.0", "cu132")),   # the same card with a new driver
    (card((590, 0), (6, 1)), ("2.9.1", "cu126")),    # Pascal: not CUDA 13, not PyTorch's CUDA 12.8 builds
    (card((575, 0), (12, 0)), ("2.9.1", "cu128")),   # an RTX 50: from CUDA 12.8 on
    (card((520, 0), (7, 5)), ("2.6.0", "cu118")),    # a driver too old for CUDA 12; never older than 2.6
    (card((551, 0), None), ("2.9.1", "cu128")),      # an old nvidia-smi without compute_cap: not CUDA 13
    (None, ("2.15.0", "cpu")),                       # no NVIDIA card
])
def test_the_newest_build_that_fits(gpu, best):
    found = versions.torch_candidates("3.12", gpu, listing=TORCH)
    assert found[0] == best
    assert all((2, 6) <= versions._version(v)[:2] < (2, 16) for v, _ in found)  # 2.16: no torch.jit.load (InstanSeg)


@pytest.mark.skipif(sys.platform == "darwin", reason="no CUDA builds on a Mac")
def test_torchvision_belongs_to_torch():
    assert versions.torchvision_for("2.9.1", "cu128", "3.12", VISION) == "0.24.1"
    assert versions.torchvision_for("2.6.0", "cu124", "3.12", VISION) == "0.21.0"
    assert versions.torchvision_for("2.15.0", "cu132", "3.12", VISION) is None


@pytest.mark.skipif(sys.platform == "darwin", reason="no CUDA builds on a Mac")
def test_the_pytorch_of_the_other_environment(tmp_path, monkeypatch):
    """A second PyTorch environment takes the PyTorch of the first (one copy on disk), only of the same kind and
    only when it goes with its networks."""
    other = tmp_path / "networks-env"
    versions.python_of(other).parent.mkdir(parents=True)
    versions.python_of(other).write_text("")
    there = {"torch": "2.9.1+cu128", "torchvision": "0.24.1+cu128"}
    monkeypatch.setattr(versions, "installed", lambda py, names: there)
    fits = {"ok": True}
    monkeypatch.setattr(versions, "dry_run", lambda *a, **k: {"torch": "2.9.1+cu128"} if fits["ok"] else None)
    reqs, index, _ = versions.shared_torch("uv", "py", ["cellpose==4.2.1.1"], {}, [other], cpu=False)
    assert reqs == ["torch==2.9.1+cu128", "torchvision==0.24.1+cu128", "cellpose==4.2.1.1"]
    assert index == versions.index_args("cu128")
    assert versions.shared_torch("uv", "py", [], {}, [other], cpu=True) is None        # a CUDA build for the CPU
    assert versions.shared_torch("uv", "py", [], {}, [tmp_path / "none"], cpu=False) is None  # not installed
    fits["ok"] = False
    assert versions.shared_torch("uv", "py", [], {}, [other], cpu=False) is None       # does not go with Cellpose 4


def test_build_of_an_installed_torch():
    if sys.platform == "darwin":
        assert versions.tag_of("2.6.0") is None
    else:
        assert versions.tag_of("2.6.0+cu124") == "cu124" and versions.tag_of("2.6.0") == "cpu"
    assert versions.cuda_of("cu128") == (12, 8) and versions.cuda_of("cu130") == (13, 0) and versions.cuda_of("cpu") is None
    assert versions.frozen("torch==2.6.0+cu124\ncellpose==4.2.1.1\n") == {"torch": "2.6.0+cu124", "cellpose": "4.2.1.1"}


def test_the_networks_environment_gets_its_new_name(tmp_path, monkeypatch):
    """models-env (up to 2.0.0b28) becomes networks-env; where that fails, the old name stays in use, and paths in
    the settings to the old name are followed to the new one."""
    old = tmp_path / "models-env"
    versions.python_of(old).parent.mkdir(parents=True)
    versions.python_of(old).write_text("")
    assert versions.env_dir(tmp_path, "networks-env") == old  # not renamed (yet): the old name
    assert versions.env_dir(tmp_path, "models-env") == old
    assert versions.ENVS[versions.env_name(old.name)]["torch"]
    py_old = str(versions.python_of(old))
    assert versions.moved(py_old) == py_old
    assert "now called networks-env" in versions.migrate(tmp_path)
    new = tmp_path / "networks-env"
    assert not old.exists() and versions.python_of(new).is_file()
    assert versions.env_dir(tmp_path, "networks-env") == versions.env_dir(tmp_path, "models-env") == new
    assert versions.moved(py_old) == str(versions.python_of(new))
    assert versions.migrate(tmp_path) == ""  # once
    old.mkdir()  # both there (should not happen): nothing is moved, the new one is used
    assert versions.migrate(tmp_path) == "" and versions.env_dir(tmp_path, "networks-env") == new

    def fail(self, target):
        raise OSError("in use")
    other = tmp_path / "other"
    (other / "models-env").mkdir(parents=True)
    monkeypatch.setattr(Path, "rename", fail)
    assert "stays under its old name" in versions.migrate(other)
    assert versions.env_dir(other, "networks-env") == other / "models-env"


def test_the_program_renames_the_networks_environment(tmp_path, monkeypatch):
    from foci_analyzer import models
    prefix = tmp_path / ".venv"
    prefix.mkdir()
    old = tmp_path / "models-env" / ("Scripts/python.exe" if sys.platform == "win32" else "bin/python")
    old.parent.mkdir(parents=True)
    old.write_text("")
    monkeypatch.setattr(sys, "prefix", str(prefix))
    monkeypatch.delenv("FOCI_ANALYZER_MODELS_PYTHON", raising=False)
    assert models.default_python() == str(old)  # not renamed (yet): still found
    assert "now called networks-env" in models.migrate_env()
    new = tmp_path / "networks-env" / old.relative_to(tmp_path / "models-env")
    assert models.default_python() == str(new) and models.migrate_env() == ""
    models.set_pythons("", {"cellpose": str(old)})  # a setting made before the rename
    try:
        assert models._pythons["cellpose"] == str(new)
    finally:
        models.set_pythons()


def test_the_cache_keeps_only_what_an_environment_uses(tmp_path):
    """After an upgrade the older PyTorch stays in uv's cache; a package of which no file is linked into an
    environment is removed. Nothing goes when nothing is linked (the cache on another disk) or it is new."""
    import os
    import time
    archive = tmp_path / "cache" / "archive-v0"
    env = tmp_path / "env"
    env.mkdir()
    for name in ("used", "old", "new"):
        (archive / name / "pkg").mkdir(parents=True)
        (archive / name / "pkg" / "a.py").write_text("x" * 1000)
    os.link(archive / "used" / "pkg" / "a.py", env / "a.py")
    long_ago = time.time() - 3600
    for name in ("used", "old"):
        os.utime(archive / name, (long_ago, long_ago))
    assert versions.prune_cache(tmp_path / "cache") == (1000, 1)
    assert sorted(p.name for p in archive.iterdir()) == ["new", "used"]
    (env / "a.py").unlink()  # nothing linked at all: nothing is removed
    assert versions.prune_cache(tmp_path / "cache", min_age=0) == (0, 0)
    assert versions.prune_cache(tmp_path / "nothing") == (0, 0)
