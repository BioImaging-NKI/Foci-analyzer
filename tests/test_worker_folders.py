"""The folders of the model processes do not pile up in the temporary folder (each held the last image it got)."""
import os
import sys
import tempfile
import time
from pathlib import Path

from foci_analyzer import models


def test_stop_removes_the_folder_and_old_folders_are_cleaned(tmp_path, monkeypatch):
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    old, new = tmp_path / (models.PREFIX + "old"), tmp_path / (models.PREFIX + "new")
    for d in (old, new):
        d.mkdir()
        (d / "in.npz").write_bytes(b"x" * 100)
    week = time.time() - 7 * 86400
    os.utime(old, (week, week))
    monkeypatch.setattr(models, "_cleaned", False)
    w = models.Worker(sys.executable)
    assert not old.exists() and new.exists()  # another session's folder of today stays
    assert Path(w.dir).is_dir()
    w.stop()
    assert not Path(w.dir).exists()


def test_the_image_sent_is_not_kept(tmp_path, monkeypatch):
    import numpy as np
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    w = models.Worker(sys.executable)

    class Proc:  # a process that answers at once
        stdin = type("I", (), {"write": lambda self, x: None, "flush": lambda self: None})()
        stdout = type("O", (), {"readline": lambda self: '{"ok": true}\n'})()
        def poll(self):
            return None
        def kill(self):
            pass
        def wait(self, t):
            pass
    w.proc = Proc()
    w.call("warm", {"img": np.zeros((4, 4))})
    assert not (Path(w.dir) / "in.npz").exists()
    w.stop()
