"""A results folder in surfdrive or OneDrive: the sync program holds a file for a moment after every change."""

import os

import pandas as pd
import pytest

from foci_analyzer import curation, files


def test_removed_cells_wait_for_the_sync_program(tmp_path, monkeypatch):
    one = pd.DataFrame([["a.tif", 1, 5.0, 6.0, -1]], columns=curation.COLUMNS)
    monkeypatch.setattr(files, "WAIT", (0, 0, 0))
    real, left = os.replace, [2]

    def held(*a):
        if left[0]:
            left[0] -= 1
            raise PermissionError(5, "Access is denied")
        return real(*a)
    monkeypatch.setattr(os, "replace", held)
    curation.save(tmp_path, one)
    assert left == [0] and len(curation.load(tmp_path)) == 1

    def locked(*a, **k):
        raise PermissionError(13, "Permission denied")
    monkeypatch.setattr(pd, "read_csv", locked)
    with pytest.raises(PermissionError):  # not "no removed cells": the next removal would overwrite the list
        curation.load(tmp_path)
