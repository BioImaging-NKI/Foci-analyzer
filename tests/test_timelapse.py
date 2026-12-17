"""The time-lapse results per track (timelapse.py) and the per-image table and SEM of the statistics."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from foci_analyzer import stats, timelapse


def cells_table():
    """One image, 6 frames. Track 1: in all frames, foci 1 2 6 4 3 2 (peak 6 at frame 3, half (≤ 3) at frame 5),
    divides at frame 4 into track 3 (Trackastra style: track 1 goes on as in overlap tracking, track 3 has
    parent 1). Track 2: frames 1-2 only (disappears). Track 4: appears at frame 5 without parent."""
    rows = []
    for f, n in zip(range(1, 7), [1, 2, 6, 4, 3, 2], strict=True):
        rows.append((f, 1, 1, 0, n, 0))
    for f in (1, 2):
        rows.append((f, 2, 2, 0, 0, 1))
    for f in (4, 5, 6):
        rows.append((f, 3, 3, 1, 3, 1))
    for f in (5, 6):
        rows.append((f, 4, 4, 0, 1, 1))
    rows.append((3, 9, 0, 0, 7, 0))  # not tracked
    df = pd.DataFrame(rows, columns=["frame", "cell", "track", "parent", "foci_ch2", "foci_ch3"])
    df["condition"], df["folder"], df["image"], df["path"], df["area"] = "c", "f", "im", "f/im.tif", 10.0
    return df


def test_track_table_rows_and_kinetics():
    t = timelapse.track_table(cells_table()).set_index("track")
    assert list(t.index) == [1, 2, 3, 4]
    one = t.loc[1]
    assert (one.first_frame, one.last_frame, one.frames) == (1, 6, 6)
    assert one.whole and not one.appears and not one.disappears
    assert one.divides and one.daughters == 1 and one.division_frame == 4
    assert one.foci_ch2_first == 1 and one.foci_ch2_last == 2 and one.foci_ch2_peak == 6
    assert one.foci_ch2_peak_frame == 3 and one.foci_ch2_frames_to_peak == 2
    assert one.foci_ch2_frames_to_half == 2  # 6 at frame 3, 3 at frame 5
    assert one.foci_ch2_before_division == 6  # frame 3, just before the daughter appears at frame 4
    assert one.foci_ch2_mean == pytest.approx(3.0)
    assert np.isnan(one.foci_ch3_frames_to_peak)  # never any foci: no peak
    assert t.loc[2].disappears and not t.loc[2].whole
    assert t.loc[3].parent == 1 and not t.loc[3].appears  # a daughter does not 'appear'
    assert np.isnan(t.loc[3].foci_ch2_frames_to_half)  # stays at its peak
    assert t.loc[4].appears and not t.loc[4].disappears
    assert "minutes" not in t.columns


def test_track_table_minutes_and_summary():
    t = timelapse.track_table(cells_table(), {"f/im.tif": 600}).set_index("track")
    assert t.loc[1].minutes == 50 and t.loc[1].foci_ch2_minutes_to_peak == 20 and t.loc[1].foci_ch2_minutes_to_half == 20
    s = timelapse.track_summary(t.reset_index()).iloc[0]
    assert (s.tracks, s.whole, s.divisions, s.appear, s.disappear, s.images) == (4, 1, 1, 1, 1, 1)
    # an interval for all images at once, in seconds
    assert timelapse.track_table(cells_table(), 60).set_index("track").loc[1].minutes == 5


def test_track_table_keeps_compared_conditions_apart():
    a = cells_table()
    b = a.assign(condition="c · earlier")
    t = timelapse.track_table(pd.concat([a, b], ignore_index=True))
    assert len(t) == 8 and t.groupby("condition").size().tolist() == [4, 4]


def test_track_table_without_tracks():
    t = timelapse.track_table(pd.DataFrame({"frame": [1], "cell": [1], "foci_ch2": [3], "condition": ["c"]}))
    assert not len(t) and "foci_ch2_peak" in t.columns
    assert not len(timelapse.track_summary(t))


def test_tracks_can_be_tested():
    a = cells_table()
    b = a.assign(condition="d", foci_ch2=a["foci_ch2"] * 3)
    t = timelapse.track_table(pd.concat([a, b], ignore_index=True))
    out = stats.compare(t, "foci_ch2_peak", "cell")
    assert [r["n"] for r in out["summary"]] == [4, 4] and out["test"] == "Mann-Whitney"


def test_per_image_and_sem():
    df = cells_table()
    img = stats.per_image(df)
    assert len(img) == 1 and img["cells"].iloc[0] == pytest.approx(len(df) / 6)
    two = pd.concat([df, df.assign(image="im2", path="f/im2.tif").iloc[:4]], ignore_index=True)
    assert sorted(stats.per_image(two)["cells"]) == pytest.approx([4 / 4, len(df) / 6])
    s = stats.compare(pd.DataFrame({"condition": ["a"] * 4, "image": ["i"] * 4, "folder": ["f"] * 4, "v": [1.0, 2, 3, 4]}), "v")
    assert s["summary"][0]["sem"] == pytest.approx(np.std([1, 2, 3, 4], ddof=1) / 2)


def test_results_page_serves_tracks(tmp_path, monkeypatch):
    """The Results page gets the tracks with the tables, can test them, and saves graphs and the track table."""
    import json

    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path / "home"))
    from foci_analyzer.server import ApiError, App
    folder = tmp_path / "results"
    folder.mkdir()
    cells_table().assign(check="").to_csv(folder / "cells.tsv", sep="\t", index=False)
    (folder / "foci.tsv").write_text("", encoding="utf-8")
    meta = {"when": "2026-12-10 12:00", "folder": str(folder), "images": {"f/im.tif": {"frames": 6, "frame_interval": 300}}}
    (folder / "run.json").write_text(json.dumps(meta), encoding="utf-8")
    app = App()
    assert app.results.load(folder)
    r = json.loads(app.results_json())
    assert len(r["tracks"]["data"]) == 4 and "foci_ch2_minutes_to_peak" in r["tracks"]["columns"]
    assert r["track_summary"]["data"][0][r["track_summary"]["columns"].index("divisions")] == 1
    st = app.compare({"table": "tracks", "measure": "foci_ch2_peak", "unit": "cell"})
    assert st["summary"][0]["n"] == 4
    assert app.compare({"table": "images", "measure": "cells", "unit": "image"})["summary"][0]["n"] == 1
    out = app.save_tracks({})
    assert out["tracks"] == 4 and (folder / "tracks.tsv").is_file()
    saved = app.save_graph_file({"kind": "csv", "name": "a graph", "data": "a,b\n1,2\n"})
    assert Path(saved["path"]).parent.name == "exported graphs and tables"
    assert Path(saved["path"]).read_text(encoding="utf-8") == "a,b\n1,2\n"
    svg = app.save_graph_file({"kind": "svg", "name": "a graph", "data": "data:image/svg+xml,%3Csvg%3E%3C%2Fsvg%3E"})
    assert Path(svg["path"]).read_text(encoding="utf-8") == "<svg></svg>"
    with pytest.raises(ApiError):
        app.save_graph_file({"kind": "exe", "data": ""})
