"""The readers of Imaris (.ims), Nikon (.nd2) and DeltaVision (.dv) files."""

from pathlib import Path

import h5py
import numpy as np
import pytest

from foci_analyzer.io import EXTENSIONS, list_series, read_image


def _chars(s: str) -> np.ndarray:  # Imaris stores every attribute as an array of single characters
    return np.array(list(s), dtype="S1")


def _write_ims(path: Path, data: np.ndarray, px: float, dz: float, pad: int = 7) -> None:
    t, c, nz, h, w = data.shape
    with h5py.File(path, "w") as f:
        f.attrs["ImarisVersion"] = _chars("5.5.0")
        for ti in range(t):
            for ci in range(c):
                g = f.create_group(f"DataSet/ResolutionLevel 0/TimePoint {ti}/Channel {ci}")
                block = np.zeros((nz + 1, h + pad, w + pad), data.dtype)  # padded to whole blocks
                block[:nz, :h, :w] = data[ti, ci]
                block[:, h:, :] = 9999
                block[:, :, w:] = 9999
                g.create_dataset("Data", data=block, chunks=True, compression="gzip")
                for k, n in (("ImageSizeX", w), ("ImageSizeY", h), ("ImageSizeZ", nz)):
                    g.attrs[k] = _chars(str(n))
        info = f.create_group("DataSetInfo")
        img = info.create_group("Image")
        for k, v in {"X": w, "Y": h, "Z": nz, "Unit": "um", "ExtMin0": -0.05, "ExtMax0": -0.05 + w * px,
                     "ExtMin1": 0, "ExtMax1": h * px, "ExtMin2": 0, "ExtMax2": nz * dz, "NumericalAperture": 1.3}.items():
            img.attrs[k] = _chars(str(v))
        for ci, (color, em) in enumerate([("0 1 0", 520), ("1 0 0", 610)][:c]):
            ch = info.create_group(f"Channel {ci}")
            ch.attrs["Color"] = _chars(color)
            ch.attrs["LSMEmissionWavelength"] = _chars(str(em))
            ch.attrs["SensorType"] = _chars("IncohWFMicr")
        ti_ = info.create_group("TimeInfo")
        for ti in range(t):
            ti_.attrs[f"TimePoint{ti + 1}"] = _chars(f"2026-12-03 10:00:{10 * ti:02d}.000")


def test_ims(tmp_path):
    rng = np.random.default_rng(1)
    data = rng.integers(0, 4000, (2, 2, 5, 40, 30)).astype(np.uint16)
    p = tmp_path / "a.ims"
    _write_ims(p, data, 0.2, 0.5)
    assert ".ims" in EXTENSIONS and list_series(p) == [""]
    arr, info = read_image(p)
    np.testing.assert_array_equal(arr, data)  # the padding is gone
    assert info.pixel_size == pytest.approx(0.2) and info.z_spacing == pytest.approx(0.5)
    assert info.frame_interval == pytest.approx(10)
    assert info.colors == ["#00ff00", "#ff0000"]
    assert info.optics["modality"] == "widefield" and info.optics["NA"] == pytest.approx(1.3)
    assert info.optics["emission"] == [520, 610]


def test_not_ims(tmp_path):
    p = tmp_path / "b.ims"
    p.write_bytes(b"not a file")
    with pytest.raises(ValueError):
        list_series(p)


_DATA = Path("D:/Surfdrive/DATA/foci_test")


@pytest.mark.skipif(not (_DATA / "For_deconvolution").exists(), reason="the test images are not on this computer")
def test_dv_file():
    p = next((_DATA / "For_deconvolution").glob("*.dv"))
    arr, info = read_image(p)
    assert arr.shape == (1, 4, 8, 1024, 1024)
    assert info.pixel_size == pytest.approx(0.1075, abs=1e-3) and info.z_spacing == pytest.approx(0.5)
    assert info.optics["modality"] == "widefield" and info.optics["NA"] == pytest.approx(1.42)
    assert info.optics["emission"][1] == pytest.approx(523)


# ---- Bio-Formats
_OME = """<OME xmlns="http://www.openmicroscopy.org/Schemas/OME/2016-06">
<Instrument ID="Instrument:0"><Objective ID="Objective:0" LensNA="1.4" Immersion="Oil" NominalMagnification="63"/></Instrument>
<Image ID="Image:0" Name="first"><Pixels ID="Pixels:0" PhysicalSizeX="0.5" SizeC="1" SizeT="1" SizeX="4" SizeY="4" SizeZ="1"
 DimensionOrder="XYCZT" Type="uint8"><Channel ID="Channel:0:0" Color="-16776961"/></Pixels></Image>
<Image ID="Image:1" Name="second"><ObjectiveSettings ID="Objective:0"/><Pixels ID="Pixels:1" PhysicalSizeX="100"
 PhysicalSizeXUnit="nm" PhysicalSizeZ="0.3" TimeIncrement="2" TimeIncrementUnit="min" SizeC="2" SizeT="1" SizeX="4"
 SizeY="4" SizeZ="3" DimensionOrder="XYCZT" Type="uint16">
 <Channel ID="Channel:1:0" Color="16711935" EmissionWavelength="520" AcquisitionMode="WideField"/>
 <Channel ID="Channel:1:1" Color="-16776961" EmissionWavelength="610" AcquisitionMode="WideField"/></Pixels></Image>
</OME>"""


def test_ome_image():
    from foci_analyzer.io import ome_image
    px, z, interval, colors, optics = ome_image(_OME, 1, 2)
    assert px == pytest.approx(0.1) and z == pytest.approx(0.3) and interval == pytest.approx(120)
    assert colors == ["#00ff00", "#ff0000"]
    assert optics["modality"] == "widefield" and optics["NA"] == pytest.approx(1.4)
    assert optics["immersion_index"] == pytest.approx(1.518) and optics["emission"] == [520, 610]
    assert ome_image(_OME, 0, 1)[0] == pytest.approx(0.5)
    assert ome_image(_OME, 5, 1) == (None, None, None, None, None)


def test_bioformats_not_installed(tmp_path, monkeypatch):
    from foci_analyzer import bioformats, experiment
    monkeypatch.setattr(bioformats, "installed", lambda: False)
    p = tmp_path / "a.oib"
    p.write_bytes(b"x")
    assert ".oib" in EXTENSIONS
    with pytest.raises(bioformats.NotInstalled, match="Preferences page"):
        read_image(p)
    images, remarks = experiment.scan([experiment.Condition("c", [str(tmp_path)], "*", False)])
    assert not images and any("Bio-Formats, which is not installed" in r for r in remarks)


@pytest.mark.skipif(not (_DATA / "hires_decon.ics").exists(), reason="the test images are not on this computer")
def test_bioformats_ics():
    from foci_analyzer import bioformats
    if not bioformats.installed():
        pytest.skip("Bio-Formats is not installed")
    try:
        arr, info = read_image(_DATA / "hires_decon.ics")
    finally:
        bioformats.stop()
    assert arr.shape == (1, 2, 67, 1200, 1200)
    assert info.pixel_size == pytest.approx(0.0684, abs=1e-4) and info.z_spacing == pytest.approx(0.1259, abs=1e-4)
    assert info.optics["emission"] == [525, 712]


# ---- the window (cli.open_window)
def test_open_window(tmp_path, monkeypatch):
    import json
    import subprocess
    import webbrowser

    from foci_analyzer import cli
    calls = []
    monkeypatch.setenv("FOCI_ANALYZER_HOME", str(tmp_path))
    monkeypatch.setattr(cli, "_app_browser", lambda: "C:/edge/msedge.exe")
    monkeypatch.setattr(subprocess, "Popen", lambda cmd, **k: calls.append(("app", cmd)))
    monkeypatch.setattr(webbrowser, "open", lambda url: calls.append(("tab", url)))
    cli.open_window("http://127.0.0.1:8770/")  # default: a window of its own
    assert calls[-1] == ("app", ["C:/edge/msedge.exe", "--app=http://127.0.0.1:8770/?window", "--window-size=760,500"])
    (tmp_path / "program.json").write_text(json.dumps({"window": False}))
    cli.open_window("http://127.0.0.1:8770/")
    assert calls[-1] == ("tab", "http://127.0.0.1:8770/")
    (tmp_path / "program.json").write_text(json.dumps({"window": True}))
    monkeypatch.setattr(cli, "_app_browser", lambda: None)  # no Edge or Chrome: a tab
    cli.open_window("http://127.0.0.1:8770/")
    assert calls[-1] == ("tab", "http://127.0.0.1:8770/")
