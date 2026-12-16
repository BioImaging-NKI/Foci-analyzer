"""Deconvolve before segmenting (Nuclei / cells): the nuclei channel deconvolved before segmenting, and the extended depth of
focus without a halo or a dark ring around the nuclei."""
from dataclasses import replace

import numpy as np
from scipy import ndimage as ndi

from foci_analyzer import analysis as an
from foci_analyzer import batch, config, pipeline
from foci_analyzer.stages import StageCache
from test_analysis import settings, synthetic


def _widefield():
    s = settings()
    s.foci_general.microscope = "widefield"  # a TIFF does not say which microscope
    s.segmentation.deconvolve = True
    return s


def test_nuclei_deconvolved_before_segmenting(monkeypatch):
    from foci_analyzer import deconvolution as dv
    data, info, _ = synthetic()
    s = _widefield()
    seen = []
    real = dv.deconvolve
    monkeypatch.setattr(dv, "deconvolve", lambda img, k, its, **kw: (seen.append(its), real(img, k, its, engine="numpy"))[1])
    cache = StageCache()
    r = pipeline.analyze_frame(cache, "k", data, info, s, segment_only=True)
    assert seen == [pipeline.CELL_ITERATIONS["widefield"]]
    assert cache.computed.index("deconvolve") < cache.computed.index("segment")
    assert len(r.cells) == 2
    assert any("deconvolved before segmenting" in x for x in r.remarks)
    # the foci settings do not segment again; the microscope (the optics of the deconvolution) does
    n = len(cache.computed)
    s.foci[0].size = 0.6
    pipeline.analyze_frame(cache, "k", data, info, s, segment_only=True)
    assert "segment" not in cache.computed[n:]
    s.foci_general.microscope = "confocal"
    pipeline.analyze_frame(cache, "k", data, info, s, segment_only=True)
    assert cache.computed[n:].count("segment") == 1 and seen[-1] == pipeline.CELL_ITERATIONS["confocal"]


def test_switch_and_optics_are_part_of_the_segmentation():
    s = settings()
    plain = pipeline.segmentation_key(s)
    s.segmentation.deconvolve = True
    on = pipeline.segmentation_key(s)
    assert on != plain and "optics" in on
    s.foci_general.numerical_aperture = 1.3
    assert pipeline.segmentation_key(s) != on
    s.segmentation.deconvolve = False
    assert pipeline.segmentation_key(s) == plain  # the optics count only when the nuclei are deconvolved


def test_without_optics_the_nuclei_stay_raw():
    data, info, _ = synthetic()
    s = settings()
    s.segmentation.deconvolve = True  # no microscope in a TIFF: not deconvolved, and said why
    r = pipeline.analyze_frame(StageCache(), "k", data, info, s, segment_only=True)
    assert len(r.cells) == 2
    assert any("not deconvolved before segmenting" in x for x in r.remarks)


def test_segmentation_kept_per_switch(tmp_path):
    from foci_analyzer.experiment import ImageEntry
    s = settings()
    entry = ImageEntry(str(tmp_path / "x.tif"), "x", "A", str(tmp_path))
    (tmp_path / "x.tif").write_bytes(b"")
    a = batch.segmentation_fingerprint(entry, s)
    s.segmentation.deconvolve = True
    assert batch.segmentation_fingerprint(entry, s) != a


def test_edf_has_no_halo_and_no_dark_ring():
    """A nucleus sharp in slice 4, blurred above and below (a widefield stack): around it the EDF shows the
    background of the sharp slice, not the haze of a slice out of focus (a halo), and not darker at the edge."""
    rng = np.random.default_rng(1)
    y, x = np.mgrid[:200, :200]
    disk = 1000.0 * (((y - 100) / 30) ** 2 + ((x - 100) / 30) ** 2 < 1)
    disk += 200 * rng.random(disk.shape) * (disk > 0)  # texture inside the nucleus: something to be sharp
    stack = np.stack([ndi.gaussian_filter(disk, 1 + 4 * abs(z - 4)) for z in range(9)]) + 100
    stack = rng.poisson(stack).astype(np.float32)
    e = an.edf(stack)[0]
    d = np.hypot(y - 100, x - 100)
    edge, halo, far = (d > 33) & (d < 38), (d > 40) & (d < 60), d > 90
    inside = d < 25
    assert abs(e[inside].mean() - stack[4][inside].mean()) < 0.05 * stack[4][inside].mean()  # the sharp slice
    assert e[halo].mean() < e[far].mean() + 30  # no bright halo
    assert e[edge].mean() > e[far].mean() - 30  # no dark ring


def test_not_for_the_extended_depth_of_focus():
    s = config.Settings()
    s.segmentation.projection = "extended depth of focus"
    off = pipeline.segmentation_key(s)
    s.segmentation.deconvolve = True
    assert not pipeline.deconvolves_cells(s) and pipeline.segmentation_key(s) == off  # nothing is segmented again
    s.segmentation.dimension = "3D"  # no projection: used
    assert pipeline.deconvolves_cells(s)
    s.segmentation.dimension, s.segmentation.projection = "2D", "max projection"
    assert pipeline.deconvolves_cells(s)


def test_automatic_projection():
    """The EDF projection for a widefield stack that was not deconvolved, else the max projection."""
    data, info, _ = synthetic()
    edf, top = "extended depth of focus", "max projection"
    s = config.Settings()
    assert s.segmentation.projection == "automatic" and not s.segmentation.deconvolve

    def chosen(s=s, **of):
        return pipeline.for_image(s, replace(info, **of)).segmentation.projection
    wide, confocal = {"modality": "widefield"}, {"modality": "confocal"}
    assert chosen(optics=wide) == edf and chosen(optics=confocal) == chosen(optics=None) == top
    assert chosen(optics=wide, slices=1) == top
    for name in ("x_decon.tif", "Deconvolved 3.tif", "a_cmle.ics", "cell_R3D_D3D.dv", "Series 3_Lng", "Huygens-1.h5"):
        assert chosen(optics=wide, name=name) == top, name
    for name in ("second.tif", "along.czi", "lngs.tif", "cell_R3D.dv"):
        assert chosen(optics=wide, name=name) == edf, name
    assert chosen(optics=wide, path="C:/decon/raw.czi", name="raw") == edf  # the folder says nothing
    on = config.from_dict({"segmentation": {"method": "stardist", "projection": "automatic", "deconvolve": True}})
    assert chosen(on, optics=wide) == top and pipeline.deconvolves_cells(pipeline.for_image(on, replace(info, optics=wide)))
    here = config.from_dict({"foci_general": {"microscope": "widefield"}})
    assert chosen(here, optics=None) == edf  # chosen in the settings
    assert config.from_dict({"segmentation": {"method": "stardist"}}).segmentation.projection == top  # an older file

    s = settings()
    s.segmentation.projection = "automatic"
    r = pipeline.analyze_frame(StageCache(), "k", data, replace(info, optics=wide), s, segment_only=True)
    assert r.segmented_on == "nuclei segmented on the EDF projection (automatic: a widefield stack)"
    s.segmentation.projection = edf
    same = pipeline.analyze_frame(StageCache(), "k", data, info, s, segment_only=True)
    assert np.array_equal(r.labels, same.labels) and same.segmented_on == "nuclei segmented on the EDF projection"
