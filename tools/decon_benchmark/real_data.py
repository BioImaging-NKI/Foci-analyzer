"""Deconvolution on real images: raw against deconvolved, without ground truth.

Per foci channel, in 3D, in the maximum projection and in the sharpest single slice (deconvolved in 2D):
- the number of foci at the default threshold (8 × noise) and at other thresholds (is the count stable?)
- the agreement between the foci found raw and deconvolved
- panels (raw | deconvolved, foci marked) to look at

    uv run --with psfmodels --with mrc --with matplotlib python tools/decon_benchmark/real_data.py
"""

from __future__ import annotations

import argparse
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.optimize import linear_sum_assignment

sys.path.insert(0, str(Path(__file__).parent))
import decon  # noqa: E402

from foci_analyzer import config, pipeline  # noqa: E402
from foci_analyzer.io import ImageInfo, read_image  # noqa: E402
from foci_analyzer.stages import StageCache  # noqa: E402

DATA = Path("D:/Surfdrive/DATA/foci_test/For_deconvolution")
OUT = Path(__file__).parent / "real_results"
THRESHOLDS = [4, 5, 6, 7, 8, 10, 12, 16, 20]
ITERS = [20, 40, 80]

# what Foci Analyzer would read from the metadata (checked by hand for these files)
IMAGES = {
    "czi_widefield": dict(file="1.0 Rep 2 E2 10min-04.czi", modality="widefield", NA=1.0, ni=1.518, px=0.1625,
                          dz=0.3, dapi=1, foci={2: (493, 517), 3: (653, 668)}, crop=1024),
    "organoid_confocal": dict(file="Organoid-4Gy-01.czi", modality="confocal", NA=1.4, ni=1.518, px=0.08769,
                              dz=0.5, dapi=1, foci={2: (653, 668)}, crop=None, pinhole=1.54),
    "dv_widefield_1": dict(file="DV3_20201201_NCSvsIR_NCS_MeOH_5h_01_01_R3D.dv", modality="widefield", NA=1.42,
                           ni=1.518, px=0.10751, dz=0.5, dapi=1, foci={2: (475, 523), 3: (575, 632)}, crop=None),
    "dv_widefield_2": dict(file="DV3_20201201_NCSvsIR_NCS_MeOH_5h_01_02_R3D.dv", modality="widefield", NA=1.42,
                           ni=1.518, px=0.10751, dz=0.5, dapi=1, foci={2: (475, 523), 3: (575, 632)}, crop=None),
}


def load(meta) -> np.ndarray:
    p = DATA / meta["file"]
    if p.suffix == ".dv":
        import mrc
        a = np.asarray(mrc.DVFile(str(p)).asarray())  # C Z Y X
    else:
        a = read_image(p)[0][0]
    if meta["crop"]:
        c, h = meta["crop"], a.shape[-1]
        o = (h - c) // 2
        a = a[..., o:o + c, o:o + c]
    return a.astype(np.float32)


def settings(dimension: str, size: float = 0.5) -> config.Settings:
    s = config.Settings()
    s.image.nuclei_channel = 1
    s.segmentation.method, s.segmentation.exclude_on_edges = "threshold", False
    s.segmentation.min_diameter, s.segmentation.max_diameter = 4, 1000
    s.foci_general.dimension = dimension
    s.foci = [config.FociChannelSettings(channel=2, size=size)]
    return s


def info(a, meta):
    return ImageInfo("x", "x", 1, 2, a.shape[1], a.shape[2], a.shape[3], "float32", meta["px"],
                     meta["dz"] if a.shape[1] > 1 else None, "µm")


def segment(dapi: np.ndarray, meta) -> np.ndarray:
    a = np.stack([dapi, dapi])
    r = pipeline.analyze_frame(StageCache(), "seg", a, info(a, meta), settings("3D"), segment_only=True)
    return r.labels


def detect(img, dapi, labels, meta, dimension):
    a = np.stack([dapi if dapi.shape == img.shape else np.broadcast_to(dapi.max(0), img.shape), img])
    r = pipeline.analyze_frame(StageCache(), "d", a, info(a, meta), settings(dimension), only_candidates=True,
                               labels=labels)
    ch = r.channels[0]
    return ch.pos, ch.height


def agreement(pa, pb, meta, projected):
    """Fraction of the foci of a that have a partner in b (one to one)."""
    if not len(pa) or not len(pb):
        return 0.0
    lat = np.hypot(*(((pa[:, None, i] - pb[None, :, i]) * meta["px"]) for i in (1, 2)))
    ax = 0 if projected else np.abs(pa[:, None, 0] - pb[None, :, 0]) * meta["dz"]
    ok = (lat <= 0.3) & (np.asarray(ax) <= 0.75)
    ri, ci = linear_sum_assignment(np.where(ok, lat, 1e3))
    return float(ok[ri, ci].sum() / len(pa))


def sharpest(stack):
    return int(np.argmax([ndi.gaussian_laplace(p, 1.5).var() for p in stack]))


def job(name: str, ch: int, threads: int) -> list[dict]:
    decon.WORKERS = threads
    meta = IMAGES[name]
    a = load(meta)
    dapi, img = a[meta["dapi"] - 1], a[ch - 1]
    ex, em = meta["foci"][ch]
    labels = segment(dapi, meta)
    bg = float(np.percentile(img, 1))
    half = 2.5 if meta["modality"] == "widefield" else 1.2
    nz = img.shape[0]
    psf_kw = dict(NA=meta["NA"], em=em / 1000, ex=ex / 1000, ni=meta["ni"])
    psfs = {"ideal": decon.pixel_psf(meta["px"], meta["dz"], nz, half, meta["modality"], ns=meta["ni"], **psf_kw)}
    m = decon.pixel_psf(meta["px"], meta["dz"], nz, half, meta["modality"], ns=1.37, pz=3.0, **psf_kw)
    psfs["aqueous"] = np.roll(m, nz - 1 - int(np.argmax(m.max(axis=(1, 2)))), axis=0)
    z0 = sharpest(img)
    plane = img[z0:z0 + 1]
    psf2d = {k: decon.pixel_psf(meta["px"], meta["dz"], 1, half, meta["modality"],
                                ns=meta["ni"] if k == "ideal" else 1.37, pz=0.0 if k == "ideal" else 3.0, **psf_kw)
             for k in psfs}

    t0 = time.time()
    versions = {("3D", "raw", "-", 0): img, ("slice", "raw", "-", 0): plane}
    for k, p in psfs.items():
        for n, est in decon.RichardsonLucy(p, img.shape, bg).run(img, ITERS).items():
            versions[("3D", "decon", k, n)] = est
        for n, est in decon.RichardsonLucy(psf2d[k], plane.shape, bg).run(plane, ITERS).items():
            versions[("slice", "decon", k, n)] = est
    print(f"{name} ch{ch}: deconvolved in {time.time() - t0:.0f} s", flush=True)

    rows, found = [], {}
    for (src, kind, psf, n), im in versions.items():
        modes = ["3D", "max projection"] if src == "3D" else ["3D"]  # a single slice: 2D detection
        for mode in modes:
            d = dapi if src == "3D" else dapi.max(0)[None]
            pos, h = detect(im, d, labels, meta, mode)
            label = "slice" if src == "slice" else mode
            found[(label, kind, psf, n)] = (pos, h)
            row = {"image": name, "channel": ch, "detection": label, "kind": kind, "psf": psf, "iterations": n,
                   "slice": z0 if src == "slice" else -1}
            for t in THRESHOLDS:
                row[f"n_{t}"] = int((h >= t).sum())
            rows.append(row)
    for row in rows:  # agreement with raw at the default threshold, both ways
        key = (row["detection"], row["kind"], row["psf"], row["iterations"])
        pa, ha = found[key]
        pr, hr = found[(row["detection"], "raw", "-", 0)]
        proj = row["detection"] != "3D"
        row["decon_in_raw"] = agreement(pa[ha >= 8], pr[hr >= 8], meta, proj)
        row["raw_in_decon"] = agreement(pr[hr >= 8], pa[ha >= 8], meta, proj)
    panels(name, ch, versions, found, meta, z0)
    return rows


def panels(name, ch, versions, found, meta, z0):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    raw = versions[("3D", "raw", "-", 0)]
    pr, hr = found[("max projection", "raw", "-", 0)]
    # the 30 µm square with the most foci
    w = int(30 / meta["px"])
    grid = np.zeros((raw.shape[1] // w + 1, raw.shape[2] // w + 1))
    for y, x in pr[hr >= 8][:, 1:]:
        grid[y // w, x // w] += 1
    gy, gx = np.unravel_index(np.argmax(grid), grid.shape)
    sl = (slice(gy * w, gy * w + w), slice(gx * w, gx * w + w))
    shown = [("max projection", "raw", "-", 0, "3D"), ("max projection", "decon", "ideal", 40, "3D"),
             ("max projection", "decon", "ideal", 80, "3D"),
             ("slice", "raw", "-", 0, "slice"), ("slice", "decon", "ideal", 40, "slice"),
             ("slice", "decon", "ideal", 80, "slice")]
    fig, axes = plt.subplots(2, 3, figsize=(15, 10.4))
    for ax, (det, kind, psf, n, src) in zip(axes.flat, shown):
        im = versions[(src, kind, psf, n)].max(0)[sl]
        lo, hi = np.percentile(im, [0.5, 99.8])
        ax.imshow(im, cmap="gray", vmin=lo, vmax=hi)
        pos, h = found[(det, kind, psf, n)]
        p = pos[h >= 8]
        inside = (p[:, 1] >= sl[0].start) & (p[:, 1] < sl[0].stop) & (p[:, 2] >= sl[1].start) & (p[:, 2] < sl[1].stop)
        ax.scatter(p[inside, 2] - sl[1].start, p[inside, 1] - sl[0].start, s=60, facecolors="none",
                   edgecolors="#ff3030", linewidths=0.8)
        title = ("max projection" if det != "slice" else f"single slice {z0}") + (
            " raw" if kind == "raw" else f" deconvolved {n} it")
        ax.set_title(f"{title}: {int(inside.sum())} foci", fontsize=11)
        ax.axis("off")
    fig.suptitle(f"{name}, channel {ch} (30 µm, foci at the default threshold 8)", fontsize=13)
    fig.tight_layout()
    fig.savefig(OUT / f"{name}_ch{ch}.png", dpi=110)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--processes", type=int, default=2)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    jobs = [(n, c) for n, m in IMAGES.items() for c in m["foci"] if not a.only or a.only in n]
    threads = max(1, 12 // a.processes)
    rows = []
    with ProcessPoolExecutor(a.processes) as pool:
        for r in pool.map(job, *zip(*jobs), [threads] * len(jobs)):
            rows += r
            pd.DataFrame(rows).to_csv(OUT / "real_results.csv", index=False)
    print("done")


if __name__ == "__main__":
    main()
