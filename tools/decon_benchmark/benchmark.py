"""Does deconvolution help Foci Analyzer find foci, and how does that depend on the pixel size?

A nucleus with known foci (single foci and pairs at set distances) is made on a fine grid, blurred with a
vectorial PSF that has the spherical aberration of an oil objective imaging into water (ns 1.36, 3 µm deep),
then sampled on camera pixels of several sizes with Poisson and read noise. Every image is analyzed by Foci
Analyzer itself, raw and after deconvolution with the PSF Foci Analyzer would compute from the metadata (no
aberration). Scores: the best F1 over all thresholds, the F1 at the default threshold (8 × noise), and the
fraction of pairs found as two foci.

    uv run --with psfmodels python tools/decon_benchmark/benchmark.py --out results.csv [--quick]
"""

from __future__ import annotations

import argparse
import itertools
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import fft as sfft
from scipy.optimize import linear_sum_assignment

sys.path.insert(0, str(Path(__file__).parent))
import decon  # noqa: E402
import psfmodels  # noqa: E402

from foci_analyzer import config, pipeline  # noqa: E402
from foci_analyzer.io import ImageInfo  # noqa: E402
from foci_analyzer.stages import StageCache  # noqa: E402

FXY, FZ = 0.0325, 0.1  # the fine grid, µm
NXY, NZ = 384, 96  # 12.48 µm × 12.48 µm × 9.6 µm
Z_HALF = 3.0  # the stack covers ±3 µm around the middle of the nucleus
SEPARATIONS = (0.25, 0.35, 0.5, 0.7)  # µm, lateral, between the two foci of a pair
NA, EM, EX, NI = 1.4, 0.52, 0.488, 1.515
CACHE = Path(__file__).parent / ".cache"


# ------------------------------------------------------------------ the sample
def phantom(rng: np.random.Generator, singles=25, pairs_per_sep=3):
    """Object on the fine grid, the foci (z, y, x in fine voxels, brightness) and the pair index of each focus."""
    zz, yy, xx = np.ogrid[:NZ, :NXY, :NXY]
    cz, cy, cx = NZ / 2, NXY / 2, NXY / 2
    ell = ((xx - cx) * FXY / 5.0) ** 2 + ((yy - cy) * FXY / 4.2) ** 2 + ((zz - cz) * FZ / 2.0) ** 2
    obj = (ell < 1).astype(np.float32)  # the nucleus, density 1

    groups = [("single", 0.0)] * singles + [("pair", s) for s in SEPARATIONS for _ in range(pairs_per_sep)]
    rng.shuffle(groups)
    placed, foci, pair_of = [], [], []
    for gi, (kind, sep) in enumerate(groups):
        for _ in range(5000):
            x, y = rng.uniform(-4.0, 4.0), rng.uniform(-3.3, 3.3)  # µm from the center
            z = rng.uniform(-1.4, 1.4)
            if (x / 4.2) ** 2 + (y / 3.5) ** 2 + (z / 1.7) ** 2 > 1:
                continue
            if all(np.hypot(x - px, y - py) > 0.9 + sep + psep for px, py, psep in placed):
                break
        else:
            continue
        placed.append((x, y, sep))
        if kind == "single":
            members = [(x, y)]
        else:
            a = rng.uniform(0, np.pi)
            dx, dy = 0.5 * sep * np.cos(a), 0.5 * sep * np.sin(a)
            members = [(x - dx, y - dy), (x + dx, y + dy)]
        for mx, my in members:
            foci.append((cz + z / FZ, cy + my / FXY, cx + mx / FXY, 10 ** rng.uniform(-0.5, 0.5),
                         rng.uniform(0.10, 0.35)))
            pair_of.append(gi if kind == "pair" else -1)
    spots = np.zeros_like(obj)
    for fz, fy, fx, b, fwhm in foci:
        s = fwhm / 2.355
        r = int(np.ceil(4 * s / FXY)) + 1
        rz = int(np.ceil(4 * s / FZ)) + 1
        iz, iy, ix = int(round(fz)), int(round(fy)), int(round(fx))
        z, y, x = np.ogrid[iz - rz:iz + rz + 1, iy - r:iy + r + 1, ix - r:ix + r + 1]
        g = np.exp(-(((z - fz) * FZ) ** 2 + ((y - fy) * FXY) ** 2 + ((x - fx) * FXY) ** 2) / (2 * s * s))
        spots[iz - rz:iz + rz + 1, iy - r:iy + r + 1, ix - r:ix + r + 1] += b * g / g.sum()
    truth = pd.DataFrame(foci, columns=["z", "y", "x", "brightness", "fwhm"])
    truth["pair"] = pair_of
    sep_of = {gi: sep for gi, (_, sep) in enumerate(groups)}
    truth["sep"] = [sep_of[p] if p >= 0 else 0.0 for p in pair_of]
    return obj, spots, truth


def sim_psf(modality: str) -> np.ndarray:
    CACHE.mkdir(exist_ok=True)
    f = CACHE / f"sim_psf_{modality}.npy"
    if f.exists():
        return np.load(f)
    kw = dict(dxy=FXY, dz=FZ, NA=NA, ni=NI, ni0=NI, ns=1.36, pz=3.0, model="vectorial")
    p = (psfmodels.confocal_psf(NZ, NXY + 1, pinhole_au=1.0, ex_wvl=EX, em_wvl=EM, **kw) if modality == "confocal"
         else psfmodels.make_psf(NZ, NXY + 1, wvl=EM, **kw))
    p = np.asarray(p, np.float64)[:, :NXY, :NXY]  # center at index NXY // 2
    zc = int(np.argmax(p.max(axis=(1, 2))))  # the aberration moves the focus: center the brightest plane
    p = np.roll(p, NZ // 2 - zc, axis=0)
    p = (p / p[NZ // 2].sum()).astype(np.float32)  # the plane in focus sums to 1
    np.save(f, p)
    return p


def blur(obj: np.ndarray, psf: np.ndarray) -> np.ndarray:
    k = sfft.ifftshift(psf)
    return sfft.irfftn(sfft.rfftn(obj, workers=WORKERS) * sfft.rfftn(k, workers=WORKERS), s=obj.shape, workers=WORKERS)


# photons: a focus of brightness 1 gives this many photons in total in the plane where it is in focus; the
# nucleus this many per fine voxel (its out-of-focus light adds up over the depth in widefield)
PHOTONS = {("widefield", "high"): (1500.0, 0.25, 1.0), ("widefield", "low"): (300.0, 0.05, 1.0),
           ("confocal", "high"): (250.0, 0.04, 0.0), ("confocal", "low"): (60.0, 0.01, 0.0)}
OFFSET, READ_NOISE, AUTOFLUOR = 100.0, 1.5, 0.1  # camera offset (ADU), read noise (e-), photons per fine pixel


def acquire(blur_nuc, blur_spots, modality, snr, k, step, rng):
    """Camera image: k × k fine pixels per camera pixel, every `step`-th fine plane within ±Z_HALF."""
    f_spot, f_nuc, camera = PHOTONS[(modality, snr)]
    photons = f_spot * blur_spots + f_nuc * blur_nuc + AUTOFLUOR
    n0 = int(round(NZ / 2 - Z_HALF / FZ))
    planes = np.arange(n0, NZ - n0 + 1, step)
    sub = photons[planes]
    h = NXY // k * k
    sub = sub[:, :h, :h].reshape(len(planes), h // k, k, h // k, k).sum(axis=(2, 4))
    img = rng.poisson(np.maximum(sub, 0)).astype(np.float32)
    if camera:
        img = img + rng.normal(0, READ_NOISE, img.shape) + OFFSET
    return np.clip(np.round(img), 0, 65535).astype(np.float32), planes


# ------------------------------------------------------------------ analysis and scoring
def nucleus_labels(k: int) -> np.ndarray:
    yy, xx = np.ogrid[:NXY // k, :NXY // k]
    c = (NXY // k) / 2
    m = ((xx - c + 0.5) * k * FXY / 5.0) ** 2 + ((yy - c + 0.5) * k * FXY / 4.2) ** 2 < 1
    return m[None].astype(np.int32)


def candidates(img: np.ndarray, k: int, dz_um: float, size: float, dimension: str):
    s = config.Settings()
    s.image.nuclei_channel = 1
    s.segmentation.exclude_on_edges, s.segmentation.min_diameter, s.segmentation.max_diameter = False, 1, 1000
    s.foci_general.dimension = dimension
    s.foci = [config.FociChannelSettings(channel=2, size=size)]
    data = np.stack([np.zeros_like(img), img])
    info = ImageInfo("sim.tif", "sim", 1, 2, img.shape[0], img.shape[1], img.shape[2], "float32",
                     k * FXY, dz_um, "µm")
    r = pipeline.analyze_frame(StageCache(), "sim", data, info, s, only_candidates=True, labels=nucleus_labels(k))
    ch = r.channels[0]
    return ch.pos, ch.height


def score(pos, height, truth, k, planes, projected: bool):
    """Best F1 over thresholds, F1 at 8 × noise, and per pair distance the fraction of pairs found as two."""
    # candidate positions in fine-grid units
    cy = pos[:, 1] * k + (k - 1) / 2 if len(pos) else np.zeros(0)
    cx = pos[:, 2] * k + (k - 1) / 2 if len(pos) else np.zeros(0)
    cz = planes[pos[:, 0]] if len(pos) and not projected else np.zeros(len(pos))
    tz, ty, tx = truth.z.to_numpy(), truth.y.to_numpy(), truth.x.to_numpy()

    def match(keep):
        if not keep.any():
            return np.zeros(len(truth), bool), 0
        lat = np.hypot((ty[:, None] - cy[keep][None]) * FXY, (tx[:, None] - cx[keep][None]) * FXY)
        ax = np.zeros_like(lat) if projected else np.abs(tz[:, None] - cz[keep][None]) * FZ
        ok = (lat <= 0.25) & (ax <= 0.7)
        cost = np.where(ok, lat + 0.3 * ax, 1e3)
        ri, ci = linear_sum_assignment(cost)
        good = ok[ri, ci]
        found = np.zeros(len(truth), bool)
        found[ri[good]] = True
        return found, int(keep.sum())

    best = (0.0, None, None)
    thresholds = np.unique(np.concatenate([np.quantile(height, np.linspace(0, 1, 120)) if len(height) else [], [8.0]]))
    at8 = 0.0
    for t in thresholds:
        found, n_det = match(height >= t)
        tp = found.sum()
        f1 = 2 * tp / (len(truth) + n_det) if (len(truth) + n_det) else 0.0
        if f1 > best[0]:
            best = (f1, t, found)
        if t == 8.0:
            at8 = f1
    found = best[2] if best[2] is not None else np.zeros(len(truth), bool)
    pairs = {}
    for sep in SEPARATIONS:
        groups = truth[truth.sep == sep].groupby("pair").groups
        pairs[f"pair_{sep}"] = np.mean([found[list(ix)].all() for ix in groups.values()]) if groups else np.nan
    return {"best_f1": best[0], "best_threshold": best[1], "f1_at_8": at8, "recall": found.mean(), **pairs}


# ------------------------------------------------------------------ run
WORKERS = -1
ITERS, SIZES = [5, 10, 20, 40, 80], [0.3, 0.4, 0.5]


def job(modality: str, seed: int, bins, steps, snrs, threads: int) -> list[dict]:
    global WORKERS
    WORKERS = decon.WORKERS = threads
    P = sim_psf(modality)
    rng = np.random.default_rng(seed)
    obj, spots, truth = phantom(rng)
    b_nuc, b_spots = blur(obj, P), blur(spots, P)
    half = 2.5 if modality == "widefield" else 1.2
    rows = []
    for snr, k, step in itertools.product(snrs, bins, steps):
        t0 = time.time()
        img, planes = acquire(b_nuc, b_spots, modality, snr, k, step, rng)
        px, dz = k * FXY, step * FZ
        bg = float(np.percentile(img, 1))
        psfs = {"ideal": decon.pixel_psf(px, dz, img.shape[0], half, modality, NA=NA, em=EM, ex=EX, ni=NI, ns=NI)}
        if k == 3 and step == 3:  # the PSF with the true aberration: how much is lost by not knowing it
            m = decon.pixel_psf(px, dz, img.shape[0], half, modality, NA=NA, em=EM, ex=EX, ni=NI, ns=1.36, pz=3.0)
            psfs["matched"] = np.roll(m, img.shape[0] - 1 - int(np.argmax(m.max(axis=(1, 2)))), axis=0)
        versions = {("raw", "-", 0): img}
        for name, psf in psfs.items():
            for n, est in decon.RichardsonLucy(psf, img.shape, bg).run(img, ITERS).items():
                versions[("decon", name, n)] = est
        for (kind, psfname, n), im in versions.items():
            for dimension, size in itertools.product(["3D", "max projection"], SIZES):
                pos, height = candidates(im, k, dz, size, dimension)
                sc = score(pos, height, truth, k, planes, dimension != "3D")
                rows.append({"modality": modality, "seed": seed, "snr": snr, "px_nm": round(px * 1000, 1),
                             "dz_um": dz, "kind": kind, "psf": psfname, "iterations": n, "dimension": dimension,
                             "size": size, "n_true": len(truth), **sc})
        print(f"{time.time() - t0:5.0f}s {modality} seed {seed} {snr} px {px * 1000:.0f} nm dz {dz:.1f}", flush=True)
    return rows


def main():
    from concurrent.futures import ProcessPoolExecutor

    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(Path(__file__).parent / "results.csv"))
    ap.add_argument("--quick", action="store_true", help="one sampling, one seed: a check that it all runs")
    ap.add_argument("--seeds", type=int, default=6)
    ap.add_argument("--modalities", default="widefield,confocal")
    ap.add_argument("--processes", type=int, default=4)
    a = ap.parse_args()
    bins = [3] if a.quick else [2, 3, 4, 5, 6, 8]  # 65, 97.5, 130, 162.5, 195, 260 nm
    steps = [3] if a.quick else [3, 5]  # 0.3, 0.5 µm
    snrs = ["high"] if a.quick else ["high", "low"]
    mods = a.modalities.split(",")
    for m in mods:
        sim_psf(m)  # made once, before the processes start
    threads = max(1, (__import__("os").cpu_count() or 4) // a.processes)
    jobs = [(m, seed) for seed in range(1 if a.quick else a.seeds) for m in mods]
    rows = []
    with ProcessPoolExecutor(a.processes) as pool:
        futures = [pool.submit(job, m, seed, bins, steps, snrs, threads) for m, seed in jobs]
        for f in futures:
            rows += f.result()
            pd.DataFrame(rows).to_csv(a.out, index=False)
    print("done", a.out)


if __name__ == "__main__":
    main()
