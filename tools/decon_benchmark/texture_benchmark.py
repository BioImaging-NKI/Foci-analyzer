"""The synthetic benchmark with chromatin texture, and "raw decides the height".

benchmark.py has a nucleus of uniform density, and there deconvolution looked good. Real nuclei are textured, and
on real stacks Richardson-Lucy turns that texture (and the noise on it) into many small spikes that pass the
default threshold. Here the nucleus gets a multiplicative texture (a log-normal random field at two scales), and
three versions are scored against the true foci:
- raw: Foci Analyzer on the raw image
- decon: positions and heights from the deconvolved image
- rawheight: positions from the deconvolved image, height (× noise) from the raw filtered image (max within ±1 voxel)

    uv run --with psfmodels python tools/decon_benchmark/texture_benchmark.py [--quick]
"""

from __future__ import annotations

import argparse
import itertools
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import benchmark as bm  # noqa: E402
import decon  # noqa: E402

from foci_analyzer import config, pipeline  # noqa: E402
from foci_analyzer.io import ImageInfo  # noqa: E402
from foci_analyzer.stages import StageCache  # noqa: E402

TEXTURE = 1.0  # SD of the log of the density
ITERS = {"widefield": [10, 20, 40, 80], "confocal": [5, 10, 20]}
SIZES = [0.3, 0.4, 0.5]
# "real": photons per pixel as measured on the DeltaVision stacks (nucleus about 270, focus peaks about 1200, outside
# the nucleus about 80; gain from the variance against the mean); bright light outside the nucleus as well
bm.PHOTONS[("widefield", "real")] = (7500.0, 1.25, 1.0)
AUTOFLUOR = {"real": 4.0}


def texture(rng, shape, amplitude=TEXTURE):
    """Log-normal density with mean about 1: fine (0.1 µm) and coarse (0.4 µm) structure."""
    g = np.zeros(shape, np.float32)
    for s_um, w in ((0.1, 0.6), (0.4, 0.8)):
        f = ndi.gaussian_filter(rng.standard_normal(shape).astype(np.float32), (s_um / bm.FZ, s_um / bm.FXY,
                                                                                s_um / bm.FXY))
        g += w * f / f.std()
    g /= g.std()
    return np.exp(amplitude * g - amplitude ** 2 / 2)


def detect(img, k, dz_um, size, dimension):
    """Candidates (positions, heights in × noise) and the filtered image in × noise."""
    s = config.Settings()
    s.image.nuclei_channel = 1
    s.segmentation.exclude_on_edges, s.segmentation.min_diameter, s.segmentation.max_diameter = False, 1, 1000
    s.foci_general.dimension = dimension
    s.foci = [config.FociChannelSettings(channel=2, size=size)]
    data = np.stack([np.zeros_like(img), img])
    info = ImageInfo("sim.tif", "sim", 1, 2, img.shape[0], img.shape[1], img.shape[2], "float32",
                     k * bm.FXY, dz_um, "µm")
    r = pipeline.analyze_frame(StageCache(), "sim", data, info, s, only_candidates=True, labels=bm.nucleus_labels(k))
    ch = r.channels[0]
    F, unit = ch.filtered
    return ch.pos, ch.height, F / unit


def job(modality, seed, bins, steps, snrs, threads, amplitude=TEXTURE):
    bm.WORKERS = decon.WORKERS = threads
    P = bm.sim_psf(modality)
    rng = np.random.default_rng(seed)
    obj, spots, truth = bm.phantom(rng)
    obj = obj * texture(rng, obj.shape, amplitude)
    b_nuc, b_spots = bm.blur(obj, P), bm.blur(spots, P)
    half = 2.5 if modality == "widefield" else 1.2
    rows = []
    for snr, k, step in itertools.product(snrs, bins, steps):
        t0 = time.time()
        bm.AUTOFLUOR = AUTOFLUOR.get(snr, 0.1)
        img, planes = bm.acquire(b_nuc, b_spots, modality, snr, k, step, rng)
        px, dz = k * bm.FXY, step * bm.FZ
        psf = decon.pixel_psf(px, dz, img.shape[0], half, modality, NA=bm.NA, em=bm.EM, ex=bm.EX, ni=bm.NI,
                              ns=bm.NI)
        est = decon.RichardsonLucy(psf, img.shape, float(np.percentile(img, 1))).run(img, ITERS[modality])
        for dimension, size in itertools.product(["3D", "max projection"], SIZES):
            pr, hr, S = detect(img, k, dz, size, dimension)
            Sn = ndi.maximum_filter(S, size=3)
            base = {"modality": modality, "seed": seed, "snr": snr, "px_nm": round(px * 1000, 1), "dz_um": dz,
                    "dimension": dimension, "size": size, "n_true": len(truth)}
            proj = dimension != "3D"
            rows.append({**base, "kind": "raw", "iterations": 0, **bm.score(pr, hr, truth, k, planes, proj)})
            for n, im in est.items():
                pos, h, _ = detect(im, k, dz, size, dimension)
                rows.append({**base, "kind": "decon", "iterations": n, **bm.score(pos, h, truth, k, planes, proj)})
                hraw = Sn[tuple(pos.T)] if len(pos) else h
                rows.append({**base, "kind": "rawheight", "iterations": n,
                             **bm.score(pos, hraw, truth, k, planes, proj)})
        print(f"{time.time() - t0:5.0f}s {modality} seed {seed} {snr} px {px * 1000:.0f} nm dz {dz:.1f}", flush=True)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(Path(__file__).parent / "results_texture.csv"))
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--modalities", default="widefield,confocal")
    ap.add_argument("--processes", type=int, default=4)
    ap.add_argument("--snrs", default="real,high,low")
    ap.add_argument("--texture", type=float, default=1.0)
    a = ap.parse_args()
    bins = [3] if a.quick else [2, 3, 5, 8]  # 65, 97.5, 162.5, 260 nm
    steps = [3] if a.quick else [3, 5]
    snrs = a.snrs.split(",")
    mods = a.modalities.split(",")
    threads = max(1, (os.cpu_count() or 4) // a.processes)
    jobs = [(m, s) for s in range(1 if a.quick else a.seeds) for m in mods]
    rows = []
    with ProcessPoolExecutor(a.processes) as pool:
        futures = [pool.submit(job, m, s, bins, steps, [x for x in snrs if (m, x) in bm.PHOTONS], threads, a.texture) for m, s in jobs]
        for f in futures:
            rows += f.result()
            pd.DataFrame(rows).to_csv(a.out, index=False)
    print("done", a.out)


if __name__ == "__main__":
    main()
