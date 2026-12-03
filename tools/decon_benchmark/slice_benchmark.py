"""Single slices (2D images) of the simulated nuclei: raw against deconvolved in 2D.

The plane goes through the middle of the nucleus. True foci are those within ±0.35 µm of the plane; a detection
of a focus further away (up to 1.5 µm) counts neither as found nor as false.

    uv run --with psfmodels python tools/decon_benchmark/slice_benchmark.py
"""

from __future__ import annotations

import itertools
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

sys.path.insert(0, str(Path(__file__).parent))
import benchmark as bm  # noqa: E402
import decon  # noqa: E402

ITERS, SIZES, BINS = [5, 10, 20, 40, 80], [0.3, 0.4, 0.5], [2, 3, 4, 5, 6, 8]


def plane_image(b_nuc, b_spots, modality, snr, k, rng):
    f_spot, f_nuc, camera = bm.PHOTONS[(modality, snr)]
    z = bm.NZ // 2
    ph = f_spot * b_spots[z] + f_nuc * b_nuc[z] + bm.AUTOFLUOR
    h = bm.NXY // k * k
    ph = ph[:h, :h].reshape(h // k, k, h // k, k).sum(axis=(1, 3))
    img = rng.poisson(np.maximum(ph, 0)).astype(np.float32)
    if camera:
        img = img + rng.normal(0, bm.READ_NOISE, img.shape) + bm.OFFSET
    return np.clip(np.round(img), 0, 65535).astype(np.float32)[None]


def score(pos, height, truth, k):
    dz = np.abs(truth.z.to_numpy() - bm.NZ // 2) * bm.FZ
    inp, near = dz <= 0.35, (dz > 0.35) & (dz <= 1.5)
    cy = pos[:, 1] * k + (k - 1) / 2
    cx = pos[:, 2] * k + (k - 1) / 2

    def lateral(sel):
        return np.hypot((truth.y.to_numpy()[sel][:, None] - cy[None]) * bm.FXY,
                        (truth.x.to_numpy()[sel][:, None] - cx[None]) * bm.FXY)

    L_in, L_near = lateral(inp), lateral(near)
    best = (0.0, 0.0)
    for t in np.unique(np.concatenate([np.quantile(height, np.linspace(0, 1, 120)) if len(height) else [], [8.0]])):
        keep = height >= t
        ok = L_in[:, keep] <= 0.25
        tp, used = 0, np.zeros(keep.sum(), bool)
        if ok.size:
            ri, ci = linear_sum_assignment(np.where(ok, L_in[:, keep], 1e3))
            good = ok[ri, ci]
            tp, used[ci[good]] = int(good.sum()), True
        ignore = (L_near[:, keep] <= 0.25).any(axis=0) & ~used if L_near.size else np.zeros(keep.sum(), bool)
        fp = int((~used & ~ignore).sum())
        f1 = 2 * tp / (2 * tp + fp + (inp.sum() - tp)) if inp.sum() else 0.0
        best = (max(best[0], f1), f1 if t == 8.0 else best[1])
    return {"best_f1": best[0], "f1_at_8": best[1], "n_in_plane": int(inp.sum())}


def job(modality, seed, threads):
    bm.WORKERS = decon.WORKERS = threads
    P = bm.sim_psf(modality)
    rng = np.random.default_rng(seed)
    obj, spots, truth = bm.phantom(rng)
    b_nuc, b_spots = bm.blur(obj, P), bm.blur(spots, P)
    rows = []
    for snr, k in itertools.product(["high", "low"], BINS):
        img = plane_image(b_nuc, b_spots, modality, snr, k, rng)
        px = k * bm.FXY
        psf = decon.pixel_psf(px, 0.1, 1, 2.5 if modality == "widefield" else 1.2, modality, NA=bm.NA, em=bm.EM,
                              ex=bm.EX, ni=bm.NI, ns=bm.NI)
        versions = {("raw", 0): img}
        for n, est in decon.RichardsonLucy(psf, img.shape, float(np.percentile(img, 1))).run(img, ITERS).items():
            versions[("decon", n)] = est
        for (kind, n), im in versions.items():
            for size in SIZES:
                pos, h = bm.candidates(im, k, 0.1, size, "3D")
                rows.append({"modality": modality, "seed": seed, "snr": snr, "px_nm": round(px * 1000, 1),
                             "kind": kind, "iterations": n, "size": size, **score(pos, h, truth, k)})
    print(modality, seed, "done", flush=True)
    return rows


def main():
    jobs = [(m, s) for s in range(6) for m in ("widefield", "confocal")]
    rows = []
    with ProcessPoolExecutor(2) as pool:
        for r in pool.map(job, *zip(*jobs), [6] * len(jobs)):
            rows += r
    d = pd.DataFrame(rows)
    d.to_csv(Path(__file__).parent / "results_slice.csv", index=False)
    m = d.groupby(["modality", "snr", "px_nm", "kind", "iterations", "size"])[["best_f1", "f1_at_8"]].mean()
    m = m.groupby(level=[0, 1, 2, 3, 4]).max()  # the best foci size
    for col in ("best_f1", "f1_at_8"):
        print(f"\n{col}\n", m[col].unstack(["kind", "iterations"]).round(3).to_string())


if __name__ == "__main__":
    main()
