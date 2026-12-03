"""3D foci detection on deconvolved real stacks, and "raw decides the height".

Positions come from the deconvolved stack. The height (× noise, the threshold criterion) is either
- "decon": that of the deconvolved stack itself (as in real_data.py), or
- "raw": that of the raw filtered image at the same voxel, or
- "raw±1": the highest raw filtered value within ±1 voxel (a deconvolved peak may sit one voxel off).
So "8 × noise" keeps its meaning; deconvolution only decides where the foci are (and can split a raw focus in two).

    uv run --with psfmodels --with mrc --with matplotlib python tools/decon_benchmark/real_3d.py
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

sys.path.insert(0, str(Path(__file__).parent))
import decon  # noqa: E402
import real_data as rd  # noqa: E402

from foci_analyzer import pipeline  # noqa: E402
from foci_analyzer.stages import StageCache  # noqa: E402

OUT = rd.OUT
ITERS = {"widefield": [10, 20, 40], "confocal": [5, 10, 20]}
HEIGHTS = ("decon", "raw", "raw±1")


def detect3d(img, dapi, labels, meta):
    a = np.stack([dapi, img])
    r = pipeline.analyze_frame(StageCache(), "d", a, rd.info(a, meta), rd.settings("3D"), only_candidates=True,
                               labels=labels)
    ch = r.channels[0]
    F, unit = ch.filtered
    return ch.pos, ch.height, F / unit


def job(name: str, ch: int, threads: int) -> list[dict]:
    decon.WORKERS = threads
    meta = rd.IMAGES[name]
    a = rd.load(meta)
    dapi, img = a[meta["dapi"] - 1], a[ch - 1]
    ex, em = meta["foci"][ch]
    labels = rd.segment(dapi, meta)
    half = 2.5 if meta["modality"] == "widefield" else 1.2
    psf = decon.pixel_psf(meta["px"], meta["dz"], img.shape[0], half, meta["modality"], NA=meta["NA"],
                          em=em / 1000, ex=ex / 1000, ni=meta["ni"], ns=meta["ni"])
    t0 = time.time()
    iters = ITERS[meta["modality"]]
    versions = {0: img, **decon.RichardsonLucy(psf, img.shape, float(np.percentile(img, 1))).run(img, iters)}
    print(f"{name} ch{ch}: deconvolved in {time.time() - t0:.0f} s", flush=True)

    found = {}
    pr, hr, S_raw = detect3d(img, dapi, labels, meta)
    S_nbr = ndi.maximum_filter(S_raw, size=3)
    for n, im in versions.items():
        pos, h, _ = detect3d(im, dapi, labels, meta) if n else (pr, hr, None)
        idx = tuple(pos.T)
        found[(n, "decon")] = (pos, h)
        found[(n, "raw")] = (pos, S_raw[idx])
        found[(n, "raw±1")] = (pos, S_nbr[idx])
    rows = []
    for (n, hk), (pos, h) in found.items():
        if n == 0 and hk != "decon":
            continue
        row = {"image": name, "channel": ch, "iterations": n, "height": hk if n else "-"}
        for t in rd.THRESHOLDS:
            row[f"n_{t}"] = int((h >= t).sum())
        row["decon_in_raw"] = rd.agreement(pos[h >= 8], pr[hr >= 8], meta, False)
        row["raw_in_decon"] = rd.agreement(pr[hr >= 8], pos[h >= 8], meta, False)
        rows.append(row)
    panels(name, ch, versions, found, meta)
    return rows


def panels(name, ch, versions, found, meta):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    raw = versions[0]
    pr, hr = found[(0, "decon")]
    p8 = pr[hr >= 8]
    w = int(min(30 / meta["px"], raw.shape[1], raw.shape[2]))
    grid = np.zeros((raw.shape[1] // w + 1, raw.shape[2] // w + 1))
    for y, x in p8[:, 1:]:
        grid[y // w, x // w] += 1
    gy, gx = np.unravel_index(np.argmax(grid), grid.shape)
    y0, x0 = min(gy * w, raw.shape[1] - w), min(gx * w, raw.shape[2] - w)
    inside = (p8[:, 1] >= y0) & (p8[:, 1] < y0 + w) & (p8[:, 2] >= x0) & (p8[:, 2] < x0 + w)
    counts = np.bincount(p8[inside, 0], minlength=raw.shape[0]).astype(float)
    counts[:2], counts[-2:] = -1, -1  # not an edge plane
    z0 = int(counts.argmax()) if inside.any() and raw.shape[0] > 4 else raw.shape[0] // 2
    sl = (slice(y0, y0 + w), slice(x0, x0 + w))

    its = list(versions)
    cols = [(0, "decon")] + [(n, hk) for hk in ("decon", "raw±1") for n in its[1:]]
    ncol = len(its)
    fig, axes = plt.subplots(3, ncol, figsize=(4.2 * ncol, 13), squeeze=False)
    for r, hk in enumerate(("decon", "raw±1", None)):
        for c, n in enumerate(its):
            ax = axes[r, c]
            ax.axis("off")
            if hk is None:  # bottom row: the plane without markers, to judge the image itself
                im = versions[n][z0][sl]
                title = f"plane {z0}, " + ("raw" if n == 0 else f"{n} it") + ", unmarked"
            else:
                if n == 0 and r == 1:
                    continue
                im = versions[n][z0][sl]
                pos, h = found[(n, hk)]
                p = pos[h >= 8]
                sel = (np.abs(p[:, 0] - z0) <= 1) & (p[:, 1] >= y0) & (p[:, 1] < y0 + w) & (p[:, 2] >= x0) & \
                      (p[:, 2] < x0 + w)
                ax.scatter(p[sel, 2] - x0, p[sel, 1] - y0, s=70, facecolors="none",
                           edgecolors="#ff3030" if hk == "decon" else "#30c0ff", linewidths=0.9)
                n_crop = int(((p[:, 1] >= y0) & (p[:, 1] < y0 + w) & (p[:, 2] >= x0) & (p[:, 2] < x0 + w)).sum())
                what = "raw" if n == 0 else f"{n} it, height " + ("deconvolved" if hk == "decon" else "raw")
                title = f"{what}\n{int(sel.sum())} in planes {z0}±1, {n_crop} in crop (3D)"
            lo, hi = np.percentile(im, [0.5, 99.8])
            ax.imshow(im, cmap="gray", vmin=lo, vmax=hi)
            ax.set_title(title, fontsize=10)
    fig.suptitle(f"{name}, channel {ch}: 3D detection, plane {z0} ({w * meta['px']:.0f} µm), threshold 8 × noise\n"
                 "red: height from the deconvolved stack; blue: height from the raw stack (±1 voxel)", fontsize=12)
    fig.tight_layout()
    fig.savefig(OUT / f"3d_{name}_ch{ch}.png", dpi=100)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--processes", type=int, default=2)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    OUT.mkdir(exist_ok=True)
    jobs = [(n, c) for n, m in rd.IMAGES.items() for c in m["foci"] if not a.only or a.only in n]
    threads = max(1, 12 // a.processes)
    rows = []
    with ProcessPoolExecutor(a.processes) as pool:
        for r in pool.map(job, *zip(*jobs), [threads] * len(jobs)):
            rows += r
            pd.DataFrame(rows).to_csv(OUT / "real_3d.csv", index=False)
    d = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print(d[["image", "channel", "iterations", "height", "n_6", "n_8", "n_12", "decon_in_raw",
             "raw_in_decon"]].round(2).to_string())


if __name__ == "__main__":
    main()
