"""Prototype Richardson-Lucy deconvolution (numpy/scipy), as Foci Analyzer would do it.

- Scaled heavy ball acceleration (SHB) as in DeconWolf (Wernersson et al., Nat Methods 2024).
- Non-circulant boundaries: the object is estimated on a domain larger than the image (image + PSF - 1), so
  light from outside the field of view and from above and below the stack is accounted for, without wrap-around.
- A constant background in the image model.
- The PSF integrated over the camera pixel (computed on a finer grid and binned).
"""

from __future__ import annotations

import numpy as np
from scipy import fft as sfft

WORKERS = -1  # FFT threads; set lower when several processes run at once

import psfmodels


def pixel_psf(px: float, dz: float, nz: int, half_xy_um: float, modality: str, NA=1.4, em=0.52, ex=0.488,
              ni=1.515, ns=1.515, pz=0.0, sub=3) -> np.ndarray:
    """PSF on the camera grid: lateral size 2*ceil(half_xy_um/px)+1, axial 2*nz-1 planes; sum 1."""
    h = int(np.ceil(half_xy_um / px))
    n = (2 * h + 1) * sub
    zplanes = 2 * nz - 1 if nz > 1 else 1
    kw = dict(dxy=px / sub, dz=dz if dz else 0.1, NA=NA, ni=ni, ni0=ni, ns=ns, pz=pz, model="vectorial")
    if modality == "confocal":
        fine = psfmodels.confocal_psf(zplanes, n, pinhole_au=1.0, ex_wvl=ex, em_wvl=em, **kw)
    else:
        fine = psfmodels.make_psf(zplanes, n, wvl=em, **kw)
    fine = np.asarray(fine, np.float64).reshape(zplanes, n, n)
    psf = fine.reshape(zplanes, 2 * h + 1, sub, 2 * h + 1, sub).sum(axis=(2, 4))
    return (psf / psf.sum()).astype(np.float32)


class RichardsonLucy:
    def __init__(self, psf: np.ndarray, shape: tuple[int, ...], background: float):
        if psf.ndim != len(shape):
            raise ValueError("psf and image differ in dimensions")
        self.N = tuple(shape)
        self.hw = tuple((p - 1) // 2 for p in psf.shape)
        self.M = tuple(n + p - 1 for n, p in zip(shape, psf.shape))
        self.L = tuple(sfft.next_fast_len(m, real=True) for m in self.M)
        k = np.zeros(self.L, np.float32)
        k[tuple(slice(0, p) for p in psf.shape)] = psf
        k = np.roll(k, [-h for h in self.hw], axis=tuple(range(k.ndim)))  # PSF center at index 0
        self.K = sfft.rfftn(k, workers=WORKERS)
        self.obs = tuple(slice(h, h + n) for h, n in zip(self.hw, self.N))  # the image inside the object domain
        self.dom = tuple(slice(0, m) for m in self.M)
        ones = np.zeros(self.L, np.float32)
        ones[self.obs] = 1
        W = self._corr(ones)[self.dom]
        self.W = np.maximum(W, 1e-2 * W.max())  # the outer margin is barely seen: keep its updates bounded
        self.bg = float(background)

    def _conv(self, x):
        return sfft.irfftn(sfft.rfftn(x, workers=WORKERS) * self.K, s=self.L, workers=WORKERS)

    def _corr(self, x):
        return sfft.irfftn(sfft.rfftn(x, workers=WORKERS) * np.conj(self.K), s=self.L, workers=WORKERS)

    def run(self, y: np.ndarray, iterations: list[int], shb: bool = True) -> dict[int, np.ndarray]:
        """Estimates (object at the image voxels) after each number of iterations in `iterations`."""
        y = y.astype(np.float32)
        out: dict[int, np.ndarray] = {}
        x = np.zeros(self.L, np.float32)
        x[self.dom] = max(float(np.mean(y) - self.bg), 1e-3)
        prev = x.copy()
        r = np.zeros(self.L, np.float32)
        for k in range(1, max(iterations) + 1):
            if shb and k > 1:
                a = (k - 1) / (k + 2)
                p = np.zeros_like(x)
                p[self.dom] = np.maximum(x[self.dom] + a * (x[self.dom] - prev[self.dom]), 1e-6)
            else:
                p = x
            est = self._conv(p)[self.obs] + self.bg
            r[self.obs] = y / np.maximum(est, 1e-6)
            upd = self._corr(r)[self.dom] / self.W
            prev = x
            x = np.zeros(self.L, np.float32)
            x[self.dom] = p[self.dom] * upd
            if k in iterations:
                out[k] = x[self.obs].astype(np.float32).copy()
        return out
