"""Richardson-Lucy deconvolution: one implementation for numpy (scipy.fft) and for PyTorch (graphics card).

This file stands alone (numpy, and scipy or torch): foci_analyzer.deconvolution imports it, and so does
model_worker.py, which runs in the models environment and cannot import foci_analyzer.

- Scaled heavy ball acceleration as in DeconWolf (Wernersson et al., Nat Methods 2024): α = (k - 1) / (k + 2).
- Free boundaries: the object is estimated on a domain larger than the image (image + PSF - 1), so light from
  outside the field of view and from above and below the stack is accounted for, without wrap-around.
- A constant background in the image model.
- Large images in tiles (in X and Y, with a margin of half the PSF), so the memory stays within a budget.
"""

from __future__ import annotations

import numpy as np


def fast_len(n: int) -> int:
    """The smallest size >= n with no prime factor above 7 (fast FFTs)."""
    m = max(1, int(n))
    while True:
        k = m
        for p in (2, 3, 5, 7):
            while k % p == 0:
                k //= p
        if k == 1:
            return m
        m += 1


class NumpyBackend:
    name = "numpy"

    def __init__(self, threads: int = -1):
        from scipy import fft
        self.fft, self.threads = fft, threads

    def array(self, a):
        return np.ascontiguousarray(a, np.float32)

    def to_numpy(self, a):
        return np.asarray(a, np.float32)

    def zeros(self, shape):
        return np.zeros(shape, np.float32)

    def full(self, shape, value):
        return np.full(shape, value, np.float32)

    def rfftn(self, x, s):
        return self.fft.rfftn(x, s=s, workers=self.threads)

    def irfftn(self, x, s):
        return self.fft.irfftn(x, s=s, workers=self.threads).astype(np.float32, copy=False)

    def conj(self, x):
        return np.conj(x)

    def floor(self, x, value):
        return np.maximum(x, value)

    def max(self, x):
        return float(x.max())

    def mean(self, x):
        return float(x.mean(dtype=np.float64))

    def poisson_nll(self, pred, y):  # the Poisson negative log likelihood of counts y, up to a constant
        return float((pred - y * np.log(pred)).sum(dtype=np.float64))


class TorchBackend:
    name = "torch"

    def __init__(self, device: str = "cpu"):
        import torch
        import torch.fft
        self.torch, self.device = torch, device

    def array(self, a):
        return self.torch.from_numpy(np.ascontiguousarray(a, np.float32)).to(self.device)

    def to_numpy(self, a):
        return a.detach().cpu().numpy().astype(np.float32, copy=False)

    def zeros(self, shape):
        return self.torch.zeros(shape, dtype=self.torch.float32, device=self.device)

    def full(self, shape, value):
        return self.torch.full(shape, float(value), dtype=self.torch.float32, device=self.device)

    def rfftn(self, x, s):
        return self.torch.fft.rfftn(x, s=s)

    def irfftn(self, x, s):
        return self.torch.fft.irfftn(x, s=s)

    def conj(self, x):
        return self.torch.conj(x)

    def floor(self, x, value):
        return self.torch.clamp_min(x, value)

    def max(self, x):
        return float(x.max())

    def mean(self, x):
        return float(x.double().mean())

    def poisson_nll(self, pred, y):
        return float((pred - y * self.torch.log(pred)).double().sum())


def _rl(y: np.ndarray, psf: np.ndarray, iterations: int, background: float, xp, stop=None, tick=None) -> np.ndarray:
    """Richardson-Lucy with SHB acceleration on one block; the estimate at the voxels of `y`. stop: asked every
    iteration; True ends the computation (Canceled).

    (A smaller object domain in Z, not reaching half the PSF beyond the stack, saves 15 to 30 % of the time but
    changes the result by 15 to 45 % per voxel, most in the first and last planes: not used.)"""
    N, P = y.shape, psf.shape
    hw = tuple((p - 1) // 2 for p in P)
    M = tuple(n + p - 1 for n, p in zip(N, P))  # the object domain
    # the FFT size: the circular convolution may wrap, but not into the parts that are read (the image for the
    # forward model, the domain for the update): that needs L >= M + hw - (the margin around the image) = M
    L = tuple(fast_len(m) for m in M)
    k = np.zeros(L, np.float32)
    k[tuple(slice(0, p) for p in P)] = psf / psf.sum()
    k = np.roll(k, [-h for h in hw], axis=tuple(range(k.ndim)))  # the PSF center at index 0
    K = xp.rfftn(xp.array(k), L)
    del k
    Kc = xp.conj(K)
    dom = tuple(slice(0, m) for m in M)
    obs = tuple(slice(h, h + n) for h, n in zip(hw, N))

    def conv(x):
        return xp.irfftn(xp.rfftn(x, L) * K, L)[dom]

    def corr(x):
        return xp.irfftn(xp.rfftn(x, L) * Kc, L)[dom]

    yy = xp.array(y)
    ones = xp.zeros(M)
    ones[obs] = 1
    W = corr(ones)
    del ones
    W = xp.floor(W, 1e-2 * xp.max(W))  # the outer margin is barely seen: keep its updates bounded
    x = xp.full(M, max(xp.mean(yy) - background, 1e-3))
    prev = x
    r = xp.zeros(M)
    for it in range(1, int(iterations) + 1):
        if stop is not None and stop():
            raise Canceled("stopped")
        if it > 1:
            a = (it - 1) / (it + 2)
            p = xp.floor(x + a * (x - prev), 1e-6)
        else:
            p = x
        est = conv(p)[obs] + background
        r[obs] = yy / xp.floor(est, 1e-6)
        del est
        prev = x
        x = p * corr(r) / W
        del p
        if tick is not None:
            tick(it)
    return xp.to_numpy(x[obs])


class Canceled(Exception):
    """The computation was stopped."""


# ---------------------------------------------------------------- the number of iterations
def noise_model(y: np.ndarray) -> tuple[float, float]:
    """(gain, offset) of a camera image: variance = gain × (mean - offset), in counts per photon and counts.

    The noise is measured in a Laplacian (which removes the smooth signal) and related to the local mean, in 40
    bins of the mean; the line through those (variance, mean) points gives the gain (its slope) and the offset (where
    the variance would be 0). ValueError when the noise does not grow with the signal (not a raw camera image)."""
    from numpy.lib.stride_tricks import sliding_window_view
    a = np.asarray(y, np.float64)
    if a.ndim == 2:
        a = a[None]
    r = (4 * a[:, 1:-1, 1:-1] - a[:, :-2, 1:-1] - a[:, 2:, 1:-1] - a[:, 1:-1, :-2] - a[:, 1:-1, 2:]) / np.sqrt(20)
    m = sliding_window_view(a, (1, 5, 5)).mean(axis=(-3, -2, -1))  # the local mean, 5 × 5
    r = r[:, 1:-1, 1:-1].ravel()  # the same voxels as m
    m = m.ravel()
    qs = np.quantile(m, np.linspace(0.01, 0.99, 41))
    xs, vs = [], []
    for lo, hi in zip(qs[:-1], qs[1:]):  # noqa: RUF007 (pairwise: not in every Python of a models environment)
        sel = (m >= lo) & (m < hi)
        if sel.sum() > 500:
            rr = r[sel]
            xs.append(m[sel].mean())
            vs.append((1.4826 * np.median(np.abs(rr - np.median(rr)))) ** 2)  # robust: foci edges are not noise
    if len(xs) < 5:
        raise ValueError("too few pixels to measure the noise")
    gain, c = np.polyfit(xs, vs, 1)
    if not gain > 0:
        raise ValueError("the noise does not grow with the signal (not a raw camera image?)")
    return float(gain), float(-c / gain)


def best_iterations(y: np.ndarray, psf: np.ndarray, xp, max_iterations: int = 200, patience: int = 30,
                    fraction: float = 0.9, seed: int = 0, stop=None, tick=None) -> dict:
    """The number of Richardson-Lucy iterations after which the estimate predicts photons it has not seen best.

    The image (a stack, a part of about 384 × 384 pixels) is turned into photon counts with its noise model, and
    the photons are split at random (binomial thinning): a fraction to deconvolve, the rest set aside. For Poisson
    noise the two parts are independent images of the same object. After every iteration the estimate, blurred again
    and scaled, predicts the set-aside part; the Poisson likelihood of that prediction improves while the estimate
    gets sharper and gets worse once it fits the noise. The best iteration is where it is highest. It stops
    `patience` iterations after the best one, or at `max_iterations` (then the best is that or more).
    Returns {"best", "curve" (the negative log likelihood per iteration), "gain", "offset", "photons" (median)}."""
    gain, offset = noise_model(y)
    ph = np.clip(np.rint((np.asarray(y, np.float64) - offset) / gain), 0, None).astype(np.int64)
    rng = np.random.default_rng(seed)
    a_ph = rng.binomial(ph, fraction)
    ya, yb = xp.array(a_ph.astype(np.float32)), xp.array((ph - a_ph).astype(np.float32))
    del a_ph
    N, P = ya.shape, psf.shape
    hw = tuple((p - 1) // 2 for p in P)
    M = tuple(n + p - 1 for n, p in zip(N, P))
    L = tuple(fast_len(m) for m in M)
    k = np.zeros(L, np.float32)
    k[tuple(slice(0, p) for p in P)] = psf / psf.sum()
    k = np.roll(k, [-h for h in hw], axis=tuple(range(k.ndim)))
    K = xp.rfftn(xp.array(k), L)
    del k
    Kc = xp.conj(K)
    dom = tuple(slice(0, m) for m in M)
    obs = tuple(slice(h, h + n) for h, n in zip(hw, N))

    def conv(x):
        return xp.irfftn(xp.rfftn(x, L) * K, L)[dom]

    def corr(x):
        return xp.irfftn(xp.rfftn(x, L) * Kc, L)[dom]

    ones = xp.zeros(M)
    ones[obs] = 1
    W = corr(ones)
    W = xp.floor(W, 1e-2 * xp.max(W))
    del ones
    bg = 1e-3  # the offset is already removed: no background in photons
    scale = (1 - fraction) / fraction
    x = xp.full(M, max(xp.mean(ya), 1e-3))
    prev = x
    r = xp.zeros(M)
    curve, best = [], 0
    for it in range(1, int(max_iterations) + 1):
        if stop is not None and stop():
            raise Canceled("stopped")
        p = xp.floor(x + (it - 1) / (it + 2) * (x - prev), 1e-6) if it > 1 else x
        r[obs] = ya / xp.floor(conv(p)[obs] + bg, 1e-6)
        prev = x
        x = p * corr(r) / W
        del p
        curve.append(xp.poisson_nll(xp.floor((conv(x)[obs] + bg) * scale, 1e-6), yb))
        if curve[-1] <= curve[best - 1] or best == 0:
            best = it
        if tick is not None:
            tick(it)
        if it - best >= patience:
            break
    return {"best": best, "curve": curve, "gain": gain, "offset": offset, "photons": float(np.median(ph))}


def domain_voxels(shape: tuple[int, ...], psf_shape: tuple[int, ...]) -> int:
    return int(np.prod([fast_len(n + p - 1) for n, p in zip(shape, psf_shape)]))


def deconvolve(img: np.ndarray, psf: np.ndarray, iterations: int, background: float, xp,
               max_voxels: int = 2**25, progress=None, stop=None) -> np.ndarray:
    """Deconvolve `img` (Z, Y, X; or Y, X) with `psf` (odd sizes, same number of dimensions).

    The image is cut into tiles in Y and X when its domain would exceed `max_voxels`; every tile gets a margin of
    half the PSF of real image around it, and only its core is kept. progress(done, total, text): after every
    iteration (of every tile).
    """
    img = np.asarray(img, np.float32)
    if psf.ndim != img.ndim:
        raise ValueError("the PSF and the image differ in dimensions")
    if iterations <= 0:
        return img.copy()
    my, mx = ((psf.shape[-2] - 1) // 2, (psf.shape[-1] - 1) // 2)
    H, Wd = img.shape[-2:]
    t = max(H, Wd)
    while t > 32 and domain_voxels((*img.shape[:-2], min(H, t + 2 * my), min(Wd, t + 2 * mx)), psf.shape) > max_voxels:
        t = int(t * 0.8)
    if t >= H and t >= Wd:
        return _rl(img, psf, iterations, background, xp, stop,
                   progress and (lambda it: progress(it, iterations, f"iteration {it} of {iterations}")))
    out = np.empty_like(img)
    ys, xs = list(range(0, H, t)), list(range(0, Wd, t))
    done, parts = 0, len(ys) * len(xs)
    for y0 in ys:
        for x0 in xs:
            y1, x1 = min(H, y0 + t), min(Wd, x0 + t)
            a0, a1 = max(0, y0 - my), min(H, y1 + my)
            b0, b1 = max(0, x0 - mx), min(Wd, x1 + mx)
            est = _rl(img[..., a0:a1, b0:b1], psf, iterations, background, xp, stop,
                      progress and (lambda it, d=done: progress(d * iterations + it, parts * iterations,
                                                                f"iteration {it} of {iterations}, part {d + 1} of {parts}")))
            out[..., y0:y1, x0:x1] = est[..., y0 - a0:y1 - a0, x0 - b0:x1 - b0]
            done += 1
    return out
