"""Richardson-Lucy deconvolution: one implementation for numpy (scipy.fft) and for PyTorch (graphics card).

This file stands alone (numpy, and scipy or torch): foci_analyzer.deconvolution imports it, and so does
model_worker.py, which runs in the networks environment and cannot import foci_analyzer.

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

    def complex(self, a):
        return np.ascontiguousarray(a).astype(np.complex64)

    def matmul(self, a, b):
        return a @ b

    def rfft2(self, x, s):  # of every plane
        return self.fft.rfft2(x, s=s, workers=self.threads)

    def irfft2(self, x, s):
        return self.fft.irfft2(x, s=s, workers=self.threads).astype(np.float32, copy=False)

    def between(self, a, b, f):  # a + f (b - a)
        return a + np.float32(f) * (b - a)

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

    def complex(self, a):
        return self.torch.from_numpy(np.ascontiguousarray(a).astype(np.complex64)).to(self.device)

    def matmul(self, a, b):  # both complex
        if self.device != "mps":
            return a @ b
        # the Apple graphics chip multiplies real matrices only (in some versions of PyTorch)
        return self.torch.complex(a.real @ b.real - a.imag @ b.imag, a.real @ b.imag + a.imag @ b.real)

    def rfft2(self, x, s):  # of every plane
        return self.torch.fft.rfft2(x, s=s)

    def irfft2(self, x, s):
        return self.torch.fft.irfft2(x, s=s)

    def between(self, a, b, f):  # a + f (b - a)
        return self.torch.lerp(a, b, float(f))

    def floor(self, x, value):
        return self.torch.clamp_min(x, value)

    def max(self, x):
        return float(x.max())

    def mean(self, x):
        return float(x.double().mean())

    def poisson_nll(self, pred, y):
        return float((pred - y * self.torch.log(pred)).double().sum())


class _Blur:
    """The forward model of the deconvolution for an image of shape `N` (Z, Y, X) and a PSF of shape `P`: `conv`
    blurs an object (the image and half the PSF around it, shape M) and gives what the camera sees of it (N);
    `corr` is its transpose (N -> M).

    Fourier transforms in XY, per plane, and only of the planes that hold something: of the M[0] planes of the object
    the camera sees N[0]. In Z, where the sizes are small, the transforms are matrices: for 29 slices (an object of 85
    planes) this is nearly twice as fast as transforms of the whole 3D block, with the same result."""

    def __init__(self, N: tuple, psf: np.ndarray, xp):
        P = psf.shape
        self.xp, self.N = xp, N
        self.hw = hw = tuple((p - 1) // 2 for p in P)
        self.M = M = tuple(n + p - 1 for n, p in zip(N, P))  # the object domain
        # the FFT size: the circular convolution may wrap, but not into the parts that are read (the image for the
        # forward model, the domain for the update): that needs L >= M + hw - (the margin around the image) = M
        self.S = S = tuple(fast_len(m) for m in M[1:])
        Lz = M[0]
        k = np.zeros((Lz, *S), np.float32)
        k[tuple(slice(0, p) for p in P)] = psf / psf.sum()
        k = np.roll(k, [-h for h in hw], axis=(0, 1, 2))  # the PSF center at index 0
        f = np.exp(-2j * np.pi * np.outer(np.arange(Lz), np.arange(Lz)) / Lz)  # the transform in Z
        obs = slice(hw[0], hw[0] + N[0])
        self.f_dom, self.f_obs = xp.complex(f), xp.complex(f[:, obs])
        self.i_dom, self.i_obs = xp.complex(f.conj().T / Lz), xp.complex(f.conj().T[obs] / Lz)
        K = xp.rfft2(xp.array(k), S)
        self.nk = K.shape[2]
        K = xp.matmul(self.f_dom, K.reshape(Lz, -1))
        # a PSF that is the same on both sides of its center (as all of ours) has a real transform: half the work
        self.real = bool(np.allclose(psf, psf[::-1, ::-1, ::-1], rtol=1e-3, atol=1e-7 * float(psf.max())))
        self.K = K.real + 0 if self.real else K

    def _through(self, x, forward, back, K):
        g = self.xp.matmul(forward, x.reshape(x.shape[0], -1))
        g *= K
        return self.xp.matmul(back, g).reshape(back.shape[0], self.S[0], self.nk)

    def conv(self, x):
        _, hy, hx = self.hw
        out = self.xp.irfft2(self._through(self.xp.rfft2(x, self.S), self.f_dom, self.i_obs, self.K), self.S)
        return out[:, hy:hy + self.N[1], hx:hx + self.N[2]]

    def corr(self, r):
        _, hy, hx = self.hw
        q = self.xp.zeros((self.N[0], *self.S))
        q[:, hy:hy + self.N[1], hx:hx + self.N[2]] = r
        q = self.xp.rfft2(q, self.S)
        out = self.xp.irfft2(self._through(q, self.f_obs, self.i_dom, self.K if self.real else self.K.conj()), self.S)
        return out[:, :self.M[1], :self.M[2]]

    def weights(self):
        """1 / how much of every voxel of the object the camera sees; the outer margin is barely seen: kept bounded."""
        w = self.corr(self.xp.full(self.N, 1.0))
        return 1 / self.xp.floor(w, 1e-2 * self.xp.max(w))


def _rl(y: np.ndarray, psf: np.ndarray, iterations: int, background: float, xp, stop=None, tick=None) -> np.ndarray:
    """Richardson-Lucy with SHB acceleration on one block; the estimate at the voxels of `y`. stop: asked every
    iteration; True ends the computation (Canceled).

    (A smaller object domain in Z, not reaching half the PSF beyond the stack, saves 15 to 30 % of the time but
    changes the result by 15 to 45 % per voxel, most in the first and last planes: not used.)"""
    if y.ndim == 2:
        return _rl(y[None], psf[None], iterations, background, xp, stop, tick)[0]
    blur = _Blur(y.shape, psf, xp)
    W = blur.weights()
    yy = xp.array(y)
    x = xp.full(blur.M, max(xp.mean(yy) - background, 1e-3))
    prev = x
    for it in range(1, int(iterations) + 1):
        if stop is not None and stop():
            raise Canceled("stopped")
        p = xp.floor(xp.between(prev, x, 1 + (it - 1) / (it + 2)), 1e-6) if it > 1 else x
        r = yy / xp.floor(blur.conv(p) + background, 1e-6)
        prev = x
        x = blur.corr(r) * p
        x *= W
        del p, r
        if tick is not None:
            tick(it)
    return xp.to_numpy(x[tuple(slice(h, h + n) for h, n in zip(blur.hw, blur.N))])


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
    for lo, hi in zip(qs[:-1], qs[1:]):  # noqa: RUF007 (pairwise: not in every Python of a networks environment)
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
    if ya.ndim == 2:
        ya, yb, psf = ya[None], yb[None], psf[None]
    blur = _Blur(tuple(ya.shape), psf, xp)
    W = blur.weights()
    bg = 1e-3  # the offset is already removed: no background in photons
    scale = (1 - fraction) / fraction
    x = xp.full(blur.M, max(xp.mean(ya), 1e-3))
    prev = x
    curve, best = [], 0
    for it in range(1, int(max_iterations) + 1):
        if stop is not None and stop():
            raise Canceled("stopped")
        p = xp.floor(xp.between(prev, x, 1 + (it - 1) / (it + 2)), 1e-6) if it > 1 else x
        r = ya / xp.floor(blur.conv(p) + bg, 1e-6)
        prev = x
        x = blur.corr(r) * p
        x *= W
        del p, r
        curve.append(xp.poisson_nll(xp.floor((blur.conv(x) + bg) * scale, 1e-6), yb))
        if curve[-1] <= curve[best - 1] or best == 0:
            best = it
        if tick is not None:
            tick(it)
        if it - best >= patience:
            break
    return {"best": best, "curve": curve, "gain": gain, "offset": offset, "photons": float(np.median(ph))}


def domain_voxels(shape: tuple[int, ...], psf_shape: tuple[int, ...]) -> int:
    """The size of the block that is transformed for a part of this shape (in Z as it is, in XY a fast FFT size)."""
    n = [a + b - 1 for a, b in zip(shape, psf_shape)]
    return int(np.prod([*n[:-2], *(fast_len(m) for m in n[-2:])]))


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
    ny, nx = -(-H // t), -(-Wd // t)  # parts of the same size (not a thin one at the end)
    ty, tx = -(-H // ny), -(-Wd // nx)
    ys, xs = list(range(0, H, ty)), list(range(0, Wd, tx))
    done, parts = 0, len(ys) * len(xs)
    for y0 in ys:
        for x0 in xs:
            y1, x1 = min(H, y0 + ty), min(Wd, x0 + tx)
            a0, a1 = max(0, y0 - my), min(H, y1 + my)
            b0, b1 = max(0, x0 - mx), min(Wd, x1 + mx)
            est = _rl(img[..., a0:a1, b0:b1], psf, iterations, background, xp, stop,
                      progress and (lambda it, d=done: progress(d * iterations + it, parts * iterations,
                                                                f"iteration {it} of {iterations}, part {d + 1} of {parts}")))
            out[..., y0:y1, x0:x1] = est[..., y0 - a0:y1 - a0, x0 - b0:x1 - b0]
            done += 1
    return out
