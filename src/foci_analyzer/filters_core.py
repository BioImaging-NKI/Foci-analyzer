"""The filters of analysis.py on the graphics card (PyTorch).

This file runs in the process of the networks (model_worker.py), which has PyTorch but not foci_analyzer: it must not
import the rest of the program. Every function gives what the one of the same name in analysis.py gives, up to the
rounding of float32: the same Gaussians (cut off at 4 sigma), the same edges (reflected), the same order of steps. A
change there is a change here; tests/test_filters_core.py compares the two.

An image that does not fit in the memory of the graphics card goes through in strips of rows, with a margin as wide
as the filter reaches.
"""

from __future__ import annotations

import numpy as np
import torch

new = np.empty  # makes the arrays of the results (model_worker.py puts them in memory shared with the program)
MARGIN_BYTES = 400 * 2**20  # left free on the graphics card


# ---------------------------------------------------------------- building blocks
def _index(n: int, reach: int, mirror: bool = False) -> np.ndarray:
    """The rows to read for a filter that looks `reach` to each side of a line of n pixels: past the edge the image
    is reflected, with the last pixel twice (scipy's "reflect") or once ("mirror")."""
    i = np.arange(-reach, n + reach)
    if n == 1:
        return np.zeros_like(i)
    if mirror:
        i = np.mod(i, 2 * n - 2)
        return np.where(i >= n, 2 * n - 2 - i, i)
    i = np.mod(i, 2 * n)
    return np.where(i >= n, 2 * n - 1 - i, i)


def _gauss(sigma: float, order: int = 0) -> np.ndarray:
    r = int(4 * sigma + 0.5)
    x = np.arange(-r, r + 1, dtype=np.float64)
    k = np.exp(-0.5 * x**2 / sigma**2)
    k /= k.sum()
    return k * (x**2 / sigma**4 - 1 / sigma**2) if order == 2 else k


def _along(x, kernel: np.ndarray, axis: int, mirror: bool = False):
    """A symmetric filter along one axis of a stack (Z, Y, X)."""
    n, r = x.shape[axis], len(kernel) // 2
    if r == 0:
        return x * float(kernel[0])
    at = _index(n, r, mirror)
    if axis == 0:  # few slices: as a matrix, with the edges in it
        m = np.zeros((n, n))
        for j, k in enumerate(kernel):
            np.add.at(m, (np.arange(n), at[j:j + n]), k)
        m = torch.as_tensor(m, dtype=torch.float32, device=x.device)
        return (m @ x.reshape(n, -1)).reshape(x.shape)
    k = torch.as_tensor(kernel, dtype=torch.float32, device=x.device)
    p = x.index_select(axis, torch.as_tensor(at, device=x.device))
    k = k[None, None, :, None] if axis == 1 else k[None, None, None, :]
    return torch.nn.functional.conv2d(p[:, None], k)[:, 0]


def _gaussian(x, sigma, order=(0, 0, 0)):
    for axis, (s, o) in enumerate(zip(sigma, order, strict=True)):
        if s > 1e-15:
            x = _along(x, _gauss(s, o), axis)
        elif o:
            raise ValueError("a derivative needs a width")
    return x


def _slide(x, k: int):
    """The largest value in a window of k × k pixels in XY (k odd)."""
    for axis in (1, 2):
        p = x.index_select(axis, torch.as_tensor(_index(x.shape[axis], k // 2), device=x.device))
        x = torch.nn.functional.max_pool2d(p[:, None], (k, 1) if axis == 1 else (1, k), stride=1)[:, 0]
    return x


def _second(x, axis: int):
    """Second difference along one axis (the edges repeated)."""
    n = x.shape[axis]
    out = x * -2
    if n == 1:
        return out.zero_()
    out.narrow(axis, 0, n - 1).add_(x.narrow(axis, 1, n - 1))
    out.narrow(axis, 1, n - 1).add_(x.narrow(axis, 0, n - 1))
    for at in (0, n - 1):
        out.narrow(axis, at, 1).add_(x.narrow(axis, at, 1))
    return out


def _free(device) -> int:
    if device == "cuda":
        torch.cuda.empty_cache()
        return max(2**28, torch.cuda.mem_get_info()[0] - MARGIN_BYTES)
    return 2 * 2**30


def _strips(shape, margin: int, copies: float, device, rows=None, multiple: int = 1):
    """Strips of rows (lo, hi, a, e) such that `copies` float32 images of a strip with its margins fit."""
    Z, Y, X = shape
    if rows is None:
        rows = int(_free(device) / (4 * copies * Z * X)) - 2 * margin
    if rows >= Y:
        return [(0, Y, 0, Y)]
    if rows < 16:
        raise RuntimeError("out of memory: the image is too large for the graphics card")
    rows = max(multiple, rows // multiple * multiple)
    return [(max(0, a - margin), min(Y, a + rows + margin), a, min(Y, a + rows)) for a in range(0, Y, rows)]


def _send(part: np.ndarray, device):
    part = np.ascontiguousarray(part)
    if part.dtype == np.uint16:  # sent as it is: half the bytes of float32
        t = torch.from_numpy(part.view(np.int16)).to(device)
        t = t.to(torch.float32)
        return torch.where(t < 0, t + 65536, t)
    return torch.from_numpy(part.astype(np.float32, copy=False)).to(device)


# ---------------------------------------------------------------- the filters
def edf_choice(stack: np.ndarray, device, report=None):
    """The first, slow part of analysis.edf: per pixel the sharpest slice and how clearly it is that."""
    _, Y, X = stack.shape
    best, w = new((Y, X), np.float32), new((Y, X), np.float32)
    parts = _strips(stack.shape, 4 + 1 + 12, 6, device)
    for n, (lo, hi, a, e) in enumerate(parts, start=1):
        g = _gaussian(_send(stack[:, lo:hi], device), (0, 1.0, 1.0))
        p = (_second(g, 1) + _second(g, 2)).abs_()
        del g
        p = _gaussian(p, (0, 3.0, 3.0))[:, a - lo:e - lo]
        most, at = p.max(0)
        Z = p.shape[0]
        mid = p.kthvalue(Z // 2 + 1, 0).values
        if Z % 2 == 0:
            mid = (mid + p.kthvalue(Z // 2, 0).values) / 2
        best[a:e] = at.to(torch.float32).cpu().numpy()
        w[a:e] = ((most - mid) ** 2).cpu().numpy()
        del p, most, at, mid
        if report:
            report(n, len(parts), "")
    return best, w


def spot_filter(img: np.ndarray, sigma, method: str, device) -> np.ndarray:
    out = new(img.shape, np.float32)
    if method == "DoG":
        a, b = tuple(0.8 * s for s in sigma), tuple(1.28 * s for s in sigma)
        margin, copies = int(4 * b[1] + 0.5), 5

        def f(x):
            return _gaussian(x, a) - _gaussian(x, b)
    elif method == "LoG":
        margin, copies = int(4 * sigma[1] + 0.5), 6

        def f(x):
            y = torch.zeros_like(x)
            for axis, s in enumerate(sigma):
                if s >= 0.3 or axis > 0:
                    order = [0, 0, 0]
                    order[axis] = 2
                    y -= s**2 * _gaussian(x, sigma, order)
            return y
    elif method == "wavelet":
        j = max(1, round(float(np.log2(max(2 * sigma[1], 1.0)))))
        margin, copies = 2 * (2 ** (j + 1) - 1), 7

        def f(x):
            planes, smooth = [], x
            for lev in range(j + 1):
                k = np.zeros(4 * 2**lev + 1)
                k[:: 2**lev] = np.array([1, 4, 6, 4, 1]) / 16
                nxt = smooth
                for axis in ((0, 1, 2) if sigma[0] >= 0.5 else (1, 2)):
                    nxt = _along(nxt, k, axis, mirror=True)
                planes = [*planes[-1:], smooth - nxt]
                smooth = nxt
            a, b = planes
            mag = (a * b).abs_().sqrt_()
            return torch.where((a > 0) & (b > 0), mag, -mag)
    else:
        raise ValueError(f"unknown filter '{method}'")
    for lo, hi, a_, e in _strips(img.shape, margin, copies, device):
        out[:, a_:e] = f(_send(img[:, lo:hi], device))[:, a_ - lo:e - lo].cpu().numpy()
    return out


def _bin(x, b: int):
    Z, Y, X = x.shape
    yp, xp = -(-Y // b) * b, -(-X // b) * b
    x = x.index_select(1, torch.arange(yp, device=x.device).clamp_(max=Y - 1))
    x = x.index_select(2, torch.arange(xp, device=x.device).clamp_(max=X - 1))
    return x.reshape(Z, yp // b, b, xp // b, b).mean((2, 4))


def _enlarge(x, b: int, a: int, e: int, width: int):
    """Rows a..e of a binned image at the full size, linear in Y and X (analysis._linear_axis)."""
    for axis, (start, stop) in ((1, (a, e)), (2, (0, width))):
        at = (np.arange(start, stop) + 0.5) / b - 0.5
        n = x.shape[axis]
        at = np.clip(at, 0, n - 1)
        i = np.minimum(np.floor(at).astype(np.int64), max(n - 2, 0))
        f = torch.as_tensor((at - i).astype(np.float32), device=x.device)
        f = f[None, :, None] if axis == 1 else f[None, None, :]
        i0 = torch.as_tensor(i, device=x.device)
        i1 = torch.as_tensor(np.minimum(i + 1, n - 1), device=x.device)
        x = x.index_select(axis, i0) * (1 - f) + x.index_select(axis, i1) * f
    return x


def background(img: np.ndarray, sigma, k: int, b: int, device) -> np.ndarray:
    """analysis.background (b = 1), or background_large with its binning b; k: the window in binned pixels."""
    out = new(img.shape, np.float32)
    s = (0, 0.5 * sigma[1], 0.5 * sigma[1])
    margin = int(4 * s[1] + 0.5) + 2 * (k // 2 + 1)
    for lo, hi, a, e in _strips(img.shape, (margin + 2) * b, 5, device, multiple=b):
        x = _send(img[:, lo:hi], device)
        if b > 1:
            x = _bin(x, b)
        x = _slide(-_slide(-_gaussian(x, s), k), k)
        out[:, a:e] = (x[:, a - lo:e - lo] if b == 1 else _enlarge(x, b, a - lo, e - lo, img.shape[2])).cpu().numpy()
        del x
    return out


def _log_and_roundness(x, sigma):
    """analysis._log_and_roundness_block."""
    G = _gaussian(x, sigma)
    yy = _second(G, 1).mul_(-sigma[1] ** 2)
    xx = _second(G, 2).mul_(-sigma[2] ** 2)
    xy = torch.zeros_like(G)
    xy[:, 1:-1, 1:-1] = (G[:, 2:, 2:] - G[:, 2:, :-2] - G[:, :-2, 2:] + G[:, :-2, :-2]) / 4
    xy.mul_(-sigma[1] * sigma[2])
    planar = yy + xx
    F = _second(G, 0).mul_(-sigma[0] ** 2).add_(planar) if sigma[0] >= 0.3 and G.shape[0] > 1 else planar.clone()
    del G
    d = yy.sub_(xx).mul_(0.5).square_().add_(xy.square_()).sqrt_()
    del xx, xy
    big, small = planar * 0.5 + d, planar * 0.5 - d
    return F, planar, torch.where(big > 0, small / big, torch.full_like(big, -1.0))


def _group_median(v, lab, start, count):
    """The median of the values of every label (lab sorted along with v here), as numpy gives it."""
    order = torch.argsort(v)
    order = order[torch.argsort(lab[order], stable=True)]
    s = v[order]
    return (s[start + (count - 1) // 2] + s[start + count // 2]) / 2


def multiscale_filter(img: np.ndarray, sigmas: list, bins: list, cells: np.ndarray | None, n: int, step: int, device, report=None):
    """analysis.multiscale_filter: response, scale, roundness, and per size the sample of the response the noise of
    the image is found from; with n > 0 also the noise per cell. step: the sample takes every step-th column, inside
    the cells when there are any."""
    Z, _, X = img.shape
    response, scale, roundness = new(img.shape, np.float32), new(img.shape, np.uint8), new(img.shape, np.float32)
    samples, inner = [[] for _ in sigmas], [[] for _ in sigmas]
    labs = []
    most = max(bins)
    margin = max(int(np.ceil(4 * s[1])) + 2 for s in sigmas)
    margin = -(-(margin + 2 * most) // most) * most  # whole blocks of the binned images
    keep = 0 if cells is None or not n else int(np.count_nonzero(cells)) * 4 * (len(sigmas) + 1)
    rows = int((_free(device) - 3 * keep) / (4 * 13 * Z * X)) - 2 * margin
    parts = _strips(img.shape, margin, 13, device, rows, most)
    for done, (lo, hi, a, e) in enumerate(parts):
        x = _send(img[:, lo:hi], device)
        c = None if cells is None else torch.from_numpy(np.ascontiguousarray(cells[:, a:e]).astype(np.int32, copy=False)).to(device)
        best = res = sc = rnd = None
        binned = {}
        for k, (sigma, b) in enumerate(zip(sigmas, bins, strict=True)):
            if b > 1:
                if b not in binned:
                    binned[b] = _bin(x, b)
                f, xy, r = (_enlarge(y, b, a - lo, e - lo, X) for y in
                            _log_and_roundness(binned[b], (sigma[0], sigma[1] / b, sigma[2] / b)))
            else:
                f, xy, r = (y[:, a - lo:e - lo] for y in _log_and_roundness(x, sigma))
            some = f[:, :, ::step]
            samples[k].append((some.reshape(-1) if c is None else some[c[:, :, ::step] > 0]).cpu().numpy())
            if n:
                inner[k].append(f[c > 0])
            if best is None:
                best, res, sc, rnd = xy.clone(), f.clone(), torch.zeros(f.shape, dtype=torch.uint8, device=f.device), r.clone()
            else:
                up = xy > best
                best = torch.where(up, xy, best)
                res = torch.where(up, f, res)
                sc = torch.where(up, torch.full_like(sc, k), sc)
                rnd = torch.where(up, r, rnd)
            if report:
                report(done * len(sigmas) + k + 1, len(parts) * len(sigmas), "")
        if n:
            labs.append(c[c > 0])
        response[:, a:e], scale[:, a:e], roundness[:, a:e] = res.cpu().numpy(), sc.cpu().numpy(), rnd.cpu().numpy()
        del x, c, best, res, sc, rnd, binned, f, xy, r
    per = []
    if n:
        lab = torch.cat(labs).long()
        count = torch.bincount(lab, minlength=n + 1)
        start = torch.cumsum(count, 0) - count
        there = count > 0
        for vs in inner:
            v = torch.cat(vs)
            med = torch.full((n + 1,), float("nan"), device=v.device)
            med[there] = _group_median(v, lab, start[there], count[there])
            sd = med.clone()
            sd[there] = 1.4826 * _group_median((v - med[lab]).abs(), lab, start[there], count[there])
            per.append(sd.cpu().numpy())
    out = {"response": response, "scale": scale, "roundness": roundness}
    for k, s in enumerate(samples):
        out[f"sample{k}"] = np.concatenate(s)
    if n:
        out["per_cell"] = np.stack(per)  # not a number: a cell that is not there
    return out
