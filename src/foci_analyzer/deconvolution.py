"""Deconvolution of the foci channels before the detection (an option, off by default).

The point spread function (PSF) follows from the optics: the vectorial (Richards-Wolf) model of an aberration-free
objective, for widefield, or for a confocal microscope (excitation PSF × emission PSF seen through the pinhole).
It is integrated over the camera pixel. When the sample medium has another refractive index than the immersion
(Sample medium), the spherical aberration this gives at the depth of the middle of the stack is added (the phase of
Gibson and Lanni, with a coverslip that matches the immersion), and the PSF is centered on its brightest plane. Richardson-Lucy (deconvolution_core.py) runs on the graphics card in the
networks environment when there is one, else on the CPU processor.

The choices below come from the benchmark in tools/decon_benchmark (simulated nuclei with texture, and real
widefield and confocal stacks):
- widefield, foci in a projection: 40 iterations, the height of a focus from the deconvolved image
- widefield, foci in 3D: 20 iterations (40 with pixels of 0.11 µm or less), the position from the deconvolved
  image but the height from the raw image (the deconvolved stack has many small spikes that would pass the
  threshold)
- confocal: 5 iterations (more give ringing); heights as for widefield
- single 2D images: no deconvolution (it cannot remove light from out of focus, and adds grain)
"""

from __future__ import annotations

import sys
from dataclasses import asdict, dataclass
from functools import lru_cache

import numpy as np
from scipy import special

from . import deconvolution_core as core
from . import models

MODALITIES = ("widefield", "confocal")
ITERATIONS = {("widefield", "projection"): 40, ("widefield", "3D"): 20,
              ("confocal", "projection"): 5, ("confocal", "3D"): 5}
NUMPY_MAX_VOXELS = 2**25  # per tile on the CPU processor (about 2 GB of memory in all)


@dataclass(frozen=True)
class Optics:
    modality: str  # "widefield" or "confocal"
    NA: float
    immersion_index: float
    emission: float  # µm
    excitation: float = 0.0  # µm; confocal only (0: the emission wavelength - 0.03 µm)
    pinhole: float = 1.0  # Airy units; confocal only
    sample_index: float = 0.0  # refractive index of the sample medium; 0: the same as the immersion
    depth: float = 0.0  # µm from the coverslip to the middle of the stack (used with sample_index)

    @property
    def mismatched(self) -> bool:
        return bool(self.sample_index) and abs(self.sample_index - self.immersion_index) > 1e-4

    def describe(self) -> str:
        s = f"{self.modality}, NA {self.NA:.2f}, n {self.immersion_index:.3f}, emission {self.emission * 1000:.0f} nm"
        s += f", pinhole {self.pinhole:.2f} AU" if self.modality == "confocal" else ""
        return s + (f", sample medium n {self.sample_index:.3f} at {self.depth:.1f} µm deep" if self.mismatched else "")


# How far the PSF reaches from its center (µm). Widefield: 5 µm since 2.0.0b29 (was 2.5): the rings of out-of-focus
# light reach further, and a PSF that stops short leaves them in the result (compared with Huygens on stacks of 1 µm
# steps: correlation 0.89 -> 0.95; 8 µm gave 0.96 but 10 % more time). Confocal: the pinhole stops that light.
PSF_RADIUS = {"widefield": 5.0, "confocal": 1.2}


def optics_key(optics: Optics) -> dict:
    """The optics for keys (also of deconvolutions kept on disk): without the sample medium when it matches the
    immersion, so that the keys of before it existed still hold; with the radius of the widefield PSF (it changed)."""
    out = asdict(optics)
    if not optics.mismatched:
        del out["sample_index"], out["depth"]
    if optics.modality == "widefield":
        out["psf_radius"] = PSF_RADIUS["widefield"]
    return out


FINE_PIXEL = 0.11  # µm: widefield stacks sampled this finely (about Nyquist at NA 1.4) get 40 iterations in 3D too


def iterations_for(modality: str, dimension: str, setting: int = 0, pixel_size: float | None = None) -> int:
    """The number of iterations: the setting, or 0 for the automatic choice. A widefield stack with pixels of
    0.11 µm or less holds finer detail, which 20 iterations leave blurred (on a 63×/1.40 stack with 0.10 µm
    pixels, 40 iterations came close to Huygens, 20 stayed soft): 40 in 3D as well."""
    if setting > 0:
        return int(setting)
    key = (modality, "3D" if dimension == "3D" else "projection")
    if key == ("widefield", "3D") and pixel_size is not None and 0 < pixel_size <= FINE_PIXEL:
        return ITERATIONS[("widefield", "projection")]
    return ITERATIONS[key]


# ---------------------------------------------------------------- the optics of a channel
IMMERSION_INDEX = {"oil": 1.518, "silicone": 1.406, "glycerol": 1.47, "water": 1.333, "air": 1.0}
# Sample media (Sample medium): refractive index; mounting media after curing, as their makers give it
SAMPLE_MEDIA = {"water or culture medium (1.33)": 1.333, "Fluoromount-G (1.40)": 1.40,
                "SlowFade Diamond (1.42)": 1.42, "Vectashield (1.45)": 1.45, "ProLong Gold (1.46)": 1.46,
                "ProLong Diamond (1.47)": 1.47, "Vectashield Vibrance (1.47)": 1.47, "glycerol (1.47)": 1.47,
                "Mowiol (1.49)": 1.49, "ProLong Glass (1.52)": 1.52, "SlowFade Glass (1.52)": 1.52}


def sample_index(general) -> float:
    """The refractive index of the sample medium of the settings; 0: the same as the immersion."""
    if general.medium == "other":
        return float(general.medium_index or 0.0)
    return SAMPLE_MEDIA.get(general.medium, 0.0)


def wavelength_of_color(color: str | None) -> float | None:
    """A likely emission wavelength (nm) for a channel shown in this color ("#rrggbb"), or None."""
    if not color or len(color) != 7:
        return None
    import colorsys
    r, g, b = (int(color[i:i + 2], 16) / 255 for i in (1, 3, 5))
    h, s, _ = colorsys.rgb_to_hsv(r, g, b)
    if s < 0.3:
        return None
    hue = h * 360  # red 0, yellow 60, green 120, cyan 180, blue 240, magenta 300
    points = [(0, 610), (60, 570), (120, 520), (180, 490), (240, 460), (300, 670), (360, 610)]
    hs, ws = zip(*points)
    return float(np.interp(hue, hs, ws))


ASSUMED_NA = 1.4  # when neither the file nor the settings give it: an oil objective, as usual for foci. Not from the
# pixel size: a camera can bin, a confocal zoom, so the pixel size says little about the objective


def coarse_sampling(optics: Optics, pixel_size: float, z_spacing: float, na_estimated: bool = False) -> str | None:
    """Words when the pixels or slices are more than twice as large as ideal for deconvolution (Nyquist: lateral
    emission / 4 NA, axial emission / 2 (n - sqrt(n² - NA²))): then it can put little light back. None if fine."""
    NA, n = optics.NA, optics.immersion_index
    lateral = optics.emission / (4 * NA)
    axial = optics.emission / (2 * (n - (max(n * n - NA * NA, 0.0)) ** 0.5))
    have, need = [], []
    if pixel_size > 2 * lateral:
        have.append(f"pixels of {pixel_size:.2f} µm"); need.append(f"{lateral:.2f}")
    if z_spacing > 2 * axial:
        have.append(f"slices {z_spacing:.2f} µm apart"); need.append(f"{axial:.2f}")
    if not have:
        return None
    return (f"{' and '.join(have)} are coarse for deconvolution "
            f"(ideally about {' and '.join(need)} µm at NA {NA:.2f}{', assumed' if na_estimated else ''})")


def estimated_immersion(NA: float) -> str:
    return "oil" if NA > 1.35 else "silicone" if NA > 1.25 else "water" if NA > 0.95 else "air"


def resolve(info, cal, general, fc) -> tuple[Optics | None, list[str]]:
    """The optics for deconvolving foci channel `fc`: the settings first, then the file, then estimates.
    Returns (None, [why]) when it cannot be done, else (optics, [what was estimated])."""
    ch = fc.channel - 1
    if info.slices <= 1:
        return None, ["no deconvolution: it needs a stack (a single image has no out-of-focus light to put back)"]
    if cal.unit != "µm":
        return None, ["no deconvolution: the file has no pixel size"]
    if info.z_spacing is None:
        return None, ["no deconvolution: the file has no Z spacing; enter it under Image, Z spacing"]
    f = info.optics or {}

    def per_channel(key):
        v = f.get(key) or []
        return v[ch] if ch < len(v) else None

    notes = []
    modality = general.microscope if general.microscope != "from file" else f.get("modality")
    if modality not in MODALITIES:
        return None, [("no deconvolution: the file does not say whether the microscope is widefield or confocal; "
                       "choose it under Foci (Microscope)")]
    NA = general.numerical_aperture or f.get("NA")
    if not NA:
        NA = ASSUMED_NA
        notes.append(f"NA {NA:.2f} assumed (not in the file)")
    if general.immersion != "from file":
        n = IMMERSION_INDEX[general.immersion]
    elif f.get("immersion_index"):
        n = f["immersion_index"]
    else:
        imm = estimated_immersion(NA)
        n = IMMERSION_INDEX[imm]
        notes.append(f"immersion ({imm}) estimated from the NA")
    if NA >= n:
        NA = round(0.97 * n, 2)
        notes.append(f"NA lowered to {NA:.2f} (it cannot exceed the refractive index of the immersion, {n:.3f})")
    em = fc.emission or per_channel("emission")
    if not em:
        em = wavelength_of_color((info.colors or [None] * (ch + 1))[ch] if info.colors and ch < len(info.colors) else None)
        notes.append(f"emission {em:.0f} nm estimated from the channel color" if em else
                     "emission 520 nm assumed (not in the file)")
        em = em or 520.0
    ex = per_channel("excitation") or 0.0
    pinhole = per_channel("pinhole") or 1.0
    if modality == "confocal" and not per_channel("pinhole"):
        notes.append("pinhole 1 Airy unit assumed")
    ns = sample_index(general)
    depth = 0.0
    if ns and abs(ns - n) > 1e-4:
        depth = round(general.coverslip_distance + (info.slices - 1) / 2 * cal.z_spacing, 2)
    else:
        ns = 0.0
    return Optics(modality, float(NA), float(n), float(em) / 1000, float(ex) / 1000, float(pinhole), float(ns),
                  float(depth)), notes


# ---------------------------------------------------------------- PSF
def _radial_psf(r: np.ndarray, z: np.ndarray, NA: float, n: float, wavelength: float, ns: float = 0.0,
                depth: float = 0.0) -> np.ndarray:
    """Intensity of the vectorial PSF (unpolarized light; Richards and Wolf 1959) at distances r from the axis and
    z from focus (µm); shape (len(z), len(r)). ns, depth: a sample medium of index ns, with the point `depth` µm
    below the coverslip: the phase of Gibson and Lanni, depth × (ns cos θs - n cos θ), is added (rays beyond the
    critical angle die out in the sample); z is then the movement of the stage, deeper for z > 0."""
    alpha = np.arcsin(min(NA / n, 0.999))
    k = 2 * np.pi * n / wavelength
    # Gauss-Legendre nodes over the aperture angle: about 10 per oscillation of the integrand
    waves = (k * np.abs(z).max(initial=0) * (1 - np.cos(alpha)) + k * r.max(initial=0) * np.sin(alpha)) / (2 * np.pi)
    t, w = np.polynomial.legendre.leggauss(int(min(2000, max(100, 10 * waves))))
    th = 0.5 * alpha * (t + 1)
    w = 0.5 * alpha * w
    c, s = np.cos(th), np.sin(th)
    a = (np.sqrt(c) * s * w).astype(complex)  # apodization (aplanatic) × the area element
    if ns and depth:
        cs = np.sqrt((ns ** 2 - (n * s) ** 2).astype(complex))  # ns cos θs; imaginary beyond the critical angle
        a = a * np.exp(1j * (2 * np.pi / wavelength) * depth * (cs - n * c))
    kr = k * r[:, None] * s[None]  # (r, θ)
    j0, j1, j2 = special.j0(kr), special.j1(kr), special.jv(2, kr)
    out = np.empty((len(z), len(r)))
    for i, zz in enumerate(z):
        ph = np.exp(-1j * k * zz * c)  # (θ); the sign: z > 0 is deeper, as for the aberration
        i0 = (j0 * (a * (1 + c) * ph)).sum(1)
        i1 = (j1 * (a * s * ph)).sum(1)
        i2 = (j2 * (a * (1 - c) * ph)).sum(1)
        out[i] = np.abs(i0) ** 2 + 2 * np.abs(i1) ** 2 + np.abs(i2) ** 2
    return out


def _planes(h: int, step: float, z: np.ndarray, NA, n, wavelength, ns: float = 0.0, depth: float = 0.0) -> np.ndarray:
    """The PSF on a square grid (len(z), 2h+1, 2h+1) with spacing `step`, by interpolating the radial profile."""
    yy, xx = np.mgrid[-h:h + 1, -h:h + 1] * step
    rr = np.hypot(yy, xx)
    rgrid = np.linspace(0, rr.max() + step, int(rr.max() / step * 4) + 8)
    prof = _radial_psf(rgrid, z, NA, n, wavelength, ns, depth)
    return np.stack([np.interp(rr, rgrid, p) for p in prof])


def focal_shift(optics: Optics, wavelength: float | None = None) -> float:
    """Where along z (stage movement, µm) the PSF of a mismatched sample medium is brightest: the PSF is centered
    there, so that the deconvolved stack is not shifted against the raw one. 0 without a mismatch."""
    if not optics.mismatched or not optics.depth:
        return 0.0
    wl = wavelength or optics.emission
    args = (optics.NA, optics.immersion_index, wl, optics.sample_index, optics.depth)
    span = 0.5 * optics.depth * abs(optics.immersion_index / optics.sample_index - 1) + 2.0
    zs = np.linspace(-span, span, 161)
    on_axis = _radial_psf(np.zeros(1), zs, *args)[:, 0]
    best = zs[int(np.argmax(on_axis))]
    fine = np.linspace(best - zs[1] + zs[0], best + zs[1] - zs[0], 41)
    return float(fine[int(np.argmax(_radial_psf(np.zeros(1), fine, *args)[:, 0]))])


@lru_cache(maxsize=16)
def psf(optics: Optics, pixel_size: float, z_spacing: float, slices: int) -> np.ndarray:
    """The PSF on the pixel grid of the image: lateral 2h+1 pixels (h for PSF_RADIUS: 5 µm widefield, 1.2 µm confocal),
    axial 2 × slices - 1 planes (so light from any plane of the stack reaches any other); sum 1, float32."""
    sub = 3  # computed on a grid 3 × finer and summed over each pixel (the pixel integrates the light)
    half = PSF_RADIUS["widefield" if optics.modality == "widefield" else "confocal"]
    h = max(3, int(np.ceil(half / pixel_size)))
    nz = 2 * slices - 1 if slices > 1 else 1
    z = (np.arange(nz) - (nz - 1) / 2) * (z_spacing if slices > 1 else 0.0)
    fine = pixel_size / sub
    hf = sub * h + (sub - 1) // 2  # the fine grid covers the 2h+1 pixels exactly
    NA, n = optics.NA, optics.immersion_index
    mm = (optics.sample_index, optics.depth) if optics.mismatched else (0.0, 0.0)
    z = z + focal_shift(optics)  # centered on the brightest plane (0 without a mismatch)
    if optics.modality == "confocal":
        ex = optics.excitation or optics.emission - 0.03
        em = _planes(hf, fine, z, NA, n, optics.emission, *mm)
        # the pinhole, back-projected to the sample: a disk with a radius of `pinhole` Airy units
        radius = optics.pinhole * 0.61 * optics.emission / NA
        q = int(np.ceil(radius / fine))
        dy, dx = np.mgrid[-q:q + 1, -q:q + 1] * fine
        disk = (np.hypot(dy, dx) <= radius).astype(np.float64)
        from scipy.signal import fftconvolve
        seen = np.stack([fftconvolve(p, disk, mode="same") for p in em]) if q > 0 else em
        p_fine = _planes(hf, fine, z, NA, n, ex, *mm) * seen
    else:
        p_fine = _planes(hf, fine, z, NA, n, optics.emission, *mm)
    m = 2 * h + 1
    p = p_fine.reshape(nz, m, sub, m, sub).sum(axis=(2, 4))
    return (p / p.sum()).astype(np.float32)


# ---------------------------------------------------------------- running it
def background(img: np.ndarray) -> float:
    """The constant background of the image model: the 1st percentile (the camera offset plus dark areas)."""
    v = img.ravel()
    if v.size > 2_000_000:
        v = v[:: v.size // 1_000_000]
    return float(np.percentile(v, 1))


def _torch_python() -> str:
    """The Python with PyTorch for the deconvolution (models.python_for: one that can use the graphics card goes
    first) when the graphics card may be used, else ''."""
    if not models.USE_GPU:
        return ""
    try:
        py = models.python_for("deconvolve")
    except Exception:  # noqa: BLE001
        return ""
    return py if py and models._versions_in(py).get("torch") else ""


def deconvolve(img: np.ndarray, kernel: np.ndarray, iterations: int, engine: str = "auto",
               stop=None, progress=None) -> tuple[np.ndarray, str]:
    """The deconvolved image (Z, Y, X; float32) and where it ran ("graphics card (cuda)", "CPU processor", ...).

    engine: "auto" (the networks environment when it has PyTorch, else numpy), "torch" or "numpy". stop: asked
    during the computation; True stops it (stages.Canceled). progress(done, total, text): after every iteration. Cancel in the window also ends the models process:
    that stops the computation on the graphics card, and is not a reason to start again on the CPU processor. A crash
    of that process is: PyTorch 2.15 for the CPU processor sometimes crashes in its Fourier transform on Windows."""
    from .stages import Canceled
    img = np.asarray(img, np.float32)
    bg = background(img)
    py = _torch_python() if engine in ("auto", "torch") else ""
    if py:
        try:
            out, info = models.worker(python=py).call("deconvolve", {"img": img, "psf": kernel},
                                                      {"iterations": int(iterations), "background": bg}, progress)
            dev = info.get("device", "")
            where = {"cuda": "graphics card", "mps": "graphics chip"}.get(dev, "CPU processor")
            return out["img"], f"{where} (PyTorch)"
        except ValueError as e:
            if (stop is not None and stop()) or "process stopped" in str(e):
                raise Canceled("stopped") from None
            if engine == "torch":
                raise
            print(f"deconvolution in the networks environment failed, now on the CPU processor: {e}", file=sys.stderr)
    try:
        out = core.deconvolve(img, kernel, iterations, bg, core.NumpyBackend(), NUMPY_MAX_VOXELS, progress, stop)
    except core.Canceled:
        raise Canceled("stopped") from None
    return out, "CPU processor"


# ---------------------------------------------------------------- the number of iterations
# The areas of the image the estimate deconvolves: how many, and their size in pixels. Only the brightest area asked for
# 48 to 84 iterations in three images of which the typical nucleus needs 30 (more photons carry more iterations).
ESTIMATE_PARTS = {"torch": (5, 256), "numpy": (3, 192)}


def signal_parts(stack: np.ndarray, size: int, n: int) -> list[tuple[int, int]]:
    """The top left corners (y, x) of at most n areas of size × size pixels of `stack` (Z, Y, X) with signal in its maximum
    projection, spread from the brightest to the dimmest of them."""
    mp = stack.max(axis=0).astype(np.float32)
    ny, nx = max(1, mp.shape[0] // size), max(1, mp.shape[1] // size)
    y0, x0 = max(0, (mp.shape[0] - ny * size) // 2), max(0, (mp.shape[1] - nx * size) // 2)  # the middle of the image
    at = [(y0 + i * size, x0 + j * size) for i in range(ny) for j in range(nx)]
    mean = np.array([mp[y:y + size, x:x + size].mean() for y, x in at])
    order = np.argsort(-mean, kind="stable")
    if len(at) > 2 and mean.max() > mean.min():
        # Otsu between the areas with and without signal; the logarithm, as the bright ones differ much
        v = np.log(np.maximum(mean[order], 1e-6))
        split = [k * (len(v) - k) * (v[:k].mean() - v[k:].mean()) ** 2 for k in range(1, len(v))]
        order = order[: int(np.argmax(split)) + 1]
    if len(order) > n:
        order = order[((np.arange(n) + 0.5) * len(order) / n).astype(int)]
    return [at[i] for i in order]


def estimate_iterations(stack: np.ndarray, kernel: np.ndarray, stop=None, progress=None) -> dict:
    """The best number of iterations for a stack (Z, Y, X): the median over some areas with signal (signal_parts), each by
    core.best_iterations. Returns {"best", "stopped_at", "where", "areas": the number per area}; "best" ==
    "stopped_at" == 200 means the prediction was still improving. ValueError when the noise cannot be measured."""
    py = _torch_python()
    n, size = ESTIMATE_PARTS["torch" if py else "numpy"]
    done, problem, where = [], None, ""
    for y, x in signal_parts(stack, size, n):
        try:
            best, stopped_at, where = _best_iterations(np.asarray(stack[:, y:y + size, x:x + size], np.float32), kernel, py,
                                                       stop, progress)
            done.append((best, stopped_at))
        except ValueError as e:  # an area without enough pixels to measure the noise in: the others count
            problem = e
    if not done:
        raise problem
    done.sort()
    best, stopped_at = done[(len(done) - 1) // 2]
    return {"best": best, "stopped_at": stopped_at, "where": where, "areas": [b for b, _ in done]}


def _best_iterations(part: np.ndarray, kernel: np.ndarray, py: str, stop, progress) -> tuple[int, int, str]:
    """(the best number of iterations, after how many it stopped, where it ran) for one area."""
    from .stages import Canceled
    if py:
        try:
            out, info = models.worker(python=py).call("best_iterations", {"img": part, "psf": kernel},
                                                      {"max_iterations": 200, "patience": 30}, progress)
            where = {"cuda": "graphics card", "mps": "graphics chip"}.get(info.get("device", ""), "CPU processor")
            return int(info["best"]), len(out["curve"]), f"{where} (PyTorch)"
        except ValueError as e:
            if (stop is not None and stop()) or "process stopped" in str(e):
                raise Canceled("stopped") from None
            if "noise" in str(e) or "too few pixels" in str(e):
                raise
            print(f"the estimate in the networks environment failed, now on the CPU processor: {e}", file=sys.stderr)
    try:
        r = core.best_iterations(part, kernel, core.NumpyBackend(), 200, 30, stop=stop,
                                 tick=progress and (lambda it: progress(it, 200, f"iteration {it}")))
    except core.Canceled:
        raise Canceled("stopped") from None
    return int(r["best"]), len(r["curve"]), "CPU processor"
