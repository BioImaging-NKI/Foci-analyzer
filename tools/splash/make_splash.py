"""The picture of the starting window (src/foci_analyzer/static/splash.jpg): one image cut into slanted strips that
show the analysis from left to right: raw, filtered, nuclei, foci.

The image is made up here (nuclei with chromatin texture and foci, blurred and noisy as on a widefield
microscope), so no real data is published, and analyzed by Foci Analyzer itself (threshold segmentation, DoG).
Another image can be used instead: a 2-channel TIFF, nuclei first, foci second.

    uv run python tools/splash/make_splash.py [--image nuclei_foci.tif --pixel-size 0.1] [--seed 3]
"""

import argparse
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image, ImageDraw
from scipy import ndimage as ndi
from skimage import measure

from foci_analyzer import config, pipeline
from foci_analyzer.io import ImageInfo
from foci_analyzer.stages import StageCache

OUT = Path(__file__).resolve().parents[2] / "src" / "foci_analyzer" / "static" / "splash.jpg"
W, H = 1520, 920  # twice the window (760 × 460), for sharp screens
PX = 0.065  # µm per pixel: a 100× widefield camera
NUCLEUS = (0.30, 0.55, 1.00)  # the colors: nuclei blue, foci green
FOCI = (0.35, 1.00, 0.35)
FOUND = (255, 60, 170, 255)  # the foci found: magenta, as the cross hairs of the logo, to stand out


def field(rng, shape, sigma):
    f = ndi.gaussian_filter(rng.standard_normal(shape).astype(np.float32), sigma)
    return f / f.std()


def synthetic(seed: int) -> np.ndarray:
    """Nuclei (channel 1) and foci (channel 2), (2, 1, H, W) uint16 (C, Z, Y, X)."""
    rng = np.random.default_rng(seed)
    y, x = np.mgrid[:H, :W].astype(np.float32)
    nuc, foc, masks = np.zeros((H, W), np.float32), np.zeros((H, W), np.float32), np.zeros((H, W), np.int32)
    centres = []
    for _ in range(20000):  # nuclei that do not overlap, some cut by the edge
        if len(centres) >= 24:
            break
        r = rng.uniform(5.5, 8.0) / PX  # µm radius
        cy, cx = rng.uniform(-0.2 * r, H + 0.2 * r), rng.uniform(-0.2 * r, W + 0.2 * r)
        if any(np.hypot(cy - a, cx - b) < (r + q) * 0.98 for a, b, q in centres):
            continue
        centres.append((cy, cx, r))
    tex_fine, tex_coarse = field(rng, (H, W), 2.5), field(rng, (H, W), 9)
    for n, (cy, cx, r) in enumerate(centres, 1):
        ang, ecc = rng.uniform(0, np.pi), rng.uniform(0.72, 0.95)
        dy, dx = y - cy, x - cx
        u = (dx * np.cos(ang) + dy * np.sin(ang)) / r
        v = (-dx * np.sin(ang) + dy * np.cos(ang)) / (r * ecc)
        theta = np.arctan2(v, u)
        wobble = 1 + sum(rng.normal(0, 0.035 / k) * np.cos(k * theta + rng.uniform(0, 6.3)) for k in range(2, 6))
        d = np.hypot(u, v) / wobble
        inside = d < 1
        masks[inside & (masks == 0)] = n
        # chromatin: textured, a little brighter at the rim, darker nucleoli
        bright = rng.lognormal(0, 0.18)
        chrom = np.exp((0.35 * tex_fine + 0.25 * tex_coarse) * np.clip(1.3 - d, 0.3, 1)) * (0.85 + 0.25 * d**4)
        for _ in range(rng.integers(1, 4)):
            a, rr = rng.uniform(0, 6.3), rng.uniform(0, 0.3)
            ny, nx, ns = cy + rr * r * np.sin(a), cx + rr * r * np.cos(a), rng.uniform(0.08, 0.16) * r
            chrom *= 1 - 0.35 * np.exp(-((y - ny) ** 2 + (x - nx) ** 2) / (2 * ns**2))
        edge = 1 / (1 + np.exp(np.clip((d - 1) * 40, -50, 50)))  # a soft edge
        nuc += 900 * bright * chrom * edge
        # foci: a few to many per nucleus, of different brightness and size
        k = int(rng.choice([rng.integers(3, 12), rng.integers(15, 45), rng.integers(50, 110)], p=[0.35, 0.4, 0.25]))
        foc += 90 * edge * np.exp(0.2 * tex_coarse)  # the faint stain of the whole nucleus
        for _ in range(k):
            a, rr = rng.uniform(0, 6.3), np.sqrt(rng.uniform(0, 0.85))
            fy = cy + rr * r * (np.sin(a) * np.cos(ang) + np.cos(a) * np.sin(ang) * ecc)
            fx = cx + rr * r * (np.cos(a) * np.cos(ang) - np.sin(a) * np.sin(ang) * ecc)
            s, e, t = rng.uniform(0.08, 0.2) / PX, rng.uniform(1, 1.7), rng.uniform(0, np.pi)  # some elongated
            box = (slice(max(0, int(fy - 6 * s)), int(fy + 6 * s) + 1), slice(max(0, int(fx - 6 * s)), int(fx + 6 * s) + 1))
            py, px = y[box] - fy, x[box] - fx
            a2, b2 = (px * np.cos(t) + py * np.sin(t)) / e, -px * np.sin(t) + py * np.cos(t)
            foc[box] += 1400 * rng.lognormal(0, 0.55) * np.exp(-(a2**2 + b2**2) / (2 * s**2))
    # widefield: the optics blur, plus haze from the planes above and below
    psf = 0.11 / PX
    nuc = ndi.gaussian_filter(nuc, psf) * 0.8 + ndi.gaussian_filter(nuc, 12 * psf) * 0.35
    foc = ndi.gaussian_filter(foc, psf) * 0.8 + ndi.gaussian_filter(foc, 10 * psf) * 0.3
    cyto = ndi.gaussian_filter((masks > 0).astype(np.float32), 25) * 25  # a little light around the nuclei
    data = np.stack([nuc + 40, foc + cyto + 30])
    data = rng.poisson(np.clip(data, 0, None)) + rng.normal(100, 3, data.shape)
    return np.clip(data, 0, 65535).astype(np.uint16)[:, None]


def analyze(data: np.ndarray):
    info = ImageInfo("splash.tif", "splash", 1, 2, 1, data.shape[-2], data.shape[-1], "uint16", PX, None, "µm")
    s = config.Settings()
    s.segmentation.method, s.segmentation.exclude_on_edges = "threshold", False
    s.foci = [config.FociChannelSettings(channel=2)]
    s.foci[0].size = 0.25
    return pipeline.analyze_frame(StageCache(), "splash", data, info, s)


def contrast(a: np.ndarray, lo_pct=0.5, hi_pct=99.7) -> np.ndarray:
    lo, hi = np.percentile(a, [lo_pct, hi_pct])
    return np.clip((a - lo) / (hi - lo), 0, 1)


def composite(*layers) -> np.ndarray:
    rgb = sum(np.asarray(c, np.float32)[None, None] * a[..., None] for a, c in layers)
    return np.clip(rgb, 0, 1)


def outlines(rgb: np.ndarray, labels: np.ndarray, color, width: float, fill=None, halo=1.6) -> np.ndarray:
    """Draws the label outlines (anti-aliased: drawn at 3×, then reduced). `fill` a color, or a list: one per object."""
    k = 3
    im = Image.fromarray((rgb * 255).astype(np.uint8)).resize((W * k, H * k), Image.NEAREST)
    over = Image.new("RGBA", im.size, (0, 0, 0, 0))
    draw = ImageDraw.Draw(over)
    for i, region in enumerate(measure.regionprops(labels)):
        sub = np.pad(region.image, 1)
        for c in measure.find_contours(sub.astype(np.float32), 0.5):
            pts = [((p[1] + region.bbox[1] - 1 + 0.5) * k, (p[0] + region.bbox[0] - 1 + 0.5) * k) for p in c]
            if len(pts) > 2:
                if fill:
                    draw.polygon(pts, fill=fill[i * 3 % len(fill)] if isinstance(fill, list) else fill)
                draw.line(pts + pts[:1], fill=(0, 0, 0, 150), width=int((width + halo) * k), joint="curve")
                draw.line(pts + pts[:1], fill=color, width=int(width * k), joint="curve")
    im = Image.alpha_composite(im.convert("RGBA"), over).resize((W, H), Image.LANCZOS)
    return np.asarray(im.convert("RGB"), np.float32) / 255


def spots(rgb: np.ndarray, labels: np.ndarray, color) -> np.ndarray:
    """Every object as a solid ellipse of its shape, at least 9 pixels across, with a thin dark edge."""
    k = 3
    im = Image.fromarray((rgb * 255).astype(np.uint8)).resize((W * k, H * k), Image.NEAREST)
    over = Image.new("RGBA", im.size, (0, 0, 0, 0))
    draw = ImageDraw.Draw(over)
    for r in measure.regionprops(labels):
        cy, cx = r.centroid
        a, b = max(4.5, r.axis_major_length / 2 + 1.5), max(4.5, r.axis_minor_length / 2 + 1.5)
        t = np.linspace(0, 2 * np.pi, 24, endpoint=False)
        ca, sa = np.cos(r.orientation), np.sin(r.orientation)  # orientation: from the row axis
        pts = [((cx + a * np.cos(u) * sa + b * np.sin(u) * ca + 0.5) * k, (cy + a * np.cos(u) * ca - b * np.sin(u) * sa + 0.5) * k)
               for u in t]
        draw.polygon(pts, fill=color, outline=(0, 0, 0, 200), width=k)
    im = Image.alpha_composite(im.convert("RGBA"), over).resize((W, H), Image.LANCZOS)
    return np.asarray(im.convert("RGB"), np.float32) / 255


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--image", help="a 2-channel TIFF (nuclei, foci; the top left 1520 × 920 pixels) instead of the made-up one")
    ap.add_argument("--pixel-size", type=float, default=0.065)
    ap.add_argument("--seed", type=int, default=3)
    ap.add_argument("--out", default=str(OUT))
    global PX
    a = ap.parse_args()
    PX = a.pixel_size
    if a.image:
        img = tifffile.imread(a.image)
        if img.ndim != 3 or img.shape[0] != 2 or img.shape[1] < H or img.shape[2] < W:
            raise SystemExit(f"--image: 2 channels (nuclei, foci) of at least {W} × {H} pixels; this one is {img.shape}")
        data = img[None, :, :H, :W].astype(np.uint16).transpose(1, 0, 2, 3)
    else:
        data = synthetic(a.seed)
    r = analyze(data)
    ch = r.channels[0]
    print(f"{len(r.cells)} cells, {len(ch.kept)} foci")
    b = r.border
    nuc = data[0, 0].astype(np.float32)
    foc = data[1, 0].astype(np.float32)
    labels = np.zeros((H, W), np.int32)
    labels[b:H - b, b:W - b] = r.labels[0]  # the analysis leaves out a border of `b` pixels
    flabels = np.zeros((H, W), np.int32)
    flabels[b:H - b, b:W - b] = ch.labels[0] if ch.labels.ndim == 3 else ch.labels
    filt, div = ch.filtered
    pct = np.zeros((H, W), np.float32)
    pct[b:H - b, b:W - b] = np.squeeze(filt) / div / ch.threshold * 100

    raw = composite((contrast(nuc) ** 0.8, NUCLEUS), (contrast(foc, 1, 99.9) ** 0.9, FOCI))
    filtered = composite((0.4 * contrast(nuc) ** 0.8, NUCLEUS), (np.clip(pct / 300, 0, 1), FOCI))
    # the nuclei strip: every nucleus tinted (as the label image), the foci strip: outlines only
    tints = [(255, 95, 150, 105), (255, 170, 60, 105), (130, 230, 90, 105), (80, 180, 255, 105), (190, 130, 255, 105),
             (255, 225, 80, 105), (60, 225, 200, 105)]
    gray = np.repeat((0.75 * contrast(nuc) ** 0.8)[..., None], 3, -1)  # the nuclei channel alone
    nuclei = outlines(gray, labels, (255, 255, 255, 230), 2.2, fill=tints)
    # the foci strip: the nuclei dimmed, the foci found on top, solid and a little larger (seen at a glance)
    dim = composite((0.55 * contrast(nuc) ** 0.8, NUCLEUS), (0.35 * contrast(foc, 1, 99.9) ** 0.9, FOCI))
    cells = outlines(dim, labels, (255, 255, 255, 200), 2.0)
    foci = spots(cells, flabels, FOUND)
    # slanted strips: raw | filtered | nuclei | foci, with a thin light line between them
    yy, xx = np.mgrid[:H, :W].astype(np.float32)
    slant = 0.32  # the strips lean right
    pos = (xx + (H - yy) * slant) / (W + H * slant)
    edges = [0.27, 0.49, 0.71]
    which = np.digitize(pos, edges)
    out = np.choose(which[..., None].repeat(3, -1), [raw, filtered, nuclei, foci])
    line = np.zeros((H, W), np.float32)
    for e in edges:
        dist = np.abs(pos - e) * (W + H * slant) / np.hypot(1, slant)
        line = np.maximum(line, np.clip(1.6 - dist, 0, 1))
    out = out * (1 - 0.8 * line[..., None]) + 0.8 * line[..., None]
    Image.fromarray((out * 255).astype(np.uint8)).save(a.out, quality=86, optimize=True, progressive=True)
    print("written", a.out, Path(a.out).stat().st_size // 1024, "kB; strip edges at", edges)


if __name__ == "__main__":
    main()
