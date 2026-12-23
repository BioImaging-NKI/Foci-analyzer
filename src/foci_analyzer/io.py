"""Reading images. Every image becomes an array in the order T, C, Z, Y, X with its calibration.

TIFF (also ImageJ and OME), Zeiss CZI (every scene is an image), Leica LIF (every series is an image), Imaris IMS,
Nikon ND2 (every position is an image) and DeltaVision DV. Other microscope formats go through Bio-Formats
(bioformats.py), when it is installed.
"""

from __future__ import annotations

import re
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import tifffile

from . import bioformats


def _czi():
    try:
        from pylibCZIrw import czi
    except ImportError as e:
        raise ValueError("CZI files cannot be read on this computer (the CZI reader pylibCZIrw has no version for "
                         "it, for example an Intel Mac); export the images as TIFF") from e
    return czi

EXTENSIONS = (".tif", ".tiff", ".czi", ".lif", ".ims", ".nd2", ".dv", ".r3d", *bioformats.EXTENSIONS)
_MICRON = {"micron", "microns", "um", "µm", "μm", "\\u00b5m"}
_AXES = "TCZYX"


_DECONVOLVED = re.compile(r"decon|huygens|(?<![a-z])(?:[cqg]mle|d3d|lightning|lng)(?![a-z])", re.IGNORECASE)


@dataclass
class ImageInfo:
    path: str
    name: str
    frames: int
    channels: int
    slices: int
    height: int
    width: int
    dtype: str
    pixel_size: float | None  # XY, in `unit`; None when the file has no calibration
    z_spacing: float | None
    unit: str  # "µm" or "px"
    series: int = 0
    frame_interval: float | None = None  # seconds
    colors: list | None = None  # per channel the color the file gives it ("#rrggbb"), None for gray or unknown
    optics: dict | None = None  # the microscope as far as the file says; see `_optics` (for deconvolution)
    z_entered: bool = False  # z_spacing is not from the file but from the Image settings (pipeline.calibrated)

    def to_dict(self) -> dict:
        return asdict(self)

    @property
    def deconvolved(self) -> bool:
        """The name of the file or of the series says that the image was deconvolved (files hardly ever say it inside):
        decon(volved), the methods of Huygens (cmle, qmle, gmle), DeltaVision's _D3D, Leica's Lightning (Lng)."""
        return bool(_DECONVOLVED.search(f"{Path(self.path).name} {self.name}"))


def _to_tczyx(arr: np.ndarray, axes: str) -> np.ndarray:
    # S (samples of an RGB image) counts as channels; unnamed stack axes (I, Q) as slices
    axes = axes.replace("S", "C").replace("I", "Z").replace("Q", "Z")
    if len(set(axes)) != len(axes) or not set(axes) <= set(_AXES):
        raise ValueError(f"cannot interpret the image axes '{axes}'")
    for a in _AXES:
        if a not in axes:
            arr, axes = arr[np.newaxis], a + axes
    return np.transpose(arr, [axes.index(a) for a in _AXES])


def _info(path: Path, name: str, arr: np.ndarray, px, z, series=0, interval=None) -> ImageInfo:
    t, c, nz, h, w = arr.shape
    return ImageInfo(path=str(path), name=name, frames=t, channels=c, slices=nz, height=h, width=w,
                     dtype=str(arr.dtype), pixel_size=px or None, z_spacing=float(z) if (px and z and nz > 1) else None,
                     unit="µm" if px else "px", series=series, frame_interval=interval)


# ---- channel colors as the microscope or Fiji stored them; gray counts as no color
_NAMED = {"red": (255, 0, 0), "green": (0, 255, 0), "blue": (0, 0, 255), "cyan": (0, 255, 255),
          "magenta": (255, 0, 255), "yellow": (255, 255, 0)}


def _hex(rgb) -> str | None:
    r, g, b = (int(v) for v in rgb)
    return None if r == g == b else f"#{r:02x}{g:02x}{b:02x}"


def _colors(found: list, channels: int) -> list | None:
    out = [found[c] if c < len(found) else None for c in range(channels)]
    if channels > 1 and len(set(out)) == 1:  # every channel the same color (some LIF files: all blue): not a choice
        return None
    return out if any(out) else None


def _tiff_colors(tf, channels: int) -> list | None:
    try:
        luts = (tf.imagej_metadata or {}).get("LUTs")
        if luts is not None:
            return _colors([_hex(np.asarray(lut)[:, -1]) for lut in luts], channels)
        if tf.is_ome:
            import re
            found = []
            for m in re.finditer(r"<(?:\w+:)?Channel\b[^>]*>", tf.ome_metadata or ""):
                c = re.search(r'\bColor="(-?\d+)"', m.group(0))
                v = int(c.group(1)) & 0xFFFFFFFF if c else None  # RGBA as a signed 32-bit number
                found.append(_hex(((v >> 24) & 255, (v >> 16) & 255, (v >> 8) & 255)) if v is not None else None)
            return _colors(found, channels)
    except (ValueError, TypeError, KeyError, IndexError, AttributeError):  # colors never stop an image opening
        return None
    return None


# ---- the optics (for deconvolution): what the microscope metadata says; missing values are None
_IMMERSION = {"oil": 1.518, "water": 1.333, "glycerol": 1.47, "glyc": 1.47, "silicone": 1.406, "sil": 1.406,
              "air": 1.0, "dry": 1.0}


def _optics(modality=None, NA=None, index=None, immersion=None, objective=None, excitation=None, emission=None,
            pinhole=None, channels=1) -> dict | None:
    """The optics of an image. modality: "widefield", "confocal" or None; NA; immersion_index; objective (its
    name); per channel excitation and emission (nm) and pinhole (Airy units, confocal), None where unknown."""
    def num(v):
        try:
            f = float(v)
            return f if np.isfinite(f) and f > 0 else None
        except (TypeError, ValueError):
            return None

    def per_channel(v):
        v = list(v or [])
        return [num(v[c]) if c < len(v) else None for c in range(channels)]

    if num(index) is None and immersion:
        index = next((n for k, n in _IMMERSION.items() if k in str(immersion).lower()), None)
    out = {"modality": modality, "NA": num(NA), "immersion_index": num(index), "objective": objective or None,
           "excitation": per_channel(excitation), "emission": per_channel(emission), "pinhole": per_channel(pinhole)}
    known = [out["modality"], out["NA"], out["immersion_index"], *out["emission"]]
    return out if any(v is not None for v in known) else None


def _modality(mode) -> str | None:
    m = str(mode or "").lower().replace(" ", "").replace("-", "")
    if "widefield" in m or m == "wf":
        return "widefield"
    if "confocal" in m or "laserscanning" in m or "spinningdisk" in m:
        return "confocal"
    return None  # Airyscan, SIM, STED, ...: not modelled


def _objective_na(name: str) -> tuple[float | None, str | None]:
    """NA and immersion from an objective name such as "HC PL APO CS2 63.0x1.40 OIL" or "Plan-Apochromat 63x/1.40 Oil"."""
    import re
    m = re.search(r"\d+(?:\.\d+)?\s*[xX]\s*/?\s*(\d\.\d+)", name or "")
    imm = next((k for k in _IMMERSION if re.search(rf"\b{k}", (name or "").lower())), None)
    return (float(m.group(1)) if m else None), imm


def _local(e) -> str:
    return e.tag.rsplit("}", 1)[-1]


def _ome_image_element(xml: str, index: int):
    """(the root, the Image element number `index`) of OME-XML, or (None, None)."""
    import xml.etree.ElementTree as ET
    try:
        root = ET.fromstring(xml)
    except ET.ParseError:
        return None, None
    images = [e for e in root.iter() if _local(e) == "Image"]
    return root, images[index] if index < len(images) else None


def _ome_optics(xml: str, channels: int, index: int = 0) -> dict | None:
    """Optics from OME-XML: the objective of the image, and per channel its wavelengths and pinhole."""
    root, image = _ome_image_element(xml, index)
    if image is None:
        return None
    local = _local
    objectives = {e.get("ID"): e for e in root.iter() if local(e) == "Objective"}
    setting = next((e for e in image.iter() if local(e) == "ObjectiveSettings"), None)
    obj = objectives.get(setting.get("ID")) if setting is not None else next(iter(objectives.values()), None)
    chans = [e for e in image.iter() if local(e) == "Channel"]
    modes = {_modality(c.get("AcquisitionMode")) for c in chans} - {None}
    na = obj.get("LensNA") if obj is not None else None
    mag = obj.get("NominalMagnification") if obj is not None else None
    emission = [c.get("EmissionWavelength") for c in chans]
    pinhole = []
    for c, em in zip(chans, emission):  # OME gives the pinhole in µm (at the pinhole): in Airy units
        try:
            pinhole.append(float(c.get("PinholeSize")) / (1.22 * float(em) / 1000 / float(na) * float(mag)))
        except (TypeError, ValueError, ZeroDivisionError):
            pinhole.append(None)
    return _optics(modes.pop() if len(modes) == 1 else None, na,
                   setting.get("RefractiveIndex") if setting is not None else None,
                   obj.get("Immersion") if obj is not None else None, obj.get("Model") if obj is not None else None,
                   [c.get("ExcitationWavelength") for c in chans], emission, pinhole, channels)


def _czi_optics(md: dict, channels: int) -> dict | None:
    def as_list(v):
        return v if isinstance(v, list) else ([v] if v else [])

    info = md.get("Information") or {}
    objs = as_list(((info.get("Instrument") or {}).get("Objectives") or {}).get("Objective"))
    settings = (info.get("Image") or {}).get("ObjectiveSettings") or {}
    ref = (settings.get("ObjectiveRef") or {}).get("@Id")
    obj = next((o for o in objs if o.get("@Id") == ref), objs[0] if objs else {})
    chans = as_list((((info.get("Image") or {}).get("Dimensions") or {}).get("Channels") or {}).get("Channel"))
    modes = {_modality(c.get("AcquisitionMode")) for c in chans} - {None}
    return _optics(modes.pop() if len(modes) == 1 else None, obj.get("LensNA"),
                   obj.get("ImmersionRefractiveIndex") or settings.get("RefractiveIndex"),
                   obj.get("Immersion") or settings.get("Medium"), obj.get("@Name"),
                   [c.get("ExcitationWavelength") for c in chans], [c.get("EmissionWavelength") for c in chans],
                   [c.get("PinholeSizeAiry") for c in chans], channels)


def _lif_optics(xml, channels: int) -> dict | None:
    """Optics from the Leica XML of one image: the objective from its name, per channel (sequential settings in
    order, the active detectors of each) the detection band and the laser line below it."""
    objective = None
    for e in xml.iter("FilterSettingRecord"):
        if e.get("Attribute") == "Objective":
            objective = e.get("Variant")
            break
    na, imm = _objective_na(objective or "")
    defs = list(xml.iter("ATLConfocalSettingDefinition"))
    camera = next(iter(xml.iter("ATLCameraSettingDefinition")), None)
    if not defs and camera is None:
        return None
    if not defs:  # a widefield (camera) system
        return _optics("widefield", na or camera.get("NumericalAperture"), camera.get("RefractionIndex"), imm,
                       objective or camera.get("ObjectiveName"), channels=channels)
    seqs = defs[1:] if len(defs) > 1 else defs  # with sequential scanning the first holds the last-used setting
    excitation, emission = [], []
    for d in seqs:
        lasers = sorted(float(x.get("LaserLine")) for x in d.iter("LaserLineSetting")
                        if x.get("LaserLine") and float(x.get("IntensityDev") or 0) > 0)
        bands = {b.get("Channel"): (float(b.get("LeftWorld")), float(b.get("RightWorld")))
                 for b in d.iter("MultiBand") if b.get("LeftWorld") and b.get("RightWorld")}
        dl = d.find("DetectorList")
        for det in (dl.iter("Detector") if dl is not None else []):
            if det.get("IsActive") == "1" and det.get("Channel") in bands:
                lo, hi = bands[det.get("Channel")]
                emission.append((lo + hi) / 2)
                excitation.append(max((x for x in lasers if x < lo), default=None))
    if len(emission) != channels:  # the channels cannot be matched to the detectors
        excitation, emission = [], []
    pinhole = defs[0].get("PinholeAiry")
    return _optics("confocal", na or defs[0].get("NumericalAperture"), defs[0].get("RefractionIndex"), imm, objective,
                   excitation, emission, [pinhole] * channels, channels)


_LENGTH = {"µm": 1.0, "um": 1.0, "nm": 1e-3, "mm": 1e3, "cm": 1e4, "m": 1e6, "Å": 1e-4}
_TIME = {"s": 1.0, "ms": 1e-3, "µs": 1e-6, "us": 1e-6, "min": 60.0, "h": 3600.0}


def _ome_calibration(xml: str) -> tuple[float | None, float | None, float | None]:
    """Pixel size and Z spacing in µm and the frame interval in seconds, from the first image of OME-XML."""
    import re
    m = re.search(r"<(?:\w+:)?Pixels\b[^>]*>", xml)
    if not m:
        return None, None, None
    tag = m.group(0)

    def value(name, units, default):
        v = re.search(rf'\b{name}="([^"]+)"', tag)
        u = re.search(rf'\b{name}Unit="([^"]+)"', tag)
        try:
            return float(v.group(1)) * units[u.group(1) if u else default] if v else None
        except (ValueError, KeyError):
            return None
    return value("PhysicalSizeX", _LENGTH, "µm"), value("PhysicalSizeZ", _LENGTH, "µm"), value("TimeIncrement", _TIME, "s")


def ome_image(xml: str, index: int, channels: int):
    """Pixel size, Z spacing (µm), frame interval (s), channel colors and optics of image `index` of OME-XML (as
    Bio-Formats gives it)."""
    _, image = _ome_image_element(xml, index)
    if image is None:
        return None, None, None, None, None
    pixels = next((e for e in image if _local(e) == "Pixels"), None)
    px = z = interval = None
    found = []
    if pixels is not None:
        def value(name, units, default):
            try:
                v = pixels.get(name)
                return float(v) * units[pixels.get(f"{name}Unit") or default] if v else None
            except (ValueError, KeyError):
                return None
        px, z, interval = value("PhysicalSizeX", _LENGTH, "µm"), value("PhysicalSizeZ", _LENGTH, "µm"), \
            value("TimeIncrement", _TIME, "s")
        for ch in (e for e in pixels if _local(e) == "Channel"):
            c = ch.get("Color")
            try:
                v = int(c) & 0xFFFFFFFF  # RGBA as a signed 32-bit number
                found.append(_hex(((v >> 24) & 255, (v >> 16) & 255, (v >> 8) & 255)))
            except (TypeError, ValueError):
                found.append(None)
    colors = _colors(found, channels) if found else None
    if colors and all(c in ("#ffffff", None) for c in colors):
        colors = None
    return px, z, interval, colors, _ome_optics(xml, channels, index)


def list_series(path: str | Path) -> list[str]:
    """The names of the images in a file; one empty name for a file with a single image."""
    path = Path(path)
    ext = path.suffix.lower()
    if bioformats.handles(path):
        return bioformats.list_series(path)
    if ext == ".lif":
        import liffile
        with liffile.LifFile(path) as lif:
            return [im.path for im in _lif_images(lif)]
    if ext == ".czi":
        czi = _czi()
        with czi.open_czi(str(path)) as doc:
            scenes = sorted(doc.scenes_bounding_rectangle)
        return [f"scene {s + 1}" for s in scenes] if len(scenes) > 1 else [""]
    if ext == ".nd2":
        import nd2
        with nd2.ND2File(path) as f:
            n = f.sizes.get("P", 1)
        return [f"position {i + 1}" for i in range(n)] if n > 1 else [""]
    if ext == ".ims":
        _ims_open(path).close()  # a file that is not an Imaris file is a remark in the image list
    return [""]


def _read_tiff(path: Path):
    with tifffile.TiffFile(path) as tf:
        series = tf.series[0]
        arr = _to_tczyx(series.asarray(), series.axes)
        ij = tf.imagej_metadata or {}
        tags = tf.pages[0].tags
        px = None
        if "XResolution" in tags:
            num, den = tags["XResolution"].value
            if num and den and num != den:  # 1/1 is what programs write when there is no calibration
                px = den / num
        if str(ij.get("unit", "")).strip().lower() not in _MICRON:
            px = None
        z, interval = ij.get("spacing"), ij.get("finterval")
        if tf.is_ome and not ij:  # an OME-TIFF without ImageJ's description: the calibration from the OME data
            px, z, interval = _ome_calibration(tf.ome_metadata or "")
        info = _info(path, path.stem, arr, px, z, 0, interval)
        info.colors = _tiff_colors(tf, info.channels)
        if tf.is_ome:
            info.optics = _ome_optics(tf.ome_metadata or "", info.channels)
        return arr, info


def _read_czi(path: Path, series: int):
    czi = _czi()
    with czi.open_czi(str(path)) as doc:
        box = doc.total_bounding_box
        scenes = sorted(doc.scenes_bounding_rectangle)
        scene = scenes[series] if scenes else None
        rect = doc.scenes_bounding_rectangle[scene] if scenes else doc.total_bounding_rectangle
        nt, nc, nz = (box[a][1] - box[a][0] for a in "TCZ")
        first = doc.read(plane={"T": box["T"][0], "C": box["C"][0], "Z": box["Z"][0]}, scene=scene,
                         roi=(rect.x, rect.y, rect.w, rect.h))
        k = first.shape[-1] if first.ndim == 3 else 1  # 3 for a color (RGB) image: each color becomes a channel
        arr = np.zeros((nt, nc * k, nz, rect.h, rect.w), first.dtype)
        for t in range(nt):
            for c in range(nc):
                for z in range(nz):
                    plane = doc.read(plane={"T": box["T"][0] + t, "C": box["C"][0] + c, "Z": box["Z"][0] + z},
                                     scene=scene, roi=(rect.x, rect.y, rect.w, rect.h))
                    plane = plane.reshape(rect.h, rect.w, -1)
                    for j in range(k):  # the library gives the colors as blue, green, red
                        arr[t, c * k + j, z] = plane[..., k - 1 - j]
        try:
            items = doc.metadata["ImageDocument"]["Metadata"]["Scaling"]["Items"]["Distance"]
            scale = {d["@Id"]: float(d["Value"]) * 1e6 for d in (items if isinstance(items, list) else [items])}
        except (KeyError, TypeError, ValueError):
            scale = {}
        try:  # "#AARRGGBB" per channel
            chans = doc.metadata["ImageDocument"]["Metadata"]["DisplaySetting"]["Channels"]["Channel"]
            chans = chans if isinstance(chans, list) else [chans]
            found = [_hex(int(str(c.get("Color"))[-6:][i:i + 2], 16) for i in (0, 2, 4)) if c.get("Color") else None
                     for c in chans]
        except (KeyError, TypeError, ValueError, AttributeError):
            found = []
        if k == 3:  # a color image: its own red, green and blue
            found = ["#ff0000", "#00ff00", "#0000ff"] * nc
        try:
            optics = _czi_optics(doc.metadata["ImageDocument"]["Metadata"], nc) if k == 1 else None
        except (KeyError, TypeError, AttributeError, ValueError):
            optics = None
    name = path.stem + (f" scene {series + 1}" if len(scenes) > 1 else "")
    info = _info(path, name, arr, scale.get("X"), scale.get("Z"), series)
    info.colors = _colors(found, info.channels)
    info.optics = optics
    return arr, info


def tile_offsets(tiles: list[dict], step: float, w: int, h: int, flags: dict | None = None) -> np.ndarray:
    """(n, 2) pixel offset (x, y) of every tile of a Leica tile scan, from its stage position.

    tiles: the attributes of the Leica <Tile> elements (FieldX, FieldY: place in the grid; PosX, PosY: stage position
    in m). step: the size of a pixel in µm. flags: Leica's FlipX, FlipY and SwapXY (True or False) of the scan: X and Y
    swapped, then X and/or Y negated. The image then runs along X and Y (checked against Fiji's stitching of a Leica
    tile scan with all flags off). Without stage positions the tiles go on the grid, without overlap."""
    f = flags or {}
    try:
        pos = np.array([[float(t["PosX"]), float(t["PosY"])] for t in tiles]) * 1e6 / step
    except (KeyError, TypeError, ValueError):
        pos = None
    if pos is None or not np.isfinite(pos).all():
        out = np.array([[float(t.get("FieldX", 0)) * w, float(t.get("FieldY", 0)) * h] for t in tiles])
    else:
        if f.get("SwapXY"):
            pos = pos[:, ::-1]
        out = pos * (-1 if f.get("FlipX") else 1, -1 if f.get("FlipY") else 1)
    return np.rint(out - out.min(axis=0)).astype(int)


def _lif_images(lif) -> list:
    """The images of a .lif file, in file order, without the raw data that are not plain images (FLIM decays)."""
    return [im for im in lif.images if set(im.dims) <= set("TMCZYX")]


def _read_lif(path: Path, series: int):
    import liffile
    with liffile.LifFile(path) as lif:
        im = _lif_images(lif)[series]
        data = np.asarray(im.asarray())
        coords, scan, name, xml, axes = im.coords, im.tilescan, im.path, im.xml_element, "".join(im.dims)
    for a in "TMCZ":
        if a not in axes:
            data, axes = data[np.newaxis], a + axes
    data = np.transpose(data, [axes.index(a) for a in "TMCZYX"])
    nt, nm, nc, nz, h, w = data.shape
    step = {a: abs(float(np.mean(np.diff(v)))) for a, v in coords.items() if a in "XZT" and len(v) > 1}
    px = step["X"] * 1e6 if step.get("X") else None
    if nm > 1:  # a tile scan: every tile where the stage was (a later tile covers the overlap of an earlier one)
        if scan is not None and len(scan.tiles) == nm:
            tiles = [{"FieldX": t["field_x"], "FieldY": t["field_y"], "PosX": t["pos_x"], "PosY": t["pos_y"]}
                     for t in scan.tiles]
            flags = {"FlipX": scan.flip_x, "FlipY": scan.flip_y, "SwapXY": scan.swap_xy}
        else:
            tiles, flags = [{"FieldX": i, "FieldY": 0} for i in range(nm)], None
        offsets = tile_offsets(tiles, px or 1.0, w, h, flags)
        arr = np.zeros((nt, nc, nz, int(offsets[:, 1].max()) + h, int(offsets[:, 0].max()) + w), data.dtype)
        for m, (ox, oy) in enumerate(offsets):
            arr[..., oy:oy + h, ox:ox + w] = data[:, m]
    else:
        arr = data[:, 0]
    info = _info(path, f"{path.stem} {name}", arr, px, step["Z"] * 1e6 if step.get("Z") else None, series,
                 step.get("T"))
    try:  # the LUT names of the channels of this image
        found = [_hex(_NAMED[lut]) if (lut := ch.get("LUTName", "").lower()) in _NAMED else None
                 for ch in xml.iter("ChannelDescription")]
        info.colors = _colors(found, info.channels)
    except AttributeError:
        pass
    try:
        info.optics = _lif_optics(xml, info.channels)
    except (AttributeError, TypeError, ValueError):
        info.optics = None
    return arr, info


def _num(v) -> float | None:
    try:
        f = float(v)
        return f if np.isfinite(f) else None
    except (TypeError, ValueError):
        return None


# ---- Imaris (.ims): HDF5. DataSet/ResolutionLevel 0/TimePoint t/Channel c/Data (Z, Y, X, padded to whole blocks),
# the description in DataSetInfo (its attributes are arrays of single characters)
def _ims_open(path: Path):
    import h5py
    try:
        f = h5py.File(path, "r")
    except OSError as e:
        raise ValueError(f"not an Imaris file that can be read ({e})") from e
    if "DataSet" not in f or "DataSetInfo" not in f:
        f.close()
        raise ValueError("not an Imaris file (no DataSet)")
    return f


def _ims_attrs(group) -> dict[str, str]:
    out = {}
    for k, v in group.attrs.items():
        a = np.asarray(v).ravel()
        try:
            out[k] = bytes(a).decode("utf-8", "replace") if a.dtype.kind == "S" else str(a[0])
        except (TypeError, ValueError, IndexError):
            pass
    return out


def _ims_modality(v: str) -> str | None:
    m = v.lower().replace(" ", "")
    if "wf" in m or "widefield" in m:  # Huygens: IncohWFMicr; Imaris: Wide Field
        return "widefield"
    if "conf" in m or "nipkow" in m or "spinning" in m:
        return "confocal"
    return None


def _read_ims(path: Path):
    from datetime import datetime
    with _ims_open(path) as f:
        level = f["DataSet/ResolutionLevel 0"]
        times = sorted(level, key=lambda k: int(k.split()[-1]))
        chans = sorted(level[times[0]], key=lambda k: int(k.split()[-1]))
        meta = f["DataSetInfo"]
        image = _ims_attrs(meta["Image"]) if "Image" in meta else {}
        first = level[times[0]][chans[0]]
        a = _ims_attrs(first)
        shape = first["Data"].shape
        nz, h, w = (int(_num(a.get(k)) or _num(image.get(k[-1])) or n)
                    for k, n in zip(("ImageSizeZ", "ImageSizeY", "ImageSizeX"), shape))
        arr = np.zeros((len(times), len(chans), nz, h, w), first["Data"].dtype)
        for t, tk in enumerate(times):
            for c, ck in enumerate(chans):
                arr[t, c] = level[tk][ck]["Data"][:nz, :h, :w]  # without the padding of the blocks
        ext = [_num(image.get(k)) for k in ("ExtMin0", "ExtMax0", "ExtMin2", "ExtMax2")]
        px = (ext[1] - ext[0]) / w if None not in ext[:2] else None
        z = (ext[3] - ext[2]) / nz if None not in ext[2:] else None
        unit = str(image.get("Unit", "um")).strip()
        if unit.lower() not in _MICRON:
            k = _LENGTH.get(unit)
            px, z = (px * k if px else None, z * k if z else None) if k else (None, None)
        tinfo = _ims_attrs(meta["TimeInfo"]) if "TimeInfo" in meta else {}
        stamps = []
        for i in range(1, len(times) + 1):
            try:
                stamps.append(datetime.fromisoformat(tinfo.get(f"TimePoint{i}", "").strip().replace(" ", "T")))
            except ValueError:
                break
        interval = ((stamps[-1] - stamps[0]).total_seconds() / (len(stamps) - 1) or None) if len(stamps) > 1 else None
        cinfo = [_ims_attrs(meta[f"Channel {c}"]) if f"Channel {c}" in meta else {} for c in range(len(chans))]
        ics = _ims_attrs(meta["ICS"]) if "ICS" in meta else {}
    info = _info(path, path.stem, arr, px if px and px > 0 else None, z if z and z > 0 else None, 0, interval)
    found = []
    for ci in cinfo:
        try:
            rgb = [float(v) for v in ci.get("Color", "").split()[:3]]
            found.append(_hex([round(255 * min(1.0, max(0.0, v))) for v in rgb]) if len(rgb) == 3 else None)
        except ValueError:
            found.append(None)
    info.colors = _colors(found, info.channels)
    modes = {_ims_modality(ci.get("SensorType") or ci.get("MicroscopeMode") or "") for ci in cinfo} - {None}
    info.optics = _optics(modes.pop() if len(modes) == 1 else None, image.get("NumericalAperture"),
                          ics.get("Refraction index of design medium") or image.get("LensRefractiveIndex"), None,
                          image.get("ObjectiveName") or image.get("Objective"),
                          [ci.get("LSMExcitationWavelength") for ci in cinfo],
                          [ci.get("LSMEmissionWavelength") for ci in cinfo], None, info.channels)
    return arr, info


# ---- Nikon ND2 (the nd2 package): every position (P) is an image
def _read_nd2(path: Path, series: int):
    import nd2
    with nd2.ND2File(path) as f:
        sizes = dict(f.sizes)
        axes = "".join(sizes)
        if "P" in axes:  # only the frames of this position
            data = np.asarray(np.take(f.to_dask(), series, axis=axes.index("P")))
            axes = axes.replace("P", "")
        else:
            data = np.asarray(f.asarray())
        arr = _to_tczyx(data, axes)
        vs = f.voxel_size()
        chans = list(getattr(f.metadata, "channels", None) or [])
        interval = None
        for loop in f.experiment or []:
            if getattr(loop, "type", "") == "TimeLoop":
                period = getattr(loop.parameters, "periodMs", None)
                interval = float(period) / 1000 if period else None
    n = sizes.get("P", 1)
    calibrated = bool(chans) and vs.x and vs.x != 1
    info = _info(path, path.stem + (f" position {series + 1}" if n > 1 else ""), arr,
                 vs.x if calibrated else None, vs.z, series, interval)
    found, ex, em, ph, modes = [], [], [], [], set()
    na = index = objective = None
    for ch in chans:
        try:
            rgb = int(ch.channel.colorRGB)  # 0x00BBGGRR
            found.append(_hex((rgb & 255, (rgb >> 8) & 255, (rgb >> 16) & 255)))
        except (AttributeError, TypeError, ValueError):
            found.append(None)
        mic = getattr(ch, "microscope", None)
        flags = [str(x).lower() for x in (getattr(mic, "modalityFlags", None) or [])]
        modes.add("confocal" if any("confocal" in x for x in flags)
                  else "widefield" if any("widefield" in x for x in flags) else None)
        na = na or getattr(mic, "objectiveNumericalAperture", None)
        index = index or getattr(mic, "immersionRefractiveIndex", None)
        objective = objective or getattr(mic, "objectiveName", None)
        ex.append(getattr(ch.channel, "excitationLambdaNm", None))
        em.append(getattr(ch.channel, "emissionLambdaNm", None))
        try:  # the pinhole (µm, at the pinhole) in Airy units
            ph.append(float(mic.pinholeDiameterUm)
                      / (1.22 * float(em[-1]) / 1000 / float(na) * float(mic.objectiveMagnification)))
        except (AttributeError, TypeError, ValueError, ZeroDivisionError):
            ph.append(None)
    info.colors = _colors(found, info.channels)
    modes -= {None}
    info.optics = _optics(modes.pop() if len(modes) == 1 else None, na, index, objective, objective, ex, em, ph,
                          info.channels)
    return arr, info


# ---- DeltaVision (.dv, .r3d; the mrc package): a widefield microscope
def _read_dv(path: Path):
    import mrc
    with mrc.DVFile(path) as f:
        sizes = f.sizes  # asarray() drops axes of size 1
        arr = _to_tczyx(np.asarray(f.asarray()).reshape([sizes[a] for a in f.axes]), f.axes)
        vs, lens, md = f.voxel_size, f.lens, f.metadata
    ext = md.get("extended_header") or {}
    head = md.get("header") or {}
    t, c = arr.shape[:2]
    interval = None
    if t > 1:
        try:
            interval = (ext[f"T{t - 1}C0Z0"]["timeStampSeconds"] - ext["T0C0Z0"]["timeStampSeconds"]) / (t - 1) or None
        except (KeyError, TypeError):
            pass
    info = _info(path, path.stem, arr, vs.x or None, vs.z, 0, interval)
    ex = [(ext.get(f"T0C{i}Z0") or {}).get("exWavelen") for i in range(c)]
    em = [(ext.get(f"T0C{i}Z0") or {}).get("emWavelen") or head.get(f"wave{i + 1}") for i in range(c)]
    na, imm = _objective_na(str(lens or ""))
    info.optics = _optics("widefield", na, None, imm, str(lens) if lens else None, ex, em, None, c)
    return arr, info


def read_image(path: str | Path, series: int = 0) -> tuple[np.ndarray, ImageInfo]:
    """The pixels (T, C, Z, Y, X) and the description of an image file."""
    path = Path(path)
    ext = path.suffix.lower()
    if ext == ".czi":
        return _read_czi(path, series)
    if ext == ".lif":
        return _read_lif(path, series)
    if ext == ".ims":
        return _read_ims(path)
    if ext == ".nd2":
        return _read_nd2(path, series)
    if ext in (".dv", ".r3d"):
        return _read_dv(path)
    if bioformats.handles(path):
        return bioformats.read_image(path, series)
    return _read_tiff(path)
