"""Settings: one definition for the form in the window, validation and the TOML files.

Every setting is a dataclass field made with `opt()`. Its metadata (label, help, advanced, choices, limits,
unit) is all the window needs to draw the form, so a new setting is added in one place only.
"""

from __future__ import annotations

import tomllib
from dataclasses import MISSING, asdict, dataclass, field, fields
from pathlib import Path
from typing import Any

import tomli_w


def opt(default: Any, label: str, help: str = "", *, advanced: bool = False, choices: list[str] | None = None,
        min: float | None = None, max: float | None = None, step: float | None = None, unit: str = "",
        slider: bool = False, when: dict | None = None, off_when: dict | None = None, off_note: str = "", catalog: bool = False,
        range_of: str | None = None, zero: str | None = None, group: str | None = None, link: str | None = None,
        slider_max: tuple[float, float] | None = None, log: bool = False, stack: bool = False,
        names: dict | None = None, missing: str | None = None):
    """A setting with what the window needs to show it. `help` is the context help (the ? in the form).

    `when` names settings of the same group and the values for which this one is shown; `off_when` those for
    which it is shown but grayed out (not used). `catalog`: a model
    name, chosen from the pretrained models of the network (models.CATALOG) or a model of your own.
    `range_of`: this setting is the upper end of a range whose lower end is that setting; the form shows the
    two as one slider with two ends when both are shown. `zero`: the word the form shows instead of 0 (an empty
    field means 0), for settings where 0 means automatic, none or no limit. `group`: advanced settings of one
    topic (such as deconvolution) are shown together under this subheading, after the other advanced settings.
    `link`: a web page with more about the setting, linked from its help. `slider_max`: where the slider ends, without
    and with deconvolution of the foci channels, when that is before `max` (which can be typed). `log`: the slider
    is logarithmic (every step the same percentage). `stack`: for stacks only (not shown while the image in the
    viewer is a single plane). `names`: choices that the window shows under another name than the settings file has.
    """
    meta = {"label": label, "help": help, "advanced": advanced, "choices": choices, "min": min, "max": max,
            "step": step, "unit": unit, "slider": slider, "when": when, "off_when": off_when, "off_note": off_note,
            "catalog": catalog, "range_of": range_of, "zero": zero, "group": group, "link": link,
            "slider_max": slider_max, "log": log, "stack": stack, "names": names, "missing": missing}
    return field(default=default, metadata=meta)


EDF_NAME = {"extended depth of focus": "EDF projection"}
# Sample media with their refractive index in the name (deconvolution.SAMPLE_MEDIA has the numbers)
MEDIA = ['water or culture medium (1.33)', 'Fluoromount-G (1.40)', 'SlowFade Diamond (1.42)', 'Vectashield (1.45)', 'ProLong Gold (1.46)', 'ProLong Diamond (1.47)', 'Vectashield Vibrance (1.47)', 'glycerol (1.47)', 'Mowiol (1.49)', 'ProLong Glass (1.52)', 'SlowFade Glass (1.52)']


@dataclass
class ImageSettings:
    """Image"""
    nuclei_channel: int = opt(1, "Nuclei channel", "The channel with the nuclear stain (for example DAPI). "
                              "Foci are counted per nucleus. Empty (none, 0): no nuclei channel.", min=0, zero="none")
    cell_channel: int = opt(0, "Cell channel", "A channel that shows whole cells (cytoplasm or membrane). When "
                            "set, cells are segmented instead of nuclei and foci are counted per cell. "
                            "Empty (none, 0): no cell channel. With neither channel the whole image is treated as one cell.", min=0,
                            zero="none")
    z_spacing: float = opt(0.0, "Z spacing", "The distance between the slices of a stack, for files that do not "
                           "give it (often a TIFF saved by Fiji); only shown for those. It is needed for deconvolution "
                           "and for sizes and distances in 3D. Images whose file gives the Z spacing keep their own. "
                           "Empty: equal to the pixel size.", min=0, step=0.05, unit="µm", zero="pixel size",
                           missing="z_spacing")
    xy_binning: int = opt(1, "XY binning", "Average n × n pixels before the analysis. Use it for images "
                          "sampled much finer than the foci size; it reduces noise and time.", advanced=True,
                          min=1)
    crop_border: int = opt(0, "Remove border", "Pixels removed from every image edge before the analysis, for "
                           "example a dark stitching border.", advanced=True, min=0, unit="px")


@dataclass
class SegmentationSettings:
    """Nuclei / cells"""
    method: str = opt("stardist", "Method", "How nuclei or cells are found. StarDist, Cellpose and InstanSeg "
                      "are neural networks and need the models to be installed. StarDist: nuclei, or round cells (a cell channel without a nuclei channel); fast and "
                      "robust. Cellpose: nuclei or cells, slower. InstanSeg: nuclei or cells, fast; made for "
                      "tissue as well. All three also segment stacks (see Segment in). 'threshold' smooths the image, applies an Otsu "
                      "threshold and splits touching objects on the distance map. 'labels from file' reads "
                      "label images made elsewhere.",
                      choices=["stardist", "cellpose", "instanseg", "threshold", "labels from file"])
    dimension: str = opt("2D", "Segment in", "2D segments a projection of the stack (the maximum projection, or as "
                         "chosen under Advanced, Projection to segment); the outlines then hold for all slices. This is faster and often more robust, and can be combined "
                         "with foci detection in 3D. 3D segments the stack itself: Cellpose in real 3D for "
                         "stacks of 20 slices or more; StarDist, InstanSeg and Cellpose on thinner stacks "
                         "segment every slice and link the slices where objects overlap (\"2.5D\"); "
                         "threshold works in 3D directly.", choices=["2D", "3D"])
    min_diameter: float = opt(3.0, "Smallest diameter", "Objects with a smaller diameter (of a circle with "
                              "the same area) are removed.", advanced=True, min=0, unit="µm")
    max_diameter: float = opt(50.0, "Largest diameter", "Objects with a larger diameter are removed. "
                              "Empty (no limit, 0): no upper limit.", advanced=True, min=0, unit="µm", zero="no limit")
    exclude_on_edges: bool = opt(True, "Remove objects on the image edge", "A nucleus that is cut by the image "
                                 "edge has an incomplete foci count.", advanced=True)
    projection: str = opt("automatic", "Projection to segment", "For stacks segmented in 2D: the image the nuclei "
                          "or cells are found in. max projection: the brightest value over Z. EDF projection (extended "
                          "depth of focus): every place from the slice where it is sharpest, so without most of the haze "
                          "of a widefield stack. automatic: the EDF projection for a widefield stack, the max projection "
                          "for a confocal one, for an image that was deconvolved already (decon, cmle, Huygens, ... in the "
                          "name of the file or series), when the file does not say which microscope it was (choose it under "
                          "Foci, Advanced, Microscope), and with Deconvolve before segmenting on. Image info says which "
                          "one was used. Only the outlines change: all intensities are measured in the raw image.",
                          choices=["automatic", "max projection", "extended depth of focus"], advanced=True,
                          when={"dimension": ["2D"]}, stack=True, names=EDF_NAME)
    deconvolve: bool = opt(False, "Deconvolve before segmenting", "The nuclei or cell channel is deconvolved before the nuclei "
                           "or cells are found (Richardson-Lucy with 5 iterations, few enough to keep the nuclei smooth; with "
                           "the optics of the file, or as set under Foci, Advanced, Deconvolution). It takes away "
                           "the haze around the nuclei of a widefield stack, so the outlines fit more tightly and "
                           "nuclei close together are told apart better. Only for stacks; mainly for widefield. "
                           "Only the outlines change: all intensities are measured in the raw image. View: Deconvolved "
                           "shows the result. Not with Projection to segment: EDF projection, which already leaves "
                           "out most of the haze.", stack=True, advanced=True,
                           off_when={"dimension": ["2D"], "projection": ["extended depth of focus"]},
                           off_note="Not used: the EDF projection already leaves out the haze. Set 'Projection to "
                                    "segment' to automatic or max projection to deconvolve.")
    model: str = opt("", "Model", "The pretrained model of the network, or a model of your own (the last choice). "
                     "Cellpose 3 and Cellpose 4 models run in environments of their own; models of a network that is "
                     "not installed are grayed out (install it on the Preferences page).", catalog=True,
                     when={"method": ["cellpose", "instanseg", "stardist"]})
    diameter: float = opt(0.0, "Expected diameter", "The typical diameter of the nuclei or cells. Empty (auto): Cellpose 3 "
                          "(nuclei, cyto3) estimates it first, shown under Image info; CellposeSAM (Cellpose 4) and "
                          "tissuenet see the image as it is, and when the objects they find are outside 5 to 100 µm "
                          "they segment once more for objects of about 25 µm (both said under Image info). A wrong "
                          "number misleads CellposeSAM too: leave it empty, or set the real size. Every model keeps "
                          "its own number (a model not used before starts at auto). StarDist is given the image at 0.25 µm per pixel and, when the nuclei then "
                          "come out smaller than 16 or larger than 120 pixels, at the scale where they are closest "
                          "to 40 pixels. InstanSeg is given the image at 0.5 µm per pixel, the size it is trained at; with a "
                          "number here, at the scale where the objects look like the nuclei (9 µm) or cells (15 µm) it "
                          "was trained on. Set it when the automatic choice is off.",
                          advanced=True, min=0, unit="µm", when={"method": ["cellpose", "instanseg", "stardist"]}, zero="auto")
    probability: float = opt(0.5, "Probability threshold", "Lower finds more and larger objects.",
                             advanced=True, min=0, max=1, step=0.05, when={"method": ["instanseg", "stardist"]})
    cell_probability: float = opt(0.0, "Cell probability threshold", "Cellpose: which pixels belong to an object, "
                                  "on the scale of the network (0, the Cellpose default, is a probability of 50 %). "
                                  "Lower finds more and larger objects, also faint ones; higher finds fewer and "
                                  "smaller ones. Useful values lie between about -3 and 3.", advanced=True, min=-6,
                                  max=6, step=0.5, when={"method": ["cellpose"]}, link="https://cellpose.readthedocs.io/en/latest/settings.html")
    flow_threshold: float = opt(0.4, "Flow threshold", "Cellpose: how well the shape of a found object must agree "
                                "with the flows the network predicts for it (the largest error allowed). Higher "
                                "keeps more objects, also odd-shaped ones; lower keeps only well-formed ones. 0 "
                                "keeps all. 0.4 is the Cellpose default. Not used for a stack of 20 slices or more, "
                                "which is segmented in full 3D.", advanced=True, min=0, max=3, step=0.1,
                                when={"method": ["cellpose"]}, link="https://cellpose.readthedocs.io/en/latest/settings.html")
    threshold_factor: float = opt(1.0, "Threshold", "For 'threshold': the Otsu threshold of the image times this "
                                  "factor. Higher makes the objects smaller and splits more of them; lower makes "
                                  "them larger.", advanced=True, min=0.2, max=3, step=0.05, unit="× Otsu",
                                  slider=True, when={"method": ["threshold"]})
    labels_folder: str = opt("", "Labels folder", "For 'labels from file': a folder with label images (TIFF) "
                             "that have the same name as the images.", when={"method": ["labels from file"]})


@dataclass
class FociGeneralSettings:
    """Foci"""
    dimension: str = opt("3D", "Detect foci in", "For stacks. 3D detects foci in the stack with filters that "
                         "work in X, Y and Z. A projection detects them in one plane, which is often more "
                         "reliable for thin samples and few slices. Ignored for 2D images.",
                         choices=["3D", "max projection", "extended depth of focus", "sum projection"], names=EDF_NAME)
    outside_distance: float = opt(0.0, "Cell border shift", "Moves the border within which foci count for a "
                                  "nucleus or cell. Positive: foci up to this distance outside it still count. "
                                  "Negative: the border moves inwards, so foci near the edge are left out. 0: the "
                                  "outline as found. The cell measurements themselves always use the outline as "
                                  "found.", advanced=True, min=-50, max=50, unit="µm",
                                  off_when={"whole_image": [True]})
    whole_image: bool = opt(False, "Foci in the whole image", "Every focus counts for the nearest nucleus or "
                            "cell, wherever it is (the cell border shift is then not used).", advanced=True)
    z_elongation: float = opt(2.0, "Axial elongation", "How much longer a focus is in Z than in XY because "
                              "of the microscope optics. Used for the filter size in Z (3D detection).",
                              advanced=True, min=0.5, max=10, step=0.5, unit="×")
    deconvolve: bool = opt(False, "Deconvolve the foci channels", "The foci channels are deconvolved before the foci are detected "
                           "(Richardson-Lucy, with the PSF computed from the optics in the file). It puts the "
                           "out-of-focus light back where it came from: foci stand out more against the haze of a "
                           "widefield image, and a projection of the stack is sharper. Only for stacks. Foci "
                           "Analyzer chooses the rest: widefield 40 iterations for a projection and 20 for 3D (40 with pixels of 0.11 µm or less), "
                           "confocal 5 (Estimate next to Iterations finds the number for your images). 'Detect foci on image' "
                           "chooses whether the foci are found in the deconvolved or the raw image. The intensities are always measured in the raw image. "
                           "Runs on the graphics "
                           "card when the neural networks are installed, else on the CPU processor (about a minute "
                           "per channel). Off by default: it helps most for widefield stacks with a projection, "
                           "much less for confocal images.", stack=True)
    microscope: str = opt("from file", "Microscope", "The kind of microscope, for the PSF. 'from file': as the "
                          "file says (CZI, LIF and OME-TIFF files do; plain TIFF files do not). A spinning disk "
                          "counts as confocal.", choices=["from file", "widefield", "confocal"],
                          advanced=True, when={"deconvolve": [True]}, group="Deconvolution")
    detect_on: str = opt("deconvolved", "Detect foci on image", "The image the foci are found in when the foci "
                         "channels are deconvolved. deconvolved: the positions, heights (the threshold) and extents "
                         "come from the filtered deconvolved image. deconvolved, raw heights: the positions from the "
                         "deconvolved image, the heights and extents from the raw image; deconvolution turns noise "
                         "into small spikes, which then do not pass the threshold (on test stacks in 3D this kept "
                         "the counts close to the raw ones). raw: as without deconvolution; the deconvolved image "
                         "is only there to look at. The intensities are always measured in the raw image.",
                         choices=["deconvolved", "deconvolved, raw heights", "raw"], advanced=True,
                         when={"deconvolve": [True]}, group="Deconvolution")
    iterations: int = opt(0, "Iterations", "Richardson-Lucy iterations. Empty (auto): widefield 40 for a "
                          "projection and 20 for 3D (40 with pixels of 0.11 µm or less), confocal 5. More "
                          "iterations make the image sharper, until they start to turn noise into small spikes. "
                          "Good, bright images can take many more than the automatic number. Estimate finds the "
                          "number for the image in the viewer: it sets a tenth of the photons aside, deconvolves "
                          "the rest of five small areas of the image (256 × 256 pixels, from bright to dim) "
                          "and stops where the result predicts the set-aside photons best; the middle of the five "
                          "numbers counts. That takes about 10 seconds on the graphics card and does not deconvolve the image itself. Use the same "
                          "number for all images of an experiment. A foci channel can have a number of its own "
                          "(its Iterations, under Advanced); Estimate fills those in when the channels need "
                          "clearly different numbers.", advanced=True, min=0, max=200, when={"deconvolve": [True]},
                          zero="auto", group="Deconvolution")
    numerical_aperture: float = opt(0.0, "Numerical aperture", "Of the objective, for the PSF. Empty (auto): from the file, "
                                    "or 1.40 (an oil objective) when the file does not say.", advanced=True,
                                    min=0, max=1.7, step=0.05, when={"deconvolve": [True]}, zero="auto",
                                    group="Deconvolution")
    immersion: str = opt("from file", "Immersion", "The immersion medium of the objective, for the PSF. 'from "
                         "file': as the file says, or estimated from the numerical aperture.", advanced=True,
                         choices=["from file", "oil", "silicone", "glycerol", "water", "air"],
                         when={"deconvolve": [True]}, group="Deconvolution")
    medium: str = opt("same as immersion", "Sample medium", "What the cells are in, for the PSF. When its refractive "
                      "index differs from that of the immersion (oil 1.518), the light is bent at the coverslip: the "
                      "PSF gets longer and lopsided in Z, the more so the deeper in the sample. The PSF is then made "
                      "for the middle of the stack. Most important for an oil objective on living cells in water, "
                      "less for mounting media close to oil. The numbers are the refractive indices after curing; "
                      "ProLong and Mowiol have a lower one before. 'other': enter it.",
                      choices=["same as immersion", *MEDIA, "other"], advanced=True,
                      when={"deconvolve": [True]}, group="Deconvolution")
    medium_index: float = opt(1.46, "Refractive index of the medium", "For Sample medium 'other'.", advanced=True,
                              min=1.0, max=1.7, step=0.01, when={"deconvolve": [True], "medium": ["other"]},
                              group="Deconvolution")
    coverslip_distance: float = opt(0.0, "Coverslip to first slice", "How far above the coverslip the stack starts, "
                                    "for a Sample medium other than the immersion: 0 for cells on the coverslip; more for "
                                    "an organoid or tissue that lies higher. The first slice is taken to be the one "
                                    "nearest to the coverslip.", advanced=True, min=0, step=1, unit="µm",
                                    when={"deconvolve": [True], "medium": [*MEDIA, "other"]}, group="Deconvolution")


@dataclass
class FociChannelSettings:
    """Foci channel"""
    channel: int = opt(2, "Channel", "The channel with the foci.", min=1)
    method: str = opt("watershed", "Method", "watershed: the image is filtered so that spots of the foci size "
                      "stand out, local maxima above the threshold become foci, and a seeded watershed gives "
                      "every focus its extent. multi-scale: the same at several sizes between the smallest and "
                      "the largest foci size, each focus at the size where it stands out most; for foci that "
                      "differ much in size. spotiflow: a neural network finds the spots and gives each a "
                      "probability; the extents are found in the same way.",
                      choices=["watershed", "multi-scale", "spotiflow"])
    size: float = opt(0.5, "Foci size", "Expected diameter of a focus (full width at half maximum). It sets "
                      "the filter scale and the smallest distance between two foci. Multi-scale: the range of "
                      "foci sizes, from the smallest to the largest. With Spotiflow the image is "
                      "resized for the network so that foci are about 3 pixels wide (as it was trained), and "
                      "the size of each focus is measured at this scale.", min=0.05, max=10, step=0.05,
                      unit="µm")
    size_max: float = opt(2.5, "Largest foci size", "Multi-scale: the diameter of the largest foci (full width at "
                          "half maximum). The image is filtered at sizes from the foci size up to this one, each "
                          "about 1.35 times the previous (at most 8).", min=0.05, max=10, step=0.05, unit="µm",
                          when={"method": ["multi-scale"]}, range_of="size")
    sensitivity: float = opt(8.0, "Threshold", "A local maximum is a focus when its height in the filtered "
                             "image is this many times the noise. The noise is how much the filtered image "
                             "goes up and down by chance between the foci: the typical size of those "
                             "random ups and downs inside the cells. It is measured as 1.4826 × the median "
                             "absolute deviation, which equals the standard deviation for pure noise but is "
                             "hardly raised by the foci themselves. So 8 means: 8 times higher than the "
                             "usual ups and downs. Lower finds more and fainter foci, but also more chance "
                             "peaks. Foci in a deconvolved image stand out much more from the noise, so there the threshold is "
                             "often much higher: hundreds or more to count only the bright foci. The slider is logarithmic, up to "
                             "200, or 10000 with deconvolution; higher can be typed. The viewer follows this slider directly.",
                             min=1, max=100000, step=0.1, unit="× noise", slider=True, slider_max=(200, 10000), log=True,
                             when={"method": ["watershed", "multi-scale"]})
    probability: float = opt(0.5, "Spotiflow probability", "Spots below this probability are left out.",
                             min=0, max=1, step=0.01, slider=True, when={"method": ["spotiflow"]})
    filter: str = opt("DoG", "Filter", "DoG: difference of two Gaussians around the foci size. LoG: Laplacian "
                      "of Gaussian at the foci size; slightly sharper, more sensitive to noise. wavelet: "
                      "product of two à trous wavelet planes; good for foci of mixed size on uneven "
                      "background. All work in 3D for 3D detection.", advanced=True,
                      choices=["DoG", "LoG", "wavelet"], when={"method": ["watershed"]})
    round_only: bool = opt(False, "Round foci only", "Only peaks around which the image curves down in every "
                           "direction (in XY) count. A focus does; the edge of a bright nucleus or nucleolus, or a "
                           "bright streak, curves in one direction only. Foci more than about 2.4 times as long as "
                           "wide are left out as well. The multi-scale method always does this.", advanced=True,
                           when={"method": ["watershed"]})
    extent: str = opt("half maximum", "Focus extent", "Where a focus ends: at half of its own peak height "
                      "(size does not depend on the threshold), or at the threshold.", advanced=True,
                      choices=["half maximum", "threshold"], when={"method": ["watershed"]})
    min_size: int = opt(2, "Smallest focus", "Smaller foci are removed.", advanced=True, min=1, unit="voxels")
    max_size: int = opt(9999, "Largest focus", "Larger foci are removed.", advanced=True, min=1, unit="voxels")
    threshold_scope: str = opt("per image", "Noise from", "per image: one noise value from all cells of the "
                               "image. per cell: every cell its own noise. fixed value: the same absolute "
                               "threshold for all images, which is the fair choice when conditions differ "
                               "strongly in foci numbers.", advanced=True,
                               choices=["per image", "per cell", "fixed value"],
                               when={"method": ["watershed", "multi-scale"]})
    fixed_threshold: float = opt(0.0, "Fixed threshold", "For 'fixed value': the threshold in units of the "
                                 "filtered image. The viewer shows the value that the current image uses.",
                                 advanced=True, min=0,
                                 when={"method": ["watershed", "multi-scale"], "threshold_scope": ["fixed value"]})
    emission: float = opt(0.0, "Emission wavelength", "Only used for deconvolution: the emission wavelength of "
                          "this channel, for the PSF. Empty (auto): from the file, or estimated from the channel color.",
                          advanced=True, min=0, max=1000, step=1, unit="nm", zero="auto",
                          group="Deconvolution")
    iterations: int = opt(0, "Iterations", "Only used for deconvolution: the number of iterations for this "
                          "channel. Empty: the Iterations of the deconvolution settings (for all channels). The "
                          "best number can differ per channel, with its wavelength and brightness; Estimate fills "
                          "this in when the channels need clearly different numbers. A change deconvolves only "
                          "this channel again.", advanced=True, min=0, max=200, zero="as all",
                          group="Deconvolution")
    spotiflow_model: str = opt("general", "Spotiflow model", "The pretrained Spotiflow model, or a model of your "
                               "own (the last choice: its folder). 3D models need a stack and 'Detect foci in' 3D.",
                               catalog=True, when={"method": ["spotiflow"]})


@dataclass
class ColocalizationSettings:
    """Colocalization"""
    enabled: bool = opt(True, "Colocalize foci channels", "Used when there are two or more foci channels; "
                        "every pair of channels is compared.")
    method: str = opt("overlap", "Method", "overlap: two foci colocalize when they share voxels. centroid "
                      "distance: when their centers are closer than the largest distance.",
                      choices=["overlap", "centroid distance"])
    min_overlap: int = opt(1, "Smallest overlap", advanced=True, min=1, unit="voxels", when={"method": ["overlap"]})
    max_distance: float = opt(0.3, "Largest distance", advanced=True, min=0, step=0.05, unit="µm", when={"method": ["centroid distance"]})
    chance_repeats: int = opt(10, "Chance control repeats", "The colocalization expected by chance: the foci of "
                              "the second channel are placed at random positions in the cell this many times "
                              "(empty or 0: off). The Results page shows it in gray next to the measured colocalization.",
                              advanced=True, min=0, zero="off")


@dataclass
class TimelapseSettings:
    """Time-lapse"""
    tracking: str = opt("off", "Track cells", "Follow nuclei or cells over the frames. overlap: a cell is "
                        "linked to the cell it overlaps most in the previous frame; a cell divides when two "
                        "cells overlap it that are each at least a quarter of its area. trackastra: a neural "
                        "network that also handles divisions.", choices=["off", "overlap", "trackastra"])


@dataclass
class Settings:
    image: ImageSettings = field(default_factory=ImageSettings)
    segmentation: SegmentationSettings = field(default_factory=SegmentationSettings)
    foci_general: FociGeneralSettings = field(default_factory=FociGeneralSettings)
    foci: list[FociChannelSettings] = field(default_factory=lambda: [FociChannelSettings()])
    colocalization: ColocalizationSettings = field(default_factory=ColocalizationSettings)
    timelapse: TimelapseSettings = field(default_factory=TimelapseSettings)


REPEATED = {"foci": FociChannelSettings}  # sections that are a list of the same group


def _field_schema(f) -> dict:
    default = f.default if f.default is not MISSING else None
    kind = {bool: "bool", int: "int", float: "float", str: "str"}[type(default)]
    if f.metadata.get("choices"):
        kind = "choice"
    return {"key": f.name, "type": kind, "default": default, **f.metadata}


def schema() -> list[dict]:
    """The sections and their settings, in the order of the form."""
    out = []
    for f in fields(Settings):
        cls = REPEATED.get(f.name) or f.default_factory
        out.append({"key": f.name, "title": (cls.__doc__ or f.name).strip(), "repeat": f.name in REPEATED,
                    "fields": [_field_schema(g) for g in fields(cls)]})
    return out


def _coerce(f, value):
    """The value as the type of the setting, inside its limits; ValueError when it cannot be used."""
    default, m = f.default, f.metadata
    if isinstance(default, bool):
        if not isinstance(value, bool):
            raise ValueError(f"{f.name}: expected true or false")
        return value
    if isinstance(default, (int, float)):
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(f"{f.name}: expected a number")
        value = type(default)(value)
        if m["min"] is not None and value < m["min"]:
            raise ValueError(f"{f.name}: smaller than {m['min']}")
        if m["max"] is not None and value > m["max"]:
            raise ValueError(f"{f.name}: larger than {m['max']}")
        return value
    if not isinstance(value, str):
        raise ValueError(f"{f.name}: expected text")
    if m["choices"] and value not in m["choices"]:
        raise ValueError(f"{f.name}: '{value}' is not one of {m['choices']}")
    return value


def _group_from_dict(cls, data: dict):
    known = {f.name: f for f in fields(cls)}
    return cls(**{k: _coerce(known[k], v) for k, v in (data or {}).items() if k in known})


def from_dict(data: dict) -> Settings:
    """Settings from a dictionary; missing settings get their default, unknown ones are ignored."""
    s = Settings()
    fg = data.get("foci_general")
    if isinstance(fg, dict) and "whole_image" not in fg and fg.get("outside_distance", 0) == -1:
        data = {**data, "foci_general": {**fg, "outside_distance": 0.0, "whole_image": True}}  # before 0.2: -1 meant this
    seg = data.get("segmentation")
    if isinstance(seg, dict) and "method" in seg and "projection" not in seg:  # before 2.0.0b26: always this one
        data = {**data, "segmentation": {**seg, "projection": "max projection"}}
    for f in fields(Settings):
        if f.name not in data:
            continue
        if f.name in REPEATED:
            groups = [_group_from_dict(REPEATED[f.name], d) for d in data[f.name]]
            if not groups:
                raise ValueError(f"{f.name}: at least one is needed")
            setattr(s, f.name, groups)
        else:
            setattr(s, f.name, _group_from_dict(f.default_factory, data[f.name]))
    return s


def to_dict(s: Settings) -> dict:
    return asdict(s)


def load(path: Path) -> Settings:
    return from_dict(tomllib.loads(Path(path).read_text(encoding="utf-8")))


def save(s: Settings, path: Path) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(tomli_w.dumps(to_dict(s)), encoding="utf-8")


def used(group) -> dict:
    """The settings of a group (a dataclass) that are used with its other values: without those that only apply
    to another choice (their `when` does not hold, or their `off_when` does). What a stage of the analysis depends
    on, so that changing a setting the chosen method does not use repeats nothing."""
    from dataclasses import fields as _fields
    values = {f.name: getattr(group, f.name) for f in _fields(group)}

    def holds(cond: dict | None) -> bool:
        return bool(cond) and all(values.get(k) in v for k, v in cond.items())
    return {f.name: values[f.name] for f in _fields(group)
            if (not f.metadata.get("when") or holds(f.metadata["when"])) and not holds(f.metadata.get("off_when"))}


def prepare_key(image) -> dict:
    """What preparing an image depends on (Image settings): not the nuclei and cell channel. The Z spacing only when
    it is used (see pipeline.for_image), so that the keys of before it existed still hold."""
    return {"crop_border": image.crop_border, "xy_binning": image.xy_binning} | (
        {"z_spacing": image.z_spacing} if image.z_spacing else {})


def image_key(image) -> dict:
    """The Image settings for keys and fingerprints: the Z spacing only when it is used, so that what was kept before
    it existed (segmentations, stopped analyses) is still found."""
    out = asdict(image)
    if not out["z_spacing"]:
        del out["z_spacing"]
    return out


def settings_key(s: Settings) -> dict:
    """All settings for fingerprints, with the Image settings as image_key gives them."""
    return to_dict(s) | {"image": image_key(s.image)}
