# Settings and analyzing

The left side of the **Analyze** page holds the analysis settings and the buttons that run the analysis on
all images. The middle is the [viewer](viewer.md); the right side its display and the result of the shown
image.

<figure markdown>
![The settings panel](../images/settings_panel.png){ width="300" }
</figure>

## The settings

The settings are grouped in sections: **Image**, **Nuclei / cells**, **Foci**, **Foci channels** (one group
per foci channel), **Colocalization** and **Time-lapse**. Each section shows the settings that are changed
most; the others are under **Advanced**. Every setting has a **?** that explains it. Settings that only
apply to one method (for example *Spotiflow probability*) appear only when that method is chosen.

All settings, their defaults and explanations: [All settings](../reference/settings.md).

Some things to know:

- **Nuclei channel** and **Cell channel**: with a cell channel (cytoplasm or membrane), whole cells are
  segmented and foci are counted per cell; otherwise per nucleus.
- **Model**: the pretrained model of the network, from a list. Models of a network that is not installed
  are grayed out. *Own model…* at the bottom of the list takes a model you trained yourself, with
  **Browse…**. The **?** links to the documentation of the models. See [Models](../reference/models.md).
- **Segment in** `3D` with **Detect foci in** a projection does not fit together (a focus on a projection
  has no slice); with 3D cells, the projections are grayed out and foci are detected in 3D.
- **Foci channels** and the section **Foci**: how foci are found, what *Foci size*, *Threshold*, *Spotiflow
  probability*, **Estimate** and the advanced settings do, and how to tune them: [Foci detection](foci.md).
- **Foci channels**: **Add** adds a foci channel, **Remove** takes one away. Each foci channel has its own
  color in the panel and in the viewer.

An orange dot before a setting says it was changed since the analysis that the Results page shows (usually the
latest **Analyze all images**): its results no longer fit these settings. Hover over the dot to see the value
in that analysis; a click sets the setting back to it. With the mouse on a setting that differs from its default, ↺ appears
after its name: hover over it to see the default, click it to set the setting back to the default.

The settings are remembered when you close the window.

## Settings files

**Save settings…** writes the settings to a file; **Load settings…** reads one. A results folder always
holds the `settings.toml` of its analysis, which can be loaded too: the way to repeat an analysis exactly.
The format is described at the top of [All settings](../reference/settings.md).

## Analyze this image, or all images

There are two ways to analyze, and they do different things:

| | **Analyze this image** (above the viewer) | **Analyze all images** / **This image only** / **Selected only** (bottom left) |
|---|---|---|
| What | the image in the viewer | all images of the experiment / only the image in the viewer / only the images ticked on the Experiment page ([Analyzing some of the images](experiment.md#analyzing-some-of-the-images)) |
| Result | shown in the viewer | tables in the results folder, then the Results page |
| Writes files | no | yes |

**Segment nuclei** (**Segment cells** with a cell channel; ++s++), left of **Analyze this image**, finds only
the nuclei or cells, without the foci. Use it to try the segmentation settings quickly. **Estimate** in a
foci channel works on these cells too, and **Analyze this image** afterwards does not segment again.

**Live**: after the first analysis of an image, every change of a setting analyzes it again (segments it
again, when it was segmented only).

**Visible part only** appears for images larger than 1024 × 1024 pixels, right of **Analyze this image**: the
preview then segments, deconvolves and analyzes only the part that is visible in the viewer (a dashed frame;
at least 1024 × 1024 pixels), which is much faster. It is on by default for images of 6 megapixels or more
(pixels × slices, so also for a 2048 × 2048 stack); once you switch it on or off, that choice is kept for the
next images. The nuclei or cells found are kept: as long as the segmentation settings stay the same, a part that
lies inside a part segmented before takes its cells from there instead of segmenting again (cells cut by the
edge of the new part are left out, as with *Remove objects on the image edge*). The numbers can differ a little from
those of the whole image, because the noise is estimated in that part only. **Analyze all images** always
uses whole images.

Before it starts, **Analyze all images** checks for what would make the analysis useless, and asks whether to go on
when it finds something: a network that is not installed, a labels folder that is not set, a results folder that
cannot be written, a channel used twice, and, in the first image of every condition, a channel the image does not
have, a missing pixel size, or deconvolution that is not possible (for example a TIFF that does not say whether
the microscope is widefield or confocal).

**Analyze all images** analyzes several images side by side (fewer when a neural network is used; see
[The Settings page](settings-page.md)). A progress bar shows how far it is and about how long it will still take
(from the images done so far); **Cancel** in the status bar stops it. When it is done while the window is not in
front, a short sound and a notice of the system say so (the browser asks once whether Foci Analyzer may show
notices); the same after installing or upgrading a network.

An analysis that is stopped, or that ends because the computer or the program stopped, continues where it was:
**Analyze all images** again with the same settings takes over the images that were done, and analyzes the
rest. The same with an unchanged experiment and settings: the analysis is done at once. An image is analyzed again
when its file, the settings, the version of Foci Analyzer or the cells removed by hand in it have changed.

With other foci settings (or Colocalization, Time-lapse), the nuclei or cells found by the previous analysis are used
again instead of segmenting again: that is where most of the time goes with Cellpose or StarDist. They are
found again when the file, the settings of Image or Nuclei / cells, or the network (an upgrade) change. The
deconvolution is not kept (it takes much space), so it is done again.

Two options write more files:

- **Also save label images**: the outlines of the cells and foci as label images (TIFF), for Fiji or napari.
- **Also save images with overlays (Fiji)**: every image as a TIFF that opens in Fiji with the outlines of
  the cells and foci as overlay.

After **Analyze all images**, opening an image shows its stored result at once, as long as the settings are
unchanged. An analysis with other settings does not replace the one before: that one is kept as a previous
analysis, which the [Results page](results.md#previous-analyses) can show again.

## The status bar

The bar at the bottom says what Foci Analyzer is doing, with a progress bar on its left that fills during
longer steps, and **Cancel** to stop the analysis.
