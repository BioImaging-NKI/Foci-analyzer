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
- **Z spacing** (Image) only appears for a stack whose file does not give the distance between its slices: see
  [Stacks without a Z spacing](experiment.md#stacks-without-a-z-spacing).
- **Model**: the pretrained model of the network, from a list. Models of a network that is not installed
  are grayed out. *Own model…* at the bottom of the list takes a model you trained yourself, with
  **Browse…**. The **?** links to the documentation of the models. See [Models](../reference/models.md).
- **Segment in** `3D` with **Detect foci in** a projection does not fit together (a focus on a projection
  has no slice); with 3D cells, the projections are grayed out and foci are detected in 3D.
- **Projection to segment** (Nuclei / cells, Advanced; for stacks with *Segment in* `2D`): the nuclei or cells
  are found on the `max projection` of the stack, or on the `EDF projection` (extended depth of focus), where every
  pixel comes from the slice where the image is sharpest. The latter leaves out most of the haze of a widefield
  stack, so nuclei close together are easier to tell apart. `automatic` (the default) takes the EDF projection for a
  widefield stack and the max projection for a confocal one, per image, as the file says which microscope it was. It
  also takes the max projection when the file does not say it, when the image was deconvolved already (seen from the
  name of the file or series: *decon*, *cmle*, *Huygens* and the like), and when *Deconvolve before segmenting* is on.
  *Image info* says which projection was used, and why. With the `EDF projection` chosen, *Deconvolve before
  segmenting* is grayed out and not used: it adds nothing (on two widefield stacks of DAPI it gave about the same
  nuclei, 3 to 7 % smaller).
- **Deconvolve before segmenting** (Nuclei / cells, Advanced; off by default): the nuclei or cell channel of a
  stack is deconvolved before the nuclei or cells are found, with 5 iterations: more brings out the texture
  inside the nuclei, which makes their outlines worse. **Deconvolved** in the viewer shows the result. In a
  widefield stack the haze around the nuclei is then gone, so the outlines fit more tightly and nuclei close
  together are told apart better. It works with the `max projection` (also that of `automatic`) and with *Segment in* `3D`. Check a few images with and without it.
  The optics come from the file, or from *Microscope*, *Numerical aperture* and *Immersion* under
  Foci, Advanced, Deconvolution (shown when *Deconvolve the foci channels* is on). Only the outlines change:
  the intensities are measured in the raw image. The deconvolution is kept like that of the foci channels, so
  it is not repeated.
- **Foci channels** and the section **Foci**: how foci are found, what *Foci size*, *Threshold*, *Spotiflow
  probability*, **Estimate** and the advanced settings do, and how to tune them: [Foci detection](foci.md).
- **Foci channels**: **Add** adds a foci channel, **Remove** takes one away. Each foci channel has its own
  color in the panel and in the viewer.

Two marks compare a setting with two different things:

- An **orange dot** before a setting: it was changed since the analysis that the Results page shows (usually the
  latest **Analyze all images**), so its results no longer fit these settings. Hover over the dot to see the
  value in that analysis; a click sets the setting back to it. While there are dots, a line above the settings
  says so, with **Set all back**: all settings as in that analysis, so the viewer shows what it found again
  (outlines, foci, numbers) without analyzing. **Undo** then brings your changes back.
- **↺** after the name, while the mouse is on a setting: the setting differs from its **default**. Hover over it
  to see the default; a click sets the setting back to the default.

So a setting can have a dot and no ↺ (it is at its default, but the analysis used another value), or ↺ and no
dot (the analysis used this value too, and it is not the default); setting it back to the default can make a
dot appear. A setting that depends on another one, such as the model of a segmentation method, only gets a dot
when that other one is the same as in the analysis: otherwise the dot of that one says it already. Every
segmentation method keeps its own model: switching from Cellpose to StarDist and back brings back the Cellpose
model you had chosen; a method you have not used yet starts with its default model. Every model keeps its own
*Expected diameter* in the same way: a model you have not used yet starts at auto.

Settings that cannot work switch off the buttons that would fail, and a red box above the settings says why:
a network that is not installed, StarDist with both a nuclei and a cell channel (StarDist sees one channel; a
cell channel alone, for round cells, is fine), *labels from file* without a folder, or a channel that the image
in the viewer does not have (only **Analysis preview** and **This image only**: other images may have more
channels). Pointing at a switched-off button says the same.

The settings are remembered when you close the window.

## Settings files

**Save settings…** writes the settings to a file; **Load settings…** reads one. A results folder always
holds the `settings.toml` of its analysis, which can be loaded too: the way to repeat an analysis exactly.
The format is described at the top of [All settings](../reference/settings.md).

## Analysis preview, or all images

There are two ways to analyze, and they do different things. (In a time-lapse the buttons say **Preview this
frame** and **This time-lapse only**.)

| | **Analysis preview** (above the viewer) | **Analyze all images** / **This image only** / **This condition only** / **Selected images only** (bottom left) |
|---|---|---|
| What | the image in the viewer | all images of the experiment, in all conditions / only the image in the viewer / only the images of the condition of the image in the viewer / only the images selected on the Experiment page ([Analyzing some of the images](experiment.md#analyzing-some-of-the-images)) |
| Result | shown in the viewer | tables in the results folder, then the Results page |
| Writes files | no | yes |

Only the buttons at the bottom left make results: nothing is saved until you press one of them. **This
condition only** appears when the experiment has two conditions or more. Images left out are never analyzed.
Analyzing one condition at a time is fine, but compare conditions on the Results page only when they were
analyzed with the same settings: with other settings, Foci Analyzer asks whether to start a new analysis.

**Segment nuclei** (**Segment cells** with a cell channel; ++s++), left of **Analysis preview**, finds only
the nuclei or cells, without the foci. Use it to try the segmentation settings quickly. **Estimate** in a
foci channel works on these cells too, and **Analysis preview** afterwards does not segment again.

**Live**: after the first analysis of an image, every change of a setting analyzes it again (segments it
again, when it was segmented only). An image (or a frame of a time-lapse) that is in the results folder with the
current settings is never analyzed again: the viewer shows what **Analyze all images** found, also when you
go to another frame, and also when you set the settings back to those of that analysis.

Going to another image never starts an analysis, also with **Live** on. An image you looked at before shows what was
found then; when the settings have changed since, *Image info* says so, and **Analysis preview** (++a++) analyzes it
with the current ones.

**Visible part only** appears for images wider or higher than 1024 pixels, right of **Analysis preview**: the
preview then segments, deconvolves and analyzes only the part that is visible in the viewer (a dashed frame;
at least 512 × 512 pixels), which is much faster. Every image opens with it on when it has 6 megapixels or more
(pixels × slices, so also for a 2048 × 2048 stack), and off when smaller. The nuclei or cells found are kept: as long as the segmentation settings stay the same, a part that
lies inside a part segmented before takes its cells from there instead of segmenting again (cells cut by the
edge of the new part are left out, as with *Remove objects on the image edge*). The numbers can differ a little from
those of the whole image, because the noise is estimated in that part only. **Analyze all images** always
uses whole images.

Outside the dashed frame the viewer keeps showing what a preview of the whole image found before (the nuclei or
cells, and the deconvolved and filtered channels), as long as their settings are the same; foci are found only
inside the frame. Clicking a cell outside the frame says so: preview the whole image to analyze it.

Changing a setting analyzes only what depends on it. *Cell border shift*, for example, does not segment the
nuclei again, and does not deconvolve or filter again; settings of a method that is not chosen change nothing.
The nuclei or cells of a whole-image preview are saved in the results folder (`.segmentation`), so they are
also used after a restart and by **Analyze all images**. A deconvolution that took 3 s or more is kept on disk
(see [Kept deconvolutions](settings-page.md#program)), so the same image is not deconvolved again with the same
settings. An image analyzed by **Analyze all images** shows its cells and foci at once; **Filtered** and
**Deconvolved** (in italics until then) are made when clicked: the cells and the deconvolution come from what was
kept, also for a visible part, and only the filter is computed again.

Before it starts, **Analyze all images** checks for what would make the analysis useless, and asks whether to go on
when it finds something: a network that is not installed, a labels folder that is not set, a results folder that
cannot be written, a channel used twice, and, in the first image of every condition, a channel the image does not
have, a missing pixel size, or deconvolution that is not possible (for example a TIFF that does not say whether
the microscope is widefield or confocal).

Images that could not be analyzed are listed under the buttons when the analysis is done, with what went wrong:
images with the same problem together, one problem per line.

**Analyze all images** analyzes several images side by side (fewer when a neural network is used; see
[The Preferences page](settings-page.md)). A progress bar shows how far it is and about how long it will still take
(from the images done so far), and what each image is doing now (reading, finding the nuclei, deconvolving, finding
the foci). When **Analysis preview** is still busy in the viewer, the analysis waits for it and says so. **Cancel**
in the status bar stops it. The button of Foci Analyzer in the taskbar shows the progress as well. When the analysis is
done while the window is not in front, a short sound and a notice of the system say so; the same after installing or
upgrading a network.

You can close the window while the analysis is running: Foci Analyzer asks whether to finish the analysis without the
window, or to stop it. Finishing without the window, it tells you when it is done and then stops by itself. Start Foci
Analyzer again to see the window while it is still busy.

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
unchanged. Images analyzed with the settings of the latest analysis are added to it. With other settings,
Foci Analyzer asks whether to start a new analysis (the one before is kept as a previous analysis, which the
Results page can show again) or to update the latest one: see [Analyses](results.md#analyses).

## The status bar

The bar at the bottom says what Foci Analyzer is doing, with a progress bar on its left that fills during
longer steps, and **Cancel** to stop the analysis. During **Analyze all images** a time-lapse shows which frame
it is at, then the tracking of the cells and its steps (with Trackastra: preparing the images, measuring the
cells, predicting the links, linking), and the time left.
