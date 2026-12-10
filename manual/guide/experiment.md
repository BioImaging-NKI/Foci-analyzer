# The Experiment page

The Experiment page says which images belong to the analysis, how they are grouped, and where the results
go. Foci Analyzer remembers it when you close the window.

![The Experiment page](../images/experiment.png)

## Images: the quick way

**Open images…** and **Open a folder…** add images to one condition called *Images*. They appear in the
list at the bottom; click one to open it on the Analyze page. Opening more images later adds them to the
same condition.

## Conditions

A condition is a group of images that belong together, for example *control* and *irradiated*. The
Results page compares conditions.

- **Add condition** adds a group; type its name in the first box.
- **Add folder** and **Add images** add folders or single files to a condition. Without a file dialog
  (for example on a server) an empty box appears in which a path can be typed or pasted.
- **Drop** image files or folders from the Explorer onto a condition to add them. A browser does not tell
  where a dropped file is, so Foci Analyzer looks it up by its name and size: near the folders of the
  experiment, in the folders chosen recently with **Add folder** or **Add images**, and in Desktop,
  Downloads, Documents and Pictures. A file it does not find there (or finds in more than one folder) is
  chosen in the file dialog, which then opens.
- **Paste** paths: in the Explorer, select files or folders and press Ctrl+Shift+C (*Copy as path*); then
  click a condition and press Ctrl+V.
- Every condition has its own light color, also in the list of images.
- **Files named** filters the files by name: `*` stands for anything, so `*DAPI*` takes only files
  with DAPI in the name. The extension may be given or left out (`*.tif` and `*` both work).
- **with sub-folders** also looks in the folders inside the folder.
- **Remove** and **Remove condition** take a folder or a whole condition out of the experiment (nothing is
  deleted from the disk). **Clear all** (next to **Update the image list**) empties the whole experiment.

A condition can have several folders. Each folder then counts as one experiment (a biological replicate)
in the statistics, with **Test per** *folder* on the Results page.

The image list updates itself after every change. **Update the image list** looks again in all folders,
for example after you typed a folder name or copied new images into a folder.

## File types

Foci Analyzer reads these files itself:

| File | From | Notes |
|---|---|---|
| `.tif`, `.tiff` | ImageJ/Fiji, OME-TIFF, most programs | pixel size from ImageJ or OME metadata |
| `.czi` | Zeiss | every scene is an image |
| `.lif` | Leica | every series is an image; tile scans are placed by stage position |
| `.ims` | Imaris (Bitplane/Oxford Instruments) | also files Huygens saved as Imaris |
| `.nd2` | Nikon | every position (multipoint) is an image |
| `.dv`, `.r3d` | DeltaVision | |

Other microscope files go through **Bio-Formats**, the reader of Fiji, which reads about 150 file types:
Olympus `.oib`, `.oif`, `.oir` and `.vsi`, Huygens and other `.ics`, Zeiss `.zvi` and `.lsm`, MetaMorph `.nd`
and `.stk`, Slidebook `.sld`, Volocity `.mvd2`, Abberior `.obf` and `.msr`, Gatan `.dm3` and `.dm4`, Hamamatsu
`.ndpi` and `.dcimg`, and more. Bio-Formats runs in Java and is not installed with Foci Analyzer. When files in
the experiment need it, the image list says so with a button **Install Bio-Formats…**, which leads to the
Preferences page. Installing takes a minute or two and about 120 MB (Java included); the files then appear in the
list. The pixel size, the channel colors and the microscope optics come from the OME metadata that
Bio-Formats gives.

## Files with several images

A CZI file with several scenes, a LIF file with several series, or an ND2 file with several positions, gives
one image per scene, series or position in the list (for example *DKO-2-11_0hR_Olap · Series008*). They are
analyzed as separate images.

A tile scan that was not stitched on the microscope opens as one image: every tile goes where the stage was
when it was taken. Where tiles overlap, the later tile covers the earlier one; the tiles are not aligned on
their content, so a cell on a seam can be off by a few pixels.

## Images without a pixel size

An image file without a pixel size is measured in pixels: the tables give sizes and positions in pixels, and
the settings in µm (such as the foci size and the nucleus diameters) are read as pixels. The result of the
preview says so. Set the pixel size in Fiji (*Image › Properties*) and save the image as TIFF to work in µm.

## The image list

One row per image, with its condition and folder. A green ✓ means that **Analyze all images** analyzed
the image with the current settings, so its result is in the results folder; a blue ✓ that it was
analyzed in the viewer (**Preview this image**) with the current settings, which writes nothing; a gray ✓
that it was analyzed with other settings. Click a row to open the image on the Analyze page.

### Analyzing some of the images

Tick the box in front of an image to select it; Shift+click ticks all images between the one ticked last and
this one, and the box at the top of the column ticks all or none. **Analyze the selected images** (above the
list, or **Selected only** at the bottom left of the Analyze page) then analyzes only these, with the current
settings, and opens the Results page. The selection is kept until you change it, also after closing Foci
Analyzer.

The analysis then holds only the selected images: its tables in the results folder have only their cells and
foci, as with **This image only**. Nothing is lost: with other settings the analysis before is kept under
*previous analyses*, and an image that was analyzed with the same settings before is not analyzed again
when you analyze all images later; its tables are taken over.

## Results folder

Where the tables, pictures and settings of the analysis are written. Left empty, it is a folder
`Foci_Analyzer_results` next to the first image. It also holds the list of cells you removed from the
analysis by hand (see [The viewer](viewer.md#removing-cells-from-the-analysis)), so keep using the same
results folder for the same experiment. Contents: [The results folder](output-folder.md).
