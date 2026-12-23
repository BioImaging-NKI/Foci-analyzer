# The Experiment page

The Experiment page says which images belong to the analysis, how they are grouped, and where the results
go. Foci Analyzer remembers it when you close the window.

![The Experiment page](../images/experiment.png)

## Experiments

An experiment is a set of conditions with their images, the settings, and the analyses made of them. It lives
in its results folder (`experiment.json`), so a colleague who opens that folder gets the same experiment.

The name of the open experiment is at the top of the page: the name of its results folder (or, for a results
folder called *Foci_Analyzer_results* or *results*, of the folder that holds it) until **✎** gives it a name of
its own. **‹ All experiments** shows the experiments opened before, newest first, each with a few of its
images, its conditions and their numbers of images, and its latest analysis (how many of the images it holds).
Click one to open it: its conditions, results and settings come back as you left them, and the experiment that
was open keeps its own. **×** on a card takes it off the list; nothing is deleted.

![The experiments opened before](../images/experiments.png)

- **New experiment** starts an empty one.
- **Drop images or folders here** starts a new experiment with them: one condition per folder, named after it.
- **Open a results folder…** opens the experiment of a results folder (or of a folder that holds a
  *Foci_Analyzer_results* folder), for example one a colleague made. A results folder of a version before
  2.0.0b20 has no `experiment.json`: its latest analysis's images become the conditions, and its settings the
  current settings.

When Foci Analyzer starts, it opens the experiment of last time.

## Input data: the quick way

**Open images…** and **Open a folder…** (card **Input data**) add images to one condition called *Images*. They appear in the
pictures at the bottom; click one to open it on the Analyze page. Opening more images later adds them to the
same condition.

## Conditions

A condition is a group of images that belong together, for example *control* and *irradiated*. The
Results page compares conditions.

- **Add condition** adds a group; type its name in the first box.
- **Add folder** and **Add images** add folders or single files to a condition.
- **Drop** image files or folders from the Explorer (macOS: the Finder) onto a condition to add them.
- **Paste** paths: in the Explorer, select files or folders and press Ctrl+Shift+C (*Copy as path*); then
  click a condition and press Ctrl+V.
- Every condition has its own light color, also in the list of images.
- **Files named** filters the files by name: `*` stands for anything, so `*DAPI*` takes only files
  with DAPI in the name. The extension may be given or left out (`*.tif` and `*` both work).
- **with sub-folders** also looks in the folders inside the folder.
- **Remove** and **Remove condition** take a folder or a whole condition out of the experiment (nothing is
  deleted from the disk). **Clear all** (next to **Update the image list**) empties the whole experiment.

### Conditions in the same folder

The images of different conditions may sit in one folder. Add that folder to each condition, and give each
condition a **Files named** filter that picks its own images, for example `*ctrl*` for *control* and `*IR*` for
*irradiated*. New images in the folder then go to the right condition by themselves, after **Update the image
list**. Without a word in the file names that tells the conditions apart, add the images one by one with
**Add images** instead.

Each image belongs to one condition only: an image that the filters of two conditions both take is kept in the
first, and the page says so. In the results folder nothing gets mixed up: every row of the tables holds its
condition, and the names of label images start with the condition.

### Replicates

A condition can have several folders. **Each folder counts as one replicate** (an independent experiment): with
**Test per** *folder* on the Results page, the statistics compare the conditions with one value per folder (the
mean of its cells), the way experiments are compared in a paper. So keep the images of each replicate in a folder
of their own, and add these folders to the condition. Above the pictures of a condition, *2 folders = 2
replicates* says how many there are.

That folder may hold all conditions of that replicate: with folders `rep1`, `rep2` and `rep3`, each with
control and irradiated images, add all three folders to both conditions, each condition with its own **Files
named** filter. Each condition then has 3 replicates. With all images of all replicates in one folder, each
condition has only 1, and **Test per** *folder* cannot test; *image* and *cell* still can.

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

## Stacks without a Z spacing

Some files give the pixel size but not the distance between the slices of a stack: often a TIFF saved by Fiji
after processing (deconvolution, cropping). The slices are then taken to be one pixel size apart, which makes
sizes and distances in 3D wrong, and such a stack cannot be deconvolved. For these images, **Z spacing** appears
in the Image settings: enter the step of the stack in µm. It holds for every image of the experiment whose file
has no Z spacing; images whose file gives one keep their own. **Image info** in the viewer shows which one is used.

## The images and their state

Below the conditions, every image of the experiment is shown as a small picture, per condition. **List** shows
them as a table instead (one row per image, with its size, condition, folder and state); **Pictures** goes back.
Below each picture, and in the list, is the size of the image: its width × height in pixels, its number of
slices (*z*) and its number of time points (*t*), such as *2048 × 2048 px · 12 z · 1 t*. Of a file with several
images (series, scenes or positions) each image has its own size.

A picture shows the maximum projection of the first frame, every channel stretched between its own darkest and
brightest values, in the colors the viewer uses. Of a large image with many cells the picture shows only the
part with the most cells (marked *part*), so that the cells are still more than a few pixels; *8 z* says that the
image is a stack of 8 slices. The pictures are made once, in the background, and kept in the folder `.thumbs`
of the results folder (a few MB); a picture is made again when its file changes.

A **time-lapse** shows ▶ and its number of frames. Move the mouse over its picture from left to right to go
through its frames (up to 8, spread over the whole time-lapse); a yellow bar at the bottom shows where you are.

Each picture says the state of the image in the analysis shown on the Results page (normally the latest one):

| Mark | State |
|---|---|
| ● *n cells* (green) | analyzed with the current settings; below the picture the mean number of foci per cell |
| ● *n cells* (gray) | analyzed with other settings than the current ones |
| ◐ *out of date* | analyzed, but the file changed since, or cells were removed or put back by hand |
| ✕ *failed* | could not be analyzed; point at it to see why |
| ○ *not yet* | not analyzed yet |
| ◇ *previewed* | analyzed in the viewer (**Analysis preview**) with the current settings, which writes nothing |
| ⊘ *left out* | left out (see below) |

The line above the pictures counts them for the whole experiment, with the name of the analysis, and
**Analyze the *n* that need it** analyzes the images that are not analyzed with the current settings (not yet,
out of date, failed, or with other settings) and adds them to the analysis. **Show** shows all images, only
those that need analysis, the failed ones, or the ones left out.

Click a picture to open the image on the Analyze page. The image list above the viewer marks the same states
(✓ analyzed, ✕ failed, ⊘ left out).

The images of a condition are sorted by file name. To put them in another order, **drag a picture** (or a line
of the list) to its new place: the experiment keeps the order, and the list, the viewer (previous and next
image), the analysis and its tables follow it. New images in the folders come after the ones you placed.

Drag a picture or a line to **another condition** (onto one of its pictures, or onto the condition in the
Conditions card) to move the image there. An image added as a file moves with its line; one found in a folder
stays in its folder, so it is left out of its first condition and added as a file to the other. In the
Conditions card, the ⠿ in front of a folder or file drags it, with its images, to another place or condition.

### Analyzing some of the images

The box in the corner of a picture (it appears when you point at the picture) selects the image; Shift+click
selects all images between the one selected last and this one. In the list, the box at the top of the column
selects all or none. **Analyze the selected images** (above the pictures, or **Selected images only** at the bottom left
of the Analyze page) then analyzes only these, with the current settings, and opens the Results page. The
selection is kept until you change it, also after closing Foci Analyzer.

The images **join the analysis**: with the same settings, the analysis keeps the images it had and the selected
ones are added, so its tables always hold all its images. An image that was analyzed with the same settings
before (and did not change) is not analyzed again: its tables are taken over. With other settings Foci Analyzer
first asks what to do; see [Analyses](results.md#analyses).

### Leaving images out

Select images and press **Leave out** to take them out of the experiment without removing their folder: a
blurred image, a field without cells. They are not analyzed, and the Results page does not use them; their
results stay in the analysis, so **Take in again** brings them back at once. The Results page names the images
it does not use, and **Use them too** uses them anyway. The same holds for an image that is no longer in the
experiment at all (its folder was removed, or the file moved).

### Removing images

**Remove** takes the selected images out of the experiment altogether; the files stay on the disk, and so do
results already written. An image added as a file disappears from its condition. An image found in a folder
cannot be taken out of the folder, so the condition says how many of its images were removed; **Put back**
there takes them in again.

## Results folder

Where the tables, pictures and settings of the analysis are written. Left empty, it is a folder
`Foci_Analyzer_results` next to the first image; it can be any folder, for example on a large data disk (the
results of a large experiment, with the outlines for the viewer, can take a few GB). It also gets
`experiment.json`, with the experiment's name, conditions, settings and images, so the experiment travels with
its results (see [Experiments](#experiments)). It also holds the list of cells you removed from the
analysis by hand (see [The viewer](viewer.md#removing-cells-from-the-analysis)), so keep using the same
results folder for the same experiment. Contents: [The results folder](output-folder.md).
