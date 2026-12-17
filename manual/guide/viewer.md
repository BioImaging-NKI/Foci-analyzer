# The viewer

The viewer shows the image with the result of the analysis on top. It loads large images in tiles, at the
resolution that the zoom needs.

![The Analyze page](../images/analyze.png)

## Moving around

- **Mouse wheel** (or ++plus++ and ++minus++): zoom; **drag**: move; **Fit** (++0++): the whole image; **100%**: one image pixel on one
  screen pixel. *Zoom*, left of these buttons, shows the current zoom.
- When part of the image is outside the view, an overview in the top right corner shows the whole image with
  the visible part outlined; click or drag in it to go elsewhere. Saved views leave it out.
- **Ctrl** + wheel: the next or previous Z slice; **Alt** + wheel: the next or previous time frame. In a
  time-lapse of single planes both step through the frames, in a stack without frames both through the slices.
- The buttons after **View** change only what the viewer shows, not the analysis.
- **Slice**, **Max projection** and **EDF projection** (++p++ switches): one Z slice, the brightest value over Z, or the extended
  depth of focus (every place from the slice where it is sharpest). A stack opens
  on its middle slice. When the foci are detected on a projection, the viewer shows that projection after
  **Analysis preview**; for the sum projection a fourth button shows it. Making the extended depth of
  focus of a large stack takes a few seconds, once per image and channel; the status bar says so.
- Under the viewer, a stack has a **Z** slider (++arrow-up++ and ++arrow-down++, or ++comma++ and ++period++)
  for the slice, and a time-lapse a **T** slider (++arrow-left++ and ++arrow-right++, or ++bracket-left++ and
  ++bracket-right++) for the time frame, with a play button (++space++) that steps through the frames (four per
  second, round and round, each frame once it is there; press it again to stop). The arrow keys and the space
  bar work when no slider or other control has the keyboard focus, so a slider or a setting still takes them. In an image without frames
  ++bracket-left++ and ++bracket-right++ step through the slices. The handle of each slider is one slice or frame wide. The Z slider is dimmed in a projection.
  Each time frame is analyzed on its own: a frame that **Analyze all images** analyzed with the current
  settings is shown from the results folder; otherwise, with **Live** on, a frame you move to is analyzed as soon
  as the image has been previewed in the viewer, or press **Analysis preview** (++a++) for it.
- **Raw**, **Deconvolved** and **Filtered** (++r++ switches), in the order the analysis makes them. A view that
  does not exist yet is gray, in italics; a click computes it: *Deconvolved* only deconvolves the shown image
  (no cells, no foci), *Filtered* analyzes it. ++r++ switches only between the views that are there, and a
  deconvolution kept on disk (read, not computed); it never starts a computation. *Deconvolved* is there when *Deconvolve the foci channels* is on
  (Foci), and for the nuclei or cell channel when *Deconvolve before segmenting* is on (Nuclei / cells,
  Advanced). *Filtered* shows the foci channels as the foci are found in them; with deconvolution that is
  the **deconvolved** image after the filter (with *Detect foci on image: deconvolved*; with *deconvolved, raw
  heights* or *raw* it is the raw image). Pointing at **Filtered** says which. It is in percent of the threshold (100 = exactly at the
  threshold). A focus is a peak above 100. The filtered channels have a contrast of their own; the other
  channels stay as recorded. Useful to choose the *Foci size* and the *Threshold*. A
  channel with Spotiflow has no filtered image.
- The image list above the viewer chooses the image. A ✓ marks analyzed images: green, in the results
  folder with the current settings; blue, analyzed in the viewer with the current settings; gray, analyzed
  with other settings or out of date. ✕ marks an image that failed, ⊘ one left out (see
  [The Experiment page](experiment.md#the-images-and-their-state)).
  The arrows ‹ › beside it (or ++page-up++ and ++page-down++) open the previous or the next image. An image you
  come back to shows its cells, foci and view again (the last images, as many as fit in the memory). While
  the next image is read, the image shown before is grayed out, with *Reading the image…* in the middle.

All keys: [Keys](../reference/keys.md), and under **Keys** at the top of the Analyze page.

## Channels

<figure markdown>
![The display panel](../images/display_panel.png){ width="280" }
</figure>

Per channel: the box shows or hides it (keys ++1++ to ++9++), the colored square chooses its color, and the
two ends of the slider set the darkest and brightest value shown. **Auto** sets the contrast from the image.

The deconvolved and filtered channels get their contrast when they are made: as bright as the raw channel
looks at that moment. Foci Analyzer takes the brightest spots of the raw image (up to 2000) and sets the
brightest value shown so that as many of them reach it as in the raw image, so foci are not shown overexposed
when deconvolution or the filter makes them sharper and brighter. This also works before the foci are found.
The contrast stays when only the threshold changes, also when you set it yourself; **Auto** does it again,
with the raw channel as it is shown then.
This changes the display only, never the measurements. The display stays the same when you open another
image with the same channels.

**Colors** chooses where the channel colors come from:

- *From the image*: the colors stored in the image file by the microscope or Fiji (ImageJ TIFF, OME-TIFF, CZI,
  LIF). A channel without a color there, or a gray one, gets the Foci Analyzer color; a file that gives every
  channel the same color (some LIF files: all blue) gets the Foci Analyzer colors.
- *Foci Analyzer*: blue for the nuclei channel, orange for the cell channel, and green, magenta, yellow, cyan
  and white for the other channels, in the order of their numbers.

Either way, changing the foci channels never changes a color. A color picked with the square overrides both;
switching **Colors** starts those over. The images with overlays of **Analyze all images** use the same
choice.

## Overlays

- **Cells** (++c++): the outlines of the nuclei or cells. When *Cell border shift* is set, a thin dashed gray
  line shows the border within which foci count for a cell: outside the outline when the shift is positive,
  inside it when it is negative. Every cell has its own dashed line: where grown cells meet, the line between
  them is the border, and a focus counts for the cell on its side (the nearest cell).
- **Foci outlines** (++f++; off at first): the detected foci, lightly filled, in a lighter tint of the color of their
  channel, with a thin dark edge: a focus lies on the brightest signal of its own channel, which shows in the
  full channel color, and the lighter tint stands out from it. Per channel they can be switched off.
- **Foci markers** (++m++): a dot on every focus, in the same lighter tint. The dots follow the threshold slider at once; the outlines
  when the analysis has been repeated.
- **Rings instead of dots** (++d++): the foci markers as a ring around every focus, so the focus itself stays visible
  and small or faint foci are easier to spot. At 100 % a ring is about three times as wide as the *Foci size*; the
  **Ring size** slider makes the rings smaller (down to 50 %) or larger (up to 250 %). This changes only the picture,
  not the foci. Both choices are remembered.
- **Numbers** (++n++): the number of every cell, as in the tables. In a tracked time-lapse shown from the
  results folder it is the number of its track, so a cell keeps its number from frame to frame (a cell that
  is not in a track has no number). When zoomed out so far that more than one in ten numbers in view would
  not fit in its cell, none are shown.
- **Tracks** (++t++): in a time-lapse analyzed with **Track cells** on (from the results folder), a line per
  track from the center of the cell in one frame to its center in the next, in the color of the track, with
  a dot where the cell is in the frame shown. Where a cell divides, a dashed line goes from the mother to the
  daughter. The **Numbers** are then the numbers of the tracks, and with **Color cells by** *track* the cells
  are filled in the colors of their tracks, the same in every frame. Below it, with the tracks on:
    - **Trailing tail**: how many frames before the frame shown the lines go back (default 10).
    - **Leading tail**: how many frames after it they go ahead, drawn fainter (default none).

    All the way to the right is the whole track. Both are kept for the next time.
- **Smooth outlines** (++e++; on at first): outlines as smooth lines instead of along the pixel edges. The nuclei or cells
  become splines: a neural network segments at a scale of its own, so their outlines often show the steps of
  a coarser grid, which the spline rounds off (it keeps the area of the outline). The saved overlays for Fiji
  always have these spline outlines. Only the drawing changes: the measurements use the pixels as segmented.
  Zoomed out, outlines smaller than about 2 screen pixels are left out (the foci markers still show them).
  In a new frame or slice the outlines along the pixels show at once, and the smooth ones replace them a moment
  later. In a time-lapse from the results folder, the frames next to the one shown are prepared in the
  background, so stepping or playing through it shows their outlines without waiting. With very many objects
  in one plane (more than about 120,000, for example foci in a projection of a large stack) that plane keeps the
  outlines along the pixels, and the status bar says so.
- **Colocalization** (++o++): from a zoom of 150%, a white ring with a black edge around the marker of every focus that
  colocalizes with a focus of another channel. With **Foci outlines** also on, and *overlap* as the *Method* of the
  colocalization, these foci get a white outline with a black edge as well, and where foci of two channels lie on top of each
  other is filled in the mix of their colors (green and red give yellow, as in a merged image; also from 150%).
- **Opacity**: how strongly the outlines, markers, numbers and tracks cover the image, from 10 to 100 %. The selected cell
  and the cells removed by hand stay as they are. It is remembered, and saved pictures use it too.
- **Color cells by**: fills every cell with a color for one of its numbers (for example the number of
  foci), from dark blue (lowest) to yellow (highest). The numbers are grouped: *Cell* (area, mean intensity
  per channel; for cells segmented in 3D also the volume, and the area is that in the projection), *Foci in channel N* (number of foci, their total and mean intensity and size), and
  *Colocalization* (Pearson correlation, colocalizing foci, shares, Manders coefficients, chance level). Drag the two ends of the slider below the color
  scale to change its range. *label* gives every cell its own color, which shows where one cell ends and
  the next begins; useful to judge a 3D segmentation slice by slice. The **Opacity** slider sets how strongly
  the cells are filled (0 % shows only the image); it is kept for the next time.
  The choice stays when you go to another frame or slice. In a time-lapse from the results folder the color
  scale is the same in every frame: its ends are the lowest and highest value in any frame, so a color means
  the same number over time.

## The selected cell

Click a cell: its outline turns yellow, and **Selected cell** on the right lists its numbers (the same as
in `cells.tsv`). **Image info** above it gives the size of the image and its pixel size (X × Y, and Z for a stack), as
the file gives them, and the totals of the image: cells, foci per channel, the noise and threshold, and the
colocalization.

In a tracked time-lapse (from the results folder), **Selected cell** also shows its track: the frames it is in,
the track it split off from and where it divides, and a small graph of its number of foci per frame (the dot
is the frame shown; click the graph to go to that frame). Its track is drawn wider, and when you go to another
frame the cell of the same track stays selected.

<figure markdown>
![The numbers of the selected cell](../images/selected_cell.png){ width="280" }
</figure>

## Removing cells from the analysis

A cell that should not count (a mitotic or dead cell, two nuclei found as one, debris) can be left out:
select it and click **Remove from the analysis** (or press ++x++). It gets a red outline and leaves the
tables, together with its foci. Click it and press the button again (**Put back in the analysis**) to
undo, or use the arrows ↶ ↷ in the title of **Selected cell** (or ++ctrl+z++ and ++ctrl+y++): they undo the
last removal (or putting back), also of several cells at once, and do it again. Their tooltip says what they
will do.

Several cells at once: hold **Ctrl** and click cells to add them to the selection (or drop one again), or hold
**Shift** and drag a box: the cells whose center lies in it are added. All selected cells get a yellow outline,
and the button says, for example, **Remove 6 cells from the analysis** (or **Put 6 cells back** when they are
all removed). ++esc++ or a click without Ctrl clears the selection, also of a single cell.

Removed cells are remembered in the results folder, in `removed_cells.tsv`, as the points you clicked. So a
removed cell stays removed when the image is analyzed again, even with other segmentation settings: the
cell at that point is left out. Run **Analyze all images** again to update the tables in the results
folder. A different results folder starts without removed cells.

To start over: under **Selected cell**, a line counts the removed cells in the image shown and in all images.
**Restore these …** makes the removed cells of this image count again (in all its frames). When other images have removed
cells too, **Restore all …** undoes every removal by hand in the experiment, after asking: each image gets its own cells
back. ++ctrl+z++ undoes both.

## Saving pictures

The **Save images** section writes into the results folder:

- **View**: a PNG of the viewer as you see it (folder `pictures`).
- **Full image**: the shown slice or projection at full resolution, with the channels and overlays as
  shown, as an RGB TIFF (folder `pictures`). The foci are drawn as outlines, also when the viewer shows only their markers.
- **For Fiji**: the whole image (all channels, slices and frames) as a TIFF that opens in Fiji with the
  outlines of the cells and foci as overlay (folder `images`). It is saved in a `.zip`, about four times
  smaller; Fiji opens the `.zip` directly.
- **Figure**: panels side by side for a figure, of the selected cell (with a margin around it), or else of
  the visible part: the image, the deconvolved foci channels (when they are deconvolved), and the image with
  the outlines and foci as shown. Each panel has a scale bar in µm (its length is written on the first), and
  small parts are enlarged by a whole factor (the pixels stay visible as square blocks, nothing is smoothed).
  Saved as PNG and as SVG (folder `pictures`); in the SVG the titles and the scale bar are text and shapes that
  can be edited, for example in Inkscape or Illustrator.

The button shows a green tick for a moment, and the line under the buttons names the file, with **Show in
folder** to open the folder it is in.
