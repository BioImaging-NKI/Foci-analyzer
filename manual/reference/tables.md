# Table columns

Positions and sizes are in micrometres (µm) when the image is calibrated, otherwise in pixels.
Intensities are in the gray values of the image. *N*, *A* and *B* stand for channel numbers.

## cells.tsv: one row per nucleus or cell

| Column | Meaning |
|---|---|
| `condition`, `image`, `folder` | where the cell comes from |
| `frame` | the time frame (1 for a single image) |
| `cell` | the number of the cell in its image and frame, as shown by **Numbers** in the viewer |
| `x`, `y` | the center of the cell (µm from the top left corner of the analyzed image) |
| `area` | the area of the cell in the projection (µm²) |
| `volume` | the volume (µm³); only for cells segmented in 3D |
| `mean_chN` | mean intensity of channel N in the cell: the values of the image itself, background not subtracted (in 2D segmentation: of the mean over the slices) |
| `background_chN` | the background of channel N: the median outside all cells, in the same image as `mean_chN`, so the same for every cell of an image and frame. `mean_chN` − `background_chN` is the mean intensity above the background. Nuclei left out by size or at the edge do not count as background. When the cells fill the image it is the 1st percentile of the image |
| `foci_chN` | the number of foci of channel N |
| `foci_chN_total_intensity`, `foci_chN_mean_intensity` | the summed and mean integrated intensity of those foci, above the local background |
| `foci_chN_total_size`, `foci_chN_mean_size` | the summed and mean size of those foci (µm³ in 3D, µm² in 2D) |
| `foci_chN_intensity_fraction` | `foci_chN_total_intensity` divided by the intensity of the cell above the background outside the cells, in the image the foci are found in; 0 without foci ([why](../guide/foci.md#conditions-with-a-different-background)) |
| `pearson_chA_chB` | Pearson correlation of the two foci channels inside the cell (on the image the foci were detected in) |
| `coloc_chA_chB` | the number of A foci that colocalize with a B focus |
| `fraction_chA_with_chB` | the share of the A foci that colocalize with a B focus (empty when the cell has no A foci) |
| `chance_chA_with_chB` | the same share when the B foci are placed at random places in the cell: the chance control (*Chance control repeats*) |
| `manders_chA_in_chB` | Manders coefficient: the share of the foci intensity of A that lies inside B foci |
| `track`, `parent` | in a tracked time-lapse: the track of the cell, and the track it divided from |
| `check` | remarks that call for a look: *on edge* (the cell touches the image edge), *much larger than the others (merged?)* (more than twice the median area of the cells in its frame), *much smaller than the others (debris?)* (less than 0.4 times it), *many foci in channel N* (at least twice the median count and far above the spread of the others). Saturated foci are reported once per image instead: under **Image info** in the viewer and in the Images table of the Results page, when more than a fifth of the foci of a channel reach the highest gray value (the counts are fine, their intensities are not) |
| `path` | the image file (and series) the row belongs to |

Cells removed by hand in the viewer are not in the table.

## foci.tsv: one row per focus

| Column | Meaning |
|---|---|
| `condition`, `image`, `folder`, `frame` | where the focus comes from |
| `cell` | the cell it belongs to (the `cell` of cells.tsv) |
| `channel`, `focus` | its foci channel, and its number in that channel |
| `track` | in a tracked time-lapse: the track of its cell |
| `x`, `y`, `z` | its center (µm; z 0 for foci found on a projection) |
| `size`, `voxels` | its size (µm³ in 3D, µm² in 2D) and number of pixels or voxels |
| `detected_size` | multi-scale method only: the size (µm, full width at half maximum) at which it stood out most |
| `mean`, `peak` | its mean and highest intensity |
| `integrated` | its summed intensity above the local background |
| `height` | the height of its peak in the filtered image, in units of the threshold (× noise), or the Spotiflow probability |
| `with_chB` | whether it colocalizes with a focus of channel B |

## tracks.tsv: one row per track

Written by **Save track table** on the Results page, for a time-lapse with **Track cells** on. A track is one
cell followed over the frames; a track that splits off from another one (its `parent`) is a division.

| Column | Meaning |
|---|---|
| `condition`, `folder`, `image`, `path` | where the track comes from |
| `track`, `parent` | the track (the `track` of cells.tsv), and the track it divided from (0: none) |
| `first_frame`, `last_frame`, `frames` | its first and last frame, and the number of frames it is in |
| `whole` | it is in the first and the last frame of its image |
| `appears` | it starts after the first frame without a parent (a cell moving in, or a track that broke) |
| `disappears` | it ends before the last frame without dividing (a cell moving out or dying, or a track that broke) |
| `divides`, `daughters`, `division_frame` | whether tracks split off from it, how many, and the first frame of its first daughter |
| `area_mean` | the mean area of the cell over the track (µm²) |
| `foci_chN_first`, `foci_chN_last`, `foci_chN_mean` | the number of foci of channel N in the first and the last frame, and its mean over the track |
| `foci_chN_peak`, `foci_chN_peak_frame` | the highest number of foci, and the first frame with it |
| `foci_chN_frames_to_peak` | frames from the start of the track to the peak (empty when the peak is 0) |
| `foci_chN_frames_to_half` | frames from the peak until the count is at most half the peak (empty when it does not drop that far) |
| `foci_chN_before_division` | the number of foci in the frame before its first division |
| `minutes`, `foci_chN_minutes_to_peak`, `foci_chN_minutes_to_half` | the same times in minutes; only when the images say the time between frames |
