# The results folder

**Analyze all images** writes into the results folder (chosen on the [Experiment page](experiment.md);
by default `Foci_Analyzer_results` next to the first image). Its tables are those of the latest analysis, with
all of its images; when a new analysis starts (see [Analyses](results.md#analyses)), the latest one moves to
`previous analyses`. Files are written under
a temporary name and renamed when complete, so an interrupted analysis never leaves half a table.

| File or folder | What it holds |
|---|---|
| `cells.tsv` | one row per nucleus or cell of every image and frame; see [Table columns](../reference/tables.md) |
| `foci.tsv` | one row per focus |
| `tracks.tsv` | a tracked time-lapse: one row per track (its frames, divisions and foci over time); see [Table columns](../reference/tables.md) |
| `settings.toml` | the settings of this analysis; **Load settings…** reads it back |
| `run.json` | the name of the analysis, when it was started and last added to, with which version, its images (with what says whether each is still up to date) and the images that failed |
| `experiment.json` | the experiment: its name, conditions and their folders, the images left out, the settings last used, and its images; **Open a results folder…** on the Experiment page opens it |
| `removed_cells.tsv` | the cells removed by hand in the viewer, as clicked points (image, frame, x, y, z in pixels; z = −1 for a click in a projection) |
| `labels/` | with **Also save label images**: per image `<condition>_<image>_cells.tif` and `<condition>_<image>_foci_ch<N>.tif` (T, Z, Y, X, 16-bit) |
| `images/` | with **Also save images with overlays (Fiji)**, or **For Fiji**: the image as an ImageJ TIFF with the outlines as overlay, in a `.zip` that Fiji opens directly |
| `pictures/` | **View** (PNG), **Full image** (RGB TIFF) and **Figure** (PNG and SVG) from the Save images section of the viewer |
| `graph_<measure>.tsv` | **Save graph data** on the Results page |
| `.viewer/` | the outlines and foci of the latest analysis, so the viewer can show an image without analyzing it again; can be deleted |
| `previous analyses/` | per previous analysis (named after it; made before 2.0.0b20: after its date and time): its tables, `settings.toml`, `run.json` and `.viewer`; the Results page can show it again |
| `.thumbs/` | the small pictures of the images on the Experiment page; can be deleted (they are made again) |
| `.parts/` | the tables per image, with what they depend on: a stopped analysis continues from them; can be deleted |
| `.segmentation/` | the nuclei or cells per image, with what they depend on: an analysis with other foci settings uses them instead of segmenting again; can be deleted |

The `.tsv` tables are tab-separated text. They open in Excel (double-click, or *Data → From Text*), in R
with `read.delim("cells.tsv")` and in Python with `pandas.read_csv("cells.tsv", sep="\t")`.

## Label images

The label images are in the grid of the analysis: after *XY binning* and without the *Remove border*
pixels (the pixel size in the file says so). Every cell has its own number: the `cell` of `cells.tsv`, or, in
a tracked time-lapse, the number of its track (the `track` of `cells.tsv`), so a cell keeps one number over
time while `cell` is counted per frame. Foci are numbered per
frame, as in `foci.tsv`. They open in Fiji and napari.

## Images for Fiji

Each image becomes a hyperstack with all its channels, slices and frames, the channel colors and contrast,
and the outlines as an overlay: cells in white, foci in a lighter tint of the color of their channel, each on its own slice
and frame (cells found in 2D are shown in every slice). Each is a `.zip` holding one TIFF: open the `.zip`
in Fiji directly (drag it onto Fiji, or *File → Open*). Zipped, the file is about four times smaller; a
compressed TIFF would be small too, but Fiji drops the overlay of a compressed TIFF.
