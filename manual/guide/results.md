# The Results page

The Results page shows the tables of an analysis as graphs, compares the conditions, and lists the images and
the cells that need a second look. An *analysis* here is one **Analyze all images** (or **This image only**, or the selected images),
with its date and time: usually the latest, but a previous one can be shown too (see below). When the settings
have changed since that analysis, a banner says so: the results then belong to the earlier settings.

![The Results page](../images/results.png)

## Choosing what to show

- **Table**: *Per cell* (one value per nucleus or cell, for example its number of foci) or *Per focus* (one
  value per focus, for example its size). With per focus, **Channel** chooses the foci channel.
- **Measure**: the column of the table; see [Table columns](../reference/tables.md).
- **Graph**:
    - *Points and box*: every cell a small dot, the box the median and quartiles, the large dots the mean
      per image.
    - *Violin* and *Histogram*: the distribution per condition.
    - *Scatter*: two measures against each other (**Against** chooses the second).
    - *Over time*: the mean per frame of a time-lapse.
    - *Tracks*: one line per tracked cell, with the mean per condition (needs tracking).
    - *Colocalization*: per pair of foci channels, the share of the foci of one channel that lie on a
      focus of the other, per cell, with in gray the share expected by chance. A share clearly above the
      gray box means real colocalization.
- **logarithmic axis** for measures that span orders of magnitude.
- **Conditions**: switch conditions on or off.

Click a point in the graph to open that cell in the viewer. A focus found in 3D (*Per focus*) also brings the
viewer to its slice.

## Comparing conditions

The table under the graph gives per condition the number of values, mean, standard deviation and median,
and the p-value of every pair of conditions. **Test per** says what counts as one independent value:

- *cell*: every cell (Mann-Whitney test). Cells of one image are not independent of each other, so this
  easily gives very small p-values.
- *image*: the mean per image (Welch t-test).
- *folder*: the mean per folder, when every folder of a condition is one experiment (Welch t-test). This is
  the careful choice for biological replicates.

All p-values of a comparison are corrected for multiple testing (Holm).

## Images, and cells to check

**Images** lists every image with its number of cells and mean foci per cell (in a time-lapse the cells of
all frames together: 9 cells in 12 frames count as 108); click a row to open the
image. **Cells to check** lists cells with a remark in the `check` column of the table, for example a cell
on the image edge, much larger or smaller than the others, or with many foci; click one to see it in the viewer, and remove it from the
analysis there if needed ([The viewer](viewer.md#removing-cells-from-the-analysis)).

## Previous analyses

An **Analyze all images** with other settings than the analysis in the results folder does not throw that
analysis away: it first moves it to the folder `previous analyses` in the results folder, named after its date
and time, with its tables, its settings and the outlines and foci the viewer shows. (With the same settings it
continues the analysis that is there instead, see [Analyze](analyze.md#analyze-this-image-or-all-images).)

**Analysis** at the top of the page chooses which analysis the page shows, by its date and time: the latest one
(*· latest*), a previous one (hover over it to see the settings in which it differs from the latest), or
**Other folder…** for an analysis in another results folder. When the current settings are not those of the
analysis shown, the banner has **Use the settings of this analysis**: they become the current settings, and the
viewer then shows its outlines and foci again, for every image it analyzed, without analyzing. (Save your own
settings first with **Save settings…** if you want to keep them.) Choosing another results folder on the
Experiment page shows its latest analysis.

## Comparing two analyses

**Compare with** chooses an analysis to show next to the one shown: a previous one, or **Other folder…**, for
example an analysis with other foci settings or without deconvolution. Its conditions are shown next to those of
the analysis shown, in a paler color of the same, with its date and time after them ("Control · 9 Dec 14:30";
the folder name for an analysis in another folder); the graphs and the table of tests include them. The banner
lists the settings that differ between the two analyses. **—** shows the analysis alone again.

The p-value between a condition and the same condition of the other analysis treats them as independent, while
they are the same images analyzed twice: read it as a rough measure of the difference only.

## Saving

**Save graph data** writes the values of the current graph as a tab-separated table (`graph_<measure>.tsv`)
into the results folder. **Open results folder** opens that folder. The graph itself can be saved as a
picture with the camera icon above it.
