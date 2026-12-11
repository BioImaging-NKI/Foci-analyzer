# The Results page

The Results page shows the tables of an analysis as graphs, compares the conditions, and lists the images and
the cells that need a second look. An *analysis* here is one **Analyze all images** (or **This image only**, or the selected images),
with its date and time: usually the latest, but a previous one can be shown too (see below). When the settings
have changed since that analysis, a banner says so: the results then belong to the earlier settings.

![The Results page](../images/results.png)

## The graphs

The page opens with an overview: a grid of small graphs of the main measures of the analysis, made from its
tables:

- the **number of foci** per cell, per foci channel;
- the **focus size** and the **integrated focus intensity** (summed above the local background), per focus;
- the **colocalization** of the foci, when there are two or more foci channels;
- the number of **cells per image** (in a time-lapse: per frame);
- in a time-lapse: the number of foci **over time**, and with tracking the **track length** and the number of
  foci **around division** (see [Time-lapse](#time-lapse)).

**Click a graph** to enlarge it. An enlarged graph has its own settings:

- **Measure**: the column of a table, *per cell*, *per focus* (of one foci channel), *per track* or *per image*;
  see [Table columns](../reference/tables.md). The names say plainly what a value is, for example *number of
  foci (ch 3)* or *total foci intensity (ch 3)*.
- **Graph**:
    - *Points and box*: every cell a small dot, the box the median and quartiles, the large dots the mean
      per image.
    - *Violin* and *Histogram*: the distribution per condition.
    - *Scatter*: two measures against each other (**Against** chooses the second).
    - *Over time*, *Tracks* and *Around division*: for a time-lapse, see below.
    - *Colocalization*: per pair of foci channels, the share of the foci of one channel that lie on a
      focus of the other, per cell, with in gray the share expected by chance. A share clearly above the
      gray box means real colocalization.
- **Y axis** (the X axis of a histogram): **log** for values that span orders of magnitude (zeros cannot be
  shown on a log axis); **min** and **max** to set the axis by hand (empty: automatic; **Auto** empties both);
  **same range as similar graphs**: graphs of the same measure in other channels (and of the same kind) get
  one range, so they compare at a glance. The **log** button above every graph switches the axis too.
- **Show**: the layers of the graph, for example the points, the box, the image means and the condition
  mean ± SEM. The SEM is over the unit of **Test per** (cells, images or folders).
- **Save**: **Data (CSV)** writes the values behind the graph as a comma-separated table, **PNG** and **SVG**
  the picture on a white background (SVG can be edited in Illustrator or Inkscape). They go to the folder
  `graphs` in the results folder.

**+ Add graph** adds a graph with its own measure and kind; **×** removes a graph, and **Reset graphs** brings
back the overview. The page remembers the graphs, also for the next analysis (a graph of a channel the
analysis does not have is not shown). **Conditions** switches conditions on or off in all graphs.

Click a point in an enlarged graph to open that cell in the viewer. A focus found in 3D (*per focus*) also
brings the viewer to its slice; a track opens at its first frame.

## Time-lapse

For a time-lapse (more than one frame) the overview starts with the number of foci per cell **over time**: the
mean per frame per condition, with its SEM as a band. Tick **relative to the first frame** to divide by the
mean of the first frame of the condition: the repair kinetics, comparable between conditions that start at
another level; **per image** adds a dotted line per image. Times are in minutes when the images say the time
between frames, otherwise in frames.

With **Track cells** on (Time-lapse settings) there is more:

- **Tracks**: one line per tracked cell, with the mean per condition as a thick line.
- **Track length**: a histogram of the number of frames per track. The **Tracking** table under the graphs
  gives per condition the number of tracks, how many are in all frames, the median length, the number of
  divisions, and the tracks that appear (start later without a parent) or disappear (end early without
  dividing). Many short tracks, or many that appear and disappear, mean that the tracking often loses cells.
- **Around division**: the measure of the mother cell before each division and of the daughters after it,
  with time 0 at the frame where the daughters appear; thin lines per division and the mean ± SEM over the
  divisions (where at least 3 take part). After the division the line is the mean of the daughters, or with
  **daughters together** their sum, to compare with the mother. With overlap tracking a cell that the
  segmentation splits in two halves also counts as a division; Trackastra is more reliable here.
- **Per track** measures, in the measure list: the number of foci at the start and the end of the track, its
  mean and its peak, the frame of the peak, the time from the start to the peak, the time from the peak until
  the count is at most half the peak, and the count just before the cell divides. They are one value per
  track, so they can be shown as points and box and tested like any other measure. Which of them make sense
  depends on the experiment: a peak and a half-time fit foci that appear after damage and are repaired, not
  foci that stay.

**Save track table** writes `tracks.tsv`, one row per track with all these values (see
[Table columns](../reference/tables.md#trackstsv-one-row-per-track)), to the results folder, to analyze further
in Excel, R or Python.

## Comparing conditions

The table under the graphs tests the measure of the enlarged graph (or, with none enlarged, of the first graph
that is not over time). It gives per condition the number of values, mean, SEM, standard deviation and median,
and the p-value of every pair of conditions. A graph over time is not tested: test a measure per track
instead. **Test per** says what counts as one independent value:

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

An analysis keeps everything the viewer needs: besides the tables (`cells.tsv`, `foci.tsv`) and the settings, the
folder `.viewer` in the results folder holds the outlines of the cells and the foci of every image and frame.
So any analysis can be looked at again later, also of another experiment: choose it with **Other folder…**.
When its images are not in the experiment, the banner has **Open the images of this analysis**: its images
become the experiment (per condition, as analyzed), its folder the results folder and its settings the current
settings, and the viewer shows its outlines and foci for every image, without analyzing again. The images must
still be where they were analyzed. (**Open results folder**, at the bottom left, only opens the folder in the
file explorer.)

## Comparing two analyses

**Compare with** chooses an analysis to show next to the one shown: a previous one, or **Other folder…**, for
example an analysis with other foci settings or without deconvolution. Its conditions are shown next to those of
the analysis shown, in a paler color of the same, with its date and time after them ("Control · 9 Dec 14:30";
the folder name for an analysis in another folder); the graphs and the table of tests include them. The banner
lists the settings that differ between the two analyses. **—** shows the analysis alone again.

The p-value between a condition and the same condition of the other analysis treats them as independent, while
they are the same images analyzed twice: read it as a rough measure of the difference only.

## Saving

**Save** under an enlarged graph writes its data (CSV) or its picture (PNG, SVG) to the folder `graphs` in the
results folder; **Save track table** writes `tracks.tsv`. **Open results folder** opens that folder.
