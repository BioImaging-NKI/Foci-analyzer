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
    - *Over time* and *Around division*: for a time-lapse, see below.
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

In an enlarged graph, point at a dot or a line to see which cell, track or image it is. **Click** it to select
that cell: the [Cell card](#the-cell-card) on the left shows it, and the other graphs mark it (a ring in the
graphs of cells and tracks, the track drawn on top in the graphs over time). A focus selects the cell it lies
in, a track its first frame, and an image opens in the viewer.

## The Cell card

The card under the settings on the left shows the selected cell as the analysis found it:

- its **picture** in the frame shown: the image around the cell, its outline in white, its neighbors in gray and
  its foci in the color of their channel. It is shown as the viewer on the Analyze page shows it: the channels
  in the same colors (also *Foci Analyzer* or *the image's* colors, and colors picked by hand) and, when the
  viewer shows the same image, with the same contrast and channels on or off, otherwise with the contrast the
  viewer would start with. The overlays follow the viewer as well: **Cells** off leaves out the neighbors,
  **Foci** and the foci channels switched off leave out those foci, **Colocalization** outlines the foci that
  colocalize, and **Smooth outlines** draws smooth lines. The picture comes from the results folder
  of the analysis shown (its folder `.viewer`), so it shows that analysis even when the current settings
  differ; the image itself must be in the experiment.
- of a stack: **Max** shows the max projection, **Slice** one slice; the slider, **↑** and **↓**, or the
  mouse wheel over the picture step through the slices, and **P** switches between the two. The card starts as
  the viewer shows the image (the projection, or the slice the viewer shows); a slice starts in the middle of
  the cell in Z, and stays when you step through the frames of a track.
- in a time-lapse with tracking: **◀ ▶** and the slider step through the frames of its track (or press **←**
  and **→**), and **▶** in the middle plays them. The small graph below shows the track over time (the measure
  of the enlarged graph over time, else the number of foci) against the cells of its condition: their median
  and the middle 50 %. Click it to go to that frame. The graphs over time mark the frame shown.
- its **values**: image, condition, frame, cell number, track (its frames, the track it comes from and the
  frame where it divides), area and number of foci per channel, and the remarks of *Cells to check*.

**Open in viewer** shows the cell on the Analyze page, in that frame. **×** or **Esc** clears the selection.

## Time-lapse

For a time-lapse (more than one frame) the overview starts with the number of foci per cell **over time**.
**Show** chooses how:

- *Mean ± SEM*: the mean per frame per condition, with its SEM as a band; **per image** adds a dotted line per
  image.
- *Each track and the mean* (with tracking): one line per tracked cell, with the mean per condition as a thick
  line. With one condition every track has its own color, the color of its cells in the viewer (*Color cells
  by: track*); with more conditions the color of its condition. Point at a line to see which track it is, and
  click it to show the cell in the [Cell card](#the-cell-card).
- *Median and spread (bands)*: per condition the median per frame, with the middle 50 % and 80 % of the cells
  as bands: how the cells spread, also with thousands of tracks.

With one condition and tracking the graph starts with every track, otherwise with the mean. Tick **relative to
the first frame** to divide by the mean of the first frame of the condition: the repair kinetics, comparable
between conditions that start at another level. Times are in minutes when the images say the time between
frames, otherwise in frames. A selected track is drawn on top of the graph in all three ways, where the axis
reaches it.

With **Track cells** on (Time-lapse settings) there is more:

- **Track length**: a histogram of the number of frames per track. The **Tracking** table under the graphs
  gives per condition the number of tracks, how many are in all frames, the median length, the number of
  divisions, and the tracks that appear (start later without a parent) or disappear (end early without
  dividing). Many short tracks, or many that appear and disappear, mean that the tracking often loses cells.
- **Around division**: the measure of the mother cell before each division and of the daughters after it,
  with time 0 at the frame where the daughters appear; thin lines per division (in the color of the mother's
  track with one condition) and the mean ± SEM over the divisions (where at least 3 take part). After the division the line is the mean of the daughters, or with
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
on the image edge, much larger or smaller than the others, or with many foci; click one to see it in the
[Cell card](#the-cell-card), and with **Open in viewer** there remove it from the analysis if needed
([The viewer](viewer.md#removing-cells-from-the-analysis)).

## Speed

The page reads the tables of an analysis once, as columns of numbers (a time-lapse of a few hundred thousand
foci in a fraction of a second), and reads them again only when another analysis is shown or compared. A graph
is drawn again only when what it shows changed. The graphs over time are drawn by the page itself, so a
thousand tracks or more stay quick to point at and click.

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
