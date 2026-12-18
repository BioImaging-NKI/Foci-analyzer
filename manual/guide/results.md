# The Results page

The Results page shows an analysis as graphs, compares the conditions, and lists the results in a table you can
sort and click. An *analysis* is a named set of results with one set of settings, which grows as more images are analyzed with
those settings: usually the latest, but a previous one can be shown too (see below). When the settings
have changed since that analysis, a banner says so: the results then belong to the earlier settings.

![The Results page](../images/results.png)

## In a window of its own

**⧉ Own window** at the top right of the page (or ++ctrl+shift+r++) shows the Results page in a second window, for example
on a second screen, next to the images on the Analyze page. What you open in the viewer from there (**Open in viewer** on the Cell card, a
double click on a row of the table) appears in the main window. Close the second window to have
the Results page in the main window again.

## The graphs

The page opens with an overview: small graphs of the main measures of the analysis, made from its tables, and
above them one of these graphs large:

- the **number of foci** per cell, per foci channel;
- the **focus size** and the **integrated focus intensity** (summed above the local background), per focus;
- the **colocalization** of the foci, when there are two or more foci channels;
- the number of **cells per image** (in a time-lapse: per frame);
- in a time-lapse: the number of foci **over time**, and with tracking the **track length** and the number of
  foci **around division** (see [Time-lapse](#time-lapse)).

**Click a small graph** to show it large. The large graph is always at the same place, and the small ones stay
where they are; the one shown large has a green border. The settings of the large graph are beside it (above it in
a narrow window):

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
  `exported graphs and tables` in the results folder.

**+ Add graph** adds a graph with its own measure and kind; **×** removes a graph, and **Reset graphs** brings
back the overview. The page remembers the graphs, also for the next analysis (a graph of a channel the
analysis does not have is not shown). **Conditions** switches conditions on or off in all graphs.

In the large graph, point at a dot or a line to see which cell, track or image it is. **Click** it to select
that cell: the [Cell card](#the-cell-card) on the left shows it, and the other graphs mark it (a ring in the
graphs of cells and tracks, the track drawn on top in the graphs over time). A focus selects the cell it lies
in, a track its first frame, and an image opens in the viewer.

## The Cell card

The card under the settings on the left shows the selected cell as the analysis found it:

- its **picture** in the frame shown: the image around the cell, its outline in white, its neighbors in gray and
  its own foci in the color of their channel. It is shown as the viewer on the Analyze page shows it: the channels
  in the same colors (also *Foci Analyzer* or *the image's* colors, and colors picked by hand) and, when the
  viewer shows the same image, with the same contrast and channels on or off, otherwise with the contrast the
  viewer would start with. The overlays follow the viewer as well: the foci as
  outlines, dots or rings (with their *Ring size*), white rings and outlines for colocalizing foci, smooth outlines, and
  the *Opacity*. **Cells** off leaves out the neighbors. A cell
  removed by hand has a red outline. The picture comes from the results folder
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

The card **Tests** under the large graph tests the measure of that graph. It gives per condition the number of values, mean, SEM, standard deviation and median,
and the p-value of every pair of conditions. A graph over time is not tested: test a measure per track
instead. **Test per** says what counts as one independent value:

- *cell*: every cell (Mann-Whitney test). Cells of one image are not independent of each other, so this
  easily gives very small p-values.
- *image*: the mean per image (Welch t-test).
- *folder*: the mean per folder, when every folder of a condition is one experiment (Welch t-test). This is
  the careful choice for biological replicates.

All p-values of a comparison are corrected for multiple testing (Holm).

## The table

The table under the tests holds the numbers behind the graphs. The buttons above it choose the rows:

- **Conditions**: per condition the number of images and cells and, for every measure, the mean of its images ±
  the standard error of the mean (SEM);
- **Images**: per image the number of cells, the total number of foci, the mean of every measure per cell, the
  number of cells to check and remarks on the whole image (in a time-lapse the cells of all frames together: 9
  cells in 12 frames count as 108);
- **Cells**, **Foci** and, with tracking, **Tracks**: one row each, with all their measures.

**Click the name of a column** to sort by it, and again to turn the order around. **Click a condition or an image**
to see what is in it: the name then stands above the table, and **×** there shows everything again. **Click a cell,
focus or track** to select that cell: the [Cell card](#the-cell-card) shows it and the graphs mark it. A **focus** also gets a yellow ring in
the picture of the card, and *Slice* shows the slice it is in. It works the
other way as well: a cell selected in a graph is marked in the table. With the table active, **↑** and **↓** go on to
the next row, and **Enter** or a double click opens the cell in the viewer. **Open**, which appears when you point at
an image, opens that image.

**Only cells to check** (Cells) leaves the cells with a remark in the `check` column, for example a cell on the image
edge, much larger or smaller than the others, or with many foci. They are never left out of the results
automatically: look at them, and remove a cell in the viewer if needed
([The viewer](viewer.md#removing-cells-from-the-analysis)).

**Copy** puts the rows shown on the clipboard, to paste in Excel; **Save (CSV)** writes them to the folder `exported graphs and tables` in
the results folder. Both keep the order of the table. The conditions switched off on the left are left out. The
complete tables are in the results folder ([Table columns](../reference/tables.md)).

## Speed

The page reads the tables of an analysis once, as columns of numbers (a time-lapse of a few hundred thousand
foci in a fraction of a second), and reads them again only when another analysis is shown or compared. A graph
is drawn again only when what it shows changed. The graphs over time are drawn by the page itself, so a
thousand tracks or more stay quick to point at and click.

## Analyses

The analyses of the results folder are cards at the top of the page; the one shown has a yellow border. An
analysis has a name (*Analysis 1*, *Analysis 2*, …; **✎** on its card renames it, for example to *wider
border*) and grows: analyzing more images with its settings adds them to it, and its tables always hold all of
its images, not only the ones analyzed last.

![The analyses of the results folder](../images/analyses.png)

A card shows:

- for the analysis shown, its main settings (method, foci channels, deconvolution, tracking); for the others,
  their own values of the settings in which they differ from the one shown (hover for both values);
- per condition, how many of its images the analysis holds (images left out on the Experiment page do not
  count), and how many of its images are no longer in the experiment;
- when it was started and last added to, its number of images, and the version of Foci Analyzer.

Its buttons:

- **Show**: the page and the viewer show that analysis.
- **Compare** / **Stop comparing**: see [Comparing two analyses](#comparing-two-analyses).
- **Use its settings**, when the current settings are not its settings: they become the current settings,
  and the viewer then shows its outlines and foci again, for every image it analyzed, without analyzing. (Save
  your own settings first with **Save settings…** if you want to keep them.)
- **Analyze the other *n***: analyzes the images of the experiment that it does not hold yet, with its
  settings, and adds them to it. A previous analysis becomes the latest one again.
- **Delete…**, on a previous analysis: deletes it from the disk, after a warning: its tables, settings and
  outlines in `previous analyses/<its name>`. This cannot be undone; the images themselves are not touched.
  Files of your own in that folder stay. When it was shown, the page shows the latest analysis again. The
  latest analysis cannot be deleted this way.

**Fold** shows only the names. The last card, **Show…** and **Compare with…**, takes an analysis of another
results folder.

When the settings differ from those of the latest analysis in the results folder, **Analyze** first asks
**Which analysis?**, with the settings that changed:

- **Start a new analysis** (the default), with a name: the latest analysis stays as it is. It moves to the folder
  `previous analyses/<its name>` in the results folder, with its tables, settings and the outlines and foci the
  viewer shows, and the Results page can show it again. The new analysis starts with the images analyzed now.
- **Update “…”**: the latest analysis gets the new settings. All its images that are still in the experiment
  are analyzed again (with the ones asked), and its tables are replaced.
- **Add to “…”**, when a previous analysis has exactly the current settings (for example after **Use the
  settings of this analysis**): the images join that analysis, which becomes the latest one again.

With the same settings there is no question: the images join the latest analysis.

When the current settings are not those of the analysis shown, the banner says so and has **Use the settings of
this analysis**, as on its card. Choosing another results folder on the Experiment page shows its latest
analysis. Analyses made before version 2.0.0b20 are named by their date and time.

Images left out on the Experiment page, or no longer in the experiment, are not used on this page: the banner
names them, and **Use them too** uses them anyway (**Leave them out again** undoes that). Their results stay in
the analysis and in its tables in the results folder.

An analysis keeps everything the viewer needs: besides the tables (`cells.tsv`, `foci.tsv`) and the settings, the
folder `.viewer` in the results folder holds the outlines of the cells and the foci of every image and frame.
So any analysis can be looked at again later, also of another experiment: choose it with **Show…** on the last
card.
When its images are not in the experiment, the banner has **Open the images of this analysis**: its images
become the experiment (per condition, as analyzed), its folder the results folder and its settings the current
settings, and the viewer shows its outlines and foci for every image, without analyzing again. The images must
still be where they were analyzed. (**Open results folder**, at the bottom left, only opens the folder in the
file explorer.)

## Comparing two analyses

**Compare** on the card of an analysis (or **Compare with…** on the last card, for an analysis of another
results folder) shows it next to the one shown, for example an analysis with other foci settings or without
deconvolution. Its card gets a dashed blue border. Its conditions are shown next to those of the analysis shown,
in a paler color of the same, with its name after them ("Control · Analysis 1"; with the folder name when both
analyses have the same name); the graphs and the table of tests include them. The banner lists the settings
that differ between the two analyses. **Stop comparing** shows the analysis alone again.

The p-value between a condition and the same condition of the other analysis treats them as independent, while
they are the same images analyzed twice: read it as a rough measure of the difference only.

## Saving

**Save** under an enlarged graph writes its data (CSV) or its picture (PNG, SVG) to the folder `exported graphs and tables` in the
results folder; **Save track table** writes `tracks.tsv`. **Open results folder** opens that folder.
