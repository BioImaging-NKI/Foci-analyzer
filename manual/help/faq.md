# Questions and problems

Something else, or none of this helps? Save a problem report (Preferences page,
[Problem report](../guide/settings-page.md#problem-report)) and send it to whoever helps you, or attach it
to an issue on GitHub.

## Foci Analyzer does not open in the browser

Open `http://127.0.0.1:8770/` yourself. **Quit** at the top right stops Foci Analyzer. When you close its window
(or tab) instead, it stops by itself a minute later, unless *Analyze all images* or an update is running.
A window that you leave open keeps it running, also when the browser lets the window sleep after hours in the
background: the window continues where it was when you use it again. Only when the browser ends without closing
its windows (a crash) does Foci Analyzer wait 12 hours before it stops. Started a second time, it opens the window
that is already running in a new tab.

## Foci Analyzer is open in another tab

Only one tab of Foci Analyzer works at a time: the one opened last. Older tabs say *Foci Analyzer is open in
another tab*; close them, or click **Use this tab** to work there again (the other tab then waits).

## The first analysis takes long

Starting a neural network takes up to a minute the first time (the status bar says so); the next analyses
take seconds. Foci Analyzer starts the networks in use when the window opens, to save that time.

## Are the networks using the graphics card?

The [Preferences page](../guide/settings-page.md) says per network whether it runs on the graphics card or the
CPU processor. StarDist always runs on the CPU processor on Windows (fast enough; the version of TensorFlow that can
use the graphics card is a hundred times slower there).

## The nuclei are not found well

- Check the *Nuclei channel*.
- Try another method or model: StarDist is robust for nuclei; Cellpose and InstanSeg for cells and tissue.
- *Smallest diameter* and *Largest diameter* (under **Advanced**) remove objects outside that range: check that your nuclei fit.
- For Cellpose, give the *Expected diameter* (under **Advanced**) when the automatic one is off.
- Use **Color cells by** *label* to see where one object ends and the next begins.
- Single wrong nuclei can be [removed from the analysis](../guide/viewer.md#removing-cells-from-the-analysis).

## Too many or too few foci

- The *Foci size* matters as much as the *Threshold*: it sets the filter scale and the smallest distance
  between two foci. Measure a few foci (their width at half maximum) and use that.
- Move the *Threshold* slider and watch the markers: they follow at once.
- For conditions that differ strongly in foci numbers, *Noise from* `fixed value` gives the same absolute
  threshold for all images.

## Why do some markers have a white ring?

A white ring (with a black edge, visible when zoomed in) marks a focus that colocalizes with a focus of
another foci channel. Switch **Colocalization** (++o++) off to hide these rings. (With **Rings instead of dots**, ++d++, every focus has a ring in the color of its channel.)

## The Fiji images have no overlay

The overlay is lost when the TIFF is saved compressed. Use the files as Foci Analyzer writes them.

## The results do not match the Fiji macro

Foci Analyzer uses its own methods (a threshold in units of the noise, foci extents at half maximum, 3D
detection); its counts are not meant to equal those of the Fiji macro.

## Where are my settings and removed cells?

The analysis settings are in `settings.toml` in every results folder, and remembered by the window.
Removed cells are in `removed_cells.tsv` in the results folder: with another results folder, no cells are
removed.
