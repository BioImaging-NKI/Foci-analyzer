# Questions and problems

Something else, or none of this helps? Save a problem report (Preferences page,
[Problem report](../guide/settings-page.md#problem-report)) and send it to whoever helps you, or attach it
to an issue on GitHub.

## The window of Foci Analyzer does not open

Foci Analyzer has a window of its own (made with [Electron](https://www.electronjs.org/)); it does not run in your web
browser.

- *The window of Foci Analyzer (Electron) is not installed or not complete*: run the setup again and choose **Update it,
  or add networks**. Your settings, experiments and results stay.
- *The window of Foci Analyzer could not be opened*: a security program or a rule of your institute may block it. The
  message names the file that has to be allowed; ask your IT department. Foci Analyzer is not signed.
- *Port 8770 cannot be used*: another program uses it. Start Foci Analyzer with `--port 8771` (or another number), for
  example in the properties of its shortcut.

## Does Foci Analyzer keep running when I close its window?

No. Closing the window stops it. While *Analyze all images* is running it first asks whether to finish the analysis
without the window; it then stops when the analysis is done. The installation of a network or an update is finished as
well. Starting Foci Analyzer a second time shows the window that is already open.

## The text in the window is too small or too large

**View → Larger text and buttons** and **Smaller text and buttons** (++ctrl+plus++ and ++ctrl+minus++); **Normal size**
(++ctrl+0++) goes back.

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
