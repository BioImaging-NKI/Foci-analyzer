# Keys and menus

On the **Analyze** page, when no text box has the focus. The keys are also shown next to their buttons, and
all of them under **Keys** at the top of the Analyze page and in the [menu bar](#the-menu-bar).

| Key | What it does |
|---|---|
| ++s++ | Segment nuclei (or Segment cells): the nuclei or cells only, without the foci |
| ++a++ | Analysis preview |
| ++l++ | Live on or off |
| ++1++ … ++9++ | show or hide channel 1 to 9 |
| ++c++ | Cells overlay |
| ++f++ | Foci outlines |
| ++m++ | Foci markers |
| ++d++ | Foci markers as dots or rings |
| ++n++ | Numbers |
| ++e++ | Smooth outlines |
| ++o++ | Colocalization |
| ++p++ | Slice, Max projection, EDF projection (and Sum, when the foci are detected on it) |
| ++r++ | Raw, Deconvolved or Filtered image of the foci channels: only those that are there (never computes one) |
| ++arrow-down++ ++arrow-up++ | previous and next slice (not while a slider has the focus) |
| ++comma++ ++period++ | previous and next slice |
| ++arrow-left++ ++arrow-right++ | previous and next time frame (not while a slider has the focus) |
| ++bracket-left++ ++bracket-right++ | previous and next time frame; in an image without frames, previous and next slice |
| ++space++ | play or pause the time-lapse (not while a button or another control has the focus) |
| ++page-up++ ++page-down++ | previous and next image of the list |
| ++t++ | Tracks (a tracked time-lapse) |
| ++x++ | remove the selected cell (or cells) from the analysis, or put them back |
| ++ctrl+z++ ++ctrl+y++ | undo the last removal of cells (or putting them back, also all at once), and do it again |
| ++0++ | Fit: the whole image |
| ++plus++ ++minus++ | zoom in and out |
| ++esc++ | close a help text; clear the selection of cells; leave full screen |
| ++f11++ | Full screen on or off (on every page; also **View › Full screen**) |

Mouse: wheel to zoom, drag to move, click a cell to select it. **Ctrl** + wheel: Z slice; **Alt** + wheel: time
frame (with only slices or only frames, both wheels step through those). **Ctrl** + click: add a cell to the selection or drop it; **Shift** + drag: select the cells in a box.

## Everywhere

These work on every page, and also when a text box has the focus. The menu bar at the top shows them too. On macOS, use
++cmd++ instead of ++ctrl++.

| Key | What it does |
|---|---|
| ++ctrl+1++ ++ctrl+2++ ++ctrl+3++ | the Experiment, Analyze and Results page |
| ++ctrl+comma++ | the Preferences page |
| ++ctrl+n++ | new experiment |
| ++ctrl+o++ | open images; with ++shift++: a folder of images |
| ++ctrl+s++ | save the settings to a file |
| ++ctrl+shift+s++ | save the view as a picture (as **View** under Save images) |
| ++ctrl+shift+r++ | the Results page in a window of its own |
| ++ctrl+plus++ ++ctrl+minus++ ++ctrl+0++ | larger or smaller text and buttons, and back to the normal size |
| ++ctrl+r++ | load the window again |
| ++f1++ | this manual |
| ++ctrl+q++ | quit (Windows, Linux; macOS ++cmd+q++) |

## Results page

When a cell is selected (see [The Cell card](../guide/results.md#the-cell-card)) and no text box has the focus:

| Key | What it does |
|---|---|
| ++arrow-left++ ++arrow-right++ | previous and next frame of the selected track (not while a slider has the focus) |
| ++esc++ | clear the selection |

## The menu bar

The menu bar holds everything that is not tied to one page. Every key of the Analyze page is in it as well, with its
key next to it: choosing it does the same as the key, and shows the Analyze page first. A tick shows what is on.

| Menu | What is in it |
|---|---|
| **File** | New experiment, **Recent experiments** (the last 8), All experiments, Open a results folder; open images or a folder of images; load and save settings; **Save the view as a picture**; show the results folder; Preferences; Quit |
| **Edit** | Undo and Redo (of typing, or of removing cells); cut, copy, paste; remove the selected cells or put them back (++x++); clear the selection of cells (++esc++) |
| **View** | **Go to** a page; the Results page in a window of its own; fit and zoom; **Channels** (1 to 9); raw, deconvolved or filtered; slice or projection; **Time and slices**; **Overlays** (all eight, as on the Analyze page); **Theme** (dark, light, or as the computer); larger or smaller text and buttons; full screen; load the window again |
| **Images** | previous and next image; Analysis preview, Segment only, Live; Analyze all images, Analyze the selected images, Stop; leave the selected images out, take them in again, or remove them from the experiment; **show the image file in its folder**, or **open it with its program** (for example Fiji) |
| **Help** | this manual (++f1++); Keyboard shortcuts; **What's new** in this version; check for updates; report a problem; show the log file; Foci Analyzer on GitHub; About |

The selected images are those ticked on the [Experiment page](../guide/experiment.md). Show and Open the image file use
the image in the viewer, or else the one selected image. Channels that the image does not have are left out of
**Channels**; Tracks and Colocalization are gray when there are none.
