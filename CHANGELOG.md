# Changes

Every entry says whether results change.

## Unreleased

Results change for widefield deconvolution (*Fewer out-of-focus rings*, below). Otherwise they do not change, except for stacks without a Z spacing in their file once you enter one (*Z spacing*,
below), and for deconvolution with a *Sample medium* other than the immersion.

- **Foci Analyzer has a window of its own** (Electron) instead of one of Edge, Chrome or your browser. The setup and the
  update download it (150 MB; 0.4 GB on the disk). It looks and works the same on every computer, has the icon of Foci
  Analyzer in the taskbar, and opens at the place and size you left it. The page no longer opens in a browser, and the
  setting *Open Foci Analyzer in a window of its own* is gone. Updating takes over the choices made in the page (theme,
  colors, graphs); installing with the setup starts with the default ones.
- **Menu bar**: File, Edit, View, Images and Help, with keys that work everywhere (Ctrl+O open images, Ctrl+1 to Ctrl+3
  for the pages, F1 for the manual). Every key of the Analyze page is in it too, with its key: View has the overlays,
  channels, zoom, slices and frames, with ticks for what is on; Images has the previous and next image, Analysis
  preview, Live, and Leave out or Remove for the selected images. Also new: File › Recent experiments and Save the view
  as a picture (Ctrl+Shift+S), Images › Show the image file in its folder or Open it with its program (for example
  Fiji), Help › What's new and Show the log file. Theme and Full screen are in View instead of at the top of the page.
  See Keys and menus in the manual.
- **Results in a window of its own**: with **Own window** at the top, for example on a second screen next to the images.
  **Open in viewer** shows the cell in the main window.
- **Dropped files and folders are always found**, also on a network drive: Foci Analyzer now gets their real place and no
  longer searches for them by name.
- **File and folder dialogs** open at once, and in front of the window.
- **Closing the window stops Foci Analyzer** right away; the button Quit is gone. While Analyze all images is running it
  asks first: finish without the window (it tells you when it is done), or stop.
- The taskbar shows the progress of Analyze all images. The notice when it is done no longer needs permission.
- **The size of every image on the Experiment page**: below each picture, and in the list, its width × height in
  pixels, its number of slices (z) and its number of time points (t); of a file with several images, of each image.
- **Fewer out-of-focus rings after widefield deconvolution**: the PSF now reaches 5 µm from its center instead of
  2.5 µm, so the rings of out-of-focus light are put back into the foci they came from instead of staying in the
  image. Compared with Huygens on stacks with 1 µm steps the result is much closer (correlation 0.89 to 0.95); the
  deconvolution takes about 10 % longer. **Results change** for widefield deconvolution.
- **Sample medium for deconvolution** (Foci, Advanced): what the cells are in, such as water, Vectashield or ProLong
  Gold or Glass, or a refractive index. When it differs from the immersion, the PSF gets the spherical aberration
  this gives at the middle of the stack, as in Huygens; *Coverslip to first slice* is for organoids or tissue that
  lie higher. **Results change** only when you choose a medium; the default is *same as immersion*.
- **What the deconvolution used is written down**: `deconvolution.tsv` in the results folder gives per image and
  channel the optics, sampling and iterations as used, and which values were estimated. With *Also save images with
  overlays* the PSFs go to the folder `images` as one TIFF with a channel per PSF (usually one file per experiment). Results do not change.
- **Z spacing for stacks whose file has none** (often a TIFF saved by Fiji): the field *Z spacing* appears in the Image
  settings for such a stack. With it, these stacks can be deconvolved, and sizes and distances in 3D are right; before,
  the slices were taken one pixel size apart. **Results of these stacks change** once you enter it. Images whose file
  gives a Z spacing keep their own and are not analyzed again.
- **Delete a previous analysis**: **Delete…** on its card on the Results page removes it from the disk (its tables,
  settings and outlines), after a warning that this cannot be undone.
- **Fixed**: a double click on a row of the table opens the cell in the viewer again.
- **Setup**: the folder page names the disk space the program needs (about 0.9 GB instead of 40 MB), and the last page
  before installing lists in words what is installed and which networks come from your own environments.
- **About 4 GB less on the disk with Cellpose 4**: it now uses the same PyTorch as the other networks, stored once,
  when that PyTorch works with it. This applies to new installations of Cellpose 4: to free the space in an existing
  one, delete the folder `cellpose4-env` in the program folder and install Cellpose 4 again with the setup.
- **The folder of the networks is now called `networks-env`** (was `models-env`) in the program folder. Foci Analyzer
  renames it by itself when it starts after the update, and a Python of your own chosen in that folder under
  Preferences is still found. Results do not change.
- **Setup**: all networks are ticked, Cellpose 4 too. Untick one to use a network already installed in an environment
  of your own (the next page), also one the setup found on this computer.
  An update no longer asks about the desktop shortcut: it keeps the one there is, and makes none when there is none.
- **Less on the disk after an upgrade of the networks**: the setup, the update and Upgrade remove from the download
  cache what no network uses any more, such as the PyTorch of before (often 4 to 8 GB). Results do not change.
- **Change the order of the images, and move them to another condition**, by dragging (Experiment page): a picture,
  a line of the list, or a folder or file in the Conditions card (⠿). The experiment keeps the order; the list, the
  viewer and the tables follow it. Results do not change.
- **Remove images from the experiment**: select them and press **Remove** (Experiment page). An image added as a file
  leaves its condition; one found in a folder is listed as removed under that condition, with **Put back**. The
  files stay on the disk. Results do not change.
- **Settings, Own Python for this network**: the button **Installed** goes back to the network installed with Foci
  Analyzer.

## 2.0.0b28 (2026-12-17)

- **Fixed: Remove objects on the image edge** did not work with StarDist, Cellpose and InstanSeg on images with small
  pixels (below 0.2 µm; InstanSeg below about 0.5 µm; StarDist also with an Expected diameter above 40 pixels): the
  outlines stopped 1 to 5 pixels before the edge, so nuclei cut by the edge stayed in the tables. **Results change** for such images: these nuclei are now removed (or, with the
  setting off, outlined up to the edge and marked *on edge*), and outlines close to the edge can change slightly. The
  nuclei are segmented once more. Analyze the images again to correct earlier tables.
- **Spotiflow**: for some image sizes the last row and column of the image it got were black. Foci at the right and
  bottom edge of the image can change slightly.

## 2.0.0b27 (2026-12-17)

Results change only where an item says so.

- **Foci no longer go missing in the preview.** Analysis preview sometimes showed the nuclei without their foci. The tables
  and Analyze all images were not affected.
- **Better estimates.** Estimate for the foci uses at least 10 nuclei when the image has them, so zooming in on one nucleus no
  longer gives a threshold in the noise. It also uses the deconvolved image right after Segment nuclei, and no longer stops
  at 50. Estimate for the iterations looks at five areas instead of only the brightest one. **New estimates can differ**;
  your settings stay until you press Estimate.
- **Count only the intense foci**: the threshold slider is logarithmic and goes to 200, or 10,000 with deconvolution.
- **Foci easier to see**: show them as rings instead of dots (key D) with an adjustable size, and set the opacity of all
  overlays. Smooth outlines are on and foci outlines off at first. Colocalization also switches the white rings; its white
  outlines need Foci outlines and the method overlap.
- **Faster**: several steps of the preview, on CPU and GPU (about 2- to 6-fold after zooming in). Changing the smallest or
  largest diameter no longer segments again, and going to another image never starts an analysis. In a preview of a part,
  foci near its edge can change slightly.
- **Nuclei in widefield stacks** are found on the EDF projection by default (Projection to segment: automatic); confocal
  stacks keep the max projection. **The outlines of widefield stacks change** with the default settings; saved settings keep
  their own choice.
- **The Cell card** (Results) shows the foci as the viewer does. Click a focus in the table and the card points it out with a
  yellow ring.
- **Background in the cell table**: the new column `background_chN` is the median outside all cells. The mean intensity
  `mean_chN` is, as before, without background subtraction.
- **Smallest diameter** is 3 µm by default (was 4), and both diameters are now under Advanced. **More small objects are kept**
  with the default settings.
- **Deconvolve before segmenting** takes 5 iterations (was 3), and is not used together with the EDF projection. **The
  outlines change** when it is on.
- **Multi-scale** measures the noise on slightly more points. **Results can change in the last digits.**
- Fixed: "Access is denied" when removing or restoring a cell with the results folder in surfdrive or OneDrive.
- Fixed: Estimate said that there were no nuclei while the viewer showed them.
- Fixed: the white rings around colocalizing foci disappeared in the whole image after removing one cell.
- Names and places: EDF projection is the name everywhere and always in View, Deconvolve the foci channels is no longer
  under Advanced, and removed cells come back with **Restore these …** and **Restore all …**. Graphs and tables saved on the
  Results page go to the folder `exported graphs and tables` (was `graphs`).

## 2.0.0b26 (2026-12-16)

- **Faster.** A stack of 2048 × 2048 pixels and 29 slices on a laptop with a Quadro RTX 3000: deconvolution of a
  channel (40 iterations) 96 s (was 168 s), extended depth of focus 3 s (was 20 s), the filters 2 to 3 s (were 8 to
  17 s), multi-scale 21 s (was 51 s). The filters, the extended depth of focus and multi-scale now use all cores of
  the CPU processor, and for large stacks the graphics card when it is free; a newer card gains more. Results change
  in the last digits only, except for multi-scale (see below).
- **Going back to an image shows it as you left it**: its cells and foci, the view (slice, projection, EDF) and the
  deconvolved and filtered images, without computing anything again. Before, the deconvolution was often done again,
  without its progress in the status bar. As many images are kept as fit in a quarter of the memory of the computer.
  Results do not change.
- **The view EDF says what it is doing** in the status bar, with a percentage. Results do not change.
- **Projection to segment** (Nuclei / cells, Advanced, for stacks): the nuclei or cells are segmented in 2D on the
  maximum projection (as before) or on the extended depth of focus, which is made after the deconvolution. Results
  only change when you choose the extended depth of focus.
- **Deconvolve before segmenting** is the new name of *Deconvolve first* (Nuclei / cells). The view **Deconvolved**
  now shows the deconvolved nuclei or cells too, and they are kept on disk like those of the foci channels. It takes
  3 iterations for widefield images (was 10): more brings out the texture inside the nuclei, which breaks up their
  outlines. **The outlines of widefield stacks change** when this is on.
- **Clicking Deconvolved keeps the cells and foci** that are there. Results do not change.
- **Spotiflow** gets the image without a filter before it, so it starts sooner; the image is filtered afterward, to
  find how far each focus reaches. Results do not change.
- **The slider of the threshold goes up to 100** when the foci channels are deconvolved (else 50); a number up to 200
  can be typed. Results do not change.
- **Fixed: a deconvolved image shown much too bright** (for example raw 147–973, deconvolved 0–5): its range is now
  never narrower than that of the raw image. The range is also written in the values of the image itself when it is
  shown scaled down (peaks above 65535). Results do not change.
- **Multi-scale**: the noise per size is now measured inside the nuclei or cells only, always at the same places.
  Before, the sample depended on the number of cores of the computer, so two computers could differ in a focus close
  to the threshold. **Results with multi-scale can change slightly.**
- **Results page, graphs**: the chosen graph is always shown large in one place above the small ones, with its
  settings beside it, and the small graphs no longer move. Results do not change.
- **Results page, table**: the conditions, images, cells, foci and tracks in a table. Sort by a column, click a
  condition or an image to see its cells, click a cell to see it in the Cell card and the graphs, double-click to open
  it in the viewer, show only the cells to check, copy or save what is shown. It replaces the cards with the images
  and the cells to check. Results do not change.
- **Less memory**: what is kept of the images looked at before has a limit that fits the computer. Results do not change.
- **CPU processor** is what the window now says where it said *processor*; the switch *Use the graphics card* in
  Preferences says that it is also for the deconvolution and the filters. Results do not change.
- **Deconvolution finds the graphics card** when only some of the environments can use it: it looks at the PyTorch
  of every network (installed with Foci Analyzer or set in Preferences) and takes one built for the graphics card.
  Before, it took the first PyTorch it found, so with an environment for the CPU processor only it was slow although
  another one could use the card. Results do not change (beyond the last digits).
- **Fixed: an analysis with deconvolution that stopped by itself**, as if it was canceled, when PyTorch crashed
  (seen with PyTorch 2.15 for the CPU processor). Foci Analyzer now goes on with its own deconvolution on the CPU
  processor. Results do not change (beyond the last digits).

## 2.0.0b25 (2026-12-15)

- **Deconvolve first** (Nuclei / cells, Advanced): the nuclei or cell channel of a stack is deconvolved before
  segmenting (10 iterations widefield, 3 confocal), which takes the haze around the nuclei of a widefield stack
  away. Off by default; when switched on, the outlines change (they fit more tightly), the intensities do not.
- **Extended depth of focus** no longer shows a bright halo with a dark ring around the nuclei: where there is no
  detail, it takes the slice of the detail nearby. Results with *Detect foci in* `extended depth of focus` can
  change slightly near the edges of the nuclei.
- **A notice when it is done**: Foci Analyzer first asks in its own window whether you want a notice when an
  analysis or installation is done, and only then lets the browser ask for permission. Results do not change.
- **Intensity fraction in foci** is always in the cell table (`foci_chN_intensity_fraction`); the switch under
  Foci is gone. Results do not change: only the column is added to new analyses.
- **Fixed: deconvolution on the processor** when the networks come from another environment (Preferences, Own
  Python for a network, for example a shared installation) and Foci Analyzer has no models environment of its
  own: it now runs in the PyTorch environment of those networks, on the graphics card. Results do not change
  (beyond the last digits, as between graphics card and processor).
- **Key R** switches only between the views that are there (Raw, Deconvolved, Filtered), and a deconvolution
  kept on disk; it no longer starts a deconvolution or an analysis. The buttons still do. Results do not change.
- **Environment of the networks** (Preferences) is gone: each network has its own box in the table, and **Use**
  under Find environments fills in the boxes of all networks an environment holds. An environment set there
  before becomes the own environment of each network it holds. Results do not change.
- **Check versions** is the new name of the button *Ask the networks again* (Preferences, Neural networks).
  Results do not change.
- **Opening another image** grays out the image shown before, with *Reading the image…* in the middle, until
  the new image is there. Results do not change.
- **Fixed: Deconvolve image with Smooth outlines on** gave the error "'NoneType' object has no attribute
  'shape'" (the viewer asked for foci outlines before there were foci). Results do not change.
- **Estimate without nuclei or cells** (after Deconvolve image, or when none were found) now says what to do:
  press Segment nuclei (S) or Analysis preview (A) first, or check the settings under Nuclei / cells. Results
  do not change.

## 2.0.0b24 (2026-12-14)

- **No more images left behind in the temporary folder.** Each start of a neural network or of the deconvolution
  left a folder in the temporary folder of Windows with the last image it got (on one computer 441 folders,
  26 GB, until the disk was full). They are now removed when the network stops, and at every start Foci
  Analyzer removes those older than a day (left by earlier versions, or after a crash). Results do not change.
- **Filtered and Deconvolved after Analyze all images** no longer deconvolve again: the deconvolution is kept
  from 3 s on (was 10 s), and a visible part is cut from the deconvolution of the whole image. The status bar says
  "Reading the deconvolution … kept from before" and "Taking the cells found before" instead of "Deconvolving" and
  "Finding the cells" when that is what happens. Results do not change.
- **Preferences** says in red when the disk is too full (less than 5 GB free) to keep deconvolutions. Results do
  not change.
- **The progress says what an image is doing**, also for a single image: reading, finding the nuclei,
  deconvolving (with a percentage), finding the foci. Before, only a time-lapse said which frame it was at, so a
  long step looked as if nothing happened. When **Analysis preview** is still busy, the analysis says it waits for
  it. Results do not change.
- **This condition only** is grayed out while an analysis runs, like the other buttons, and shows its number of
  images: "This condition only (4)". Results do not change.

## 2.0.0b23 (2026-12-13)

- **Experiment page**: the card with **Open images…** and **Open a folder…** is called **Input data**, so it is
  no longer mistaken for the card **Images** below it, which now says "· 12 in total" instead of "(12)". Results
  do not change.
- **Intensity fraction in foci** is now a normal switch under **Foci**, no longer under Advanced. It stays off by
  default. Results do not change.

## 2.0.0b22 (2026-12-13)

- **Intensity fraction in foci** (Foci, Advanced, *Advanced analysis*; off by default): a column per foci
  channel with the fraction of the cell's intensity that is in its foci, also on the Results page. It depends much
  less on the threshold than the number of foci, and measures recruitment when the protein is also spread through
  the nucleus. The manual has a new section on conditions with a different background. Results do not change
  unless it is switched on (then one column more).
- **The viewer no longer turns white** after clicking around on the Results page. A browser allows a page about
  16 WebGL drawing surfaces and took the viewer's away when the graphs used more; the viewer now gets it back,
  and graphs that are replaced give theirs back at once. Results do not change.
- **Iterations per foci channel.** The best number of deconvolution iterations can differ per channel, with its
  wavelength and brightness. A foci channel now has an *Iterations* of its own (Advanced, under *Deconvolution*);
  empty, it uses the general *Iterations*. **Estimate** fills these in when the channels need clearly different
  numbers (by more than a quarter), and otherwise one number for all, as before. A change deconvolves only that
  channel again. Results change only when a channel gets a number of its own.
- **This condition only**, next to **This image only** (with two conditions or more): analyzes the images of the
  condition of the image in the viewer. **Selected only** is now called **Selected images only**. The **?** there
  says that only these buttons make results. Results do not change.
- **The sliders of the Cell card** (slice, frame of the track) on the Results page can be dragged again; the
  picture follows while dragging. Before, only a click on the bar moved them. Results do not change.
- **Analyses keep their settings after an update.** A setting added in a new version no longer makes an analysis
  made before look as if it had other settings (orange dots, the question which analysis to use). Results do not
  change.

## 2.0.0b21 (2026-12-13)

- **Deconvolve image**, next to the *Deconvolution* heading of the advanced foci settings: deconvolves the image
  in the viewer and shows it, without finding cells or foci, to judge the deconvolution settings. Results do not
  change.
- **Dropping images and folders works from anywhere.** A dropped file or folder is now looked for first in what
  is selected in the open Explorer windows (macOS: Finder) and in the folders they show, so files on another
  disk or a network share are found too. Before, only files near the experiment's folders, in recently chosen
  folders or in the usual user folders were found, and other drops ended in an error. When a file still cannot
  be found, the file dialog opens without an error. Results do not change.
- **One way of explaining.** Explanations are behind a **?** (click it), also for *Visible part only*, the
  two *Also save* boxes, the replicates of a condition and the
  deconvolved values above 65535; they were long texts that appeared when pointing at them. Pointing at a button
  now says in a few words what it does. Results do not change.
- **The experiment open before 2.0.0b20 is in the list of experiments** at the next start, without changing
  anything in it first. Results do not change.

## 2.0.0b20 (2026-12-12)

- **Analyses grow and have names.** Analyzing some images with the settings of the latest analysis adds them to
  it: its tables always hold all its images. Before, analyzing a few images replaced the tables with those few.
  With other settings, **Analyze** asks whether to start a new analysis (with a name; the latest one moves to
  `previous analyses/<its name>`), to update the latest one (all its images again), or to add the images to a
  previous analysis that has exactly these settings. Analyses made before are named by their date. Results do
  not change.
- **Results page: a card per analysis** instead of the Analysis and Compare with lists: its name (**✎** renames
  it), its main settings or how they differ from the analysis shown, per condition how many of its images it
  holds, and **Show**, **Compare**, **Use its settings** and **Analyze the other *n*** (the images it does not
  hold yet, with its settings). **Show…** and **Compare with…** take an analysis of another results folder.
  Results do not change.
- **Experiment page: pictures of the images**, per condition, with their state in the analysis (analyzed,
  other settings, out of date, failed, not yet, previewed, left out), the number of cells and foci, and
  **Analyze the *n* that need it**. A large image shows the part with the most cells; a time-lapse shows ▶ and
  goes through its frames under the mouse (a cell of about 10 µm is at least 12 pixels in the picture).
  **List** shows the table as before. The pictures are kept in
  `.thumbs` in the results folder. Each condition says how many folders (= replicates) it has. Results do not
  change.
- **Leave out** (Experiment page): images left out are not analyzed and not used on the Results page; their
  results stay. The Results page names the images it does not use (also images no longer in the experiment) and
  can use them anyway. Results on the Results page change only when images are left out.
- **Experiments**: **‹ All experiments** on the Experiment page lists the experiments opened before, with a few
  pictures, their conditions and how far their latest analysis is; click one to go on with it (its conditions,
  results and settings come back). **New experiment**, dropping folders on the list (one condition per folder),
  and **Open a results folder…** (also one a colleague made) start or open one; **✎** names it. An experiment
  lives in its results folder: `experiment.json` holds its name, conditions, the images left out, the settings
  and its images. Results do not change.
- Preferences › Program: the kept deconvolutions can be kept in another folder (for example on a large data
  disk; what is kept can move along) and their maximum size can be set. Results do not change.
- *Cell border shift* in 3D is about 10 times faster (an IRF3 stack of 34 × 2048 × 2048 pixels with 112 cells:
  4 to 6 s instead of 40 to 45 s), and with *whole image* too. Results do not change (only pixels exactly halfway
  between two cells can go to the other cell, about 0.01 % of the pixels).
- Changing a setting no longer redoes work that does not depend on it: *Cell border shift* does not segment,
  deconvolve or filter again; settings of a method that is not chosen and the nuclei channel no longer cause a
  new deconvolution. The preview uses the nuclei or cells saved in the results folder, and a whole-image preview
  saves them there. Deconvolutions that took 10 s or more are kept on disk (at most 10 GB; Preferences › Program
  shows how much and has **Clear**), also after a restart. Results do not change.
- Visible part only: outside the dashed frame the viewer keeps the nuclei or cells and the deconvolved and
  filtered channels of the whole image, instead of hiding them. Results do not change.
- Results page, Cell card: a stack can be shown slice by slice (**Slice**, the slider, ↑ ↓ or the mouse wheel)
  or as max projection (**Max**; **P** switches); it starts as the viewer shows the image. The overlays follow
  the viewer (cells, foci channels, colocalization, smooth outlines). The colors are those of the viewer also for
  an image that is not open in the viewer: before, such a picture had the colors of the image file even with
  *Foci Analyzer* colors chosen. Results do not change.
- **Preview this image** is now called **Analysis preview** (key A). Results do not change.
- **Put back in all images…** asks in the window itself instead of in a box of the browser. Results do not change.
- Smooth outlines: a slice no longer borrows the outlines of another slice while its own are on their way, which
  made many foci outlines seem lost. With very many objects in one plane that plane shows the outlines along the
  pixels instead of turning smooth outlines off. Results do not change.

## 2.0.0b19 (2026-12-11)

- Results page rebuilt for speed: the tables come as columns of numbers instead of text (a time-lapse of a few
  hundred thousand foci in a fraction of a second instead of seconds), are read again only when another
  analysis is shown, and a graph is drawn again only when what it shows changed. The graphs over time are drawn
  by the page itself, so thousands of tracks stay quick. Results do not change.
- Results page, over time: **Show** chooses *Mean ± SEM*, *Each track and the mean* or *Median and spread
  (bands)*. With one condition each track has its own color, the color of its cells in the viewer, and the mean
  is a thick line. *Tracks* is no longer a graph of its own (a saved Tracks graph becomes Over time with each
  track). Around division colors its lines by track too. Results do not change.
- Results page: the new **Cell card** shows the cell you click in a graph (a point, a track, a cell to check):
  its picture with outline and foci, its values, and in a time-lapse its track frame by frame (◀ ▶, play, or
  ← →) with a small graph of the track against its condition. The other graphs mark the selected cell.
  **Open in viewer** opens it on the Analyze page. Results do not change.

## 2.0.0b18 (2026-12-11)

- Viewer: **Color cells by** no longer goes back to *nothing* when you go to another frame. In a time-lapse from
  the results folder its color scale is the same in all frames (the lowest and highest value in any frame), so
  changes over time show. Results do not change.
- Viewer, tracks: under **Tracks** (Overlays) the **Trailing tail** (frames before the frame shown) and the new
  **Leading tail** (frames after it, fainter) are sliders; all the way to the right is the whole track.
  Results do not change.
- Viewer: stepping through a time-lapse from the results folder is much faster: the frames next to the one
  shown are prepared in the background, outlines are made about twice as fast, and with smooth outlines the
  outlines along the pixels show at once until the smooth ones are there. Play waits for each frame instead of
  skipping it. Results do not change.
- New keys on the Analyze page: ← → previous and next frame, ↑ ↓ next and previous slice, space play or pause,
  + and − zoom. **Keys** at the top of the Analyze page lists all keys. Results do not change.
- Results page: an analysis whose images are not in the experiment (for example one of another experiment,
  opened with **Other folder…**) has **Open the images of this analysis**: its images, results folder and
  settings are taken over, and the viewer shows its outlines and foci. The viewer also says when an image is in
  the analysis on the Results page but with other settings, with **Set all back**. Results do not change.
- **Results change** for *Track cells* `overlap`: a cell divides only when the two largest cells that
  overlap it are each at least a quarter of its area; both daughters get a new track. Before, every cell that
  overlapped it most became a daughter (up to 7), and one of them kept the mother's track. A small piece split
  off by the segmentation now starts a new track without parent. On the test time-lapse: 16 divisions with 2
  daughters each (were 12 with up to 7).

## 2.0.0b17 (2026-12-11)

- Viewer: the arrows ‹ › beside the image list (or Page Up and Page Down) open the previous or the next image.
  Results do not change.
- Cells removed by hand: under **Selected cell**, a line counts them in the image shown and in all images,
  with **Put back in this image** and **Put back in all images…** (Ctrl+Z undoes both). Results change only
  when you put cells back (after **Analyze all images** again).
- Viewer: Esc also clears the selection of a single cell; **Color cells by** has an **Opacity** slider; for
  cells segmented in 3D, *volume* is under *Cell* and *area* says it is the area in the projection. Results do
  not change.
- Cellpose: the *Probability threshold* worked the wrong way round (lower found fewer objects, and 0 found
  hardly any). Cellpose now has its own two settings, as in Cellpose itself: **Cell probability threshold**
  (−6 to 6, default 0; lower finds more and larger objects) and the new **Flow threshold** (default 0.4; higher
  keeps more, also odd-shaped objects; 0 keeps all). Their help links to the Cellpose documentation. A
  probability threshold set before for Cellpose is not taken over. **Results change** for Cellpose when the
  probability threshold was not 0.5.
- Multi-scale foci with the noise per cell: the viewer stopped with "IndexError: index … is out of bounds".
  Fixed. Results do not change.
- Viewer: smooth outlines no longer slow down moving and zooming when zoomed out over many cells (the outlines
  are drawn as one ready path per zoom level, and outlines smaller than 2 screen pixels are left out). Results
  do not change.
- Viewer: with only slices or only time frames, Ctrl + wheel and Alt + wheel both step through them. When more
  than one in ten cell numbers in view would not fit, no numbers are shown. Results do not change.
- **Visible part only**: at least 512 × 512 pixels (was 1024 × 1024), so faster; every large image opens with
  it on (the choice is no longer carried over to the next images). Results do not change for whole images; a
  smaller part can give slightly other numbers, since its noise is estimated in that part.
- An image or time-lapse in the results folder with the current settings is no longer analyzed again in the
  viewer with Live on (for example when going to another frame): the viewer shows what Analyze all images
  found. Setting the settings back to those of that analysis shows it again, without analyzing. Results do not
  change.
- Above the settings, with the orange dots: **Set all back** (the settings of the analysis on the Results
  page) and then **Undo**. Results do not change.
- The Settings page is now called **Preferences**, so it is not mixed up with the analysis settings. The
  versions of the networks are remembered, also after a restart, and asked again only when something is
  installed in their environment (or with **Ask the networks again**). Results do not change.
- **Analyze this image** is now **Preview this image** (in a time-lapse **Preview this frame**), so it is not
  mixed up with Analyze all images, which saves the results; **This image only** says **This time-lapse only**
  for a time-lapse. Results do not change.
- Analyze all images shows, for a time-lapse, which frame it is at, then the tracking and its steps (also with
  Trackastra), and the time left from the frames done. Results do not change.
- Viewer, tracked time-lapses: the numbers of the cells are their tracks, the same in every frame; **Tracks**
  (key T) draws the tracks from center to center (the last 10 or 3 frames, or whole), with the divisions;
  **Color cells by: track** gives every track its own color in every frame. Results do not change.
- Selected cell, in a tracked time-lapse: its track (frames, the track it came from, its division) and a small
  graph of its foci per frame (click: go to that frame); the selection follows the track to other frames.
  Results do not change.
- The Results page opens with an overview of small graphs of the main measures; click one to enlarge it and
  change its measure, kind, axis and layers. **+ Add graph** adds graphs of your own; the page remembers them.
  Results do not change.
- Every graph has a log axis, min and max values, the same range as similar graphs (the same measure in other
  channels), and layers to show or hide (points, box, image means, mean ± SEM). Results do not change.
- Every graph can be saved as data (CSV) or as a picture (PNG, SVG) in the folder 'graphs' of the results
  folder. Results do not change.
- The measures have plain names, for example "number of foci (ch 3)" instead of "foci ch 3". Results do not
  change.
- Time-lapse: the number of foci over time can be shown relative to the first frame, and around division
  (mother before, daughters after, with time 0 at the division). Times are in minutes when the images say the
  time between frames. Results do not change.
- Time-lapse with tracking: a Tracking table (tracks, tracks in all frames, divisions, tracks that appear or
  disappear), per-track measures (foci at start and end, peak, time to peak, time to half the peak, foci before
  division), and `tracks.tsv` in the results folder (one row per track). Results do not change.
- The tests table shows the SEM. Results do not change.

## 2.0.0b16 (2026-12-10)

- Settings page: the table of the neural networks fits in the window again; a long Python path is cut off (the
  whole path shows when you point at it). Results do not change.
- Updates: **Automatically check for updates** and **Check for updates now**; the link to the manual reads
  **User manual**. Results do not change.
- Images that **Analyze all images** could not analyze are listed in a box under the buttons: names in bold,
  images with the same problem together, one problem per line. The box with these buttons is now called
  **Analyze and save results**. Results do not change.
- A brighter logo, for dark backgrounds such as the taskbar: lighter magenta, blue and green.
  Results do not change.
- **Estimate** (deconvolution iterations): when the best number is 1 or 2, the note says that deconvolution hardly
  helps the image, and whether its pixels or slices are coarse for it (more than twice the ideal size at that
  NA), for example when the pixel size is wrong. Results do not change.
- Deconvolution: when neither the file nor the settings give the numerical aperture, NA 1.40 (oil) is assumed for
  widefield too, no longer estimated from the pixel size (a camera can bin, so that often came out far too low
  and gave far too many iterations). **Results change** for widefield images without an NA in the file and in
  the settings; the remark says "NA 1.40 assumed". A note on coarse pixels or slices now also comes with a
  higher estimate.
- The outlines of the cells no longer blink when only foci settings (such as the threshold) change.
- **Deconvolved** and **Filtered** in the viewer start with a contrast at which the foci look as bright as in the
  raw image (as many of its brightest spots reach the brightest value shown), instead of overexposed. A
  threshold change no longer resets that contrast; **Auto** sets it again. Results do not change.
- The card right of the viewer is called **Image info**; it shows the size and pixel size (X, Y and Z) of the image,
  and colocalization has a head of its own. The cards there are as wide as the settings on the left, and a
  scroll bar no longer narrows them. Where the deconvolution ran (graphics card or processor) is no longer
  shown there. Results do not change.

## 2.0.0b15 (2026-12-10)

- **InstanSeg outlines are smooth**: its models are trained at 0.5 µm per pixel; the image is now scaled to that
  by Foci Analyzer and the outlines enlarged smoothly, instead of by InstanSeg, which enlarged them pixel by
  pixel (jagged outlines). The *Expected diameter* now works for InstanSeg: the image is scaled so the objects
  look like the nuclei (9 µm) or cells (15 µm) it was trained on. Results of InstanSeg change a little (the
  outlines).
- While an image was analyzed or deconvolved, the image in the viewer was 3 pixels shorter (the Cancel button
  made the status bar taller), so a fitted image no longer fitted and the overview in the corner appeared.
- **Cellpose without its own diameter estimate** (CellposeSAM, tissuenet) and *Expected diameter* auto: when
  the objects it finds are outside 5 to 100 µm, it segments once more for objects of about 25 µm and keeps the
  result closest to that; *This image* says so. Every model keeps its own *Expected diameter*; a model not used
  before starts at auto. CellposeSAM says in the model list that it is slow on a large stack in 3D. Results
  can change only where the second try is taken.
- **StarDist on a cell channel**: with a cell channel and no nuclei channel, StarDist segments the cells (for
  round cells). With both channels it still refuses, and now says to set one of them to *none*.
- With neither a nuclei nor a cell channel, *This image* says that the whole image counts as one cell.
- **Settings that cannot work switch off the buttons** that would fail, with the reason in a red box above the
  settings and on the buttons: a network that is not installed, StarDist with two channels, *labels from file*
  without a folder, a channel the image in the viewer does not have. Results do not change.
- The model lists start every model with its own name, as the network calls it (`nuclei`, `cyto3`,
  `cpsam_v2`, `2D_versatile_fluo`, …); pointing at the list shows the whole name. CellposeSAM no longer says that
  its diameter needs no estimate. The views above the image are now **Raw**, **Deconvolved**, **Filtered**, in
  the order the analysis makes them (key R too); pointing at **Filtered** says which image is filtered: the
  deconvolved one when the foci are detected in it. Results do not change.
- Settings: while orange dots are shown, a line above the settings says what they mean (changed since the
  analysis on the Results page; click to set back) and what ↺ means (back to the default). Each segmentation
  method keeps its own model: switching from Cellpose to StarDist no longer leaves the Cellpose model in place
  (which then showed as an own model), and switching back brings it back. A model only gets a dot when the
  method is the same as in the analysis. *Deconvolve* is now called *Deconvolve the foci channels*. Results do
  not change.
- **This image** (Analyze page) is easier to read: per foci channel its count, then per cell, threshold and
  noise in two columns, with the deconvolution and what was estimated or assumed for it on lines of their own.
  Large counts have a space between the thousands (65 716).
- `tools/download-counts.bat` (for the developers) shows how often each release was downloaded, as setup and as
  update.
- An update from within the program downloads the new version as a file attached to the release
  (`FociAnalyzer-<version>-source.zip`) instead of GitHub's archive of it: the same files, but GitHub counts
  these downloads, so the number of updates to a version can be seen next to the number of new installations.
  Nothing else is sent. A release without that file is downloaded as before. Results do not change.
- **Errors in words**: a channel in the settings that the image does not have is now said as such, for every
  way of analyzing and for both Estimate buttons ("Foci channel 2 is set to channel 3, but this image has only
  2 channels: choose a channel from 1 to 2 there"), instead of "IndexError: index 2 is out of bounds…".
  Other unexpected errors say what they probably mean and what to do: not enough memory, the graphics card
  out of memory, a table that is open in Excel, a file that was moved. The full error stays in the program
  log, for a problem report. Results do not change.
- **Analyze some of the images**: tick images in the image list of the Experiment page (Shift+click for a
  range) and choose **Analyze the selected images** there, or **Selected only** on the Analyze page. The
  selection is kept for next time. Results do not change.
- **Problem report** on the Settings page: one text file with the version, the computer (processor, memory,
  graphics card and driver), the networks and what they run with, the settings, and the end of the logs, to send
  to whoever helps (or to an AI assistant), or to attach to an issue on GitHub. Your name is left out of the
  paths; image names are not in it. Foci Analyzer now keeps a log (`foci-analyzer.log` in the settings folder)
  with what it reports and the errors the window showed. Results do not change.
- The table of neural networks on the Settings page keeps the network names on one line and gives *Runs on*
  more room; the path of the Python gives way.
- Questions (upgrade a network, analyze despite warnings, remove all conditions, quit during an analysis) appear in the window of Foci Analyzer, in its theme, with buttons that say what they do, instead of the browser's box with "127.0.0.1:8770 says". Results do not change.

## 2.0.0b14 (2026-12-09)

- **Estimate** next to *Iterations* (Foci, Advanced, Deconvolution) finds the number of deconvolution
  iterations for the image in the viewer: it sets a tenth of the photons aside, deconvolves the rest of a bright
  part of the image, and takes the iteration that predicts the set-aside photons best. A few seconds on the
  graphics card; the image itself is not deconvolved. Good, bright widefield stacks often take 100 or more
  instead of 40. Results change only when you use the estimated number. The manual explains how it works.
- *Detection image* is now called *Detect foci on image* (the stored setting is the same). Results do not change.
- Clicking a focus found in 3D in a graph of the Results page shows its slice in the viewer, not only its
  position. Results do not change.
- Foci Analyzer stopped while its window was still open, hours after it was last used: the browser lets a window
  sleep that has long been in the background, and the sleeping window no longer said it was there. Now a window
  says goodbye when it closes, and Foci Analyzer stops a minute after that; without a goodbye (a crashed
  browser) it waits 12 hours. Results do not change.
- The Settings page shows per network what it is built with: the PyTorch version and the CUDA version it was
  made for (or processor only), TensorFlow for StarDist, and the Python version when hovering over the Python.
- The setup installs the newest PyTorch that fits the graphics card (driver version and generation of the
  card), checks it with a test on the card, and falls back to the tested PyTorch 2.6 when that fails; it was
  always PyTorch 2.6 for CUDA 12.4, which does not run on the newest cards (RTX 50).
- Newer versions from the Settings page, for the environments installed with Foci Analyzer: Cellpose (of the
  same major version), InstanSeg, Spotiflow, Trackastra, StarDist and PyTorch. An upgrade is checked on the
  computer and undone by itself when the networks do not work; **Back to the setup's versions** undoes it
  later. Results can differ slightly after an upgrade; without one they do not change.
- Zoomed in with *Visible part only*, Filtered, Deconvolved or Analyze this image deconvolved the image again,
  though a larger part (or the whole image) had been deconvolved already: the part is now cut from that
  deconvolution (a 2048×2048×23 stack: 22 s instead of 38 s to analyze, a deconvolved view at once instead of
  14 s). Results of a part can differ slightly near its edges: cut from a larger deconvolution they are
  better there.
- **Analyze all images** continues where it was after it was stopped (or the computer or the program stopped):
  the tables of every image are kept in the results folder (`.parts`) with what they depend on (the image file,
  the settings, the version, the cells removed by hand), and the next analysis takes over the images whose tables still fit.
  The same settings again: done at once. Results do not change.
- With other foci settings, **Analyze all images** uses the nuclei or cells of the previous analysis (`.segmentation`
  in the results folder) instead of segmenting again, as long as the image file, the settings of Image and
  Nuclei / cells and the network (its versions) are the same. Results do not change.
- **Analyze all images** says about how long it will still take, and, when it is done while the window is not in
  front, a short sound and a notice of the system say so (the same after installing or upgrading a network).
- Before **Analyze all images** starts, the settings and the first image of every condition are checked for
  what would make the analysis useless (a network that is not installed, a results folder that cannot be written, a
  channel the images do not have, no pixel size, deconvolution that is not possible); the window asks whether
  to go on.
- Undo and redo of removing cells from the analysis (or putting them back): the arrows ↶ ↷ at **Selected cell**,
  or ++ctrl+z++ and ++ctrl+y++.
- An orange dot before a setting changed since the analysis on the Results page (hovering shows the value there,
  a click sets it back); with the mouse on a setting that differs from its default, ↺ sets it back to the
  default.
- Previous analyses are kept: **Analyze all images** with other settings first moves the analysis in the results
  folder to `previous analyses/<date time>` (tables, settings, the outlines and foci of the viewer).
  **Analysis** on the Results page shows the latest or a previous one (or one in another folder); **Use the
  settings of this analysis** makes the viewer show its outlines and foci again without analyzing. Choosing
  another results folder shows its latest analysis.
- **Compare with** on the Results page: the conditions of another analysis next to those of the analysis shown
  (paler, with its date and time), in the graphs and the tests, with the settings that differ between the two.
- **Figure** in Save images: panels side by side of the selected cell or the visible part (the image, the
  deconvolved foci channels, the image with outlines and foci), each with a scale bar in µm, as PNG and as an
  editable SVG.
- The window is dark by default (**Theme** at the top right: dark, auto as the computer, light; a choice made
  before is kept).

## 2.0.0b12 (2026-12-08)

Results do not change: everything here is in the viewer and the starting window.

- Deconvolution progress counts the iterations on the graphics card too (they all seemed done at once, and
  only the parts moved).
- **Deconvolved** in the viewer deconvolves the shown image only: no cells and no foci. **Analyze this image**
  reuses the deconvolution.
- **Filtered** and **Deconvolved** are gray, in italics, until they exist; their tooltip says what a click does.
- The bar above the viewer has two rows: the actions (image, Segment nuclei, Analyze this image, Visible part
  only, Live), then what the viewer shows, after one **View** label. Each row stays on one line.
- A stack opens on its middle slice, not on the max projection.
- The hand over the viewer is white with a black edge: the black hand could hardly be seen on the dark image.
- An overview in the top right corner of the viewer when zoomed in: the whole image, the visible part outlined;
  click or drag in it to move there.
- A starting window: small, in the middle of the screen, with a picture of the analysis (raw, filtered, nuclei,
  foci found) made from a synthetic image (tools/splash/make_splash.py), the logo and the step in the middle, and a
  progress bar along the bottom; then the full window, with the viewer square.

## 2.0.0b11 (2026-12-07)

- Foci Analyzer stops by itself 5 minutes after its last window (or tab) was closed, so it no longer keeps running
  unseen (with the networks in memory). Not while Analyze all images or an update runs; Quit still stops it at
  once.
- StarDist on stacks with small pixels (below 0.25 µm) hung for many minutes after the network was done, and
  Cancel did not stop it (since 2.0.0b10): the smooth enlarging of the nuclei treated nuclei with the same
  number in different slices as one object. Now each slice is enlarged on its own (seconds), and Cancel stops it.
- StarDist on stacks (3D) chose the wrong scale when Expected diameter is auto: the size of the nuclei was
  measured over all slices together, so with 34 slices they seemed 6 times too large, and StarDist was run at
  four more scales (up to an image 16 times larger) and kept the one closest to its preferred size. Now the size
  is measured per slice, and StarDist usually runs once (36 s instead of 5½ minutes for 34 slices of 2048 ×
  2048 pixels at 0.10 µm). **Results change** for StarDist on stacks with Expected diameter auto: other nuclei
  outlines, and so other counts per nucleus. Single images and Expected diameter set do not change.
- The dashed outline (Cell border shift) of large 3D stacks took tens of seconds for every slice, and again for
  smooth outlines (E); meanwhile the outline of before (elsewhere) or none was shown. The cells are now grown
  once, in the analysis, for all foci channels together (also faster: in 3D the growing was done per foci channel),
  and the outline of another analysis is no longer shown while the new one loads. Results do not change.
- Cellpose 3 in 3D with Expected diameter auto (stacks of 20 slices or more): Cellpose's size model estimated the
  diameter on one slice, which gave 4.2 µm for nuclei of 8 to 15 µm (34 slices of widefield at 0.10 µm per
  pixel), and the nuclei fell apart (186 pieces instead of 44 nuclei in a slice). The diameter now comes from the
  maximum projection, as it already did for thinner stacks. **Results change** for Cellpose 3D with Expected
  diameter auto on stacks of 20 slices or more.
- The dashed line of the Cell border shift goes around every cell on its own, also where grown cells meet: there
  the line is the border, and a focus counts for the cell on its side. Before, touching grown cells got one line
  around them together, which looked as if they had merged (they had not: the counts do not change).
- Deconvolve switched on for an image that cannot be deconvolved (for example a TIFF that does not say whether
  the microscope is widefield or confocal): the status bar now says why after the analysis, and so does the
  Deconvolved button, which did nothing before.
- The status bar shows how far the deconvolution is (iteration 12 of 40) and the segmentation: the slices for
  StarDist and InstanSeg, the passes of Cellpose's network (3 in 3D) and then "finding the objects".
- The Slice/Max projection and Raw/Filtered/Deconvolved switches have the label "View" and a blue-gray instead
  of the green of the buttons that analyze: they change only what the viewer shows.
- Cellpose's automatic model says what it is on this computer: "Nuclei, or Cells general with a cell channel
  (Cellpose 3.1; diameter estimated)" with the setup; "CellposeSAM v2" is now "CellposeSAM (Cellpose 4)".
- Browsing through Z: when the slice on screen is loaded, the viewer loads the three slices above and below it
  (nearest first), so the next slice shows at once.
- The window of its own opens as high as the screen and as wide as makes the viewer square (the browser
  ignored "maximized" when it remembered a size).

## 2.0.0b10 (2026-12-04)

- Smoother nuclei and cells in images with small pixels (below 0.25 µm). Such images are made smaller for
  StarDist, Cellpose and InstanSeg, and their labels were then enlarged pixel by pixel, so every outline had steps
  of several pixels (2.4 at 0.10 µm per pixel, 4 at 0.065 µm). Now every object is enlarged smoothly. **Results
  change a little** for these images: the areas and intensities of the nuclei or cells, and, for foci at the edge
  of a nucleus, whether they count for it. Images with larger pixels do not change.
- All deconvolution settings are under **Advanced** in the Foci section, subheading Deconvolution: *Deconvolve*,
  *Microscope* and *Detection image* as well. When deconvolution is on, the closed section says "Advanced ·
  deconvolution on". Results do not change.
- **Estimate** measures the foci size more accurately on a hazy nucleus (widefield): half height is now taken
  above the background just around the focus (a ring at 1.5 times the size) instead of the lowest value within
  2 µm, which lay below the haze and made foci look up to 1.5 times wider (on a 63×/1.40 widefield stack 0.45 µm
  instead of 0.25 µm; on test images with known sizes now within 0.05 µm). The size is measured on the clear
  foci (1.5 times above the threshold) and does not go below 2.5 pixels. Results do not change (the estimate
  only fills in the settings).
- Deconvolution of widefield stacks with pixels of 0.11 µm or less: 40 iterations also when the foci are
  detected in 3D (it was 20, which left such finely sampled stacks soft; 40 came close to Huygens on a
  63×/1.40 stack). **Results change** for those images when deconvolution is on in 3D with automatic
  iterations.
- **Visible part only** is offered for every image larger than 1024 × 1024 pixels (it was from 6 megapixels),
  and is on by default from 6 megapixels × slices, so also for a 2048 × 2048 stack. Your choice is kept for the
  next images. The deconvolution of the preview then also runs on that part only. Results do not change.
- The colors of the conditions are used everywhere: the image box of the Analyze page takes the color of the
  condition of the shown image, and its list shows every image on the light color of its condition; the
  Results page uses the same colors as the conditions (graphs, condition list, the tables). Results do not
  change.

## 2.0.0b9 (2026-12-04)

- The update check works when GitHub's limit for programs (60 questions an hour, shared by everyone on the same
  network, such as an institute's) is used up: it then reads the releases page of GitHub itself, and the update
  is downloaded from there too ("could not reach GitHub: HTTP Error 403: rate limit exceeded"). Results do not
  change.
- Foci found in a projection of a deconvolved stack: **Deconvolved** with **Slice** shows that slice of the
  deconvolved stack (it showed the projection in every slice), and **Max projection** the projection the foci are
  found in. Images that are the same in every slice (found in a projection) are made once, not again for every
  slice. Results do not change.
- **Filtered** and **Deconvolved** analyze the image first when it is not analyzed yet, or when it shows the
  results of **Analyze all images** (those hold the foci, not these images), and then show it (they said "Press
  Analyze this image first"). Results do not change.
- Cellpose with *Expected diameter* auto: the diameter Cellpose estimated is shown under **This image**
  (`nuclei: diameter estimated by Cellpose: 16.7 µm`); Cellpose 4, which does not estimate one first, shows the
  median diameter of what it found. Set that value as *Expected diameter* to keep it fixed. Results do not change.
- Networks from another environment, easier: **Find environments** (Settings page) finds environments with
  networks on this computer (other Foci Analyzer installations, for example one installed once for everybody
  on a server, and conda environments) and lists them with their networks, to use with one click; **Look in
  a folder…** looks in a folder you choose. The folder of an environment is enough (its python is found in
  it), and **Browse…** chooses it. The setup also looks for them, and offers what it finds instead of
  installing those networks again. Results do not change.
- Image files and folders dropped on a condition (Experiment page) are added to it: they are looked up by
  name and size near the experiment's folders and in recently used folders (a browser does not tell where a
  dropped file is); paths copied in the Explorer (Ctrl+Shift+C) can be pasted onto a condition (Ctrl+V).
  Every condition has its own light color, also in the image list. Results do not change.
- Right of the Z slider: the slice and its depth from the first slice (`14 / 23 · 3.90 µm`), or `all 23` in a
  projection. Results do not change.

## 2.0.0b8 (2026-12-04)

- Foci Analyzer opens in a window of its own (Edge or Chrome as an app window, without tabs or address bar), like a
  normal program; **Open Foci Analyzer in a window of its own** on the Settings page switches back to a browser
  tab. Results do not change.
- **Clear all** on the Experiment page empties the experiment (nothing is deleted from the disk). Results do not
  change.
- With **Detection image** `deconvolved`, the viewer shows **Deconvolved** after the analysis (and **Raw** again
  when the foci are no longer found in the deconvolved image). Results do not change.
- Multi-scale with **Detection image** `deconvolved`: the foci extents are grown on the deconvolved image minus
  its own background (it was the background of the raw image). Results change slightly for that combination.
- **Open images…** shows the new file types too: IMS, ND2 and DV with TIFF, CZI and LIF, and the types read
  with Bio-Formats under their own filter. Results do not change.
- Settings where 0 means automatic, none or no limit show that word instead of 0 (*Iterations*, *Numerical
  aperture*, *Emission wavelength*, *Expected diameter* and *Images at a time*: auto; *Cell channel*: none;
  *Largest diameter*: no limit when set to 0); an empty field is 0. Results do not change.

- The display slider of a deconvolved channel reaches its brightest pixel (it stopped at twice the 99.9
  percentile, while deconvolution puts the light of a focus into its peak). Results do not change.
- A deconvolved image whose peaks go above 65535 is shown scaled down to fit the 16 bits of the viewer
  (they were cut off); a switch **Scale / Clip** in the Channels card (shown only then) shows the values as
  they are, cut off at 65535, instead. The foci are still measured in the raw image. Results do not change.
- Filtered and deconvolved slices of a stack load faster: only the slice that is shown is converted for
  the viewer, not the whole stack. Results do not change.

- The advanced deconvolution settings (*Iterations*, *Numerical aperture*, *Immersion*, and *Emission
  wavelength* of a foci channel) are grouped under their own subheading, and only shown with **Deconvolve**
  on. Results do not change.

- Smooth outlines of nuclei and cells follow them within about a pixel, also at corners and necks (the
  spline over the whole outline cut those by 2 to 4 pixels): the outline is now smoothed along its length over
  1.5 pixels. Also in the Fiji overlays. Results do not change.

- **Detection image** (section Foci, with **Deconvolve**): the foci are found in the deconvolved image, also in
  3D (`deconvolved`, the new default), only their positions (`deconvolved, raw heights`, what 3D did before), or in
  the raw image (`raw`, for comparison). Multi-scale and Spotiflow are now deconvolved in 3D too. **Filtered**
  and **Estimate** use the image the foci are found in. Results change for deconvolved stacks in 3D: more foci
  at the same threshold (on a widefield test stack about twice as many), so a higher *Threshold* may be needed.
- **Cancel** stops a deconvolution: it went on on the processor, much slower, after the graphics card had been
  stopped. Results do not change.
- **Analyze all images** with **Deconvolve** on analyzes the images side by side in one process, sharing the
  graphics card, instead of one deconvolution per image process on the same card. Results do not change.

## 2.0.0b7 (2026-12-03)

- New file types: Imaris `.ims` (also Huygens results saved as Imaris), Nikon `.nd2` (every position is an
  image) and DeltaVision `.dv` / `.r3d`, with their pixel size, channel colors (IMS, ND2) and microscope optics. Results do not change for
  files that opened before.
- **Bio-Formats** for all other microscope files (Olympus `.oib`/`.oir`/`.vsi`, `.ics`, `.zvi`, `.lsm`,
  MetaMorph `.nd`/`.stk`, and more): installed from the Settings page (Java included, about 120 MB). When files in
  the experiment need it, the image list says so, with a button that leads to the Settings page. Results do
  not change for files that opened before (TIFF, CZI and LIF keep their own readers).
- **Deconvolve** (section Foci, off by default): the foci channels of a stack are deconvolved
  (Richardson-Lucy) before the foci are found, with the PSF computed from the optics in the file (CZI, LIF,
  OME-TIFF) or estimated. It helps most for widefield stacks with a projection. Foci Analyzer chooses the
  iterations (widefield 40 for a projection and 20 for 3D, confocal 5); the intensities are still measured in
  the raw image. Runs on the graphics card when the neural networks are installed. The viewer shows the
  deconvolved image under **Deconvolved** (key R). Results do not change unless it is switched on; with it,
  a projection often has more foci (on test images 0 to 40 % more).
- The release notes in the update dialog wrap to the window, as a list (they broke at the line ends of the
  changelog). Results do not change.
- Updating no longer opens an empty command window on Windows. Results do not change.

## 2.0.0b6 (2026-11-26)

- Updates: a failed update puts the version that was there back (the old program and its environment are set
  aside until the new ones are installed), and a release candidate now counts as newer than a beta of the
  same version (`2.0.0rc1` after `2.0.0b5`).
- OME-TIFF files without ImageJ metadata are calibrated: pixel size, Z spacing and frame interval from the
  OME data (they opened in pixels). Results change for such files: sizes in µm instead of pixels, and the
  µm settings apply as meant.
- Color (RGB) CZI files open as three channels, red, green and blue (only the blue part was read). Results
  change for such files.
- LIF files are read with liffile instead of readlif (no longer maintained). readlif mixed up the tiles and time
  points of tile scans over time.
- LIF tile scans that were not stitched on the microscope open as one image, every tile at its stage position
  (only the first tile was read), as Fiji's stitching places them. Raw FLIM data in a LIF file are left out of the
  image list; the FLIM intensity and lifetime images stay. Results change for tile scans.
- An image without a pixel size gets a remark that the µm settings are read as pixels.

## 2.0.0b5 (2026-11-23)

- The update check in the background runs every 6 hours instead of once a day, also while Foci Analyzer
  stays open, so a new version shows up without **Check for updates**.
- The viewer shows its zoom (*Zoom 66%*), and **100%** next to **Fit** shows one image pixel on one screen
  pixel. Results do not change.
- Smooth outlines follow the nuclei and cells more closely (the spline cut the corners of elongated and
  dented nuclei). Results do not change.
- Channel colors: **Colors** above the channels takes the colors stored in the image file (ImageJ TIFF,
  OME-TIFF, CZI, LIF; not when they give every channel the same color, as some LIF files do), or Foci
  Analyzer's own. Foci Analyzer's colors now go by channel number, so changing the foci channels no longer
  changes the colors. Foci are drawn in a lighter tint of their channel color,
  which stands out on their own signal (also in the saved pictures and Fiji overlays). The colored bars of
  the foci channels in the settings follow a change of channel. Results do not change.
- Colocalization map: where foci of two channels overlap is filled in the mix of their colors (green and red
  give yellow) instead of black and white stripes, and only from a zoom of 150%. Results do not change.

## 2.0.0b4 (2026-11-22)

- **Segment nuclei** / **Segment cells** (key S, left of **Analyze this image**) finds only the nuclei or
  cells, to try the segmentation settings quickly. **Estimate** works on them, and **Analyze this image**
  afterwards does not segment again. **Smooth outlines** moved to key E.
- **Visible part only** sits right of **Analyze this image** and works for segmenting too. Nuclei and cells
  found in a visible part are kept: as long as the segmentation settings stay the same, a part inside an
  earlier one takes its cells from there instead of segmenting again.
- **Estimate** (watershed) measures the foci size on the foci above a threshold it finds itself, sampled
  over all cells, instead of on the 300 brightest peaks: it now works for images with few foci and for large
  tiled images with many. Results change only when **Estimate** is used.
- Smooth outlines of nuclei and cells are fitted with a spline (in the viewer and in the Fiji overlays); a
  nucleus or cell in several pieces now shows all of them (one piece could vanish). Foci are drawn in the
  color of their channel. Results do not change.
- **Full screen** at the top right (or F11) uses the whole screen; Esc or F11 goes back.
- Only the newest browser tab of Foci Analyzer works; older tabs say so and can take over again.
- The starting page: a thicker progress ring in the colors of the manual's title, the logo centered in it.

## 2.0.0b3 (2026-11-20)

- Windows setup: the installation stopped at *[1/4] The program* with *Failed to create Python minor version
  link directory ... untrusted mount point (os error 448)*. Inno Setup 6.7 passes Windows' RedirectionGuard
  on to the installation, which then cannot use the link uv makes in the Python folder; the setup now turns it
  off. Results do not change.

## 2.0.0b2 (2026-11-19)

- New foci method **multi-scale**, for foci of very different sizes: the filter at several sizes between the
  smallest and the largest foci size (a slider with two ends), each focus at the size where it stands out
  most, only round peaks, one focus per large focus. The size at which each focus was found is the new column
  `detected_size` of `foci.tsv`. **Estimate** proposes the size range too. Results of the other methods do not
  change.
- Watershed: **Round foci only** (Advanced, off by default) leaves out peaks that are not round, such as the
  edge of a bright nucleus or a side peak of a larger focus (1 to 8 % of the foci on test images). Results
  change only when it is turned on.
- The starting page shows how far the start is: a ring around the logo and the current step, timed as at the
  last start.
- Spotiflow works with any *Foci size* and with the 3D models: the image is now resized by Foci Analyzer
  itself (Spotiflow's own resizing refused 3D models and most sizes, with *3D scaling is not supported yet*
  or *Invalid scale factor*). Results change only where these errors occurred.
- Windows: `Foci Analyzer.exe` has the logo again (newer uv launchers keep their start data inside the program
  file, which the setup did not expect).
- **Estimate** has a **?** like the settings. Manual: a page *Foci detection* on the methods, every foci
  setting and how to tune them. Results do not change.

## 2.0.0b1 (2026-11-18)

The first public version of Foci Analyzer in Python, the successor of the Fiji macro (1.x, now in
[Foci-analyzer-Fiji](https://github.com/BioImaging-NKI/Foci-analyzer-Fiji)). A beta: please report problems.
It does not reproduce the Fiji results exactly; it has its own methods.

- A window in the browser on your own computer: experiments with conditions, a live preview of the analysis
  in a viewer for large 2D and 3D images and time-lapses, and a Results page with graphs and statistics.
- Nuclei and cells with StarDist, Cellpose 3 or 4, InstanSeg, a threshold, or labels from file; 2D or 3D.
- Foci with a seeded watershed on a filtered image (threshold in units of the image noise) or Spotiflow;
  colocalization between foci channels with a chance control; tracking of cells in time-lapses.
- Cells can be removed from the analysis by hand; tables, label images and images for Fiji with overlays.
- Reads TIFF, CZI and LIF. Installers for Windows (setup.exe), macOS and Linux, with the neural networks of
  your choice; updates from within the program.
- **Estimate** per foci channel: the foci size and threshold from the shown image, as a starting point.
- The viewer can show the foci channels after the filter (**Filtered**, key R), in percent of the threshold.
- *Cells to check* lists cells on the image edge, much larger or smaller than the others, or with far more foci;
  images with many saturated foci get a remark.
- The Z and T sliders have a handle as wide as one slice or frame. A browser tab whose program stopped (for
  example closed by the setup) says so, and comes back by itself when Foci Analyzer starts again.
- License: GNU General Public License v3.0 or later.
- Manual: https://bioimaging-nki.github.io/Foci-analyzer/

## Development before 2.0.0b1

First working version (0.1.0 in development). There are no earlier results to compare with.

- Viewer: WebGL, tiles per pyramid level, smooth zoom, slice or max projection, contrast and color per
  channel, outlines of cells and foci, markers that follow the threshold slider.
- Nuclei and cells: Cellpose, InstanSeg, StarDist, threshold, or labels from file; 2D or 3D.
- Foci: seeded watershed on a DoG, LoG or wavelet filtered image, or Spotiflow; extent at half maximum;
  threshold in units of the noise, per image, per cell or fixed.
- Colocalization per pair of foci channels: overlap or centroid distance, Pearson, Manders, chance control.
- Experiments with conditions, batch run, tables as CSV, Results page with tests (Holm corrected).
- Time-lapse: tracking of cells by overlap or Trackastra.
- Reads TIFF, CZI and LIF.
- Faster: the filters and the foci channels run at the same time on the processor; a batch with networks
  analyzes three images at a time; the networks are started when the window opens. Results do not change,
  except threshold segmentation (seeds found on a coarser grid; cell counts were the same on the test images).
- StarDist works, in an environment of its own (`stardist-env`, TensorFlow 2.15).
- Analyze page: nothing is analyzed until `Analyze this image` is pressed; `Live` then repeats it after every
  change. Cancel button in the status bar. Panel on the right with the channels (one slider with two ends,
  values, keys), the overlays per foci channel, the numbers of the image and the selected cell. Foci are
  lightly filled; colocalizing foci get a white ring and their share is shown. The projection the foci are
  detected on (max, EDF, sum) is shown in the viewer. No flicker when changing slices.
- Settings page: the networks, their versions, where they run (graphics card or processor) and from which
  Python; `Python of the models` moved there and can differ per network.
- Colocalization: a map in the viewer (white outline = colocalizing focus, white fill = overlap; key O),
  the share per pair of channels next to the image, and a Colocalization graph on the Results page with the
  chance control in gray. The chance control is now on by default (10 repeats) and in both directions: the
  cell table gets `chance_...` columns. `Color cells by` fills the cells with a color for any of their numbers.
- Large images (from 6 megapixels): `Visible part only` analyzes just what the viewer shows; a dashed frame
  marks that part. `Analyze all images` always uses whole images.
- StarDist is the default segmentation (it found the nuclei in all test sets and is the fastest). StarDist
  and InstanSeg say so when asked for 3D or (StarDist) a cell channel. Cellpose 3D on stacks of fewer than
  20 slices now segments every slice and links the slices (8 times faster, no over-splitting): results of
  3D Cellpose change.
- Wavelet filter: its noise estimate was too high, so it found far fewer foci than DoG at the same threshold;
  it now finds a comparable number. Results with the wavelet filter change.
- Spotiflow works on finely sampled images (it failed when the image had to be rescaled).
- Results page: `Tracks` graph (one line per tracked cell) and `Save graph data` (CSV of what the graph shows).
- `Also save label images`: a batch run can write the cells and the foci of every channel as label TIFFs.
- StarDist and InstanSeg in 3D ("2.5D"): every slice is segmented and the slices are linked where objects
  overlap (at least half of the smaller one); pieces of a nucleus that the network split in one slice stay one
  nucleus. On `3-channel` 24 nuclei (2D: 21); on the organoid 55 (2D: 26, nuclei on top of each other merge
  in a projection).
- Installers: `FociAnalyzer-Setup.exe` for Windows (choose the networks, or use your own environments) and
  `install.sh` for macOS and Linux. On Apple Silicon the PyTorch networks use the graphics chip.
  `installer/check.py` checks an installation. Results do not change.
- Foci no longer extend outside their cell (or outside the distance outside cells); in 3D this removed foci
  pixels above and below the cells. **Results change a little**: foci at a cell edge are a bit smaller.
- Cells segmented in 3D: foci are detected in 3D too (projections are grayed out); before, a projection
  could put foci where no cell is in that slice.
- A foci size smaller than a pixel no longer stops the analysis (IndexError).
- Smooth outlines, cell numbers, color cells by label, an adjustable range for the color scale, the
  selected cell highlighted, the distance outside cells as a gray line.
- Cells can be removed from the analysis by hand (key X); remembered in `removed_cells.tsv` in the results
  folder as points, so they stay out after a new analysis.
- Models chosen from a list per network (Cellpose 3: nuclei, cyto3, tissuenet_cp3; Cellpose 4: cpsam_v2,
  cpdino-vitb; StarDist; InstanSeg; Spotiflow) or a model of your own. Cellpose 4 has its own environment.
- Threshold segmentation: a slider for the threshold (× Otsu).
- Settings page: install a network with one click; use the graphics card or not; images at a time.
- Experiment page: stays open after opening images, updates the image list by itself, ✓ for analyzed images
  (also in the image list of the Analyze page). The status bar keeps its progress bar in one place.
- StarDist: when its nuclei come out smaller than 16 or larger than 120 pixels, the image is tried at four
  other scales and the result with nuclei closest to 40 pixels is kept (an uncalibrated high-resolution
  image gave 532 fragments, now 3 nuclei); *Expected diameter* now also enlarges. Results of the test
  images do not change. The Data Science Bowl 2018 model is no longer offered.
- Images for Fiji are saved as `.zip` (one uncompressed TIFF inside; Fiji opens it with the overlay), about
  a quarter of the size.
- Fixed: the dashed line at the distance outside cells was drawn around one group of cells only.
- Images analyzed in the viewer get a blue ✓; the progress bar sits left in the status bar.
- Fixed: an own Cellpose 4 environment given for Cellpose was reported as not installed, and its models
  grayed out. The automatic Cellpose model works with Cellpose 3 and 4.
- Windows: `Foci Analyzer.exe` in the installation folder, with the logo as icon (also for the shortcuts);
  Linux: the icon is also put in the icon theme.
- **Files named** matches with or without the extension (`*.tif` found nothing before).
- A user manual (`manual/`, not online yet).
- Logo in the window, the browser tab, the setup and the shortcuts.
- Colocalization map: a white line with a black edge, and overlap hatched black and white, visible on any color.
- After `Analyze all images` the viewer shows the stored result of an image at once (same settings), also
  when it is opened from the Results page; contrast and channels shown stay when another image is opened.
- `Load settings…` and `Save settings…` (a results folder's settings.toml can be loaded too).
- Tables are tab-separated (`cells.tsv`, `foci.tsv`); older results folders with CSV are still read. `Save
  graph data` writes into the results folder.
- Save: the view (PNG), the whole image as shown (RGB TIFF), and the image for Fiji (TIFF with the outlines
  as overlay; also for all images with `Also save images with overlays`). In a tracked time-lapse the label
  images number a cell by its track.
- Status bar at the bottom: what the program is doing, step and progress bar, and when it is ready.
  Shortcut keys are shown next to their buttons; `[` and `]` step through slices when there is no time-lapse.
  Results do not change.
- Windows setup: the size of every network and the total for the choice; the page for your own
  environments only lists the networks left unticked (and is skipped when all are ticked); the installation's
  messages, step and progress bar are shown in the setup window (no console window); the Foci Analyzer logo
  in the wizard. Results do not change.
- Starting: the browser opens at once with a starting page, which turns into the window when the program is
  ready. On Windows a second Foci Analyzer (for example an installed one next to a development one) could
  take the same port, so the two answered at random; now the second start shows the first window.
- Setup: a Foci Analyzer still running from the installation folder is closed first (it made a reinstall
  fail); a failure shows the last messages, also when Python itself could not start
  (`install-output.log`). Cellpose is called Cellpose 3 there; the CellposeSAM download is only mentioned
  with Cellpose 4.
- Your own network environments may be conda environments: their library folders are put on PATH as
  `conda activate` would. Results do not change.
- Setup: a Python or environment left half-removed (an uninstall while the program ran) is removed and made
  again instead of failing; the folder choice is always shown.
- Updates: Foci Analyzer looks on GitHub for a newer version (at start, at most once a day; Settings page:
  on/off and Check for updates) and offers it with its release notes: Update now, Later, Not for a week,
  Skip this version. Updating downloads the new version, installs it with the same networks and starts it
  again; the browser tab follows. Results do not change.
- Setup: finds an existing installation (version, folder, networks) and offers Update/add networks or
  Remove; installed networks are shown as installed and only new ones count in the size. The window stays
  movable and scrollable while it installs (it was frozen).
- Cell border shift (was *Distance outside cells*): negative values move the border inwards, so foci near the
  edge of a cell are left out; the new checkbox *Foci in the whole image* replaces the old -1 (settings files
  with -1 are converted). **Results change** only when a negative shift is chosen.
- Several cells can be removed at once: Ctrl + click and Shift + drag a box select them, Esc clears.
- Viewer: the Z and T sliders are under the image, with a play button for time-lapses; Ctrl + wheel steps
  through Z, Alt + wheel through time. An image opened while the Analyze page was hidden no longer stays black.
- Overlays *Foci outlines* and *Foci markers* (were Foci and Markers); *Save images* with View, Full image and
  For Fiji, a green tick and Show in folder; *Color cells by* in groups; the Threshold help explains the noise.
- The progress bar fills up when a task ends and then empties at once (it slid back); it no longer jumps back
  during an analysis. The starting page no longer reloads itself all the time (the logo blinked).
- Settings page: installing a network no longer asks the other networks for their version while it runs (red
  errors) and hides its messages when it succeeded.
- Setup: networks taken from your own environment are remembered and shown as such.
- Fixed: before the first analysis (or with Live off) only the first change of a setting was kept; later
  changes went into an old copy and were lost. Removed cells can be selected with a Shift box again (to put
  them back). With Live on, another time frame of an image analyzed in the viewer is analyzed too.
- *Cells to check*: a cell is flagged for saturated foci only when more than a fifth of its foci are saturated.
  *Color cells by*: clearer names, and the channel in every foci entry.
