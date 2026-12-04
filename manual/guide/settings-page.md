# The Settings page

The Settings page holds the settings of this computer, not of an analysis: they are not saved with the
analysis settings.

![The Settings page](../images/settings_page.png)

## Neural networks

The table lists every network with its version, whether it runs on the graphics card or the processor, and
which Python environment runs it. Opening the page asks the networks themselves, which takes a few seconds.

- **Install**: a network that is not installed has this button instead of a version. It downloads the
  network into the folder of Foci Analyzer (a few GB; minutes). The messages of the installer appear under
  the table while it runs (and stay there when it failed). Close other Foci Analyzer windows first: a network that is in use cannot be replaced.
- **Own Python for this network**: use a network from another Python environment, for example an existing
  Cellpose installation or another Foci Analyzer: give the folder of the environment (**Browse…**, or type
  or paste it), and press Enter or **Apply**. Foci Analyzer finds the Python in it (`python.exe` or
  `Scripts\python.exe` on Windows, `bin/python` on macOS and Linux); giving the Python itself works too.
- **Environment of the networks**: the same for all networks at once. Empty: the environments installed
  with Foci Analyzer.
- **Find environments** looks on this computer for environments that have networks: those of other Foci
  Analyzer installations (of other users, in Program Files or ProgramData, or in a folder such as
  `D:\FociAnalyzer` on a disk) and conda environments. **Look in a folder…** looks in a folder you choose
  (an environment, or a folder that holds several). The list shows each environment with its networks:
  **Use** takes all its networks from it, a network button only that one. When a network is found in several
  environments, choose the one you want. Without any installed network, the search runs by itself when the
  page opens.

**On a server** (several users on one computer), the networks need to be installed only once. Install Foci
Analyzer with all networks into a folder everybody can read, for example `D:\FociAnalyzer` (the setup asks
where). Every user then installs Foci Analyzer without networks: the setup finds those in `D:\FociAnalyzer`
and offers them, and **Find environments** finds them later too. The networks are then read from the shared
folder; each user keeps their own settings and results.

Cellpose 3 and Cellpose 4 are separate rows, because they cannot be installed in the same environment: the
models *nuclei*, *cyto3* and *tissuenet_cp3* need Cellpose 3, *cpsam_v2* and *cpdino-vitb* Cellpose 4. The
automatic choice works with either. An environment of your own with Cellpose 4, given for Cellpose 3, is
used for the Cellpose 4 models as well when there is no Cellpose 4 environment of Foci Analyzer.

## Program

- **Use the graphics card for the neural networks**: off makes the networks run on the processor; slower,
  but it leaves the graphics card free or avoids running out of its memory.
- **Images at a time (Analyze all images)**: how many images are analyzed side by side. Empty (auto): half
  the processors (at most 6), or 3 when a neural network or deconvolution is used. Lower it when the computer
  runs out of memory on large images.
- **Open Foci Analyzer in a window of its own** (on by default): Foci Analyzer starts in a window of its own,
  Edge or Chrome as an app window without tabs or address bar, like a normal program. Off: in a tab of your
  browser. It takes effect the next time Foci Analyzer starts; without Edge or Chrome it always opens in a tab.

The line below gives the version of Foci Analyzer and the folder where the window keeps its state (the last
settings and experiment).

## Updates

Foci Analyzer can look on GitHub whether there is a newer version: in the background when it starts and
while it runs (at most every 6 hours) if **Look for a newer version by itself** is on, and at once with
**Check for updates**. Only the question goes to GitHub; nothing about you or your images.

A newer version is offered in a window with its release notes:

- **Update now** downloads it, closes Foci Analyzer, installs the new version and starts it again. The
  browser tab shows the progress and turns into the new window by itself; this takes a minute or a few
  (longer when a network needs a newer version). Your settings, experiment, results and networks stay.
- **Later** asks again the next time Foci Analyzer starts; **Not for a week** waits a week; **Skip this
  version** only offers a version newer than this one.

A copy that was not installed with the setup or `install.sh` (a developer's copy) shows the release notes and
a link instead; update it with `git pull`.

Under the buttons are links to Foci Analyzer on GitHub (releases, and where to report problems or ask
questions) and to this manual.
