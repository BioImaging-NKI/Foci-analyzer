# The Preferences page

The Preferences page holds the settings of this computer, not of an analysis: they are not saved with the
analysis settings.

![The Preferences page](../images/settings_page.png)

## Neural networks

The table lists every network with its version, whether it runs on the graphics card or the CPU processor, what
it is built with (the PyTorch version and the CUDA version it was made for, or *CPU processor only*; for StarDist
the TensorFlow version), and which Python environment runs it (hover over it for the Python version).
Opening the page asks the networks themselves, which takes a few seconds.

- **Install**: a network that is not installed has this button instead of a version. It downloads the
  network into the folder of Foci Analyzer (a few GB; minutes). The messages of the installer appear under
  the table while it runs (and stay there when it failed). Close other Foci Analyzer windows first: a network that is in use cannot be replaced.
- **Own Python for this network**: use a network from another Python environment, for example an existing
  Cellpose installation or another Foci Analyzer: give the folder of the environment (**Browse…**, or type
  or paste it), and press Enter. Foci Analyzer finds the Python in it (`python.exe` or
  `Scripts\python.exe` on Windows, `bin/python` on macOS and Linux); giving the Python itself works too.
  Empty: the environment installed with Foci Analyzer. To take several networks from one environment at
  once, use **Find environments** or **Look in a folder…** (below) and press **Use**.
- **Newer versions**: for the environments installed with Foci Analyzer, the page looks (once per start,
  or again with **Look again**) for newer versions: of the same Cellpose (3 stays 3, 4 stays 4), of
  InstanSeg, Spotiflow, Trackastra and StarDist, and the newest PyTorch that fits the graphics card.
  **Upgrade** installs them (PyTorch is a few GB) and checks them on this computer: when the networks do not
  work with them, the versions from before come back by themselves. Cellpose 3, InstanSeg, Spotiflow and
  Trackastra share one environment, so they move together. **Back to the setup's versions** undoes upgrades.
  TensorFlow (StarDist) stays at the setup's version: newer ones are much slower on Windows. Results can
  differ slightly with other versions of a network.
- The versions and the graphics card of the networks are checked once and remembered, also after a restart;
  they are checked again by themselves when something is installed in their environment, or with **Check
  versions**.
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

- **Use the graphics card**: for the neural networks, the deconvolution and, for large stacks, the filters and the
  extended depth of focus. Off makes them run on the CPU processor; slower,
  but it leaves the graphics card free or avoids running out of its memory.
- **Images at a time (Analyze all images)**: how many images are analyzed side by side. Empty (auto): half
  the CPU processors (at most 6), or 3 when a neural network or deconvolution is used. Lower it when the computer
  runs out of memory on large images.
- **Open Foci Analyzer in a window of its own** (on by default): Foci Analyzer starts in a window of its own,
  Edge or Chrome as an app window without tabs or address bar, like a normal program. Off: in a tab of your
  browser. It takes effect the next time Foci Analyzer starts; without Edge or Chrome it always opens in a tab.

- **Kept deconvolutions**: deconvolutions that took 3 s or more are kept on disk, so the same image with the
  same deconvolution settings is not deconvolved again, also not after a restart. The line says how much they
  use; **Clear** deletes them. Results do not change. None are kept when less than 5 GB would be left free on the
  disk, and the line then says so in red (choose a folder on another disk with **in**); the ones used longest ago
  go first.
  - **At most … GB**: how much is kept; empty is 10 GB, 0 keeps nothing.
  - **in**: the folder. By default it is `cache/deconvolved` in the folder named below, in your user folder,
    which can be small (a roaming profile, a small system disk). **Choose…** takes a folder on a larger disk
    and offers to move what is kept there (in the background; the line shows how far it is); **Default** goes
    back to the default folder.

The line below gives the version of Foci Analyzer and the folder where the window keeps its state (the last
settings and experiment).

## Updates

Foci Analyzer can look on GitHub whether there is a newer version: in the background when it starts and
while it runs (at most every 6 hours) if **Automatically check for updates** is on, and at once with
**Check for updates now**. Only the question goes to GitHub; nothing about you or your images.

A newer version is offered in a window with its release notes:

- **Update now** downloads it, closes Foci Analyzer, installs the new version and starts it again. The
  browser tab shows the progress and turns into the new window by itself; this takes a minute or a few
  (longer when a network needs a newer version). Your settings, experiment, results and networks stay.
- **Later** asks again the next time Foci Analyzer starts; **Not for a week** waits a week; **Skip this
  version** only offers a version newer than this one.

A copy that was not installed with the setup or `install.sh` (a developer's copy) shows the release notes and
a link instead; update it with `git pull`.

Under the buttons are links to Foci Analyzer on GitHub (releases, and where to report problems or ask
questions) and to this user manual.

## Problem report

When something does not work, **Save report…** saves one text file (`foci-analyzer-report-<date>.txt`, in
your downloads folder) with what is needed to find out why:

- the version of Foci Analyzer and its Python;
- the computer: system, CPU processor, memory, free disk space, and the graphics card with its driver, memory and
  the CUDA version the driver supports;
- per network: its version, whether it runs on the graphics card, the PyTorch (or TensorFlow) and CUDA it is
  built with, its Python, and the error when it does not work;
- Bio-Formats, and the upgrades offered;
- how many conditions and images, of which file types, and the images that failed in *Analyze all images*;
- the analysis settings;
- the end of the program log, and of the logs of the network processes and of the installation.

Your name is left out of the paths (your home folder becomes `~`), and the names of images and folders are not
in it. Read it before you send it. Nothing is sent by itself.

**Copy** puts the same text on the clipboard, for an e-mail or an AI assistant: tell it what you did and what
went wrong along with the report. **Report on GitHub** opens a new issue (with a GitHub account); drag the
saved report into it.

The **program log** is `foci-analyzer.log` in the settings folder (`.foci_analyzer` in your home folder). It
holds everything Foci Analyzer reports while it runs, with the time, and every error the window showed, also
from earlier days: it is kept across starts and cut back to its last half at 1 MB.
