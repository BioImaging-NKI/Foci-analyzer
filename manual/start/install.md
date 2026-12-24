# Installation

Foci Analyzer installs into one folder of its own, with its own Python and, if you choose them, the neural
networks. Removing that folder removes everything. No administrator rights are needed. Without networks it takes about
1 GB on the disk, of which 0.4 GB for its window.

The neural networks are optional: without them Foci Analyzer segments nuclei with a threshold and detects
foci with the watershed method. With them it finds nuclei and cells far more reliably. Cellpose, InstanSeg,
Spotiflow, Trackastra and Cellpose 4 share one PyTorch (4.4 GB with an NVIDIA graphics card, 1 GB without);
StarDist takes 1.6 GB. The setup shows the total for your choice. Windows Explorer shows the program folder
larger than it is: the networks use the same files as the download cache in that folder, and Explorer counts them
twice.
The PyTorch networks use an NVIDIA graphics card when there is one, or the graphics chip of an Apple Silicon
Mac; StarDist runs on the CPU processor. The setup installs the newest PyTorch that fits the NVIDIA card: it reads
the driver version and the generation of the card, chooses the build for the newest CUDA that the driver runs
(CUDA 12 needs a driver of version 528 or newer, CUDA 13 version 580), and then runs a test on the card. When
that fails it installs the tested PyTorch 2.6 (CUDA 12.4) instead. Without an NVIDIA card it installs PyTorch
for the CPU processor. The networks themselves come in tested versions. The
[Preferences page](../guide/settings-page.md) shows what each network uses, and can upgrade them later.

## Download

Everything is on the [latest release](https://github.com/BioImaging-NKI/Foci-analyzer/releases/latest) page
on GitHub. Under **Assets** at the bottom:

- **Windows**: `FociAnalyzer-Setup-<version>.exe` (for example `FociAnalyzer-Setup-2.0.0b29.exe`).
- **macOS and Linux**: **Source code (zip)** or **Source code (tar.gz)**; unpack it.

Older versions are under **Releases** on the [GitHub page](https://github.com/BioImaging-NKI/Foci-analyzer).
Once installed, Foci Analyzer looks for new versions itself: see [Updates](../guide/settings-page.md#updates).

## Windows

1. Download `FociAnalyzer-Setup-<version>.exe` (see above) and run it.
2. Windows may warn that the publisher is unknown (the setup is not signed): choose **More info** and
   **Run anyway**.
3. Choose the networks. All are ticked; the size of each and the total are shown. Untick a network to
   leave it out, or to use one that is already installed in a Python environment of your own (next step).
4. Networks that are found on this computer already (in another Foci Analyzer, for example one installed
   once for everybody on a server, or in a conda environment) are marked *also on this computer*. Untick
   them to use that one: the next page fills in where they were found (the arrow of a box lists all that
   were found). You can also give the folder of a Python environment of your own there (for example your
   own Cellpose; **Browse…**). A venv and a conda environment both work. This page only appears when a
   network is unticked. See also *On a server* under [Neural networks](../guide/settings-page.md#neural-networks).
5. The setup downloads the window, Python and the networks, and shows what it is doing; this takes 5 to 20 minutes.
   Everything is also written to `install-output.log` in the installation folder. A Foci Analyzer that is
   still running from that folder is closed first (your experiment and settings are kept); start it again afterwards.

Start Foci Analyzer from the start menu, or with `Foci Analyzer.exe` in the installation folder
(`%LOCALAPPDATA%\FociAnalyzer`). First a small starting window with the logo opens while the program starts, then the full window, at the place and size
you left it. Starting it a second time shows the window that is already open.

Running the setup when Foci Analyzer is installed already offers **Update it, or add networks** (into the
same folder; installed networks are ticked and stay) or **Remove it**. Networks that Foci Analyzer takes
from an environment of your own are marked *now from your own environment*; they stay unticked, and the next
page shows their `python.exe` again. Ticking one installs it and uses that instead of your own. Updating can also be done from Foci
Analyzer itself: see [Updates](../guide/settings-page.md#updates).

Silent installation, for example for several computers:
`FociAnalyzer-Setup-<version>.exe /SILENT /NETWORKS=stardist,spotiflow`
(`all`, `none`, or a list of `stardist`, `cellpose`, `cellpose4`, `instanseg`, `spotiflow`, `trackastra`).

The window is [Electron](https://www.electronjs.org/), which the setup downloads from GitHub. On a network that does not
reach GitHub, set the environment variable `ELECTRON_MIRROR` to an address that has the same files.

## macOS and Linux

In a terminal, in the folder with the downloaded program:

```bash
sh install.sh
```

The script fetches [uv](https://docs.astral.sh/uv/) (a small tool that installs Python and packages),
asks which networks to install, and adds Foci Analyzer to Applications (macOS) or the applications menu
(Linux). No Apple developer account is involved: files fetched in the terminal are not blocked by macOS.

On a Mac with an Intel processor, CZI files cannot be read, and Cellpose (3 and 4), InstanSeg, Spotiflow and
Trackastra cannot be installed: recent versions of PyTorch no longer support these Macs. Leave them out when
the script asks which networks to install; otherwise the installation stops.

## Adding networks later

On the [Preferences page](../guide/settings-page.md), a network that is not installed has an **Install**
button. You can also point Foci Analyzer to a Python environment of your own there.

## Removing

Windows: *Settings → Apps → Foci Analyzer → Uninstall*. macOS and Linux: remove the installation folder
(`~/FociAnalyzer` unless you chose another), the app in `~/Applications` or the menu entry, and
`~/.foci_analyzer` (the remembered settings).
