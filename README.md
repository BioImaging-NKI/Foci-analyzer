<img src="manual/images/logo-320.png" alt="The Foci Analyzer logo: a nucleus with foci and a crosshair" width="96" align="right">

# Foci Analyzer

[![status: beta](https://img.shields.io/badge/status-beta-c9a40a)](CHANGELOG.md)
[![user manual: online](https://img.shields.io/badge/user%20manual-online-2a74d0)](https://bioimaging-nki.github.io/Foci-analyzer/)
[![latest release](https://img.shields.io/github/v/release/BioImaging-NKI/Foci-analyzer?include_prereleases&label=latest%20release)](https://github.com/BioImaging-NKI/Foci-analyzer/releases/latest)
[![runs on: Windows, macOS, Linux](https://img.shields.io/badge/runs%20on-Windows%20%7C%20macOS%20%7C%20Linux-555)](#get-started)
[![license: GPL-3.0](https://img.shields.io/badge/license-GPL--3.0-2a8a5a)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25140061.svg)](https://doi.org/10.5281/zenodo.25140061)

**Count and measure foci in nuclei and cells: in 2D, in 3D and over time.**

Foci Analyzer finds the nuclei or cells in your microscope images, detects the foci in one or more channels
(for example DNA-damage foci of γH2AX, 53BP1 or RPA), and measures their number, size and intensity per cell.
It compares your conditions with graphs and statistics, and shows which foci of two channels overlap.

You set up the analysis while you look at the result in the image, then analyze all images in one go. It runs
on your own computer, in a window of its own: your images and results never leave it. No programming needed.

![The Analyze page: the settings on the left, the image with the detected nuclei and foci in the middle, the display and the numbers on the right](manual/images/analyze.png)

> **Looking for the Fiji macro?** Foci Analyzer for Fiji (versions 1.x) is now at
> [BioImaging-NKI/Foci-analyzer-Fiji](https://github.com/BioImaging-NKI/Foci-analyzer-Fiji), and is still
> supported. This page is about its successor, Foci Analyzer 2.

## Get started

1. **Download** the [latest release](https://github.com/BioImaging-NKI/Foci-analyzer/releases/latest). Under
   *Assets*, take:
   - **Windows**: `FociAnalyzer-Setup-<version>.exe`
   - **macOS and Linux**: *Source code (zip)*
2. **Install**:
   - **Windows**: run the setup. If Windows warns about an unknown publisher, choose *More info* > *Run
     anyway*.
   - **macOS and Linux**: unpack the zip, open a Terminal in its folder and type `sh install.sh`.

   You do not need to install Python or anything else first; you do need an internet connection. The setup
   asks which neural networks for finding cells you want (about 7 GB together); you can add them later too.
3. **Try it**: [Your first analysis](https://bioimaging-nki.github.io/Foci-analyzer/start/first-analysis/)
   takes you from two example images to a graph in about ten minutes.

Foci Analyzer tells you when a new version is out, and updates itself on request.

## What it can do

- **Images**: TIFF, Zeiss CZI, Leica LIF, Imaris IMS, Nikon ND2 and DeltaVision DV, and many more file types
  with Bio-Formats (one click to install). Single images, Z-stacks and time-lapses, also large stitched images.
- **Nuclei and cells**: found with StarDist, Cellpose, InstanSeg or a simple threshold.
- **Foci**: found with a filter and a threshold in units of the noise, so one setting works for bright and
  dim images, or with the Spotiflow network; optionally after deconvolution.
- **Results**: tables per cell and per focus that open in Excel, R or Python; graphs per condition with tests
  that treat images (or experiments), not single cells, as replicates; colocalization compared with chance;
  the cells to check, one click away in the image; tracks of cells over time.
- **Pictures**: images with the outlines for Fiji, label images, and figure panels with a scale bar.

## Beta

Foci Analyzer 2 is in beta: it works and is used for real analyses, but the window and the settings can still
change between versions. When an improvement changes the numbers, the [list of changes](CHANGELOG.md) says
so. The settings of every analysis are saved with its results, so you can always see, and repeat, how it was
done.

## Help

- The [user manual](https://bioimaging-nki.github.io/Foci-analyzer/), and the **?** next to every setting in
  the program.
- Something does not work, or you miss something: open an
  [issue](https://github.com/BioImaging-NKI/Foci-analyzer/issues). *Problem report* on the Preferences page
  makes one file with what we need to find the cause.

## For developers

```
uv sync
uv run --no-project --python 3.12 installer/install.py --window-only --target .   # the window (Electron), once
uv run foci-analyzer
uv run pytest -q
```

Installers: `installer/install.py` does the work on every system; `installer/build-windows.ps1` builds the
Windows setup (needs Inno Setup 6). The GitHub workflow `build` tests on Windows, Linux and macOS, and
builds and tries the installers when run by hand or for a version tag.

The networks live in separate environments next to the program environment: `networks-env` (PyTorch: Cellpose,
InstanSeg, Spotiflow, Trackastra) and `stardist-env` (TensorFlow 2.15: StarDist). Another Python can be given
on the Preferences page, or with `FOCI_ANALYZER_MODELS_PYTHON`. To check an installation:
`<install folder>/.venv/Scripts/python.exe installer/check.py` (on macOS and Linux `.venv/bin/python`) runs
every installed network on a made-up image, and `python tools/check_window.py <that python>` opens and closes the window.

The window is Electron (`src/foci_analyzer/electron/`, started by `window.py`); the rest is the Python program and its
page (`static/`). `python tools/electron_version.py <version>` changes the version of Electron.

## How to cite

If you use Foci Analyzer in your research, please cite it with its DOI:

> van den Broek, B. *Foci Analyzer* (version 2). Zenodo. https://doi.org/10.5281/zenodo.25140061

This DOI always leads to the latest version; each version also has a DOI of its own, listed on
[Zenodo](https://doi.org/10.5281/zenodo.25140061). Please mention the version you used (shown in the window under
Preferences). **Cite this repository** at the top right of this page gives the reference in other formats.

## About Foci Analyzer

Foci Analyzer is written and maintained by the [BioImaging Facility](https://www.nki.nl/research/facilities-platforms/bioimaging) of the
[Netherlands Cancer Institute](https://www.nki.nl/) (NKI) in Amsterdam.

## License

Foci Analyzer is free software under the [GNU General Public License v3.0](LICENSE) or (at your option) any
later version.
