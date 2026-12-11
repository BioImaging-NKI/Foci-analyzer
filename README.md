# Foci Analyzer (Python)

> **Looking for the Fiji macro?** Foci Analyzer for Fiji (versions 1.x) has moved to
> [BioImaging-NKI/Foci-analyzer-Fiji](https://github.com/BioImaging-NKI/Foci-analyzer-Fiji), with its releases,
> issues and the QuPath scripts. It is still supported. This repository holds its Python successor.

Detection, quantification and colocalization of foci in nuclei and cells, in a browser window on your own
computer. Python successor of the [Foci Analyzer](https://imagej.net/plugins/foci-analyzer) Fiji macro.
The user manual: <https://bioimaging-nki.github.io/Foci-analyzer/>.

## Download

Open the [latest release](https://github.com/BioImaging-NKI/Foci-analyzer/releases/latest) (also under
*Releases* on the right of this page) and download, under *Assets*:

- **Windows**: `FociAnalyzer-Setup-<version>.exe`
- **macOS and Linux**: *Source code (zip)* or *Source code (tar.gz)*

Once installed, Foci Analyzer checks for new versions itself (Preferences page, *Updates*).

## Install

No Python is needed beforehand; an internet connection is. Everything goes into one folder, and removing it
removes the program. Run the installer again to update or to add networks.

- **Windows**: run `FociAnalyzer-Setup-<version>.exe`. It asks which neural networks to install (StarDist,
  Cellpose, InstanSeg, Spotiflow, Trackastra; about 7 GB together) and whether you want to use networks from
  an environment you already have. Windows may warn about an unknown publisher: choose *More info* > *Run
  anyway*.
- **macOS and Linux**: unpack the program, open a Terminal in its folder and type `sh install.sh`. It asks the
  same questions, installs in `~/FociAnalyzer` and adds Foci Analyzer to Applications (macOS) or to the
  applications menu (Linux).

To check an installation: `<install folder>/.venv/Scripts/python.exe installer/check.py` (Windows; on macOS
and Linux `.venv/bin/python`) runs every installed network on a made-up image.

## Use

1. **Experiment**: open images or a folder, or make one condition per group you want to compare.
2. **Analyze**: choose the channels, press `Preview this image` and move the threshold slider while you look
   at the image. The `?` next to every setting explains it. The panel on the right has the channels, the
   overlays (cells, foci outlines, foci markers, the colocalization map, a color per cell for any of its numbers) and the
   numbers of the image and of a clicked cell. `Analyze all images` writes the tables to the results folder.
3. **Results**: graphs per condition with tests (also colocalization against chance, and tracks of a
   time-lapse), a list per image and the cells to check. A click on a point opens that cell in the viewer.
4. **Preferences**: which networks are installed, whether they use the graphics card, and which Python runs
   them (your own Cellpose environment can be given there).

Images: TIFF (ImageJ, OME), Zeiss CZI, Leica LIF, Imaris IMS, Nikon ND2 and DeltaVision DV; other formats through
Bio-Formats (installed from the Preferences page); 2D, stacks, time-lapse.

## For developers

```
uv sync
uv run foci-analyzer
uv run pytest -q
```

Installers: `installer/install.py` does the work on every system; `installer/build-windows.ps1` builds the
Windows setup (needs Inno Setup 6). The GitHub workflow `build` tests on Windows, Linux and macOS, and
builds and tries the installers when run by hand or for a version tag.

The networks live in separate environments next to the program environment: `models-env` (PyTorch: Cellpose,
InstanSeg, Spotiflow, Trackastra) and `stardist-env` (TensorFlow 2.15: StarDist). Another Python can be given
on the Preferences page, or with `FOCI_ANALYZER_MODELS_PYTHON`.

## License

Foci Analyzer is free software under the [GNU General Public License v3.0](LICENSE) or (at your option) any
later version. Questions and problems: [Issues](https://github.com/BioImaging-NKI/Foci-analyzer/issues).
