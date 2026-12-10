<!-- Made by tools/manual/gen_reference.py from models.py: do not edit by hand. -->

# Models

The pretrained models that the **Model** lists offer, per network. A model needs its network to be installed (see [The Preferences page](../guide/settings-page.md)); models of a network that is not installed are grayed out. *Own model…*, at the bottom of every list, takes the folder or file of a model you trained yourself.

## StarDist

More about these models: <https://github.com/stardist/stardist#pretrained-models-for-2d>

| Name | In the list | Runs in |
|---|---|---|
| `(default)` | 2D_versatile_fluo: fluorescent nuclei, versatile | StarDist |

## Cellpose

More about these models: <https://cellpose.readthedocs.io/en/latest/models.html>

| Name | In the list | Runs in |
|---|---|---|
| `(default)` | Automatic: nuclei, or cyto3 with a cell channel (Cellpose 3); cpsam (Cellpose 4) | Cellpose 3 |
| `nuclei` | nuclei: nuclei (Cellpose 3) | cellpose3 |
| `cyto3` | cyto3: cells, general (Cellpose 3) | cellpose3 |
| `tissuenet_cp3` | tissuenet_cp3: tissue, cells and nuclei (Cellpose 3) | cellpose3 |
| `cpsam_v2` | cpsam_v2: CellposeSAM, any cell or nucleus (Cellpose 4; slow on a large stack in 3D) | Cellpose 4 |
| `cpdino-vitb` | cpdino-vitb: CellposeDINO ViT-B (Cellpose 4; needs the dinov3 package, see the help) | Cellpose 4 |

## InstanSeg

More about these models: <https://github.com/instanseg/instanseg>

| Name | In the list | Runs in |
|---|---|---|
| `(default)` | fluorescence_nuclei_and_cells: fluorescent nuclei and cells | InstanSeg |
| `brightfield_nuclei` | brightfield_nuclei: nuclei in brightfield (H&E, DAB) | InstanSeg |

## Spotiflow

More about these models: <https://weigertlab.org/spotiflow/pretrained.html>

| Name | In the list | Runs in |
|---|---|---|
| `general` | general: spots from many microscopes (2D) | Spotiflow |
| `hybiss` | hybiss: HybISS spots (2D) | Spotiflow |
| `synth_complex` | synth_complex: synthetic spots with aberrations and background (2D) | Spotiflow |
| `fluo_live` | fluo_live: live-cell fluorescence (2D) | Spotiflow |
| `synth_3d` | synth_3d: synthetic 3D spots (3D stacks) | Spotiflow |
| `smfish_3d` | smfish_3d: smFISH in 3D (3D stacks) | Spotiflow |
