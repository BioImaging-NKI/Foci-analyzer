<!-- Made by tools/manual/gen_reference.py from config.py: do not edit by hand. -->

# All settings

Every analysis setting of the panel on the left of the **Analyze** page, with its default and the text of its **?**. Settings marked *advanced* are under **Advanced** in their section. Settings files (**Save settings…**, and `settings.toml` in every results folder) use the names in `code`, under the section name in brackets.

## Image

In a settings file: `[image]`.

| Setting | Default | Description |
|---|---|---|
| **Nuclei channel**<br>`nuclei_channel` | 1 | The channel with the nuclear stain (for example DAPI). Foci are counted per nucleus. Empty (none, 0): no nuclei channel. At least 0. |
| **Cell channel**<br>`cell_channel` | none (0) | A channel that shows whole cells (cytoplasm or membrane). When set, cells are segmented instead of nuclei and foci are counted per cell. Empty (none, 0): no cell channel. With neither channel the whole image is treated as one cell. At least 0. |
| **XY binning**<br>`xy_binning`<br>*advanced* | 1 | Average n × n pixels before the analysis. Use it for images sampled much finer than the foci size; it reduces noise and time. At least 1. |
| **Remove border**<br>`crop_border`<br>*advanced* | 0 px | Pixels removed from every image edge before the analysis, for example a dark stitching border. At least 0. |

## Nuclei / cells

In a settings file: `[segmentation]`.

| Setting | Default | Description |
|---|---|---|
| **Method**<br>`method` | stardist | How nuclei or cells are found. StarDist, Cellpose and InstanSeg are neural networks and need the models to be installed. StarDist: nuclei, or round cells (a cell channel without a nuclei channel); fast and robust. Cellpose: nuclei or cells, slower. InstanSeg: nuclei or cells, fast; made for tissue as well. All three also segment stacks (see Segment in). 'threshold' smooths the image, applies an Otsu threshold and splits touching objects on the distance map. 'labels from file' reads label images made elsewhere. Choices: `stardist`, `cellpose`, `instanseg`, `threshold`, `labels from file`. |
| **Segment in**<br>`dimension` | 2D | 2D segments a projection of the stack (the maximum projection, or as chosen under Advanced, Projection to segment); the outlines then hold for all slices. This is faster and often more robust, and can be combined with foci detection in 3D. 3D segments the stack itself: Cellpose in real 3D for stacks of 20 slices or more; StarDist, InstanSeg and Cellpose on thinner stacks segment every slice and link the slices where objects overlap ("2.5D"); threshold works in 3D directly. Choices: `2D`, `3D`. |
| **Smallest diameter**<br>`min_diameter`<br>*advanced* | 3 µm | Objects with a smaller diameter (of a circle with the same area) are removed. At least 0. |
| **Largest diameter**<br>`max_diameter`<br>*advanced* | 50 µm | Objects with a larger diameter are removed. Empty (no limit, 0): no upper limit. At least 0. |
| **Remove objects on the image edge**<br>`exclude_on_edges`<br>*advanced* | on | A nucleus that is cut by the image edge has an incomplete foci count. |
| **Projection to segment**<br>`projection`<br>*advanced* | max projection | For stacks segmented in 2D: the image the nuclei or cells are found in. max projection: the brightest value over Z. extended depth of focus: every place from the slice where it is sharpest, so without most of the haze of a widefield stack; try it when blurred light around the nuclei ends up inside the outlines. Deconvolve before segmenting is then not used: it adds nothing to it. Only the outlines change: all intensities are measured in the raw image. Choices: `max projection`, `extended depth of focus`. Shown when *Segment in* is `2D`. |
| **Deconvolve before segmenting**<br>`deconvolve`<br>*advanced* | off | The nuclei or cell channel is deconvolved before the nuclei or cells are found (Richardson-Lucy with 5 iterations, few enough to keep the nuclei smooth; with the optics of the file, or as set under Foci, Advanced, Deconvolution). It takes away the haze around the nuclei of a widefield stack, so the outlines fit more tightly and nuclei close together are told apart better. Only for stacks; mainly for widefield. Only the outlines change: all intensities are measured in the raw image. View: Deconvolved shows the result. Not with Projection to segment: extended depth of focus, which already leaves out most of the haze. Grayed out (not used) when *Segment in* is `2D` and *Projection to segment* is `extended depth of focus`. |
| **Model**<br>`model` | (empty) | The pretrained model of the network, or a model of your own (the last choice). Cellpose 3 and Cellpose 4 models run in environments of their own; models of a network that is not installed are grayed out (install it on the Preferences page). The list of models is on [Models](models.md). Shown when *Method* is `cellpose` or `instanseg` or `stardist`. |
| **Expected diameter**<br>`diameter`<br>*advanced* | auto (0) | The typical diameter of the nuclei or cells. Empty (auto): Cellpose 3 (nuclei, cyto3) estimates it first, shown under Image info; CellposeSAM (Cellpose 4) and tissuenet see the image as it is, and when the objects they find are outside 5 to 100 µm they segment once more for objects of about 25 µm (both said under Image info). A wrong number misleads CellposeSAM too: leave it empty, or set the real size. Every model keeps its own number (a model not used before starts at auto). StarDist is given the image at 0.25 µm per pixel and, when the nuclei then come out smaller than 16 or larger than 120 pixels, at the scale where they are closest to 40 pixels. InstanSeg is given the image at 0.5 µm per pixel, the size it is trained at; with a number here, at the scale where the objects look like the nuclei (9 µm) or cells (15 µm) it was trained on. Set it when the automatic choice is off. At least 0. Shown when *Method* is `cellpose` or `instanseg` or `stardist`. |
| **Probability threshold**<br>`probability`<br>*advanced* | 0.5 | Lower finds more and larger objects. Range: 0 to 1. Shown when *Method* is `instanseg` or `stardist`. |
| **Cell probability threshold**<br>`cell_probability`<br>*advanced* | 0 | Cellpose: which pixels belong to an object, on the scale of the network (0, the Cellpose default, is a probability of 50 %). Lower finds more and larger objects, also faint ones; higher finds fewer and smaller ones. Useful values lie between about -3 and 3. Range: -6 to 6. Shown when *Method* is `cellpose`. |
| **Flow threshold**<br>`flow_threshold`<br>*advanced* | 0.4 | Cellpose: how well the shape of a found object must agree with the flows the network predicts for it (the largest error allowed). Higher keeps more objects, also odd-shaped ones; lower keeps only well-formed ones. 0 keeps all. 0.4 is the Cellpose default. Not used for a stack of 20 slices or more, which is segmented in full 3D. Range: 0 to 3. Shown when *Method* is `cellpose`. |
| **Threshold**<br>`threshold_factor`<br>*advanced* | 1 × Otsu | For 'threshold': the Otsu threshold of the image times this factor. Higher makes the objects smaller and splits more of them; lower makes them larger. Range: 0.2 to 3. Shown when *Method* is `threshold`. |
| **Labels folder**<br>`labels_folder` | (empty) | For 'labels from file': a folder with label images (TIFF) that have the same name as the images. Shown when *Method* is `labels from file`. |

## Foci

In a settings file: `[foci_general]`.

| Setting | Default | Description |
|---|---|---|
| **Detect foci in**<br>`dimension` | 3D | For stacks. 3D detects foci in the stack with filters that work in X, Y and Z. A projection detects them in one plane, which is often more reliable for thin samples and few slices. Ignored for 2D images. Choices: `3D`, `max projection`, `extended depth of focus`, `sum projection`. |
| **Cell border shift**<br>`outside_distance`<br>*advanced* | 0 µm | Moves the border within which foci count for a nucleus or cell. Positive: foci up to this distance outside it still count. Negative: the border moves inwards, so foci near the edge are left out. 0: the outline as found. The cell measurements themselves always use the outline as found. Range: -50 to 50. Grayed out (not used) when *Foci in the whole image* is `on`. |
| **Foci in the whole image**<br>`whole_image`<br>*advanced* | off | Every focus counts for the nearest nucleus or cell, wherever it is (the cell border shift is then not used). |
| **Axial elongation**<br>`z_elongation`<br>*advanced* | 2 × | How much longer a focus is in Z than in XY because of the microscope optics. Used for the filter size in Z (3D detection). Range: 0.5 to 10. |
| **Deconvolve the foci channels**<br>`deconvolve` | off | The foci channels are deconvolved before the foci are detected (Richardson-Lucy, with the PSF computed from the optics in the file). It puts the out-of-focus light back where it came from: foci stand out more against the haze of a widefield image, and a projection of the stack is sharper. Only for stacks. Foci Analyzer chooses the rest: widefield 40 iterations for a projection and 20 for 3D (40 with pixels of 0.11 µm or less), confocal 5 (Estimate next to Iterations finds the number for your images). 'Detect foci on image' chooses whether the foci are found in the deconvolved or the raw image. The intensities are always measured in the raw image. Runs on the graphics card when the neural networks are installed, else on the CPU processor (about a minute per channel). Off by default: it helps most for widefield stacks with a projection, much less for confocal images. |
| **Microscope**<br>`microscope`<br>*advanced* | from file | The kind of microscope, for the PSF. 'from file': as the file says (CZI, LIF and OME-TIFF files do; plain TIFF files do not). A spinning disk counts as confocal. Choices: `from file`, `widefield`, `confocal`. Shown when *Deconvolve the foci channels* is `True`. |
| **Detect foci on image**<br>`detect_on`<br>*advanced* | deconvolved | The image the foci are found in when the foci channels are deconvolved. deconvolved: the positions, heights (the threshold) and extents come from the filtered deconvolved image. deconvolved, raw heights: the positions from the deconvolved image, the heights and extents from the raw image; deconvolution turns noise into small spikes, which then do not pass the threshold (on test stacks in 3D this kept the counts close to the raw ones). raw: as without deconvolution; the deconvolved image is only there to look at. The intensities are always measured in the raw image. Choices: `deconvolved`, `deconvolved, raw heights`, `raw`. Shown when *Deconvolve the foci channels* is `True`. |
| **Iterations**<br>`iterations`<br>*advanced* | auto (0) | Richardson-Lucy iterations. Empty (auto): widefield 40 for a projection and 20 for 3D (40 with pixels of 0.11 µm or less), confocal 5. More iterations make the image sharper, until they start to turn noise into small spikes. Good, bright images can take many more than the automatic number. Estimate finds the number for the image in the viewer: it sets a tenth of the photons aside, deconvolves the rest of a small part of the image (about 384 × 384 pixels, with the most signal) and stops where the result predicts the set-aside photons best. That takes a few seconds on the graphics card and does not deconvolve the image itself. Use the same number for all images of an experiment. A foci channel can have a number of its own (its Iterations, under Advanced); Estimate fills those in when the channels need clearly different numbers. Range: 0 to 200. Shown when *Deconvolve the foci channels* is `True`. |
| **Numerical aperture**<br>`numerical_aperture`<br>*advanced* | auto (0) | Of the objective, for the PSF. Empty (auto): from the file, or 1.40 (an oil objective) when the file does not say. Range: 0 to 1.7. Shown when *Deconvolve the foci channels* is `True`. |
| **Immersion**<br>`immersion`<br>*advanced* | from file | The immersion medium of the objective, for the PSF. 'from file': as the file says, or estimated from the numerical aperture. Choices: `from file`, `oil`, `silicone`, `glycerol`, `water`, `air`. Shown when *Deconvolve the foci channels* is `True`. |

## Foci channel (one per foci channel)

In a settings file: `[[foci]]`.

| Setting | Default | Description |
|---|---|---|
| **Channel**<br>`channel` | 2 | The channel with the foci. At least 1. |
| **Method**<br>`method` | watershed | watershed: the image is filtered so that spots of the foci size stand out, local maxima above the threshold become foci, and a seeded watershed gives every focus its extent. multi-scale: the same at several sizes between the smallest and the largest foci size, each focus at the size where it stands out most; for foci that differ much in size. spotiflow: a neural network finds the spots and gives each a probability; the extents are found in the same way. Choices: `watershed`, `multi-scale`, `spotiflow`. |
| **Foci size**<br>`size` | 0.5 µm | Expected diameter of a focus (full width at half maximum). It sets the filter scale and the smallest distance between two foci. Multi-scale: the range of foci sizes, from the smallest to the largest. With Spotiflow the image is resized for the network so that foci are about 3 pixels wide (as it was trained), and the size of each focus is measured at this scale. Range: 0.05 to 10. |
| **Largest foci size**<br>`size_max` | 2.5 µm | Multi-scale: the diameter of the largest foci (full width at half maximum). The image is filtered at sizes from the foci size up to this one, each about 1.35 times the previous (at most 8). Range: 0.05 to 10. Shown when *Method* is `multi-scale`. |
| **Threshold**<br>`sensitivity` | 8 × noise | A local maximum is a focus when its height in the filtered image is this many times the noise. The noise is how much the filtered image goes up and down by chance between the foci: the typical size of those random ups and downs inside the cells. It is measured as 1.4826 × the median absolute deviation, which equals the standard deviation for pure noise but is hardly raised by the foci themselves. So 8 means: 8 times higher than the usual ups and downs. Lower finds more and fainter foci, but also more chance peaks. Foci in a deconvolved image stand out much more from the noise, so there the threshold is often much higher: hundreds or more to count only the bright foci. The slider is logarithmic, up to 200, or 10000 with deconvolution; higher can be typed. The viewer follows this slider directly. Range: 1 to 100000. Shown when *Method* is `watershed` or `multi-scale`. |
| **Spotiflow probability**<br>`probability` | 0.5 | Spots below this probability are left out. Range: 0 to 1. Shown when *Method* is `spotiflow`. |
| **Filter**<br>`filter`<br>*advanced* | DoG | DoG: difference of two Gaussians around the foci size. LoG: Laplacian of Gaussian at the foci size; slightly sharper, more sensitive to noise. wavelet: product of two à trous wavelet planes; good for foci of mixed size on uneven background. All work in 3D for 3D detection. Choices: `DoG`, `LoG`, `wavelet`. Shown when *Method* is `watershed`. |
| **Round foci only**<br>`round_only`<br>*advanced* | off | Only peaks around which the image curves down in every direction (in XY) count. A focus does; the edge of a bright nucleus or nucleolus, or a bright streak, curves in one direction only. Foci more than about 2.4 times as long as wide are left out as well. The multi-scale method always does this. Shown when *Method* is `watershed`. |
| **Focus extent**<br>`extent`<br>*advanced* | half maximum | Where a focus ends: at half of its own peak height (size does not depend on the threshold), or at the threshold. Choices: `half maximum`, `threshold`. Shown when *Method* is `watershed`. |
| **Smallest focus**<br>`min_size`<br>*advanced* | 2 voxels | Smaller foci are removed. At least 1. |
| **Largest focus**<br>`max_size`<br>*advanced* | 9999 voxels | Larger foci are removed. At least 1. |
| **Noise from**<br>`threshold_scope`<br>*advanced* | per image | per image: one noise value from all cells of the image. per cell: every cell its own noise. fixed value: the same absolute threshold for all images, which is the fair choice when conditions differ strongly in foci numbers. Choices: `per image`, `per cell`, `fixed value`. Shown when *Method* is `watershed` or `multi-scale`. |
| **Fixed threshold**<br>`fixed_threshold`<br>*advanced* | 0 | For 'fixed value': the threshold in units of the filtered image. The viewer shows the value that the current image uses. At least 0. Shown when *Method* is `watershed` or `multi-scale` and *Noise from* is `fixed value`. |
| **Emission wavelength**<br>`emission`<br>*advanced* | auto (0) | Only used for deconvolution: the emission wavelength of this channel, for the PSF. Empty (auto): from the file, or estimated from the channel color. Range: 0 to 1000. |
| **Iterations**<br>`iterations`<br>*advanced* | as all (0) | Only used for deconvolution: the number of iterations for this channel. Empty: the Iterations of the deconvolution settings (for all channels). The best number can differ per channel, with its wavelength and brightness; Estimate fills this in when the channels need clearly different numbers. A change deconvolves only this channel again. Range: 0 to 200. |
| **Spotiflow model**<br>`spotiflow_model` | general | The pretrained Spotiflow model, or a model of your own (the last choice: its folder). 3D models need a stack and 'Detect foci in' 3D. The list of models is on [Models](models.md). Shown when *Method* is `spotiflow`. |

## Colocalization

In a settings file: `[colocalization]`.

| Setting | Default | Description |
|---|---|---|
| **Colocalize foci channels**<br>`enabled` | on | Used when there are two or more foci channels; every pair of channels is compared. |
| **Method**<br>`method` | overlap | overlap: two foci colocalize when they share voxels. centroid distance: when their centers are closer than the largest distance. Choices: `overlap`, `centroid distance`. |
| **Smallest overlap**<br>`min_overlap`<br>*advanced* | 1 voxels | At least 1. Shown when *Method* is `overlap`. |
| **Largest distance**<br>`max_distance`<br>*advanced* | 0.3 µm | At least 0. Shown when *Method* is `centroid distance`. |
| **Chance control repeats**<br>`chance_repeats`<br>*advanced* | 10 | The colocalization expected by chance: the foci of the second channel are placed at random positions in the cell this many times (empty or 0: off). The Results page shows it in gray next to the measured colocalization. At least 0. |

## Time-lapse

In a settings file: `[timelapse]`.

| Setting | Default | Description |
|---|---|---|
| **Track cells**<br>`tracking` | off | Follow nuclei or cells over the frames. overlap: a cell is linked to the cell it overlaps most in the previous frame; a cell divides when two cells overlap it that are each at least a quarter of its area. trackastra: a neural network that also handles divisions. Choices: `off`, `overlap`, `trackastra`. |
