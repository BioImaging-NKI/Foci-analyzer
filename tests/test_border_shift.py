"""Cell border shift: growing, shrinking (also between touching cells), the whole image, and old settings."""

import numpy as np

from foci_analyzer import analysis as an
from foci_analyzer import config


def _cal():
    return an.Calibration(pixel_size=1.0, z_spacing=1.0, unit="px")


def test_shrink_grow_and_whole_image():
    lab = np.zeros((1, 40, 60), np.uint16)
    lab[0, 10:30, 10:30] = 1
    lab[0, 10:30, 30:50] = 2  # touches cell 1
    area = lambda x, i: int((x == i).sum())
    small = an.expand(lab, _cal(), -3)
    assert area(small, 1) < area(lab, 1) and area(small, 2) < area(lab, 2)
    # shrunk away from the neighbor too: a gap between the two cells
    assert not small[0, 20, 27:33].any()
    big = an.expand(lab, _cal(), 3)
    assert area(big, 1) > area(lab, 1)
    everywhere = an.expand(lab, _cal(), np.inf)
    assert (everywhere > 0).all()


def test_old_minus_one_becomes_whole_image():
    s = config.from_dict({"foci_general": {"outside_distance": -1}})
    assert s.foci_general.whole_image and s.foci_general.outside_distance == 0
    s = config.from_dict({"foci_general": {"outside_distance": -1.5, "whole_image": False}})
    assert not s.foci_general.whole_image and s.foci_general.outside_distance == -1.5
    assert an.reach(config.from_dict({"foci_general": {"whole_image": True}}).foci_general) == np.inf


def _old_expand(labels, cal, distance):
    """expand as it was (one transform over the whole stack): the reference for the object-by-object one."""
    from scipy import ndimage as ndi
    from skimage import segmentation
    d = abs(distance) / cal.pixel_size
    spacing = (cal.z_spacing / cal.pixel_size, 1.0, 1.0)
    if distance < 0:
        inner = (labels > 0) & ~segmentation.find_boundaries(labels, mode="inner")
        depth = ndi.distance_transform_edt(np.pad(inner, 1), sampling=spacing)[1:-1, 1:-1, 1:-1]
        return np.where(depth >= d, labels, 0).astype(labels.dtype)
    return segmentation.expand_labels(labels, distance=d, spacing=spacing)


def test_3d_grow_and_shrink_match_the_whole_stack_transform():
    rng = np.random.default_rng(3)
    lab = np.zeros((12, 90, 110), np.int32)
    zz, yy, xx = np.indices(lab.shape)
    for i in range(1, 9):  # touching and separate ellipsoids, some on the edge
        cz, cy, cx = rng.integers(2, 10), rng.integers(0, 90), rng.integers(0, 110)
        lab[((zz - cz) / 4.0) ** 2 + ((yy - cy) / 14.0) ** 2 + ((xx - cx) / 11.0) ** 2 < 1] = i
    cal = an.Calibration(pixel_size=0.1, z_spacing=0.3, unit="µm")
    for dist in (0.4, 1.5, -0.3):
        new, old = an.expand(lab, cal, dist), _old_expand(lab, cal, dist)
        assert ((new > 0) == (old > 0)).all()
        assert (new != old).mean() < 0.002  # only voxels at the same distance from two cells may differ
