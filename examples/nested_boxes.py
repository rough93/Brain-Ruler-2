"""Write the synthetic nested-box example into a new directory."""
import sys
from pathlib import Path

import nibabel as nib
import numpy as np


def write_boxes(directory):
    directory.mkdir()
    affine = np.array([[0, -3, 0, 10], [2, 0, 0, 20], [0, 0, -4, 30], [0, 0, 0, 1.0]])
    for label, region in (("head", slice(1, 8)), ("brain", slice(3, 6))):
        data = np.zeros((9, 9, 9), dtype=np.uint8)
        data[region, region, region] = 1
        image = nib.Nifti1Image(data, affine)
        image.header.set_xyzt_units("mm")
        nib.save(image, directory / (label + ".nii.gz"))

    i, j, k = np.indices(data.shape)
    intensity = (12 * i + 7 * j + 4 * k + 50 * data).astype(np.int16)
    image = nib.Nifti1Image(intensity, affine)
    image.header.set_xyzt_units("mm")
    nib.save(image, directory / "structural.nii.gz")


if __name__ == "__main__":
    write_boxes(Path(sys.argv[1]))
