"""Create only synthetic prepared inputs in a fresh subject directory."""
from pathlib import Path

import nibabel as nib
import numpy as np

subject = Path("subjects/synthetic")
subject.mkdir(parents=True, exist_ok=False)
affine = [[0, -1.5, 0, 100], [2, 0, 0, -40], [0, 0, 3, 12], [0, 0, 0, 1]]
for role in ("head", "brain", "skull", "scalp"):
    data = np.zeros((27, 28, 22), dtype=np.uint8)
    if role in ("brain", "scalp"):
        low, high, z0, z1, value = (4, 19, 7, 15, 245) if role == "brain" else (2, 21, 5, 17, 255)
        data[low:high, low:high+1, z0:z1] = value
        data[23:26, 23:26, 16:19] = value-1  # subthreshold control
        data[24, 24, 5] = value  # isolated above-threshold control
        # A solid box retains precisely its interior under the seventh-neighbor
        # criterion: self and all six face neighbors must be present (sqrt(2)>1.4).
        points = [(i, j, k) for k in range(z0+1, z1-1)
                  for j in range(low+1, high) for i in range(low+1, high-1)][::10]
        np.savetxt(subject/f"{role}-full-ijk.csv", points, fmt="%d", delimiter=",")
    elif role == "head":
        data[10, 11, 15] = 200
    else:
        data[3:21, 3:21, 6:16] = 80
    image = nib.Nifti1Image(data, affine)
    image.set_qform(affine, 1)
    image.set_sform(affine, 1)
    image.header.set_xyzt_units("mm")
    nib.save(image, subject/f"subject_{role}.nii")
