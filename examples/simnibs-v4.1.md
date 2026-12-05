# SimNIBS v4.1 volume qualification

Ernie passed the viewer's file-import checks and two independent numerical
probes at revision `f5e76bafbcfc0476beba45b6f58d0a95413c4cd8`. The earlier
MNI152 example from the same archive failed the head extent guard.

**Source and reuse.** The official release and archive readme identify the
dataset as © SimNIBS developers 2024, CC BY-NC 4.0. Retain attribution, indicate
the mask derivation described below, and observe the noncommercial restriction.
The readme requests citation of Thielscher, Antunes and Saturnino, IEEE EMBS
2015. [Release v4.1](https://github.com/simnibs/example-dataset/releases/tag/v4.1)
· [License](https://creativecommons.org/licenses/by-nc/4.0/)

**Inputs.** From release asset `simnibs4_examples.zip`, only the following Ernie
members were retrieved using byte ranges, with member size and ZIP CRC checked.
Hashes refer to the extracted member bytes, including NIfTI compression.

| Member relative to m2m_ernie/ | SHA-256 |
|---|---|
| T1.nii.gz | bf53e74da73b0faa8d9e7bf8831365530b00de0479a9fe410a303f2127896e81 |
| final_tissues.nii.gz | 53efead2a2dc4b030e036a2ab85caf95be206dce0f021bd1b64ad77a39443b82 |
| final_tissues_LUT.txt | 696be1af8206949d7e924dcaa8cc8bc70f3b960a8bbae3d2cab1d91990cd5f7c |
| eeg_positions/Fiducials.csv | 34112ad1518e1eeae286bd7b35d05f356952a4def70d41ebd4b9de4b387bb2ef |

The CSV contains four named records (Nz, Iz, LPA, RPA). The file inventory
establishes their presence only. Landmark accuracy and coordinate registration
were outside the measurement check.

**Geometry.** T1 has shape (256, 256, 208); the tissue labels have one extra
trailing singleton. Both specify mm and qform/sform codes 2/2, with matching
matrices across all four transforms. In mm, world XYZ equals
(k − 99.737457275390625, 154.1875 − i, j − 143.64227294921875).
The head has zero foreground voxels on each of the six image faces. Foreground
index ranges are i=21–246, j=6–243 and k=16–184 inclusive. This establishes
voxel clearance. Anatomical completeness and segmentation accuracy require
separate review.

**Reproduction.** From the checkout with the preview dependencies, set CASE
to a private directory containing the original Ernie T1 and label file, and OUT
to an empty private output directory. Generate the two role masks using
the supplied label table. Keep the original coded transforms and voxel grid.

```sh
python - "$CASE" "$OUT" <<'PY'
from pathlib import Path
import sys
import nibabel as nib
import numpy as np

case, out = map(Path, sys.argv[1:])
image = nib.load(case / "final_tissues.nii.gz")
assert image.shape == (256, 256, 208, 1)
labels = np.asarray(image.dataobj)[..., 0]
assert set(np.unique(labels)) == {0, 1, 2, 3, 5, 6, 7, 8, 9, 10}
for role, mask in (("head", labels > 0), ("brain", np.isin(labels, [1, 2]))):
    result = nib.Nifti1Image(mask.astype("uint8"), image.affine, image.header.copy())
    result.set_data_dtype("uint8")
    nib.save(result, out / (role + ".nii.gz"))
PY
python -m examples.validate_local --head "$OUT/head.nii.gz" --brain "$OUT/brain.nii.gz" --structural "$CASE/T1.nii.gz"
```

The head uses the union of all labeled tissues; the engine excludes walls of
sealed voids. The brain uses the union of white and gray matter. All brain
voxels were contained in the head. The validator loaded T1 and both masks
through the viewer's file loader. From its deterministic maximum-i face-centre
probe on each source, the engine measured **12.5099960032 mm head to brain**
and **11.0000000000 mm brain to head**. The two probes start at different
locations. Independent projections onto exposed voxel-face rectangles returned
the same distances and zero endpoint residual in each direction. This tests
numerics on supplied tissue boundaries. Independent pial truth, fiducial
placement, scalp routes, and anatomical accuracy remain unverified.
