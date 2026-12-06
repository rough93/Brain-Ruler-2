# Two Linux geometry checks on published anatomy

At Brain Ruler 2 revision `dc72473b488ee72ed2af3d65f90b33bd2f5f35a8`, the running Tk viewer reproduced independently calculated contours on one bilateral pial reconstruction and nearest distances on one population-average tissue segmentation. The two cases use different anatomy, reference frames and viewer modes. Neither provides paired pial and scalp ground truth.

For a local repeat, use a checkout of that revision, its Python requirements (including NiBabel, NumPy and SciPy), Tk and a working display. Supply the pinned inputs locally, verify SHA-256 with `sha256sum`, and create outputs in a fresh private directory outside Git. Install the checkout into the active environment with `python -m pip install --no-deps .` once its dependencies are present (the launcher imports the installed `brain_ruler` package). Run the module commands below with the checkout on `PYTHONPATH`. File-dialog selections were supplied programmatically in the pial test. These runs exercised Linux source entry points. Windows, macOS and bundled builds were not tested with these inputs.

## Planum CDMD — bilateral pial contours

Planum identifies the input as the MGH CDMD sub_013 T1 defaced before release and its reconstruction as FreeSurfer 8.2. The publisher assigns CC0 1.0 to the CDMD assets used here and describes research and education as the intended use. Other Planum assets have separate terms. Use the conformed reconstruction volume, not the acquisition-grid T1. [Methods](https://planumatlas.com/docs/features/internal-anatomy.html) · [Asset terms](https://planumatlas.com/docs/reference/references.html#cc0-1-0-cdmd) · [Pinned reconstruction](https://github.com/JoshuaDuq/planumatlas/tree/5093210b59c35d68f129cc06d3d68130e4981def/data/cdmd)

| Local path within the reconstruction | Bytes | SHA-256 |
|---|---:|---|
| mri/orig.mgz | 5,233,251 | 9e32d45483acf4f992fc987bf6ad31337b5ec1f738c693f1fa80142fd136db81 |
| surf/lh.pial | 3,901,711 | 75ba707c512c289ad0d6e7aabefbcac854ae5bdf2b3e8ceecddf9834e162cee2 |
| surf/rh.pial | 3,902,863 | bcee0a1346002663e77d9832202d4c04793402c96a3162aefbdb3ff7d7d256f9 |

From the reconstruction directory, write a new NIfTI on exactly the same grid. No resampling is needed.

```python
from pathlib import Path
import nibabel as nib
import numpy as np

orig = nib.load("mri/orig.mgz")
data = np.asarray(orig.dataobj)
out = nib.Nifti1Image(data, orig.affine)
out.header.set_xyzt_units("mm")
out.set_qform(orig.affine, 1)
out.set_sform(orig.affine, 1)
path = Path("reference.nii")
with path.open("xb") as stream:
    out.to_stream(stream)
check = nib.load(path)
assert np.array_equal(check.affine, orig.affine)
assert np.array_equal(np.asarray(check.dataobj), data)
```

Open the standalone viewer (`python -m bundle.launcher`), then **Inspect pial alignment… → Open FreeSurfer hemispheres…**. Select the generated NIfTI and the reconstruction directory. **Save inspection receipt…** records both transforms and triangle counts. The original run's NIfTI SHA-256 was `170ed6f2cc541019e2768c3992f36c74a2684d2f036b78e5cc7dd0d100bb8f47`. The receipt for each hemisphere gave identity rotation and surface-to-scanner translation **(2.5373077392578125, 2.6237411499023438, −14.066368103027344) mm**, exactly the inverse of the published scanner-to-surface matrix. The left mesh had 108,347 vertices and 216,690 triangles, the right 108,379 and 216,754. [Publisher frame and anchors](https://github.com/JoshuaDuq/planumatlas/blob/5093210b59c35d68f129cc06d3d68130e4981def/public/diffusion/cdmd-sub-013/surface-space.json)

| Anatomical plane on this grid | Zero-based slice | Left segments | Right segments |
|---|---|---:|---:|
| Sagittal | i = 149 | 2,436 | 0 |
| Axial | j = 111 | 2,245 | 1,899 |
| Coronal | k = 136 | 1,363 | 1,508 |

The independent calculation transformed the original vertices with the publisher's inverse matrix and intersected each crossing triangle with the scanner plane through the indicated voxel slice. For each edge with opposite signed distances, it interpolated the crossing at the fraction d₁/(d₁−d₂). The comparison recovered world endpoints from the Tk canvas line coordinates using the inverse display mapping (340 pixels across 256 isotropic voxels, half-voxel centering). It required equal counts and one-to-one segment matches per hemisphere, allowing endpoint order to reverse. The largest endpoint difference was 4.69 × 10⁻¹⁴ mm. This tests numerical frame and display agreement at three slices. Independent anatomical tracing and biological boundary accuracy remain unverified.

## Symmetric New York Head — head and brain mask boundaries

Use the authors' symmetric release from ROAST commit `df4dfc8ce2d451b497be6158852ca3da3604a626`. The publisher distinguishes this composite of averages from the asymmetric evaluation model. Retain the 2015 copyright notice of Yu Huang (Andy), Lucas C. Parra and Stefan Haufe in all copies. The publisher permits use, copying, modification and distribution subject to that notice and provides no warranty. [Publisher](https://www.parralab.org/nyhead/) · [Notice](https://www.parralab.org/nyhead/license) · [Pinned archive](https://github.com/andypotatohy/roast/blob/df4dfc8ce2d451b497be6158852ca3da3604a626/example/nyhead_T1orT2_SPM_masks.nii.zip) · [ROAST tissue labels](https://github.com/andypotatohy/roast/blob/df4dfc8ce2d451b497be6158852ca3da3604a626/roast_py/roast_py/segmentation/touchup.py)

| File | SHA-256 |
|---|---|
| nyhead_T1orT2_SPM_masks.nii.zip | 820ec688462c5e20f26b186df882d30c0c53366fd0a3c40da829a35fb33aa23a |
| nyhead_T1orT2_SPM_masks.nii | f50f513dcbaf1822c490da44de4fc66d9785ac0b215cdaf26699bf5a1a875764 |

The 394 × 466 × 620 uint8 volume has 0.5 mm isotropic spacing. Its qform and sform agree (both code 2), with positive diagonal spatial scales and translation (−98, −134, −193) mm. The head union uses white matter, gray matter, CSF, bone and skin (1–5), excluding background (0) and air (6). The brain union uses white and gray matter (1–2). All six outermost planes contain background only and the brain is contained in the head. In the directory containing the extracted NIfTI, create the masks with the original header:

```python
import nibabel as nib
import numpy as np

im = nib.load("nyhead_T1orT2_SPM_masks.nii")
a = np.asarray(im.dataobj)
for role, last_label in (("head", 5), ("brain", 2)):
    mask = ((a >= 1) & (a <= last_label)).astype("uint8")
    with open(role + ".nii", "xb") as stream:
        nib.Nifti1Image(mask, im.affine, im.header.copy()).to_stream(stream)
```

Run each command separately, closing the first viewer before opening the second. The inputs are zero-based voxel coordinates on a superior cell face, selected separately for each direction.

```sh
python -m measurement.viewer --head head.nii --brain brain.nii --from head --point 168 240 582.5
python -m measurement.viewer --head head.nii --brain brain.nii --from brain --point 226 252 541.5
```

| Source → target | Independent minimum (mm) | Viewer (mm, displayed) | Distinct minimizing endpoints |
|---|---:|---:|---:|
| Exterior head → brain | 18.557343560 | 18.557 | 1 |
| Brain → exterior head | 17.793959649 | 17.794 | 2 |

The independent oracle clamped the source to each opposing voxel's closed unit box, scaled the Euclidean distance by 0.5 mm and retained every minimizing endpoint. For the first probe the boxes were brain foreground. For the reverse probe they were exterior background after six-connected hole filling of the head. Both unrounded GUI distances and the chosen endpoint's distance to the nearest reference minimizer agreed within 10⁻⁸ mm. The reverse GUI result is one of two equally near points. This qualifies two probes on exposed voxel-cell faces; the brain tissue union supplies no independent pial reference.

Neither case tested scalp landmark identification, registered electrode accuracy, generated EEG positions, or physically traced tape routes.
