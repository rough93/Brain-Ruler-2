# Coordinate witness for a cropped legacy grid

Run the synthetic audit from a source checkout with NumPy, SciPy and NiBabel installed:

```sh
PYTHONPATH=. python validation/crop_origin/check_crop.py
```

The witness writes temporary NIfTI files and invokes the public legacy preflight and mask measurement CLIs. Its known grid maps full zero-based (i,j,k) to scanner RAS+ millimeters as (100−1.5j, −40+2i, 12+3k). The original dimensions are 19 × 21 × 16. For MATLAB z_start=4 the crop removes three slices, so its world origin must advance 9 mm along scanner Z. A single marked intensity voxel at full (9,10,10) becomes cropped MATLAB (10,11,8); both denote (85,−22,42) mm. Applying only the one-based correction with the full affine would yield Z=33 mm.

## What the original code retains

- Both c5 and c1 are cropped with `(:,:,z_start:end)` before `ind2sub` supplies one-based row/column/slice. The sampled points and FV vertices use these cropped coordinates. For a legacy vertex (r,c,v), apply the original NIfTI affine to (r−1,c−1,v+z_start−2). Apply the same mapping to a query expressed in that frame. A shared translation cancels in a distance, but anisotropic index differences still require the affine's linear part.
- The unqualified workspace save in `pre_process_func.m` includes z_start, original arrays, and entered spacings. The crop offset is recoverable when paired with the exact source header. The function uses `niftiread` without reading the coded affine. The direct/inverse calls use FV3/FV2 and user-entered query triples as-is. Neither call restores the crop origin or applies spacing. The driver comment mentioning inverse only does not change the fact that both meshes were cropped.
- The standard path consumes prepared T1 and tissue inputs. SPM-style c1/c4/c5 generation is upstream; there is no SPM segmentation call here. c5 == 255 and c1 >= 245 are legacy selection thresholds. The function requires the seventh neighbor (counting self) within 1.4 voxel-index units, takes every tenth retained row, then takes the convex hull. c4 is loaded but does not build either hull. There is no temporal sampling-rate input. These steps do not define a general whole-head or pial segmentation.
- The full EEG path additionally prompts for three tape measurements and calls Cz_finder on the **uncropped** T1. The later scalp_pathing and search calls receive original arrays. Loading a previous subject uses its saved preprocessing workspace. Standard preprocessing itself requires neither EEG landmarks nor a preexisting annotation. This audit exercises neither EEG nor an archived subject.
- Native end-to-end preprocessing remains unverified. The earlier native search job used base MATLAB; this function also needs Image Processing Toolbox (niftiread), Statistics and Machine Learning Toolbox (knnsearch), graphics, and answers to interactive input prompts. No toolbox installation, simulated answers or substitute implementation was used in this audit.

## Observed full-grid and crop controls

Two independently defined binary boxes supply the mask surfaces. On the fixed probe column their superior faces are two full slices apart, 6 mm; both perpendicular feet lie inside their respective faces and all other sides are farther away.

| Metadata supplied to the CLIs | Head → brain endpoint Z | Brain → head endpoint Z | Both lengths |
|---|---:|---:|---:|
| Full grid | 46.5 mm | 52.5 mm | 6 mm |
| Cropped arrays, correctly shifted affine | 46.5 mm | 52.5 mm | 6 mm |
| Cropped arrays, original origin copied into all three files | 37.5 mm | 43.5 mm | 6 mm |

All six endpoints have X=85 and Y=−22 mm. Preflight accepts all three internally consistent pairs, including the deliberately stale common header. It rejects the cropped pair when checked against the original full-grid T1, and rejects the stale pair against the correctly shifted cropped T1 even though the shapes match. It checks agreement of supplied headers and binary containment/extent, and inventories MAT filenames; it cannot discover a missing common transform, interpret a legacy saved hull, or certify anatomical registration. The standalone CLI honors the coded affine and voxel-cell faces. A passing distance alone cannot establish absolute endpoint position.
