# Check a legacy subject folder

From the source checkout with the preview's Python dependencies installed:

```sh
python -m examples.legacy_preflight subjects/012
python -m examples.legacy_preflight subjects/012 --mask-pair /prepared/head.nii.gz /prepared/brain.nii.gz
```

The first command inventories known files without opening MAT/FIG workspaces or
writing outputs. Missing roles are reported individually. The second checks a
pair you explicitly identify as full binary segmentations, including containment,
head edge clearance and alignment with every present legacy NIfTI. With no
legacy NIfTI present, only the pair's own geometry is checked. Read
`mask_pair_ready` for the result; a successful inventory alone exits zero.
Malformed or incompatible inputs exit 2. When the pair passes, use **Open masks…**
with the same pair. If available, subject_head.nii is a candidate structural
background after checking its provenance and visual alignment.

## What the checked-in MATLAB code produces

The driver expects subjects/<id>/subject_head.nii (T1), subject_brain.nii (c1
gray matter), subject_skull.nii (c4 skull), and subject_scalp.nii (c5 scalp).
The diagnostic also understands single-file gzip variants. These names describe
tissue/intensity inputs. A c1 map does not establish a filled brain boundary,
and a c5 tissue shell does not establish a filled exterior head mask.
pre_process_func.m substitutes c5 when T1 is missing and uses 1×1×1 zero
placeholders for missing c1/c4/c5. The diagnostic reports absence directly.

The preprocessing function crops c5 and c1 at z_start:end, selects c5 == 255
and c1 >= 245, rejects point neighborhoods using seven nearest neighbors and
a 1.4-index-unit cutoff, samples every tenth remaining point, and takes a
convex hull. c4 is loaded but does not contribute to those two hulls.
rcv2/FV2 and rcv3/FV3 refer to sampled scalp and brain geometry on the cropped
grid. Their row, column and slice indices start at one. For a cropped index
(r,c,k), the original zero-based index is (r−1,c−1,k+z_start−2).
The user-entered res_x/y/z values are millimeters per voxel; the three head
tape measurements are centimeters. Spacing alone cannot recover a NIfTI
rotation, reflection or translation.

The function saves its workspace in <id>_preprocessed.mat, including original
arrays, cropped target_cluster_scalp/brain arrays, sampled points and hulls.
Optional checkpoints include main_cz.mat, main_scalp.mat and main_search.mat;
the driver also writes BrainRuler2_<id>.mat and can write subjectprocessed.fig.
No save call explicitly exports a registered, binary whole-head/whole-brain
NIfTI pair. MAT contents may vary by run. An inventory entry means only that
a named file exists. A convex hull cannot restore anatomical concavities.

## Next acceptance criterion

An automatic mask conversion needs a documented definition for each output
tissue region and independent full-grid reference masks. For a generated
asymmetric, rotated, anisotropic control, compare every output voxel and
coded affine against those references, including crop offset and one-based
index handling. Verify both nearest endpoints against independent voxel-face
distances and confirm rejection of clipped or mismatched cases. Legacy
toolbox preprocessing has not been run for comparison. The current handoff
uses independently prepared filled masks and makes no pial claim.
