# Measurement examples

| Tested examples | What they exercise |
| --- | --- |
| Built-in synthetic volumes | **Nested Boxes** gives an exact 4 mm bidirectional check. **Head Phantom** illustrates orientation and slice inspection. **Rotated Slabs** demonstrates world-mm measurement on an anisotropic, rotated grid. |
| [SimNIBS Ernie](simnibs-v4.1.md) | Local MRI and aligned tissue-mask boundary calculation. |
| [scatterBrains Subjects 01–03](scatterbrains.md) | Local anatomical mesh interfaces, with two independent endpoint checks per case in mesh coordinates. |

### Additional examples and acquisition notes

| Case | Input and intended use | Reference or status |
| --- | --- | --- |
| Parallel triangles | Copy the synthetic JSON in the [measurement guide](../measurement/README.md) and run its CLI command. | Exact separation 6 mm. |
| Nested boxes | Generate the two synthetic NIfTI files and run the commands below. Rotated, reflected, anisotropic grid. | Exact separation 4 mm in both directions. |
| McGill ICBM152 nonlinear symmetric 6th generation | Choose the NIfTI archive from the [McGill atlas page](https://www.mcgill.ca/bic/software/tools-data-analysis/anatomical-mri/atlases/icbm152-non-linear). Use its head and brain masks as a candidate aligned pair. | Average of 152 scans. Import smoke candidate only. The brain mask represents a whole-brain boundary and supplies no cortical ground truth. Archive access returned HTTP 403 during this milestone. |
| OpenNeuro ds008765 v1.2.1 | [Pinned release](https://openneuro.org/datasets/ds008765/versions/1.2.1), [dataset metadata](https://github.com/OpenNeuroDatasets/ds008765/blob/1.2.1/dataset_description.json). | CC0 individual MRI candidate for later import after preparing aligned masks. The structural scans were defaced using pydeface. Frontal scalp and landmarks are unsuitable for full-head or EEG validation. Metadata inspected only. |

Run from the repo root using a fresh output directory.

```sh
python examples/nested_boxes.py boxes
python measurement/nifti_measure.py --head boxes/head.nii.gz --brain boxes/brain.nii.gz --from head --point 0.5 4 4
python measurement/nifti_measure.py --head boxes/head.nii.gz --brain boxes/brain.nii.gz --from brain --point 2.5 4 4
```

Expected world endpoints are (-2, 25, 14) mm and (-2, 21, 14) mm respectively.

Atlas copyright (C) 1993–2009 Louis Collins, McConnell Brain Imaging Centre,
Montreal Neurological Institute, McGill University. Retain the copyright notice
in all copies and consult the terms on the linked atlas page.

### Sixth-generation atlas acquisition check (2026-12-04)

McGill's NIfTI download returned HTTP 403. The [MNI model source at revision
6cd510a](https://github.com/aces/mni-models_icbm152-nl/tree/6cd510a991215f9d35cbcd9c5f552f4b0b8e2394)
identifies the same sixth-generation symmetric average and separately names the
T1, head mask, and brain mask. Its volumes are MINC files tracked by Git LFS.
The following ordinary retrieval selects only those three average volumes:

```sh
GIT_LFS_SKIP_SMUDGE=1 git clone --no-checkout https://github.com/aces/mni-models_icbm152-nl.git
cd mni-models_icbm152-nl
GIT_LFS_SKIP_SMUDGE=1 git checkout --detach 6cd510a991215f9d35cbcd9c5f552f4b0b8e2394
git lfs pull --include='icbm_avg_152_t1_tal_nlin_symmetric_VI.mnc.gz,icbm_avg_152_t1_tal_nlin_symmetric_VI_headmask.mnc.gz,icbm_avg_152_t1_tal_nlin_symmetric_VI_mask.mnc.gz'
```

Expected SHA-256 identifiers from the pinned LFS pointers (compressed payloads):

| Volume | Bytes | SHA-256 |
| --- | ---: | --- |
| T1 | 11105352 | 94f0c8fd5289bf74f0c02fbb148938c5be34142a61d9b69c91999ace99f976c3 |
| Head | 68972 | b50d60ef774bb71c87ac18e4282ba5c2ad5b71c8bd4c2ac4c20a0e26499631f0 |
| Brain | 64987 | 08fd3ede0d07cb5f4e9adf740811060ba8cf87d04f751d6f851e4927f2695373 |

Only pointers were available here. Git LFS returned “Resource not accessible by
integration”. The payload hashes, geometry and application import remain unverified.
The upstream README describes a hole-filled brain mask including ventricular CSF.

Retain the pinned distribution's COPYING file with any copies or conversions.
It credits Copyright (C) 1993-2004 Louis Collins, McConnell Brain Imaging
Centre, Montreal Neurological Institute, McGill University. Its permission to
use, copy, modify and distribute requires retaining the copyright notice.
McGill's NIfTI distribution page separately gives the 1993–2009 notice above.

### TemplateFlow distribution of the same averaged atlas

The [pinned TemplateFlow record](https://github.com/templateflow/tpl-MNI152NLin6Sym/tree/e72a967d3a52bf5c619ce829a0b3ba65f64566f0)
identifies MNI152NLin6Sym, RRID SCR_008364. For res-01 the metadata lists
193 × 229 × 193 voxels, 1 mm spacing and origin (−96, −132, −74) mm.
Retain its LICENSE with copies: Copyright (C) 1993–2009 Louis Collins,
McConnell Brain Imaging Centre, Montreal Neurological Institute, McGill
University. It permits use, copying, modification and distribution without fee
provided the copyright notice appears in all copies.

Retrieve in an empty directory using the public object root used by the
[TemplateFlow client](https://www.templateflow.org/usage/client/):

```sh
base=https://templateflow.s3.amazonaws.com/tpl-MNI152NLin6Sym
for suffix in T1w desc-head_mask desc-brain_mask; do
  file="tpl-MNI152NLin6Sym_res-01_${suffix}.nii.gz"
  curl --fail --location "$base/$file" --output "$file" || exit 1
done
```

| File suffix | Expected compressed bytes | Expected MD5 from pinned git-annex key |
| --- | ---: | --- |
| T1w | 10071845 | aae222cdd9d7e7a098f0463266ad3a19 |
| desc-head_mask | 189609 | dd7296ba6fe7727b2e9c1d10c50bde1a |
| desc-brain_mask | 159679 | b9e5213aeafed7e4943f3bbed22d1e3f |

On 2026-12-04 the workspace proxy rejected the HTTPS CONNECT tunnel to the
public S3 host (403). All three requests transferred zero bytes. The grid above
comes from template metadata; the NIfTI headers, actual checksums, mask
containment and crop status remain unchecked. No CLI or viewer measurement
is reported for this distribution.

### Validate a locally supplied atlas

McGill lists the **original 1998 Colin27** NIfTI (24 MB), an average of 27 T1
acquisitions of one person, and **MNI305** (4.8 MB). Each entry lists head and
brain masks. Both permit use, copying, modification and distribution with the
copyright notice retained. Preserve the supplied notice and warranty terms.
Credit Louis Collins, McConnell Brain Imaging Centre, Montreal Neurological
Institute, McGill University, copyright 1993–2009. Both download links use the
previously denied McGill package host. Neither archive was fetched or inspected
in this pass. [Official catalogue, terms and downloads](https://www.mcgill.ca/bic/neuroinformatics/brain-atlases-human#MNI_Colin27)

From the checkout with viewer dependencies installed, run against the three
unmodified, single-file NIfTIs. The command uses the viewer import path without
opening a window. It prints JSON and exits nonzero on failure.

```sh
python -m examples.validate_local --head head.nii.gz --brain brain.nii.gz --structural t1.nii.gz
python -m unittest examples.test_validate_local
```

The report records SHA-256 for the supplied file bytes, header units, affine
(in the reported unit), transform codes and dimensions. The import checks the
grids, containment and head clearance on all six image faces. Edge clearance
alone cannot establish complete anatomical coverage. For each direction the
probe is a face centre on the maximum occupied i plane. An independent check
projects the source onto every target voxel-face rectangle on an orthogonal
grid and compares the minimum distance and endpoint, accepting tied minima.
World coordinates and distances use mm. On the rotated synthetic boxes both
directions measured 4 mm, with endpoint discrepancies below 1e-12 mm. A
cropped fixture failed before measurement. Two probes check numerical agreement
on the supplied segmentation. Anatomical coverage needs visual review, and a
whole-brain boundary supplies no pial reference. Four-origin routes remain gated.

See the [SimNIBS v4.1 Ernie qualification record](simnibs-v4.1.md) for a reproducible real-data import and two independent boundary probes.

### Built-in synthetic volumes

Use **Open synthetic volume example** in the viewer. Each selection starts with
a head-boundary probe. The table gives a brain-boundary probe for checking the
reverse direction with the **From** and **Source voxel (i j k)** controls.

| Example | Geometry | Initial distance | Brain probe (i j k) | Reverse distance |
|---|---|---:|---|---:|
| Nested Boxes | Original nested cubes on the rotated anisotropic grid | 4 mm | 2.5 4 4 | 4 mm |
| Head Phantom | Ellipsoids with a nose and generated structural contrast | 4 mm | 41.5 30 28 | 3.0414 mm |
| Rotated Slabs | Two i-index steps along the 3 mm voxel axis | 6 mm | 4.5 5 4 | 6 mm |

The phantom measures between voxel-cell faces. Its reverse probe is nearest
to a different point on the stepped head boundary. All three volumes are
generated on demand. The Ernie recipe requires separately obtained local data.

### Registered montage batch geometry (source-only research example)

From the checkout, run the native mesh importer and batch measurement on a
montage already registered to the same structural MRI:

```sh
python -m examples.registered_montage --structural ref.nii --scalp scalp.npz --pial pial.npz --montage montage.json > measurements.csv
python -m unittest examples.test_registered_montage
```

Use the [native triangle contract](../measurement/README.md#native-scalp-and-pial-triangles-experimental-window-and-cli)
for both meshes. The montage JSON has this structure (illustrative synthetic values):

```json
{
  "space": "NIfTI-RAS+-mm",
  "reference_sha256": "<digest of exact structural file bytes>",
  "xform_code": 2,
  "registration_provenance": "synthetic shared world frame; explicit model symmetry plane",
  "midsagittal_plane": {"point_mm": [0, 0, 0], "right_unit_normal": [1, 0, 0]},
  "electrodes": [
    {"label": "A", "xyz_mm": [-2, 4, 12], "side": "left", "position_uncertainty_mm": 0.1}
  ]
}
```

Supply the provenance of both registration and midplane determination. Use a
documented midsagittal plane and a rightward unit normal in the registered
frame. The synthetic origin above belongs to that fixture. Side is declared
explicitly for every electrode. Left/right points must clear the plane by more
than the supplied positional error bound; a midline point must be consistent
with the plane within that bound. Uncertainty is a supplied radial bound in
mm, retained in the CSV. It neither expands the source-surface tolerance nor
quantifies errors in the opposing mesh or the registration. The checks cannot
authenticate upstream anatomy or electrode labels.

Exit 0 means all rows passed. Exit 1 produces a mixed-validity CSV, with a
reason and empty endpoint/distance for each failed row. Missing or invalid XYZ
leaves the source columns empty; finite off-surface coordinates are preserved.
The core checks the supplied source against the scalp triangles within 1e-6 mm
and computes the Euclidean distance to the nearest pial triangle. Spatially distinct target endpoints tied within 1e-7 mm produce a failed row.
Shared points on adjacent faces remain eligible. The CSV includes SHA-256 of
both original NPZ files, the structural file and the input montage. Text
columns for labels, side and provenance escape control characters, quotes,
backslashes and non-ASCII characters as JSON string content. A leading
apostrophe protects encoded values starting with punctuation or whitespace.
Numeric coordinates remain numeric. Duplicate JSON keys are batch errors. Exit 2 indicates
a batch error (including mismatched frame, missing registration provenance,
duplicate label after trimming/case folding, or identical supplied points);
no CSV records are emitted.

The acceptance fixture has two parallel synthetic surfaces separated by 6 mm.
Its two valid scalp electrodes project to the same X and Y on the opposite
surface. Real montage registration, real pial geometry and electrode placement
remain unqualified. No electrode coordinates are generated by this command.

### Utah SCI Head Model acquisition check (2026-12-05)

The University of Utah describes public research use with acknowledgement of Warner et al. (2019) and NIH/NIGMS grants P41 GM103545 and R24 GM136986. Its catalogue groups raw DICOM and bias-corrected T1 NRRD under one T1 download and lists a separate eight-layer Seg3D full-head NRRD. The catalogue text reviewed did not establish de-identification of either specific NRRD. A direct workspace request for the catalogue returned HTTP 403. Acquisition stopped before any archive request. Archive sizes, file headers, tissue-label values, grid alignment, crop extent and distances in both directions remain unverified. [Official catalogue and acknowledgement instructions](https://sci.utah.edu/sci-head-model/)
