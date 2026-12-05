# Measurement examples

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

### Outside-data source checks (December 2026)

**BrainWeb model 04.** McGill's provider pages identify a matched discrete
tissue model and simulated T1. The reported MINC spatial metadata, in x/y/z
order, are:

| File | Shape | Step (mm) | Start (mm) |
|---|---|---|---|
| subject04_crisp | 362 × 434 × 362 | +0.5, +0.5, +0.5 | −90.25, −126.25, −72.25 |
| subject04_t1w | 256 × 256 × 181 | +1, +1, +1 | −127.75, −145.75, −72.25 |

Both pages list storage dimensions in z/y/x order. These are catalogue
values; the actual headers, including direction cosines, remain unverified.
The grids differ in extent and sampling. The workspace proxy returned HTTP
403 during CONNECT to the official BrainWeb host. No contact data were
submitted, and no download terms were accepted. Crop coverage, containment
and independent endpoint probes remain untested. With authorized local files,
check masks derived from the discrete grid on that grid alone. The simulated
T1 is ineligible for a direct aligned overlay on these published dimensions.
[Discrete model](https://brainweb.bic.mni.mcgill.ca/cgi/brainweb1?alias=subject04_crisp&download=1)
· [Simulated T1](https://brainweb.bic.mni.mcgill.ca/cgi/brainweb1?alias=subject04_t1w&download=1)

**OpenNeuro structural-only candidate.** Snapshot ds008765 v1.2.1 declares CC0
and reports pydeface processing of its structural images. The snapshot's annex
pointer for `sub-OA001/anat/sub-OA001_T1w.nii.gz` identifies 11,555,998 bytes
with SHA-256 `b94ae231f4a639814b33b92a85be4c64d4f0f29d44d40100d8befe265abfd423`.
The public S3 object request returned HTTP 403. Only the snapshot metadata and
expected digest were verified; no file bytes or image geometry were qualified.
[Snapshot metadata](https://github.com/OpenNeuroDatasets/ds008765/blob/d0322f85f1459165fe25dc48b60c94c0fdaffd9f/dataset_description.json)
· [Defacing record](https://github.com/OpenNeuroDatasets/ds008765/blob/d0322f85f1459165fe25dc48b60c94c0fdaffd9f/README)

For an authorized local copy, set T1 to the original compressed file and run
from the checkout. This checks the preview's structural decoding and display
conversion against the image's own grid. Cross-file alignment, head coverage
and scalp measurements require separate evidence.

```sh
python - "$T1" <<'PY'
import hashlib
from pathlib import Path
import sys
from measurement.nifti_measure import load_volume
from measurement.viewer import load_background

path = Path(sys.argv[1])
if hashlib.sha256(path.read_bytes()).hexdigest() != "b94ae231f4a639814b33b92a85be4c64d4f0f29d44d40100d8befe265abfd423":
    raise SystemExit("File differs from the pinned OpenNeuro snapshot")
data, affine_mm, code = load_volume(path)
pixels = load_background(path, data.shape, affine_mm, code)
print("Structural import passed", pixels.shape, pixels.dtype, "frame code", code)
PY
```
