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

### Landmark and outer-skin audit

Run `python -m examples.audit_ernie_landmarks "$CASE" "$CASE/eeg_positions"`
with the original native T1, tissues and the seven position CSV files. The
audit pins their bytes and reports summary distances. Its synthetic test is
`python -m unittest examples.test_ernie_landmarks`. SimNIBS defines the
coordinates in subject-world mm relative to the original T1.
[Coordinate convention](https://simnibs.github.io/simnibs/build/html/documentation/coordinates.html)

For each direction (anterior Nz, posterior Iz, lateral LPA/RPA, superior Cz),
cast parallel rays inward from the corresponding image face. Keep only the
first occupied voxel on each ray, and only when its label is scalp (5).
Compute point-to-square distances to the exposed faces in the native 1 mm grid.
This independently selects skin faces before evaluating the fiducial distance;
hidden cavity walls and tissues behind the first hit cannot win. The minimum
is an upper bound on distance to the union of exterior voxel faces.
Directional visibility alone cannot establish anatomical landmark identity,
exclude every open recess, or establish native mesh registration.

| Official fiducial row | Exterior-face upper bound (mm) |
|---|---:|
| Nz | 0.106 |
| Iz | 0.174 |
| LPA | 0.359 |
| RPA | 0.038 |

The dedicated CSV supplies those four names without a Cz row. Five montage
CSVs separately supply a reference electrode called Cz. Their superior
outer-skin bounds range from 0.015 to 0.496 mm (rounded). Pairwise Cz
separation reaches 16.097 mm; even among the three montages with exactly
matching four fiducials it reaches 5.584 mm. The Neuroelectrics and extended
SPM12 montages differ from the dedicated fiducials by up to 2.931 and
20.109 mm respectively. Some montages also contain an electrode labeled Iz;
the audit filters by row type before comparing names.

Proximity supports local registration at voxel resolution. These rows lack
independent evidence that the landmark picks implement the anatomical
definitions used in the route construction, particularly the preauricular
points and vertex. Next obtain or independently adjudicate one explicitly
defined five-landmark set in this T1 frame and verify it against a
provenance-linked exterior scalp mesh. Only then test the connectedness,
branching and uniqueness of the published reference sections. Alternate
origins would additionally require their own path definition, junction and
target-invariance checks. No real route was computed.
[Published CPC construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC6124906/)

### Simultaneous midpoint feasibility (synthetic cap only)

Giacometti et al. define the central position by the midpoints of the two scalp
arcs joining opposing fiducials and track changes in the central estimate
between iterations. Alexander et al. form section planes through two surface
points and the preauricular midpoint, order intersections assuming convexity,
and adjust the estimate until the two distances within each opposing pair
agree to 1 mm. [Giacometti et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4071772/)
· [Alexander et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11906917/)

Run `python -m examples.cz_balance` for the symmetric control and
`python -m unittest examples.test_cz_balance` for the regression controls.
The diagnostic takes a supplied triangulated cap in mm, four landmark vertex
indices (left, right, nasion, inion) and explicit candidate vertex indices.
For each opposing pair it intersects triangles with the plane through both
endpoints and the candidate. This evaluates a common balance condition; the
plane choice can differ from Alexander's origin-based construction on other
geometries. Section topology must be a single open path running between the
two endpoints through the candidate. Closed, disconnected, branched and
coplanar-face sections are unresolved. No angular sorting or convex hull
repair is applied.

The signed residuals in mm are left minus right length and nasion minus inion
length along those sections. Finite enumeration reports completion, topology
and within-tolerance multiplicity over the supplied candidates. It does not
iterate to a continuous solution or establish global uniqueness. On the
symmetric four-face cap the apex has residuals (0, 0) mm. Displacing it 10 mm
laterally gives (14.071, 0) mm to three decimals. Closing the cap with a lower
apex produces loops and prevents qualification.

Ernie remains a holdout. The pinned T1 frame and directional exterior voxel
faces establish local proximity only. The native FEM mesh has no audited
exterior triangle selection excluding internal tissue interfaces, facial
cavities and artificial closure faces, or qualified mapping of the four
anatomical landmarks to that surface. The next milestone is to validate that
exterior selection and landmark correspondence before testing a closed-mesh
superior-arc selection rule or continuous solver. No montage Cz was used.

### Native mesh exterior audit

Run `python -m examples.audit_ernie_mesh "$CASE" "$CASE/eeg_positions/Fiducials.csv"`
from the checkout with meshio 5.3.5 installed in the audit environment. The
script verifies SHA-256 of the T1, labels and fiducials above, and of the
original `m2m_ernie/ernie.msh` member:
`847707671cc93db548948b46b715c4c67513e1cb7fbed289b6609963174e67cc`.
The physical tags for scalp tissue and its triangle surface are 5 and 1005.
Distances use the supplied subject-world mm coordinates directly.
[SimNIBS tag definitions](https://github.com/simnibs/simnibs/blob/fde509f6f8de38a4b03947944cf7ee93b8bebabe/simnibs/utils/mesh_element_properties.py)
· [Coordinate convention](https://simnibs.github.io/simnibs/build/html/documentation/coordinates.html)

**Incidence and topology.** Across 4,463,007 tetrahedra, the set of faces
incident to exactly one tetrahedron matched the 112,064 triangles tagged
1005 exactly by sorted node IDs. There were zero duplicate tagged faces,
two-tetra faces in the tag, or tetrahedral faces with incidence above two.
Only 86,048 tagged triangles adjoined a scalp tetrahedron. Across the tag,
every edge had two incident triangles, but there were 22 vertex-connected
components. The largest contained 104,864 faces; the other 21 contained
7,200 combined. A one-tetra face can bound an internal void or a closure.
Edge incidence alone does not certify skin visible from the surrounding air.

Across six cardinal first-hit views, 210,826 scalp-labelled voxel-face centres
had nearest tagged mesh vertex distances of 0.846 mm median, 1.314 mm at
the 95th percentile and 1.970 mm maximum. These one-way vertex distances
upper-bound closest triangle distances and do not detect extra mesh interfaces.

**Local agreement.** Nearest tagged-triangle distances for Nz, Iz, LPA and
RPA each rounded to 0.0000 mm. The resulting mesh endpoints had distances
of at most 0.1062, 0.1738, 0.3588 and 0.0383 mm, respectively (rounded), to
the previously defined directionally exposed voxel skin faces. This checks
coordinate registration near those four rows. It does not adjudicate their
anatomical definitions or the identities of all 22 components.

**Decision.** Preserve all components in the audit. Superior-path selection
remains gated. The next input is a provenance-linked outer-skin face annotation
in this mesh frame, or independently reviewed classification of its components,
tissue interfaces and closure patches, together with verified landmark definitions.

### Component containment decision

Run `OPENBLAS_NUM_THREADS=1 python -m examples.ernie_shells "$CASE/ernie.msh"`
with meshio 5.3.5 and audit-only CGAL Python bindings 6.0.1.post202410241521.
The command verifies the mesh digest, finds each tagged face's single incident
tetrahedron, orients the face away from its opposite tetrahedral vertex, and
groups faces by shared vertices. It rejects a component if CGAL cannot retain
all faces as a valid closed polyhedron or detects self-intersection. For valid
inputs it checks inter-component intersections, compares solid-angle winding
against at least three independent non-grazing ray parities, and checks shell
orientation against nesting depth. Analytic controls include a hollow solid,
a smaller detached exterior, crossing shells and reversed cavity orientation.
Run `python -m unittest examples.test_ernie_shells`.

**Verified counts under these checks:** 0 uniquely exterior, 0 demonstrably
enclosed, 22 unresolved. On the original triangles, single-point winding and
ray probes suggest one depth-zero component and 21 depth-one components.
However, the 104,864-face component produced only 104,860 CGAL facets and an
open polyhedron. The other 21 passed individual closure and self-intersection
checks. Without a certified embedding of the containing shell, a single probe
cannot establish containment of an entire connected component. The audit exits
nonzero before issuing a classification. No faces were removed to obtain a pass.

On the 104,864-face candidate the sole incident tetrahedron was scalp on
84,175 faces, compact bone on 20,042, blood on 287, CSF on 215 and white
matter on 145. Relative to thirds of that component's world-Z face-centre
extent, 2,928 non-skin face centres were inferior, 17,476 middle and 285
superior. These counts locate the tissue transitions only coarsely; they do
not identify an anatomical closure patch. The command prints the corresponding
tissue cross-tab for every component. Across the other components, 1,873
faces adjoined scalp and 5,327 adjoined other tissues.

**Dataset decision:** close the Ernie routing investigation until a
provenance-linked exterior skin annotation resolves shell membership, closures
and the usable crown. Neither an exterior shell nor a skin-only crown was
certified. An independent next deliverable is a runnable synthetic example
that walks through mask loading, both measurement directions and CSV export.
