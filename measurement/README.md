# Point-to-surface measurement

Run from the repository root with Python 3 and NumPy. Save this synthetic scene as scene.json.

```json
{"affine":[[1,0,0,0],[0,1,0,0],[0,0,2,0],[0,0,0,1]],"scalp":[[[0,0,3],[4,0,3],[0,4,3]]],"cortex":[[[0,0,0],[4,0,0],[0,4,0]]]}
```

```sh
python measurement/measure.py scene.json --from scalp --point 1 1 3
python -m unittest discover -s measurement -v
```

The example returns 6 mm and world endpoint [1, 1, 0]. For the reverse direction use
`--from cortex --point 1 1 0`. The caller supplies a point selected on the source
surface. The core trusts that selection. Both meshes and the point share one NIfTI
voxel frame (zero-based i,j,k, integer coordinates at voxel centers, fractional
coordinates allowed). Supply the image's full voxel-to-world affine with spatial
units converted to mm, including translation. Each mesh is an ordered list of
nondegenerate triangles, each given by three vertices from the segmented boundary.
Only the opposing mesh is queried. NIfTI reading and surface extraction are upstream.

`measure(point, triangles, affine)` returns the unsigned minimum Euclidean distance
in mm, its world-space endpoint in mm, and the zero-based index in the target mesh.
It projects onto each triangle plane and checks the finite edges, including their
endpoints. Winding is immaterial. Equal computed distances select the first listed
triangle. Runtime and temporary storage scale linearly with target triangle count.
Invalid geometry raises ValueError. CLI input errors exit with status 2.

In the MATLAB driver, direct_search(FV3,target_coords) queries cortex and
inverse_search(FV2,target_coords) queries scalp. Both wrap point2trimesh.
pre_process_func.m constructs FV2 and FV3 from subsampled ind2sub coordinates
and convexHull. The Python interface consumes explicit segmentation triangles
so that recesses remain represented. EEG mapping uses a separate search.m path.

## NIfTI mask entry point

Install SciPy, NiBabel and NumPy in a Python environment (tested with NiBabel 5.5.0
and NumPy 2.3.5). From the repo root run the nested-box commands in
[examples](../examples/README.md).

Supply two aligned single-file NIfTI-1 or NIfTI-2 masks (.nii or .nii.gz).
Each must be 3D, with both 0 and 1 present after intensity scaling. The brain
foreground must be contained by the head foreground. A supplied brain mask
measures its own segmentation boundary. Interpreting this boundary as cortical
surface requires independent justification.

The importer accepts metre, millimetre and micron headers and converts the
entire affine to mm. At least one valid coded sform or qform is required.
If both are coded, they must agree on frame code and map every field-of-view
corner within 0.001 mm. The sform is then used. Both files must have matching
dimensions and satisfy the same frame and coordinate checks. Resolve conflicting
metadata or register/resample upstream using known provenance.

Each foreground voxel occupies a closed cell extending half a voxel on each
side of its centre. Head faces contribute only where they meet exterior air connected to the
image edge through voxel faces (6-connectivity). This excludes enclosed void
walls for both source selection and target queries. Head foreground touching
any volume edge blocks measurement in either direction. Boundary-open cavities
remain part of this geometric exterior; mask review is needed to determine
whether a returned endpoint represents scalp. Padding cropped data cannot
recover missing anatomy.

For the brain mask all exposed faces contribute, including cavity walls. The
voxel-cell boundary is stair-stepped and has not been validated as a pial surface.
Pass the selected point in source voxel coordinates within 0.001 mm of its
boundary. The CLI measures from the supplied point and returns the closest world
endpoint in mm. Dense mask and mesh storage limits practical input size.

## Research slice viewer

With Python's Tk bindings and a desktop display, run from the repository root.
Use a fresh output directory for the first command, or reuse existing example masks.

```sh
python examples/nested_boxes.py boxes
python measurement/viewer.py --head boxes/head.nii.gz --brain boxes/brain.nii.gz --from head --point 0.5 4 4
```

Choose head or brain, enter a source boundary point in voxel i j k and press
Measure or Return. For the reverse example select brain and enter 2.5 4 4.
The image displays segmented masks on the nearest source k slice. Increasing i
runs right and increasing j runs down. The line joins the projected endpoints
in index space. Out-of-plane segments can appear shortened or collapse to one
pixel. The reported XYZ endpoints and distance use the full 3D affine in mm.
This research view displays geometry only and provides no clinical navigation
or coil prescription.

### Requested UI roadmap

Add a **Start from** dropdown with left preauricular landmark, right preauricular
landmark, nasion, and inion. Draw two explicitly directed scalp-arc measurements
in cm on the map. Switching origins must preserve target XYZ. When a required
landmark is unavailable, show that state and leave the measurement unavailable
without guessing its location. CPC and scalp-arc calculations are deferred.

### Optional structural background

Generate the nested-box example in a fresh directory, then run:

```sh
python measurement/viewer.py --head boxes/head.nii.gz --brain boxes/brain.nii.gz --structural boxes/structural.nii.gz --from head --point 0.5 4 4
```

The generated intensity ramp is synthetic. The optional volume must have finite
real intensities and pass the same coded-affine, unit, shape and alignment checks
as the masks. Structural mode supports orthogonal voxel grids, including oblique orientations.
The selector identifies the fixed voxel axis and names anatomical planes only
when their normals align with a world axis. The displayed axes increase right
and down as labeled. No registration or anatomical reformatting is performed.

Use the slider to browse the selected plane or center the nearest slice on
either endpoint. The line projects the full 3D measurement into the current
voxel view. Filled markers indicate endpoints on the exact slice centre plane;
rings and signed voxel offsets identify endpoints away from it. Display scaling
uses voxel spacing. Grayscale uses the volume-wide 1st and 99th percentiles.
Blue and mauve outline the head and brain masks. Without a structural image,
the viewer draws filled masks. CSV picks record the fixed voxel axis and slice
index; the original click_slice_k field applies to fixed-k picks.

### Install the research wheel

In an activated Python 3.10+ virtual environment, run these commands from
the repository root. The viewer also requires a Python installation with Tk
and a graphical display.

```sh
python -m pip wheel --no-deps --wheel-dir dist .
python -m pip install dist/brain_ruler-0.1.0.dev0-py3-none-any.whl
```

From any directory, use `brain-ruler-measure` for triangle JSON,
`brain-ruler-nifti` for binary masks, and `brain-ruler-viewer` for the
slice viewer. Each accepts the same arguments as its source script.
The wheel contains Python code. Pip installs its scientific dependencies.

### Four-origin synthetic geometry prototype

`synthetic_arcs.directed_arcs(origin, landmarks_mm, target_mm, radius_mm)`
models a sphere centred at world (0,0,0) in RAS mm. Supply all five exact
cardinal landmarks: left/right preauricular at −X/+X, nasion/inion at +Y/−Y,
and Cz at +Z, each one radius from the centre. Targets must lie on the sphere
strictly above its base. No landmark is inferred. Each returned arc carries
its direction, exact spherical length in cm and 65 ordered XYZ display samples.

Published CPC uses the scalp section through nasion, Cz and inion and the
section through both preauricular landmarks and the target. Its two coordinates
are fractions measured from nasion and the left preauricular landmark along
their respective curves. See the Methods section of
[Transcranial brain atlas](https://pmc.ncbi.nlm.nih.gov/articles/PMC6124906/).

This prototype instead describes two consecutive lengths. Starting from
nasion or inion, follow the upper midline arc to its intersection with the
target section, then follow that section to the target. Starting from either
ear, exchange the landmark pairs: the reference arc crosses Cz between the
ears and the target section passes through nasion and inion. On this sphere
both sections are great circles. The returned target remains the input world
point for every origin. The ear-origin exchange is an experimental convention;
these lengths are not CPC coordinates. No anatomical mesh, landmark detection
or placement use is supported. Before GUI integration, review the route
convention and define how to select or reject ambiguous plane/mesh intersections.

To pick a point, choose the source mask and slice, enable **Pick source boundary
on slice**, and click near its outline. The picker uses the exposed voxel-cell
edges in that slice and the same exterior-air rule as the head measurement.
Within 5 screen pixels, a unique nearest edge point becomes the orange source.
The white ring marks the click; the readout gives their screen offset. Outside,
distant, and tied picks clear the result. The entry shows the selected source
voxel coordinates and remains editable. Picking uses screen distance only for
selection; measurement between surfaces still uses full 3D world millimetres.

Use **Export measurement CSV…** after a successful measurement to save one row.
Source and target XYZ are the measured endpoints in NIfTI world RAS+ millimetres.
The source and target voxel-to-world matrices are JSON arrays in row-major order.
The head-to-brain vector is brain endpoint minus head endpoint in either query
direction. Coincident endpoints have zero displacement and undefined direction.
This axis describes mask geometry only; it provides no coil pose. The brain
endpoint belongs to the supplied segmentation and has no pial-surface validation.
For a slice pick, separate fields give the original canvas pixels, source slice
index and screen-space snap distance. File paths and volume data are omitted.

### Native scalp and pial triangles (experimental window and CLI)

In the mask viewer, select **Experimental native surfaces…** to open a separate
numeric measurement window. Choose the structural reference, outer scalp NPZ
and pial NPZ, then enter a point on the selected source mesh in NIfTI RAS+
world mm. Both endpoints and the full 3D distance appear in this window.
**Inspect pial alignment…** in the main window opens an independent inspection with a structural NIfTI and one registered pial NPZ. The same reference hash, transform code, role, bounds and triangle checks apply. Green segments show triangle intersections at the selected native voxel-center plane. Isolated point contacts have zero length; fully coplanar triangles are counted and omitted. The synthetic example uses a bipyramid. Anatomical registration requires independent evidence.
Within that window, **Open FreeSurfer hemispheres…** takes a matching scanner-anatomical NIfTI and one reconstruction directory containing regular files at `mri/orig.mgz`, `surf/lh.pial` and `surf/rh.pial`. Left is teal and right is amber. Both files must pass the existing FreeSurfer footer, scanner-grid and tkregister conversion checks before the view changes. Paths through symlinks and duplicate files are rejected. Temporary conversions are discarded. Membership is declared by the canonical layout; a renamed or mislabeled reconstruction with otherwise matching metadata requires independent provenance review.
**Save inspection receipt…** writes a new local JSON file for the successfully loaded geometry. It records source hashes, roles, hemisphere declarations, the coded voxel-to-world affine in mm and the source-to-world transform. For FreeSurfer it also records the orig hash and each temporary converted NPZ hash. Native NPZ coordinates already use the declared world frame. The receipt omits filenames, images and surface coordinates. Canceling selection preserves the receipt. A rejected selection leaves the prior contours visible and disables receipt export until a successful load. The receipt documents import provenance; anatomical alignment requires independent assessment.
The mask canvas continues to show its own session. Both viewers label the right/down voxel axes and preserve the physical aspect ratio of orthogonal in-plane axes, including oblique slices. For a sheared plane the legend flags the omitted skew. The rectangular voxel-grid display then approximates the geometry, while measurements still use the full affine.
Orange and teal markers are world-orthogonal endpoint projections. Their signed
distances use the inverse-affine plane normal, positive toward increasing slice
index. Center controls select the nearest slice. Use **Open synthetic 8 mm
example** for a tilted anisotropic reference and parallel triangle pair.
The dashed line joins the endpoint projections on the displayed plane. In **Open synthetic off-slice example (10 mm)**, the axial source slice shows a 6 mm projection. The target lies 8 mm above that slice, giving a 10 mm Euclidean distance.
**Inspect surfaces in 3D…** opens a rotatable, uniformly scaled world-mm wireframe. Drag to rotate, zoom, or hide either surface. Large meshes display at most 600 sampled triangles each, so small features can disappear. The gold segment follows the measured endpoints from the full meshes. Picking stays in the slice viewer.
**Export native measurement CSV…** saves one native triangle measurement with the declared source and target roles, both measured XYZ endpoints in NIfTI RAS+ mm, Euclidean distance, structural and mesh file SHA-256 hashes, and transform code. After an explicitly accepted projection, separate fields preserve the originally entered XYZ and its displacement in mm. Mesh contours and anatomical pial qualification remain pending.

From the checkout, run the following with a point on the selected source mesh
in the structural image's NIfTI RAS+ world coordinates (mm). A wheel built from
this revision provides the equivalent `brain-ruler-surfaces` command.

```sh
python -m measurement.native_surface --structural T1.nii.gz \
  --pial pial.npz --scalp scalp.npz --from pial --point-mm X Y Z
```

Each input NPZ is an indexed triangle mesh. Its exporter must establish the
surface role, registration, coordinate convention and units from the upstream
surface provenance. With coordinates already in the structural image's world
mm frame, write each surface with the following schema:

```python
np.savez(path, vertices=world_vertices_mm, faces=zero_based_triangle_indices,
         role=role, space="NIfTI-RAS+-mm", reference_sha256=structural_file_digest,
         xform_code=coded_structural_frame)
```

Use scalar strings for role (`pial` or `scalp`), space and lowercase SHA-256
of the exact structural file bytes. The transform code is a scalar integer.
Vertices are numeric N×3 and faces are integral M×3. Use the cortical
gray-matter outer surface and the exterior skin surface. Keep both hemispheres
when the intended target covers both. Apply any documented upstream transform
once during export. If registration, units or boundary identity are unknown,
the surface is ineligible.

The importer matches both reference digests and transform codes against the
coded T1, checks finite vertices and image extent, and rejects invalid indices
and degenerate triangles. Digest and bounds checks cannot establish anatomical
registration or detect incorrect upstream declarations. The source point must
be within 0.000001 mm of a source triangle. The output gives the supplied
source XYZ, exact nearest opposing triangle point in world mm, distance and
zero-based target face index. Mesh completeness, topology and pial accuracy
require independent review.

**Ernie v4.1 inventory.** Under `m2m_ernie/surfaces/` the archive contains
`lh.central.gii`, `lh.sphere.gii`, `lh.sphere.reg.gii` and their three
right-hemisphere counterparts. It also contains `m2m_ernie/ernie.msh`, a head
volume mesh. SimNIBS documents subject-space world mm relative to the original
T1. The central cortical and spherical registration surfaces do not supply an
explicit pial pair. The release mentions FreeSurfer-informed improvements to
meshing, but ships no named Ernie pial GIFTIs or dedicated outer scalp surface.
The CLI does not infer pial or outer scalp identity from a generic FEM tissue
tag. No native Ernie endpoint pair was qualified. The next step is to obtain
the provenance-linked pial reconstructions and verify the exterior scalp
interface and coordinate transform against the same T1 before conversion.
[Release](https://github.com/simnibs/example-dataset/releases/tag/v4.1) ·
[SimNIBS coordinate conventions](https://simnibs.github.io/simnibs/build/html/documentation/coordinates.html)

Launch the standalone synthetic map mode with
`python measurement/viewer.py --synthetic-arcs`. **Start from** selects one of
four cardinal landmarks on the 100 mm hemisphere. The superior projection
shows each directed leg; the reported lengths follow the curved surface.
Switching origins preserves the fixture's target XYZ. This mode uses only the
built-in hemisphere and is unavailable for loaded MRI data.

In the experimental native window, enter an approximate world XYZ and choose
**Preview nearest source XYZ**. Review the entered and proposed coordinates
and their separation in mm. **Use proposed XYZ** applies the full-precision
point and measures to the opposing mesh. Changing the entry, source or
loaded pair clears the proposal. Equally near, spatially distinct source
points within the 1e-7 mm tie tolerance make the proposal unavailable.
**Measure** continues to require a point on the source. On-plane status uses
a 1e-6 mm display tolerance.

### Convert a FreeSurfer surface offline

In **Experimental native surfaces…**, choose **Convert and open FreeSurfer surfaces…**. Select the scanner-coordinate structural NIfTI, its matching original MGH/MGZ reference, then the outer scalp and pial triangle files in their labeled dialogs. Choose a parent folder. Each run creates a new subfolder for the two NPZ files and their JSON receipts and opens the pair after both validate. Each receipt gives the applied surface-to-scanner matrix and input/output hashes. This workflow requires already reconstructed, registered inputs.

From the source checkout, you can also convert each surface separately. Supply the original MGH/MGZ reference from the reconstruction and a structural NIfTI from the same acquisition on the identical scanner grid. Confirm from the generating pipeline that the supplied vertices are in FreeSurfer surface (tkregister) RAS millimeters. This command accepts binary triangle files with a valid embedded volume-geometry footer. Other exports, including vertices already in scanner coordinates, need a separately verified conversion.

```sh
python -m measurement.convert_freesurfer --surface path/to/surface \
  --role pial --orig path/to/orig.mgz --structural path/to/structural.nii.gz \
  --output pial.npz > pial-receipt.json
```

Repeat with the outer scalp surface, `--role scalp`, and separate output and receipt names. Open the two NPZ files with the same structural NIfTI in the experimental native viewer. The role is your declaration of the mesh's anatomy. A hemisphere-only pial input limits the nearest-point search to that hemisphere. Keep the original reconstruction records for subject identity and surface type. Grid agreement alone cannot establish either.

The converter checks the surface footer against the FreeSurfer reference and requires the target NIfTI to declare scanner-anatomical coordinates (code 1). Dimensions must match and the maximum corner displacement must be within 0.001 mm. Vertices are transformed by `orig.vox2ras @ inverse(orig.vox2ras_tkr)` and checked by the viewer's NPZ reader before writing a new output. The JSON receipt records the matrix and SHA-256 of all three inputs and the output. Conversion requires a destination filesystem supporting hard links. Qualification so far uses generated surfaces. [FreeSurfer coordinate systems, within-subject example 3](https://surfer.nmr.mgh.harvard.edu/fswiki/CoordinateSystems)

#### MNE fsaverage 1.0 qualification record

Metadata review only. The public release mirrors two archives. MNE identifies the subject files as FreeSurfer 6 fsaverage. Its root manifest lists the full-resolution surface candidates `fsaverage/surf/lh.pial` and `rh.pial`, and the scanner-reference candidate `fsaverage/mri/orig.mgz`. The separate BEM manifest lists `bem/outer_skin.surf`. [Release](https://github.com/mne-tools/mne-data/releases/tag/fsaverage-1.0) · [Fetcher documentation](https://mne.tools/stable/generated/mne.datasets.fetch_fsaverage.html) · [Subject manifest](https://github.com/mne-tools/mne-python/blob/main/mne/datasets/_fsaverage/root.txt) · [BEM manifest](https://github.com/mne-tools/mne-python/blob/main/mne/datasets/_fsaverage/bem.txt)

The FreeSurfer downloading agreement covers data and conditions use on acceptance. This review found neither existing authorization under those terms nor separate data-specific permission covering this subject and the MNE BEM addition. The archives were therefore left unopened. The frame and geometry footer of the outer skin, its smoothing and closure, MRI alignment, and bidirectional endpoints remain unverified. BEM membership alone establishes no tape-navigation coverage. Revisit when documented permission covers both inputs. [FreeSurfer downloading agreement, Part B](https://surfer.nmr.mgh.harvard.edu/fswiki/FreeSurferSoftwareLicense)

### Synthetic 10–20 preview (19 sites + 2 anchors)

The main viewer opens a separate, rotatable scalp-only window for the shipped
symmetric faceted ellipsoid. Fpz/Fz/Pz/Oz lie at 10/30/70/90% of the superior
nasion-to-inion section. C3/C4 lie at 30/70% of the superior left-to-right
preauricular section. Both half-length points must coincide with the known
apex. Lengths follow world-mm triangle sections; markers interpolate within
those sections. The independent test constructs the designed polygonal
meridians directly from the ellipsoid radii and angular sampling.

These fractions follow the corresponding subset of
[Cedalion v26.5.0](https://github.com/ibs-lab/cedalion/blob/v26.5.0/src/cedalion/geometry/landmarks.py#L293-L325).
On this symmetric fixture, T7/T8 delimit the middle 80% of the same section;
2/8 and 6/8 of that interval give C3/C4. Cedalion cautions about distances
around ears. The synthetic anchors are designed preauricular reference points.
The [six-control comparator](https://github.com/rough93/Brain-Ruler-2/pull/26)
uses a sphere and a spline comparison; no Cedalion code or dependencies ship.
Uploaded anatomy and registered montage measurements have separate workflows.
The original MATLAB table prints O2 twice.

The peripheral arc on each side runs from Fpz through T7 (left) or T8
(right) to Oz. T7/T8 are at 10/90% of the superior preauricular section.
A plane through those three feet defines each cut. The ordered branch must
lie on the declared side and bisect at its temporal foot. Fp1/F7/P7/O1
and Fp2/F8/P8/O2 use 10/30/70/90% of their respective half-circumferences.
The independent test intersects each plane with the nine known longitude
edges of the fixture's first upper band, then accumulates the eight straight
distances across its planar trapezoids. All eight markers agree within
1e-9 mm and lie on the original triangles to that tolerance.

Using the same three exact input feet per side, Cedalion v26.5.0's
`_intersect_mesh_with_triangle` with VTK 9.4.2 returned spline samples
0.061/0.882/0.799/1.154 mm and 0.083/0.489/0.985/0.461 mm from the
left and right polygonal results, respectively (anterior to posterior).
This isolates its 0.5 mm spline subdivision, ordering and sample selection
from differences in how the two methods derive the feet. It supplies no
physical accuracy threshold.

The preview counts the classic 19 scalp sites. Fpz and Oz are
separately displayed construction anchors. Historical T3/T4 correspond
to T7/T8, and T5/T6 to P7/P8. Ear and reference electrodes are outside
this count. [ACNS Guideline 1, §2.3](https://doi.org/10.1097/WNP.0000000000000308)
and [Guideline 3, longitudinal montage tables](https://www.acns.org/UserFiles/file/Guideline3-ProposalforStandardMontagestobeUsedinClinicalEEG.pdf).

On the shipped symmetric fixture, the F7–Fz–F8 and P7–Pz–P8 upper
sections supply F3/F4 and P3/P4 at one and three quarters of the ordered
world-mm length. Exact feet subdivide their containing triangles. An
independent edge-intersection calculation orders the convex upper cut by
RAS X and agrees within 1e-9 mm. Running the pinned Cedalion spline on
the same three feet gave differences of 0.680/1.085 mm (F3/F4) and
0.961/0.651 mm (P3/P4). [Cedalion definitions](https://github.com/ibs-lab/cedalion/blob/v26.5.0/src/cedalion/geometry/landmarks.py)

Cz uses the common superior midpoint at (0, 0, 104) mm. The two ordered
meridians must each bisect at that unique fixture apex and agree within
1e-8 mm. On the separate asymmetric tape fixture the reported central
half-points are 3.451 mm apart. The regression stretches one upper arc and
requires rejection. All 19 positions qualify only on the shipped fixture.

In this generated scene, **Inspect site** selects one of the 19 scalp sites
and shows its unchanged source XYZ, closest point on the nested synthetic
target surface, and straight-line 3D distance in mm. Scalp arc length is
used only to construct the sites. Fpz and Oz remain visible anchors. The
distance uses the full inner triangles in the common synthetic RAS+ frame
and requires a unique nearest point. Crown and lateral tests use independent
supporting-plane witnesses on the convex fixture.

In the registered montage results window, **View accepted sites on scalp…**
opens the loaded scalp in 3D with the accepted input positions and labels.
Drag to rotate and reveal hidden sites. The display may simplify dense scalp
meshes. Marker visibility is checked against the original triangles. Replacing
the montage or loading another native session closes the previous overlay.
