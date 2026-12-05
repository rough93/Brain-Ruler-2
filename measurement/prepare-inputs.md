# Prepare a dataset for the standalone preview

Choose the workflow your files can support. Keep a local record of dataset version,
session, processing software, file hashes, spatial frame and any applied transforms.

| Available input | Entry point | Boundary measured |
|---|---|---|
| Aligned binary head and brain masks, optional aligned T1 | **Open masks…** | Exterior head voxel faces and brain-mask voxel faces |
| Matched structural NIfTI and registered scalp/pial triangles | **Experimental native surfaces…** | Declared scalp and pial triangle surfaces |
| Native pair above plus an explicitly registered, labelled montage | **Registered EEG montage…** in the native window | Supplied scalp electrode to opposing mesh; inspect per-row validity |
| T1 and matched pial NPZ, or a matched FreeSurfer reconstruction with bilateral pial files | **Inspect pial alignment…** | Inspect triangle intersections in three native slice planes |
| T1 alone | Prepare or obtain matched boundaries | Intensity alone does not define a measured surface |

## Before measuring

1. **Identify the inputs.** Check permission for local use and exact case/session.
   Preserve the originals. Record what each mask or mesh represents. A whole-brain
   mask, a white-matter mesh and a pial reconstruction have different boundaries.
2. **For masks**, prepare separate 3D NIfTIs containing 0 and 1 with foreground
   and background in each. Require matching shape, unambiguous coded transforms,
   declared spatial units and matching world grids, including any structural image.
   The brain must lie inside the head, with background at every volume edge around
   the head. Stop if the head is cropped. Inspect boundary-open cavities and
   defacing before interpreting any exterior endpoint.
3. **For native surfaces**, identify the originating reconstruction and its
   coordinate convention. Use the supplied NPZ contract or **Convert and open
   FreeSurfer surfaces…** with its matched FreeSurfer volume and aligned structural
   NIfTI. Record the structural SHA-256, transform code, units and explicit roles.
   The converter checks scanner-grid compatibility. A shared subject name or
   a visually plausible axis flip cannot establish registration. GIFTI inputs
   require separately verified pointset space and mapping before conversion.
4. **Check alignment independently.** Inspect both hemispheres against the intended
   tissue boundary in multiple axial, coronal and sagittal slices. Check sidedness,
   anterior/posterior orientation, coverage and any defacing. Record the independent
   viewer or geometry method and deviations. If the mapping is unresolved, stop.
5. **Check a measurement.** In mask mode enter voxel i,j,k or pick the boundary.
   In native mode enter world XYZ in mm or use the slice to preview and explicitly
   accept a projection. Check both measured endpoints, center each in the slice
   viewer, then check the full 3D distance and CSV. Keep any click-to-source
   displacement separate from the measurement. For montage results retain
   rejected rows with their reasons.

## Moving from the MATLAB workflow

| Released MATLAB workflow | Standalone research preview |
|---|---|
| Subject directory, T1 and processed c1/c4/c5 tissue inputs, MATLAB preprocessing | Open prepared mask pairs or registered mesh pairs directly. Raw segmentation and importing a MATLAB preprocessed subject are outside the preview. |
| Direct and inverse scalp/cortex search | Select either source role. Mask distances use voxel boundaries; native distances use triangle geometry in world mm. Numerical agreement with every legacy output has not been established. |
| EEG preprocessing uses head measurements, Cz and scalp tracks to locate 10–20 points | Batch measurement starts from a supplied registered montage. The preview does not generate a participant's Cz or electrodes. |
| Subject scalp tracks and measurements | The four-origin 3D map uses a generated phantom. Reproducing both legs and the turn with a physical tape remains unverified. |

See the [preview input contracts and commands](README.md) and the
[released MATLAB setup and required subject files](../README.md#getting-started).
