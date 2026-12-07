# Planum CDMD superior scalp patch checkout

On Linux the experimental native viewer measured two points on a locally estimated nonfacial scalp patch against the complete bilateral pial reconstruction of the same defaced subject. This was an offline fixture preparation and geometry check. The viewer accepts prepared surfaces; it does not automatically segment a scan.

## Reproduce locally

1. Use Planum CDMD sub_013 at revision `5093210b59c35d68f129cc06d3d68130e4981def`. Verify the SHA-256 digests of FreeSurfer 8.2 `mri/orig.mgz`, `surf/lh.pial` and `surf/rh.pial`, then reproduce the conformed structural NIfTI and its digest. The existing checkout records all four digests, CDMD-specific CC0 provenance, the scanner transform and the three-plane cortical overlay. [Input hashes and conversion recipe](../examples/anatomy-inspection.md#planum-cdmd--bilateral-pial-contours)
2. Work on original intensities and zero-based voxel indices. On this 1 mm grid, sample the columns with inclusive bounds i = 88…168 and k = 65…145. In each column read j = 10…69 in increasing order (superior to inferior). Find the first three consecutive values at or above 60. Linearly interpolate the threshold between the first of the three and its predecessor. Require a predecessor below threshold and a valid crossing in every column.
3. Map the 81 × 81 interpolated voxel points through the conformed NIfTI affine into scanner RAS+ mm. Split each adjacent grid cell along the diagonal joining (i+1,k) and (i,k+1). The result is one open disk with 6,561 vertices, 12,800 triangles, 320 perimeter edges and two incident triangles on each of the other 19,040 edges. Leave the perimeter open.
4. For a visual check, inspect raw sagittal i = 110 at k = 85, 105, 125 and raw coronal k = 105 at i = 108, 128, 148. Mark the outer edge before overlaying the estimated trace. In this checkout the largest absolute j difference across six visual picks was 0.77 mm. These were single-reader picks on the same image. Repeat the extraction with thresholds 40 and 80. Relative to 60, the 95th percentile absolute height changes were 0.64 and 0.42 mm and the maxima were 1.32 and 0.91 mm respectively.
5. Transform both original pial vertex arrays by the verified surface-to-scanner matrix; concatenate them and offset right face indices by the left vertex count. Save local patch and pial NPZs with their respective roles, vertices, faces, reference digest, transform code 1 and space `NIfTI-RAS+-mm`. In **Experimental native surfaces…**, load the structural and both meshes. For the two patch columns (i,k) = (112,99) and (141,112), use the interpolated vertex's full-precision world XYZ as the scalp source. Reverse each query using the full-precision pial endpoint from the native measurement export. Rounded screen coordinates can fail the source-membership check.
6. Independently build a VTK `vtkStaticCellLocator` on each target triangle set. Call `FindClosestPoint` with the same source, then compare its endpoint and square root of squared distance to the native result. All four comparisons returned zero observed endpoint and distance differences in the double-precision arrays.

| Probe | Patch to complete pial (mm) | Pial endpoint to patch (mm) | Reverse source clearance to prism boundary (mm) |
|---|---:|---:|---:|
| 1 | 19.880335 | 19.817110 | 21.570 |
| 2 | 20.906586 | 19.054752 | 22.799 |

The clearance is the minimum distance to the six planes through the *sampled voxel centers* at i = 88/168, j = 10/69 and k = 65/145. For each reverse query this exceeds the measured distance. Geometry outside that prism cannot win; anatomical validity inside it still depends on the single-crossing scalp estimate. The forward queries used both complete pial meshes.

The result supports closest-triangle computation on this local estimate. Whole-head coverage, independent anatomical ground truth and biological segmentation accuracy remain unverified. The defaced scan and its released reconstruction did not establish four annotated scalp landmarks or independently measured electrode locations. These probes therefore provide no electrode-placement or tape-route validation.
