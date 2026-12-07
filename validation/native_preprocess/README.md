# Native preprocessing witness

The job creates synthetic T1/c1/c4/c5 inputs in a fresh subject folder. It
calls the unchanged standard-path pre_process_func with z_start=4. A temporary
input.m shadows MATLAB input for only its three spacing prompts, supplying
2, 1.5 and 3 mm. Every other prompt raises an error. The references for the
solid boxes are computed by enumerating their interiors in column-major order
and taking every tenth point. A separate subthreshold block and an isolated
qualifying voxel must contribute no retained points.

The MATLAB step reopens the saved workspace, checks all sampled indices and
uses the original direct/inverse functions on its finite hulls. The Python
step checks the extreme vertices against an independent convex hull, transforms
the saved vertices with the known crop offset and scanner affine, and supplies
those same triangles to the standalone native CLI. The inner synthetic hull
occupies the CLI's pial input solely for this geometric comparison. Its top
face is two index units (6 mm) below the outer hull at the probe column.
Translation of a shared crop cancels in this distance and still matters for
both absolute endpoints.

This exercises prepared volumes. It does not run SPM, produce biological
pial truth, compare the hull to a voxel-mask boundary, or run EEG mapping.
