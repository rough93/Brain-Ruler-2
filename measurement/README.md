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
