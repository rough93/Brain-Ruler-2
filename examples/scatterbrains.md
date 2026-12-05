# Three scatterBrains mesh-space checks

Wu, Horstmeyer and Carp (2023) describe tetrahedral head models generated from segmented T1-weighted scans. This check used the released de-identified Subject01–03 meshes from revision `2fe4cee49d4970be7a24c06d06121335c3568fa2`. The repository documents ear removal and millimeter mesh units. Its data license permits use and redistribution with retention of the specified copyright, conditions and disclaimer. Copyright © 2023 Melissa M. Wu and Stefan A. Carp. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10557038/) · [Data license](https://github.com/wumelissa/scatterBrains/blob/2fe4cee49d4970be7a24c06d06121335c3568fa2/LICENSE.txt) · [Model definitions](https://github.com/wumelissa/scatterBrains/blob/2fe4cee49d4970be7a24c06d06121335c3568fa2/README.md) · [Mesh units](https://github.com/wumelissa/scatterBrains/blob/2fe4cee49d4970be7a24c06d06121335c3568fa2/example_mesh_generation.m)

From the Brain-Ruler source checkout, using the existing measurement dependencies and a local copy of each pinned mesh in turn, run:

```sh
python -m examples.check_scatterbrains /local/path/to/Subject01_mesh.mat
```

The recipe verifies the file SHA-256 before reading the nodes and tetrahedra. It selects scalp (label 1) faces incident on just one tetrahedron and shared faces between CSF (3) and gray matter (4). This defines the model boundaries exactly, including any artificial closures or void walls. [Pinned case directory](https://github.com/wumelissa/scatterBrains/tree/2fe4cee49d4970be7a24c06d06121335c3568fa2/Subject01)

All cases below use the same documented tissue dictionary and mesh units (mm). For each surface the topology tuple gives triangle count / open edges (one incident triangle) / edges incident on more than two triangles. No tetrahedral face in these cases had more than two incident tetrahedra. The selected interfaces have open edges in every case.

| Case | Tetrahedra | Scalp topology | CSF/GM topology | Scalp → CSF/GM (mm) | CSF/GM → scalp (mm) | Endpoint error, forward / reverse (mm) |
| --- | ---: | --- | --- | ---: | ---: | --- |
| Subject01 | 1,160,451 | 19,036 / 1,356 / 0 | 137,837 / 4,634 / 551 | 27.94788384 | 19.68142586 | 0 / 0 |
| Subject02 | 1,238,761 | 16,644 / 954 / 1 | 150,625 / 6,815 / 728 | 27.12857832 | 15.86741865 | 0 / 0 |
| Subject03 | 1,223,324 | 17,545 / 1,743 / 1 | 138,196 / 5,704 / 593 | 20.68056072 | 15.40538375 | 0 / 3.81e-7 |

| Mesh | SHA-256 |
| --- | --- |
| Subject01 | `5be01512b5f2965b9fc8c8755e61a3ff3db9a63db13c03ba5d16f31bbe8ccc6d` |
| Subject02 | `e14ee9c5333532569d33a045a39edfea25af6c2649f917d072b1cf6794589fb2` |
| Subject03 | `5a087ccaa4bb4dc4acc5d60712c4023f5443ab86b058b27625329d65a1af54c9` |

Each direction uses its own deterministic source triangle centroid with maximal model z. An independent constrained least-squares fit over target triangles agreed within 0.000001 mm on all six endpoints. All six passed the core’s distinct-endpoint ambiguity check. A vertex upper bound and triangle-box lower bounds exclude triangles that cannot minimize distance. These are two point-to-surface probes, not global layer thickness estimates or reproductions of the authors’ optode-to-voxel example.

The released case inventory lists a segmentation volume and mesh files. A matched structural MRI and scanner transform were not established. The evidence supports geometry on the labeled tissue interfaces only. It does not qualify the native MRI viewer, a FreeSurfer pial surface, or facial, ear or scalp-landmark routing.
