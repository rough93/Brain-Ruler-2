# One scatterBrains mesh-space check

Wu, Horstmeyer and Carp (2023) describe tetrahedral head models generated from segmented T1-weighted scans. This check used only the released de-identified Subject01 mesh, 17,608,496 bytes, from revision `2fe4cee49d4970be7a24c06d06121335c3568fa2`. The repository documents ear removal and millimeter mesh units. Its data license permits use and redistribution with retention of the specified copyright, conditions and disclaimer. Copyright © 2023 Melissa M. Wu and Stefan A. Carp. [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10557038/) · [Data license](https://github.com/wumelissa/scatterBrains/blob/2fe4cee49d4970be7a24c06d06121335c3568fa2/LICENSE.txt) · [Model definitions](https://github.com/wumelissa/scatterBrains/blob/2fe4cee49d4970be7a24c06d06121335c3568fa2/README.md) · [Mesh units](https://github.com/wumelissa/scatterBrains/blob/2fe4cee49d4970be7a24c06d06121335c3568fa2/example_mesh_generation.m)

From the Brain-Ruler source checkout, using the existing measurement dependencies and a local copy of the pinned file, run:

```sh
python -m examples.check_scatterbrains /local/path/to/Subject01_mesh.mat
```

The recipe verifies the file SHA-256 before reading the nodes and tetrahedra. It selects scalp (label 1) faces incident on just one tetrahedron and shared faces between CSF (3) and gray matter (4). This defines the model boundaries exactly, including any artificial closures or void walls. [Pinned case directory](https://github.com/wumelissa/scatterBrains/tree/2fe4cee49d4970be7a24c06d06121335c3568fa2/Subject01)

| Source → target | Target triangles | Distance (mm) |
| --- | ---: | ---: |
| Scalp boundary → CSF/gray matter | 137,837 | 27.94788384 |
| CSF/gray matter → scalp boundary | 19,036 | 19.68142586 |

Each direction uses its own deterministic source triangle centroid with maximal model z. An independent constrained least-squares fit over target triangles reproduced both endpoints (observed discrepancy 0 mm at stored precision). A vertex upper bound and triangle-box lower bounds exclude triangles that cannot minimize distance. These are two point-to-surface probes, not global layer thickness estimates or reproductions of the authors’ optode-to-voxel example.

The released case inventory lists a segmentation volume and mesh files. A matched structural MRI and scanner transform were not established. The evidence supports geometry on the labeled tissue interfaces only. It does not qualify the native MRI viewer, a FreeSurfer pial surface, or facial, ear or scalp-landmark routing.
