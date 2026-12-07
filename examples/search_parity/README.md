# Direct and inverse search on the same physical triangles

From the repository root, install the standalone wheel in the active Python
environment. Generate a fresh fixture directory and check the public native
surface measurement command. Then run the original search functions in MATLAB
with graphics available (the wrappers plot even when the figure is hidden).

```sh
python examples/search_parity/standalone.py parity-fixture
matlab -batch "addpath('examples/search_parity'); check_legacy_search('parity-fixture')"
```

Both consumers read the same vertex values in world millimeters. The MATLAB
face CSVs use one-based indices, and the NPZ files use zero-based indices.
The surface normal is (0.6, 0, 0.8). The direct interior query at (0,0,0)
lands at (6,0,8), and the inverse query returns to (0,0,0). Both lengths
are 10 mm with an 8 mm axial offset. For the direct edge control, (0,-8,0)
lies on the extended scalp patch. Its plane projection falls beyond the pial
edge at y=-5, so the unique closest point is (6,-5,8), at sqrt(109) mm.
Each command checks its own endpoints and absolute distances against those
analytic answers at 1e-8 mm tolerance. The legacy driver reports the absolute
value of its signed triangle distance.

Record the runtime and outputs of both commands before claiming execution
parity. These inputs bypass tissue segmentation, cropped voxel indexing,
hull creation, EEG mapping and interactive selection.

## Observed native MATLAB result

On the standard GitHub-hosted Ubuntu 22.04 runner, MATLAB
24.2.0.3361896 (R2024b Update 10, GLNXA64) executed the original
`direct_search.m` and `inverse_search.m` with the repository's
`point2trimesh.m`. The Python CLI and MATLAB checks both passed at
`e28bf322403e36c802d4f0896c4fa1f915233843`.
[Execution log](https://github.com/rough93/Brain-Ruler-2/actions/runs/47860986546/job/146774717234)

| Witness | MATLAB nearest XYZ (mm) | MATLAB absolute distance (mm, printed) |
|---|---|---:|
| Direct, face interior | (6, 0, 8) | 10 |
| Inverse, face interior | (0, 0, 0) | 10 |
| Direct, finite edge | (6, −5, 8) | 10.44030651 |

The assertions used the full-precision values before printing. This establishes
agreement for the three supplied queries in one common physical frame.
