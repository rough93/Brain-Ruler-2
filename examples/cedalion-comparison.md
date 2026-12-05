# Four-anchor synthetic section comparison

This offline check executes four unmodified functions from [Cedalion v26.5.0 landmarks.py](https://github.com/ibs-lab/cedalion/blob/v26.5.0/src/cedalion/geometry/landmarks.py) in an isolated namespace after checking the file's SHA-256. The [upstream license is MIT](https://github.com/ibs-lab/cedalion/blob/v26.5.0/LICENSE.md). The harness runs the VTK cut/clip/spline and cranial-vertex estimators, then replays the five coronal/sagittal midpoint updates from the builder. It does not exercise the full package, labeled-point schema, or complete 10–10 montage.

From the repository root with a disposable Python 3.12 environment:

```sh
python -m pip install 'numpy==2.5.5' 'vtk==9.4.2' 'xarray==2025.6.1'
curl -fsSL https://raw.githubusercontent.com/ibs-lab/cedalion/v26.5.0/src/cedalion/geometry/landmarks.py -o /tmp/cedalion-landmarks.py
python -m examples.compare_cedalion /tmp/cedalion-landmarks.py
python -m unittest examples.test_cz_balance
```

Both evaluations start with the same generated 50 mm radius sphere with superior +z and four supplied equatorial vertices at opposite x and y extrema. Without an explicit superior cue our diagnostic rejects the closed section. With the fixture’s +z cue the closed-mesh residuals are each 2.84e-14 mm. On the explicitly selected superior half of that mesh its two half-arc imbalance residuals at the pole were each 2.84e-14 mm. Only the pole was tested as a candidate. Cedalion clips a plane cut on the closed mesh toward the third point, fits a spline, and selects the first sample reaching each fraction at nominal 0.5 mm sampling. Its refined Cz was 0.501562 mm from the known pole.

For a separate fraction comparison both meridians passed through the known pole. Equal-angle meridian segments have equal chord lengths on this triangulation, giving known reference vertices at 25%, 50% and 75%.

| Superior meridian | 25% error (mm) | 50% error (mm) | 75% error (mm) |
| --- | ---: | ---: | ---: |
| Left to right preauricular | 0.250125 | 0.669630 | 0.250125 |
| Nasion to inion | 0.328399 | 0.076606 | 0.030489 |

The coronal midpoint exceeded the harness's exploratory 0.6 mm comparison threshold. These differences include spline geometry and discrete sample selection. No anatomical accuracy tolerance follows from this fixture. Cedalion explicitly warns that distance calculations around the ears are a work in progress. The sphere has no ears and provides no evidence for individual scalp routing, alternate origins, or near-ear distances.

### Closed-section decision

The synthetic audit requires one connected cycle containing both anchor vertices. It splits the cycle at the anchors and computes signed heights in mm using the supplied unit superior direction perpendicular to the anchor chord (the projected cue is left unscaled). One whole arc must lie above the chord within the 1e-6 mm default height tolerance and reach strictly above that tolerance. The other must satisfy the reflected inferior condition. A near-orthogonal cue, two arches on the same side, a disconnected cut, a missing anchor or a candidate off the selected branch yields an unresolved diagnostic. Plane-cut vertex classification uses 1e-8 mm. The separate 1 mm default imbalance tolerance applies only after arc selection.

The closed-sphere and explicitly upper-half controls select the same geometric pole. Cedalion’s 0.670 mm coronal midpoint offset concerns its spline and discrete fraction sampling on this fixture. It neither verifies nor refutes which branch is anatomically superior on an individual head. The remaining gate is an independently annotated exterior scalp with matched landmark definitions and a verified superior frame.
