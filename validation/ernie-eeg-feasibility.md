# Ernie v4.1 EEG geometry feasibility

An offline check constructed 19 classical sites on the original SimNIBS v4.1 Ernie exterior from four supplied fiducials. Two runs returned identical coordinates. The check establishes reproducibility on this model. Physical placement accuracy requires independent measurements.

## Inputs and exterior

Use the original v4.1 example archive. The existing volume qualification pins the SHA-256 values for the conformed inputs used here: T1, aligned categorical segmentation, tissue lookup table and `m2m_ernie/eeg_positions/Fiducials.csv`. It records the voxel-to-world transform, millimeter units and CC BY-NC 4.0 attribution. The secondary comparator is the same directory's `EEG10-10_UI_Jurak_2007.csv`, SHA-256 `4ad8b6ed64430da721eedbbe03aa2a773813ddbdd93fa1165c1230e50591137c`. An older study describes facial averaging for the Ernie it used. The exact v4.1 replacement mask and preservation of the original nasion remain unverified. [Release and input hashes](../examples/simnibs-v4.1.md) · [Older study, section 3.1](https://www.mdpi.com/2306-5354/8/8/111)

1. Flood-fill zero labels from the image faces with six-neighbor connectivity. No foreground touched the crop; 7,876 enclosed background voxels were excluded from the exterior. Extract a 0.5 isosurface of the complement with VTK Flying Edges at native 1 mm resolution, then apply the supplied affine. No smoothing or tetrahedral component selection was used.
2. Retain the supplied Nz, Iz, LPA and RPA in world mm. Their closest-triangle distances were respectively 0.106, 0.174, 0.352 and 0.038 mm. Preserve the marks when constructing planes. For each ordered triple, intersect triangles with the plane through the two endpoint marks and the intermediate point; clip to the half-plane on the intermediate point's side of the endpoint chord.
3. Join matching segment endpoints (round world mm to seven decimals). Require exactly one degree-one tip within 1 mm of each endpoint mark and an unbranched chain connecting those tips. Reject a coplanar face, ambiguous tips, a missing link or a non-scalp segment. For each triangle on the chain, require the tissue-side label at each of its three grid-edge crossings to be scalp (5). Interpolate by cumulative straight segment length. For constructed triples, require the named intermediate site to lie on the selected chain within 1e-5 mm. The 1 mm tip allowance is an engineering match bound tied to voxel spacing.

## Cz and failure checks

Fixed superior sections through the supplied landmark pairs gave half-length points 4.324 mm apart on exposed voxel faces and 3.710 mm apart on the 0.5 isosurface. An initial cut using the pinned Cedalion default apex convention returned four disconnected polylines. That comparison stopped before spline midpoint iteration. The following refinement uses connected components explicitly. [Cedalion v26.5.0 construction](https://github.com/ibs-lab/cedalion/blob/v26.5.0/src/cedalion/geometry/landmarks.py)

Start at the centroid of the highest-vertex plateau. Recut Nz–Iz through the iterate and take the selected arc midpoint; recut LPA–RPA through that midpoint and take its midpoint as the next iterate. At the new iterate recut both meridians independently. Require each point-to-midpoint distance and the full-cycle step to be below 0.0001 mm. Reject cycles, incompatible starts or exhaustion of 25 cycles. Repeat from offsets of (+5, −5, 0) and (−5, +5, 0) mm relative to the seed.

All three starts converged after four cycles. Worst final residuals were 8.9e-8 mm for Nz–Iz and 5.1e-8 mm for LPA–RPA; final positions differed by about 1e-7 mm, near graph rounding resolution. Those residuals describe the moving-plane solver on this triangulation. They do not estimate uncertainty in Cz.

## Construction and comparison

| Ordered section | Fraction of full selected arc and labels in traversal order | Length (mm) |
|---|---|---:|
| Nz–Cz–Iz | 0.1 Fpz, 0.3 Fz, 0.7 Pz, 0.9 Oz | 391.435 |
| LPA–Cz–RPA | 0.1 T7, 0.9 T8 | 372.203 |
| T7–Cz–T8 | 0.25 C3, 0.75 C4 | 297.762 |
| Fpz–T7–Oz | 0.1 Fp1, 0.3 F7, 0.7 P7, 0.9 O1 | 315.319 |
| Fpz–T8–Oz | 0.1 Fp2, 0.3 F8, 0.7 P8, 0.9 O2 | 316.284 |
| F7–Fz–F8 | 0.25 F3, 0.75 F4 | 233.596 |
| P7–Pz–P8 | 0.25 P3, 0.75 P4 | 236.630 |

Count Cz among the 19; keep Fpz and Oz as separate construction anchors. Check odd/even labels against the signed left-to-right fiducial axis through Cz. Check each interpolated fraction point against the original triangles (residual below 1e-6 mm) and repeat from the original inputs. All seven chains passed. The largest original-mark to selected-tip gap was 0.359 mm.

All four fiducial rows in the comparison sheet matched the supplied fiducials exactly. Compare like-named sites directly in world mm without fitting a transform. Across 19 sites, Euclidean differences were **0.341–9.490 mm**, median **3.248 mm**, with the largest at Fz. The sheet supplies a second model-derived convention. Establishing physical accuracy would require independently digitized sites and landmarks registered to the same MRI, together with their measurement uncertainty.
