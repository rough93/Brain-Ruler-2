# Two-leg section acceptance on a synthetic closed scalp

Draft #3's `examples/cz_balance.py` (4757cc3) intersects triangles using shared
edge IDs, checks section connectivity and selects the upper of two branches
between supplied vertices using a superior cue. It returns a scalar midpoint
imbalance. It does not determine a second cutting plane, identify a junction
inside a crossed face, or return two directed tracks. Those are distinct
requirements. The following is a proposed synthetic verifier contract.

## Two distinguishable conventions

Use an explicitly supplied right/anterior/superior orthonormal frame in mm
and an explicit origin O. In the control, O is the sphere center. Let u be
the positive axis of the selected landmark pair (right or anterior), v the
other horizontal axis, and w superior. The first plane spans u,w through O.
The first track starts at the named anchor and follows the upper section
toward its opposite. Given fixed target T, two possible second sections are:

* **A, central plane.** Cut through O and T parallel to v. Intersect the cut
  with the first upper track to find J. From J follow the section toward the
  signed v side of T, stopping at T on the upper branch.
* **B, parallel slice.** Cut perpendicular to u at the u coordinate of T.
  Take its junction with the upper first track and follow its upper section
  toward T. This holds the u coordinate fixed along the second leg.

Choose A for the next verifier because it reproduces main's spherical
`directed_arcs` convention and permits explicitly checking both cuts against
triangles. B is a plausible alternative with measurably different lengths.
Neither convention follows solely from the four landmark names. On anatomical
inputs the origin and plane definitions would need independent justification.

## Independent numerical oracle

Use a sphere of radius 100 mm centered at zero, with landmarks at the four
horizontal axis extrema and target (36,48,80) mm. For a = T·u, b = T·v and
r = sqrt(100² − a²), the first angle from the positive anchor is atan2(80,a)
for A and acos(a/100) for B. From the negative anchor use its supplement.
The second length in mm is 100 asin(b/100) for A or r asin(b/r) for B
(this fixture has b positive). Convert arc lengths to cm after integration.

| Start | A first / second (cm) | B first / second (cm) |
|---|---:|---:|
| Right preauricular | 11.47942 / 5.00655 | 12.02528 / 5.04186 |
| Left preauricular | 19.93650 / 5.00655 | 19.39064 / 5.04186 |
| Nasion | 10.30377 / 3.68268 | 10.70142 / 3.70956 |
| Inion | 21.11216 / 3.68268 | 20.71451 / 3.70956 |

## Next implementation acceptance

1. Generate closed, outward triangulated spheres from latitude rings and
   longitude meridians at 4°, 2°, 1° spacing (include both poles, equator,
   and cardinal meridians). Insert the target latitude asin(0.8) and longitude
   atan2(48,36) as extra rings/meridians before triangulation, so the exact
   target is a shared vertex at every resolution. Split each ring quad on
   the same diagonal; repeat with reversed diagonals. Record generator,
   spacing, mesh hash, mm frame, anchor IDs, superior cue and fixed target.
2. Extract ordered section polylines, splitting segments at J. Require a
   single upper junction, unique directed segments and exact common endpoint
   identity across all starts. Reject extra loops, branches, coplanar faces,
   open/nonmanifold mesh, unmatched target, degenerate planes and tied
   branches. Never select the largest component or move T. Exercise each
   rejection with a deliberately altered control, including a detached
   sphere crossing the plane and a missing face away from the cut.
3. On the finest mesh require both length errors below 0.1 mm versus A,
   pointwise plane residual below 1e-7 mm and junction error below 0.1 mm
   versus 100 times the unit vector along (T − b v). Record errors at all
   resolutions. Repeat after applying one rigid transform to all inputs,
   including O and the frame. These are proposed synthetic tolerances.
4. Before use as tape measurements, freeze an observable rule for locating
   the second track and its direction on a physical surface. On independently
   annotated complete scalp phantoms, obtain blinded repeat traces from two
   operators for all four starts to the same marked target. Compare junction,
   target, each leg length, whole-track deviation, tape bridging over
   concavities and inter-operator disagreement. Include ears, asymmetric
   crowns and ambiguous sections. Preregister physical tolerances and retain
   rejected trials. Synthetic plane agreement alone cannot establish that a
   researcher can reproduce the turn or the two tracks with a tape.
