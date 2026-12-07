# Matching an exterior section to a landmark pair

This source-only prerequisite orders an already cut meridian and reports its half-length point, length and two endpoint gaps. Call `match_section` with indexed section segments in millimeters. The caller must supply the verified common world frame, orthonormal anatomical axis rows, four named marks and source resolution. Every segment needs affirmative evidence of exterior skin and preserved crop coverage to be traversed. False includes unknown. Frame IDs and evidence are caller assertions; this helper cannot independently certify registration, landmark identity or anatomy.

Supply the full section graph clipped to the half-plane defined by the directed anchor chord and superior cue. Distinct connected mesh nodes must retain their identities; do not join nearby curves or discard inconvenient components. A single degree-one tip must match each mark within one source resolution in mm. The returned midpoint follows only the unbranched, certified chain between those tips. The original mark coordinates are preserved. Endpoint gaps expose the difference between marks and cut tips. The bound is numerical and carries no physical placement accuracy claim.

Run `python -m unittest validation.cz_section.test_section` from the repository root. Tests cover symmetric and asymmetric generated meridians, a proper rigid transform, reversed edge storage, perturbed marks and invalid evidence, frames or topology.


### Cutting a closed indexed mesh

Call `cut_section(vertices, faces, eligible_faces, start=start, end=end, via=via)`
in the same world-mm frame. Supply original vertex indices and one boolean per
face certifying both exterior skin and known coverage. Pass the result's
`points`, `edges` and `eligible` to `match_section` with the same anchors
and cue. The matcher checks the anatomical frame and named landmark order.

Vertex keys are (i,i), crossing keys are sorted edge indices (i,j), and a
chord-clip key identifies its original section segment. Segment face IDs
allow a caller to audit every eligibility decision. When two incident faces
observe the same transverse mesh edge, both must certify the segment.
The cutter checks closed edge incidence and full-section degree before
clipping. Coplanar faces, tangent sections and chord overlaps are rejected.
A plane-distance tolerance of 1e-8 mm classifies incidence; coordinates never
establish connectivity. Inputs assume an embedded mesh with caller-verified
registration and anatomical coverage; the cutter does not check global
self-intersection or infer tissue identity.

Run both focused suites with
`python -m unittest validation.cz_section.test_section validation.cz_section.test_cutter`.

### Simultaneous midpoint diagnostic

Call `adaptive_cz` in `validation.cz_section.adaptive` with the same indexed
mesh, face evidence, landmarks, frame IDs, right/anterior/superior axis rows
and source resolution described above. All coordinates and tolerances are in
physical mm. Supply exactly three finite crown cues separated pairwise by more
than one source resolution. Relative to the four-mark centroid, each cue
must lie within a quarter of the landmark span on each horizontal axis and
within a quarter of the mesh crown height vertically. Cues define planes and
may lie off the mesh. These bounds describe the tested initialization region.

One full iteration cuts and matches Nz–Iz through the current cue, then
LPA–RPA through that chain's half-length point. At the new LPA–RPA midpoint
both cuts are independently repeated. The two residuals are Euclidean gaps
to those recut half-length points, reported in Nz–Iz, LPA–RPA order. Both
gaps and the full iteration displacement must each be at most 0.0001 mm by
default. A repeated unresolved iterate, an invalid section, exhaustion of the
25-iteration default, or any pair of final positions farther apart than the
tolerance raises an error. Success returns three diagnostics in input order.
This tests local numerical reproducibility from the supplied cues. Other
basins and physical EEG accuracy remain untested.

Run `python -m unittest validation.cz_section.test_adaptive`. The symmetric
fixture converges to its analytic pole. On the asymmetric fixture the fixed
planes give midpoints 3.451 mm apart. Reflection symmetry about the coronal
plane makes the fixed left–right half-length point the adaptive solution:
the sagittal cut through it has equal anterior and posterior halves.

### Composing a classical candidate montage

`validation.cz_section.montage.candidate_montage` takes the same explicit
mesh, evidence, landmarks, seeds and world-mm frame as the default adaptive
diagnostic. The first of its three agreeing Cz solutions supplies the cue.
Each row below is a fresh indexed cut. Fractions measure cumulative lengths
along the ordered segment chain from its first foot.

| Feet | Required intermediate | Fractions and names |
|---|---|---|
| Nz → Iz | Cz | .1 Fpz, .3 Fz, .7 Pz, .9 Oz |
| LPA → RPA | Cz | .1 T7, .9 T8 |
| T7 → T8 | Cz | .25 C3, .75 C4 |
| Fpz → Oz | T7 on left / T8 on right | .1 Fp1/2, .3 F7/8, .7 P7/8, .9 O1/2 |
| F7 → F8 / P7 → P8 | Fz / Pz | .25 F3/P3, .75 F4/P4 |

Original landmarks use the declared source resolution for tip matching.
Generated feet and intermediate sites must match within 0.0001 mm. Each
intermediate must occur at a unique chain position between the sampled sites
flanking it. The intermediate may occur away from half-length on an
asymmetric head. Odd/even and frontal/posterior labels are checked against
the declared right/anterior axes through Cz. Input identity, preserved
coverage and exterior tissue remain caller assertions. Any rejected chain
aborts the composition.

The returned 19 candidate sites and two construction anchors (Fpz, Oz)
occupy separate dictionaries. The three refinement diagnostics accompany
them. Run `python -m unittest validation.cz_section.test_montage` for the
generated fixtures. Agreement with a second construction on the symmetric
fixture and rigid-transform checks test implementation consistency. Physical
site accuracy still requires independent measurements.
