# Matching an exterior section to a landmark pair

This source-only prerequisite orders an already cut meridian and reports its half-length point, length and two endpoint gaps. Call `match_section` with indexed section segments in millimeters. The caller must supply the verified common world frame, orthonormal anatomical axis rows, four named marks and source resolution. Every segment needs affirmative evidence of exterior skin and preserved crop coverage to be traversed. False includes unknown. Frame IDs and evidence are caller assertions; this helper cannot independently certify registration, landmark identity or anatomy.

Supply the full section graph clipped to the half-plane defined by the directed anchor chord and superior cue. Distinct connected mesh nodes must retain their identities; do not join nearby curves or discard inconvenient components. A single degree-one tip must match each mark within one source resolution in mm. The returned midpoint follows only the unbranched, certified chain between those tips. The original mark coordinates are preserved. Endpoint gaps expose the difference between marks and cut tips. The bound is numerical and carries no physical placement accuracy claim.

Run `python -m unittest validation.cz_section.test_section` from the repository root. Tests cover symmetric and asymmetric generated meridians, a proper rigid transform, reversed edge storage, perturbed marks and invalid evidence, frames or topology. A later multi-start refinement must recut both meridians at its proposed solution, check both residuals and reject oscillation, iteration exhaustion and start disagreement. No Cz solver or montage is exposed here.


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
