# Blinded tape-track pilot on a manufactured phantom

Proposed protocol. No physical measurements have been collected. The pilot assesses reproducibility on one manufactured shape.

## Fixture and independent reference

1. Print a rigid, matte, life-size closed shell from the synthetic asymmetric fixture in Brain-Ruler-2 commit 9b5367c. Preserve millimeters. Mount it on a keyed base with three noncollinear registration markers outside the measurement area. Mark the four fixture anchors, a superior dot and two coded crown targets on opposite sides. Include the demo target and its lateral reflection on the asymmetric surface. Record exact target vertex IDs, CAD file hash, printer settings and scale. Use a removable thin marking film with a documented thickness.
2. Check caliper spans in three axes against CAD and digitize the visible markers with a calibrated tracked stylus or calibrated multiview imaging. Capture a separate, independently measured 50 mm reference bar. Compare its captured endpoint separation in mm with its independently measured length to check the capture scale. Register the capture to CAD using only A/B/C with a rigid rotation and translation (unit scale, determinant +1). Exclude D from the fit and score its Euclidean residual in mm against its nominal location. Require span errors ≤1 mm and held-out registration error ≤1 mm. Stop and correct the fixture if these checks fail.
3. An independent reference maker uses the keyed base and a calibrated plane laser. For each origin-target combination, align the first sheet of light through the center and the selected pair's meridian. Align a second sheet through the center and target, parallel to the other horizontal anchor axis. Use a gimbal and known base coordinates. Check each plane at three noncollinear jig marks within 1 mm. Digitize both superior light traces and their common turn at intervals ≤2 mm; repeat after resetting the jig. Require repeat turn separation and per-leg length difference ≤1 mm. Freeze reference traces before viewing app results. Use increasingly fine samples until each length changes by ≤0.5 mm. Remove all reference traces before operator trials.

## Blinded trials

Each of two operators independently performs two randomized rounds of four origins × two targets (32 trials total). Conceal reference traces, numeric lengths, app displays and prior marks. Supply a nonstretch, 1 mm graduated narrow tape, removable pencil and identical instruction card. Make only the start labels, superior cue, target dot and keyed horizontal axes visible. Instruct operators to follow the upper meridian from the named start and turn onto the central plane through the target parallel to the other horizontal axis. Allow sighting along the base axes; do not provide a marked turn or laser. If the rule does not determine an observable turn, record “unresolved.” Do not coach placement.

Record trial ID, origin, target, operator, repeat, turn XYZ, digitized centerline of each leg, tape lengths, final XYZ, bridging/loss of contact and inability to resolve the route. Photograph only the manufactured fixture for digitization. Clean the surface and replace the film between trials. A separate assessor receives coded traces and unlocks the app results after measurements are frozen.

## Proposed pilot acceptance

For every trial require a resolved, continuous two-leg trace, turn error ≤3 mm, per-leg absolute tape-length error ≤3 mm, final endpoint error ≤2 mm and symmetric maximum centerline deviation ≤5 mm against the independently digitized physical reference. Distances are in the registered fixture frame. Also compare paired turns and leg lengths between operators and within repeats, with ≤3 mm allowed per pair. Compare app turn and both polyline lengths to the same physical reference using the same 3 mm bounds. Report all errors and denominator of 32 including failures, per origin and target. Record uncertainty from registration and digitization; if the uncertainty interval spans a threshold, report inconclusive. These engineering thresholds are proposed for this pilot and must be fixed before data collection. A failure to locate the turn is a result about usability, even if the numerical mesh calculation agrees. This smooth shell does not test ears or concave regions; those require a separately measured holdout fixture.

## Offline package

From the repository root with NumPy and SciPy installed, run
`python -m examples.tape_fixture.fixture generate /tmp/tape-kit` into a new directory.
The operator folder contains a nominal closed OBJ exterior plus a JSON marking layout
in mm. OBJ readers may require manual unit selection. Nominal spans are 134 × 176 ×
208 mm. A/B/C specify an asymmetric base registration triangle; The printed A–B spacing of 50 mm is nominal datum spacing only and cannot calibrate the capture. The separate reference bar is external to the kit. D is held out and scored after rigid registration. Base marks are coordinates for a separately made jig.
Wall thickness, base mounting, shrinkage and marking hardware remain fabrication work.
The assessor folder contains ordered nominal app traces for eight routes and the blank
coded trial roster. Keep assessor files from operators. Nominal traces may be used
for the app comparison only. Acquire the independent laser reference separately.

Record raw observations and registration evidence in the lab record. After blinding is
lifted, enter nonnegative errors in mm relative to frozen physical traces in trials.csv.
Use the greater of the two per-leg symmetric maximum deviations for max_trace_deviation_mm;
compare each uniformly sampled centerline to the opposing polyline in both directions.
For each paired field use the larger difference between this trial and its other-round
same-operator partner and its same-round other-operator partner at the same origin/target.
Use a documented conservative upper bound on absolute measurement uncertainty across
those comparisons. Enter resolved, unresolved or bridged; leave status empty until run.
Run `python -m examples.tape_fixture.fixture score /tmp/tape-kit/assessor/trials.csv`.
Each trial passes only if its upper error bounds satisfy all limits. An interval
straddling a limit is inconclusive unless another metric definitively fails.
The scorer thresholds assessor-reduced data. Raw trace reduction, fixture qualification,
and the separate comparison of nominal app tracks to laser traces require assessor review.
