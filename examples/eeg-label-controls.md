# Six labelled synthetic EEG controls

The checked-in MATLAB table in brain_ruler_V_2_0_3.m lists, in order,
Cz, Fz, Fpz, C4, T4, F8, Fp2, F4, C3, T3, Fp1, F7, F3, Pz, Oz, T6, O2,
O2, T5, P3, P4. Its order comments and scalp_pathing.m describe slot 18
as O1. There are 21 slots and 20 distinct printed labels. The registered
importer rejects duplicate labels; do not silently repair or relabel the
legacy table. This is an audit of the checked-in source.

Run from the repository root in a disposable environment with the preview's
NumPy, SciPy and NiBabel dependencies and optional VTK 9.4.2:

```sh
python -m examples.compare_eeg_labels /path/to/v26.5.0/landmarks.py
```

The harness checks the source SHA-256 before executing only the upstream
line sorting and mesh cut/clip/spline functions. It replays the relevant
label fractions from the pinned build method, supplying the fixture's known
apex as Cz. No third-party source or anatomy is bundled. Upstream warns
about distances around the ears. [Cedalion v26.5.0 source](https://github.com/ibs-lab/cedalion/blob/v26.5.0/src/cedalion/geometry/landmarks.py)
and [MIT license](https://github.com/ibs-lab/cedalion/blob/v26.5.0/LICENSE.md).

On closed spheres of radius 50 and 65 mm, compare Fpz/Fz/Pz/Oz at fractions
0.1/0.3/0.7/0.9 from anterior to posterior and C3/C4 on the left-to-right
superior arc. The upstream lateral construction uses T7/T8 at 0.1/0.9 and
2/8 and 6/8 of the intervening arc. On these spheres the latter correspond
to 0.3 and 0.7 of the original arc. The independent coordinate oracle uses
cosine and sine of the fraction times pi. The ordered triangle-section
polyline has equally spaced meridian vertices on this fixture. Its six
labels per radius meet the 0.001 mm numerical check. The upstream spline
samples meet the 1.5 mm exploratory comparison bound; maximum observed
error was 0.6960 mm. These thresholds describe synthetic controls only.

Both sets pass through the same registered montage reader using generated
NIfTI and NPZ bytes, reference and mesh hashes, declared synthetic RAS+
frame, midplane, provenance and 0.001 mm synthetic uncertainty. All 12
ordered-section rows were accepted. All 12 upstream spline rows were
rejected as off the source triangles. Both deliberately mislabelled C4
rows were rejected. Coordinates are never projected by the comparator.

## Remaining qualification

1. Resolve the legacy O1/O2 slot and verify temporal-label aliases and
   landmark definitions from the intended montage specification.
2. Independently qualify Cz and the peripheral tracks on asymmetric,
   ear-bearing holdouts. The current comparator supplies Cz and observes
   T7/T8 only as intermediate points.
3. Check every remaining label and laterality against independently traced
   or digitized reference points, with declared registration uncertainty.
4. Evaluate any proposed spline-to-mesh transfer separately, retaining both
   positions and displacement. Preserve off-surface and ambiguity rejection
   in the registered workflow until that transfer is qualified.
