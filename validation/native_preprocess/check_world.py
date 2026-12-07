"""Compare the actual saved MATLAB hulls in the known synthetic scanner frame."""
from pathlib import Path
import hashlib
import json
import subprocess
import sys

import nibabel as nib
import numpy as np
from scipy.spatial import ConvexHull

folder = Path("subjects/synthetic")
ref = folder/"subject_head.nii"
affine = nib.load(ref).affine
digest = hashlib.sha256(ref.read_bytes()).hexdigest()
for role in ("scalp", "brain"):
    verts = np.loadtxt(folder/f"{role}-vertices.csv", delimiter=",")
    faces = np.loadtxt(folder/f"{role}-faces.csv", delimiter=",", dtype=int)-1
    full = np.loadtxt(folder/f"{role}-full-ijk.csv", delimiter=",")
    full_vertices = verts - [1, 1, -2]
    # Qhull may triangulate coplanar facets differently; verify all extremes.
    assert set(map(tuple, full[ConvexHull(full).vertices])) <= set(map(tuple, full_vertices))
    world = nib.affines.apply_affine(affine, full_vertices)
    i, j, k = full_vertices.T
    np.testing.assert_array_equal(world, np.column_stack((100-1.5*j, -40+2*i, 12+3*k)))
    np.savez(folder/f"{role}.npz", vertices=world, faces=faces, role={"scalp": "scalp", "brain": "pial"}[role],
             space="NIfTI-RAS+-mm", reference_sha256=digest, xform_code=1)

for role, start, end in (("scalp", 57, 51), ("pial", 51, 57)):
    # The pial CLI role is a synthetic adapter label for this test brain hull.
    cmd = [sys.executable, "-m", "brain_ruler.native_surface", "--structural", str(ref),
           "--scalp", str(folder/"scalp.npz"), "--pial", str(folder/"brain.npz"),
           "--from", role, "--point-mm", "83.5", "-20", str(start)]
    result = json.loads(subprocess.check_output(cmd, text=True))
    actual = [*result["closest_point_mm"], result["distance_mm"]]
    np.testing.assert_allclose(actual, [83.5, -20, end, 6], rtol=0, atol=1e-8)
    print(role, "endpoint XYZ and distance in mm:", actual)
