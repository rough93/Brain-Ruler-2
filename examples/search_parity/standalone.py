"""Write one synthetic world-mm fixture and check the installed native-surface CLI."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import nibabel as nib
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="new local output directory")
    folder = parser.parse_args().folder
    folder.mkdir()
    affine = np.diag([1., 1., 2., 1.])
    affine[:3, 3] = [-15, -14, -18]
    ref = folder / "reference.nii"
    image = nib.Nifti1Image(np.zeros((31, 29, 19), dtype=np.uint8), affine)
    image.header.set_xyzt_units("mm")
    nib.save(image, ref)
    digest = hashlib.sha256(ref.read_bytes()).hexdigest()
    base = np.array([[-4., -5, 3], [4, -5, -3], [0, 8, 0]])
    # Add a single adjoining scalp face so a valid scalp query can project
    # outside the smaller pial patch. The first triangle matches the GUI demo.
    for role, vertices, faces in (
        ("scalp", np.vstack([base, [0, -10, 0]]), [[0, 1, 2], [1, 0, 3]]),
        ("pial", base + [6, 0, 8], [[0, 1, 2]]),
    ):
        np.savetxt(folder/f"{role}-vertices.csv", vertices, delimiter=",")
        np.savetxt(folder/f"{role}-faces.csv", np.asarray(faces)+1, delimiter=",", fmt="%d")
        np.savez(folder/f"{role}.npz", vertices=vertices, faces=faces, role=role,
                 space="NIfTI-RAS+-mm", reference_sha256=digest, xform_code=2)

    # Columns: source XYZ, expected nearest XYZ, expected unsigned distance.
    cases = [[0, 0, 0, 6, 0, 8, 10], [6, 0, 8, 0, 0, 0, 10],
             [0, -8, 0, 6, -5, 8, np.sqrt(109)]]
    np.savetxt(folder/"cases.csv", cases, delimiter=",")
    for role, case in zip(("scalp", "pial", "scalp"), cases):
        command = [sys.executable, "-m", "brain_ruler.native_surface", "--structural", str(ref),
                   "--scalp", str(folder/"scalp.npz"), "--pial", str(folder/"pial.npz"),
                   "--from", role, "--point-mm", *map(str, case[:3])]
        result = json.loads(subprocess.check_output(command, text=True))
        actual = [*result["closest_point_mm"], result["distance_mm"]]
        np.testing.assert_allclose(actual, case[3:], rtol=0, atol=1e-8)
        print(role, case[:3], "->", actual)


if __name__ == "__main__":
    main()
