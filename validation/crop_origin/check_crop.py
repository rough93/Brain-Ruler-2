"""Exercise public preflight and mask CLI on a generated cropped-grid counterexample."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import nibabel as nib
import numpy as np


def run(module, *args, expected=0):
    result = subprocess.run([sys.executable, "-m", module, *map(str, args)],
                            capture_output=True, text=True)
    if result.returncode != expected:
        raise RuntimeError(result.stderr or result.stdout)
    return json.loads(result.stdout) if expected == 0 else result.stderr.strip()


def check(folder):
    shape = (19, 21, 16)
    full = np.array([[0, -1.5, 0, 100], [2, 0, 0, -40],
                     [0, 0, 3, 12], [0, 0, 0, 1.]])
    # MATLAB z_start=4 keeps full zero-based slice 3 as cropped slice 0.
    crop = full.copy()
    crop[2, 3] += 9
    marker = np.zeros(shape, dtype=np.uint8)
    marker[9, 10, 10] = 200
    head = np.zeros_like(marker)
    brain = np.zeros_like(marker)
    head[1:18, 1:20, 5:14] = 1
    brain[3:16, 3:18, 7:12] = 1
    assert marker[:, :, 3:][9, 10, 7] == 200  # cropped MATLAB (10,11,8)
    assert np.array_equal(nib.affines.apply_affine(crop, [9, 10, 7]), [85, -22, 42])

    for label, offset, affine in (("full", 0, full), ("cropped", 3, crop),
                                  ("stale", 3, full)):
        path = folder/label
        path.mkdir()
        files = [path/name for name in ("subject_head.nii", "head.nii", "brain.nii")]
        for values, dest in zip((marker, head, brain), files):
            image = nib.Nifti1Image(values[:, :, offset:], affine)
            image.header.set_xyzt_units("mm")
            image.set_qform(affine, 1)
            image.set_sform(affine, 1)
            nib.save(image, dest)
        ref, h, b = files
        reference = nib.load(ref)
        marker_index, = np.argwhere(np.asarray(reference.dataobj) == 200)
        marker_z = 33 if label == "stale" else 42
        np.testing.assert_allclose(nib.affines.apply_affine(reference.affine, marker_index),
                                   [85, -22, marker_z], rtol=0, atol=1e-8)
        assert run("examples.legacy_preflight", path, "--mask-pair", h, b)["mask_pair_ready"]
        for role, source_k, endpoint_z in (("head", 13.5, 46.5), ("brain", 11.5, 52.5)):
            result = run("measurement.nifti_measure", "--head", h, "--brain", b,
                         "--from", role, "--point", 9, 10, source_k-offset)
            expected = [85, -22, endpoint_z - (9 if label == "stale" else 0)]
            np.testing.assert_allclose(result["closest_point_mm"], expected, rtol=0, atol=1e-8)
            assert abs(result["distance_mm"]-6) <= 1e-8
            print(label, role, result["closest_point_mm"], result["distance_mm"])
    error = run("examples.legacy_preflight", folder/"full", "--mask-pair",
                folder/"cropped/head.nii", folder/"cropped/brain.nii", expected=2)
    assert "differs from legacy volume grid" in error
    print(error)
    error = run("examples.legacy_preflight", folder/"cropped", "--mask-pair",
                folder/"stale/head.nii", folder/"stale/brain.nii", expected=2)
    assert "differs from legacy volume grid" in error
    print(error)


if __name__ == "__main__":
    with TemporaryDirectory() as work:
        check(Path(work))
