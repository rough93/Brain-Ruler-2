"""Audit three local NIfTI files and compare two probes with voxel-face projections."""
import argparse
import hashlib
import json
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy.ndimage import label

from measurement.nifti_measure import measure_pair
from measurement.viewer import load_files


def describe(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    image = nib.load(path)
    return dict(sha256=digest.hexdigest(), shape=image.shape,
                spatial_unit=image.header.get_xyzt_units()[0],
                qform_code=int(image.header["qform_code"]),
                sform_code=int(image.header["sform_code"]), affine=image.affine.tolist())


def probe(mask):
    i = np.flatnonzero(mask.any(axis=(1, 2)))[-1]
    jk = np.argwhere(mask[i])
    # Pick the face closest to this plane's centroid; argmin breaks ties in index order.
    j, k = jk[np.argmin(np.sum((jk - jk.mean(axis=0)) ** 2, axis=1))]
    return np.array([i + 0.5, j, k])


def reference(mask, role, affine, world, endpoint):
    axes = affine[:3, :3]
    unit = axes / np.linalg.norm(axes, axis=0)
    if not np.allclose(unit.T @ unit, np.eye(3), rtol=0, atol=1e-8):
        raise ValueError("rectangle reference requires orthogonal target axes")
    if role == "head":
        components, _ = label(~mask)  # Six-connected air; corner is verified exterior.
        mask = components != components[0, 0, 0]
    query = nib.affines.apply_affine(np.linalg.inv(affine), world)
    projections = []
    for axis in range(3):
        # Every occupancy transition is one rectangle half-way between voxel centres.
        index = np.argwhere(np.diff(mask, axis=axis))
        centre = index.astype(float)
        centre[:, axis] += 0.5
        closest = np.clip(query, centre - 0.5, centre + 0.5)
        closest[:, axis] = centre[:, axis]
        projections.append(nib.affines.apply_affine(affine, closest))
    points = np.concatenate(projections)
    distances = np.linalg.norm(points - world, axis=1)
    minimum = distances.min()
    ties = points[distances <= minimum + 1e-8]
    return float(minimum), float(np.linalg.norm(ties - endpoint, axis=1).min())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for role in ("head", "brain", "structural"):
        parser.add_argument("--" + role, required=True, type=Path)
    paths = vars(parser.parse_args())
    report = dict(files={}, probes=[], verified=[],
                  unverified=["anatomical accuracy", "pial surface", "landmarks and scalp routes"])
    try:
        for role, path in paths.items():
            report["files"][role] = describe(path)
        (masks, affines), _ = load_files(**paths)
        report["verified"] += ["viewer file import", "coded aligned grids", "binary masks",
                               "brain contained in head", "head clear of all six volume edges"]
        for source, target in (("head", "brain"), ("brain", "head")):
            point = probe(masks[source])
            world = nib.affines.apply_affine(affines[source], point)
            result = measure_pair(masks, affines, source, point)
            distance, residual = reference(masks[target], target, affines[target], world,
                                           result["closest_point_mm"])
            passed = abs(distance - result["distance_mm"]) <= 1e-6 and residual <= 1e-6
            report["probes"].append(dict(**result, source_ijk=point.tolist(),
                                         source_xyz_mm=world.tolist(), reference_mm=distance,
                                         endpoint_residual_mm=residual, passed=bool(passed)))
            if not passed:
                raise ValueError("independent endpoint or distance check failed")
    except (ValueError, OSError, EOFError, KeyError, nib.filebasedimages.ImageFileError,
            nib.spatialimages.HeaderDataError, np.linalg.LinAlgError) as error:
        report["error"] = str(error)
    report["passed"] = "error" not in report
    print(json.dumps(report, indent=2, allow_nan=False))
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
