"""Measure between declared pial and outer scalp triangles in structural MRI world mm."""
import argparse
import hashlib
import json
from zipfile import BadZipFile

import nibabel as nib
import numpy as np

if __package__:
    from .measure import measure
    from .nifti_measure import load_volume
else:
    from measure import measure
    from nifti_measure import load_volume

INPUT_ERRORS = (OSError, ValueError, TypeError, EOFError, KeyError, BadZipFile,
                nib.filebasedimages.ImageFileError, nib.spatialimages.HeaderDataError)


def read_surface(path, role, digest, code, inverse, shape):
    with np.load(path, allow_pickle=False) as data:
        required = {"role", "space", "reference_sha256", "xform_code", "vertices", "faces"}
        if set(data.files) != required or len(data.files) != len(required):
            raise ValueError(f"{role}: invalid surface fields")
        for key, expected in (("role", role), ("space", "NIfTI-RAS+-mm"),
                              ("reference_sha256", digest)):
            value = data[key]
            if value.shape != () or value.dtype.kind != "U" or value.item() != expected:
                raise ValueError(f"{role}: incompatible {key}")
        frame = data["xform_code"]
        if frame.shape != () or frame.dtype.kind not in "iu" or frame.item() != code:
            raise ValueError(f"{role}: incompatible xform_code")
        verts, faces = data["vertices"], data["faces"]
    if (verts.ndim != 2 or verts.shape[1] != 3 or verts.dtype.kind not in "fiu"
            or not np.isfinite(verts).all()):
        raise ValueError(f"{role}: expected finite XYZ vertices")
    if (faces.ndim != 2 or faces.shape[1] != 3 or faces.dtype.kind not in "iu"
            or not len(faces) or faces.min() < 0 or faces.max() >= len(verts)):
        raise ValueError(f"{role}: invalid triangle indices")
    voxels = nib.affines.apply_affine(inverse, verts)
    if np.any(voxels < -0.500001) or np.any(voxels > np.asarray(shape) - 0.499999):
        raise ValueError(f"{role}: vertex outside reference image")
    triangles = verts[faces].astype(float, copy=False)
    a, b, c = triangles.transpose(1, 0, 2)
    if np.any(np.all(np.cross(b-a, c-a) == 0, axis=1)):
        raise ValueError(f"{role}: degenerate triangle")
    return triangles


def read_reference(structural):
    volume, affine, code = load_volume(structural)
    hashed = hashlib.sha256()
    with open(structural, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            hashed.update(block)
    digest = hashed.hexdigest()
    return volume, affine, code, digest


def load_surface_reference(structural, scalp, pial):
    volume, affine, code, digest = read_reference(structural)
    inverse = np.linalg.inv(affine)
    meshes = {role: read_surface(path, role, digest, code, inverse, volume.shape)
              for role, path in (("scalp", scalp), ("pial", pial))}
    return (meshes, digest, code), volume, affine


def load_surfaces(structural, scalp, pial):
    return load_surface_reference(structural, scalp, pial)[0]


def propose_source(session, source, point):
    return measure(point, session[0][source], np.eye(4), require_unique=True)


def measure_surfaces(session, source, point, *, require_unique_target=False, include_source_witness=False):
    meshes, digest, code = session
    target = {"pial": "scalp", "scalp": "pial"}[source]
    source_result = measure(point, meshes[source], np.eye(4))
    if source_result["distance_mm"] > 1e-6:
        raise ValueError("selected point is off the source surface")
    result = measure(point, meshes[target], np.eye(4), require_unique=require_unique_target)
    if include_source_witness:
        result["source_witness_mm"] = source_result["closest_point_mm"]
    return dict(source=source, target=target, source_xyz_mm=list(point), space="NIfTI-RAS+-mm",
                reference_sha256=digest, xform_code=code, **result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("structural", "pial", "scalp"):
        parser.add_argument("--" + name, required=True)
    parser.add_argument("--from", dest="source", choices=("pial", "scalp"), required=True)
    parser.add_argument("--point-mm", type=float, nargs=3, required=True)
    args = parser.parse_args()
    try:
        session = load_surfaces(args.structural, args.scalp, args.pial)
        print(json.dumps(measure_surfaces(session, args.source, args.point_mm), allow_nan=False))
    except INPUT_ERRORS as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()

def slice_segments(triangles, axis, index):
    """Clip voxel-space triangles to a voxel-center plane; report coplanar faces."""
    h = triangles[:, :, axis] - index
    h[np.abs(h) <= 1e-8] = 0
    candidate = (h.min(axis=1) <= 0) & (h.max(axis=1) >= 0)
    segments = []
    coplanar = 0
    for tri, distances in zip(triangles[candidate], h[candidate]):
        points = list(tri[distances == 0])
        if len(points) == 3:
            coplanar += 1
            continue
        for i, j in ((0,1),(1,2),(2,0)):
            if distances[i]*distances[j] < 0:
                t = distances[i]/(distances[i]-distances[j])
                points.append(tri[i] + t*(tri[j]-tri[i]))
        if len(points) == 2:
            segments.append(points)
    return np.asarray(segments).reshape(-1,2,3), coplanar
