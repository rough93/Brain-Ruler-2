"""Measure between aligned binary NIfTI masks in physical millimetres."""
import argparse
import gzip
import itertools
import json

import nibabel as nib
import numpy as np
from scipy.ndimage import binary_fill_holes, generate_binary_structure

if __package__:
    from .measure import measure
else:  # Direct source-script entry point
    from measure import measure


def aligned(left, right, shape):
    corners = np.array(list(itertools.product(*[(-0.5, n - 0.5) for n in shape])))
    delta = nib.affines.apply_affine(left, corners) - nib.affines.apply_affine(right, corners)
    return np.max(np.linalg.norm(delta, axis=1)) <= 0.001


def load_volume(path):
    # Inspect stored codes before NiBabel's normal image-load header repairs.
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    with opener(path, "rb") as stream:
        size = stream.read(4)
        stream.seek(0)
        headers = {348: nib.Nifti1Header, 540: nib.Nifti2Header}
        kind = headers.get(int.from_bytes(size, "little")) or headers.get(int.from_bytes(size, "big"))
        if kind is None:
            raise ValueError(f"{path}: expected a single-file NIfTI")
        header = kind.from_fileobj(stream, check=False)

    shape = header.get_data_shape()
    if len(shape) != 3 or min(shape) <= 0:
        raise ValueError(f"{path}: expected a nonempty 3D volume")
    factor = {"mm": 1, "meter": 1000, "micron": 0.001}.get(header.get_xyzt_units()[0])
    if factor is None:
        raise ValueError(f"{path}: unknown spatial units")
    forms = []
    for name in ("sform", "qform"):
        code = int(header[name + "_code"])
        if code == 0:
            continue
        if code not in nib.nifti1.xform_codes.value_set():
            raise ValueError(f"{path}: invalid {name} code")
        affine = getattr(header, "get_" + name)()
        affine[:3] *= factor
        if not np.isfinite(affine).all() or np.linalg.matrix_rank(affine[:3, :3]) != 3:
            raise ValueError(f"{path}: invalid {name} affine")
        forms.append((affine, code))
    if not forms:
        raise ValueError(f"{path}: no coded spatial transform")
    affine, code = forms[0]
    if any(c != code or not aligned(affine, a, shape) for a, c in forms[1:]):
        raise ValueError(f"{path}: conflicting spatial transforms")

    image = nib.load(path)
    if not isinstance(image, (nib.Nifti1Image, nib.Nifti2Image)):
        raise ValueError(f"{path}: expected a single-file NIfTI")
    return np.asanyarray(image.dataobj), affine, code


def load_mask(path):
    data, affine, code = load_volume(path)
    if data.dtype.kind not in "buif" or not np.all((data == 0) | (data == 1)):
        raise ValueError(f"{path}: expected binary values 0 and 1")
    mask = data.astype(bool)
    if not mask.any() or mask.all():
        raise ValueError(f"{path}: mask requires foreground and background")
    return mask, affine, code


def validate_head_extent(mask):
    for axis in range(3):
        planes = np.moveaxis(mask, axis, 0)
        if planes[0].any() or planes[-1].any():
            raise ValueError("head foreground touches an image edge; exterior is uncertain")


def surface_mask(mask, role):
    if role == "head":
        validate_head_extent(mask)
        # Face-connected exterior air reaches open channels but excludes sealed voids.
        mask = binary_fill_holes(mask, structure=generate_binary_structure(3, 1))
    return mask


def boundary(mask, role):
    """Triangulate exposed faces of occupied voxel cells in index space."""
    mask = surface_mask(mask, role)
    padded = np.pad(mask, 1)
    faces = []
    for axis in range(3):
        u, v = np.eye(3)[[(axis + 1) % 3, (axis + 2) % 3]]
        for sign in (-1, 1):
            slices = [slice(1, -1)] * 3
            slices[axis] = slice(0, -2) if sign < 0 else slice(2, None)
            centres = np.argwhere(mask & ~padded[tuple(slices)]).astype(float)
            centres[:, axis] += sign * 0.5
            offsets = np.array([-u-v, u-v, u+v, -u+v]) / 2
            quad = centres[:, None, :] + offsets
            faces.extend([quad[:, [0, 1, 2]], quad[:, [0, 2, 3]]])
    return np.concatenate(faces)


def load_mask_grid(head, brain):
    masks = {}
    for label, path in (("head", head), ("brain", brain)):
        masks[label], affine, code = load_mask(path)
        if label == "head":
            head_affine, head_code = affine, code
        elif (masks["head"].shape != masks["brain"].shape or head_code != code
              or not aligned(head_affine, affine, masks[label].shape)):
            raise ValueError("mask grids or spatial frames differ")
    if np.any(masks["brain"] & ~masks["head"]):
        raise ValueError("brain mask extends beyond head mask")
    affines = {"head": head_affine, "brain": affine}
    return masks, affines, head_code


def load_pair(head, brain):
    masks, affines, _ = load_mask_grid(head, brain)
    return masks, affines


def measure_pair(masks, affines, source, point, triangles=None):
    if triangles is None:
        def triangles(role):
            return boundary(masks[role], role)

    target = {"head": "brain", "brain": "head"}[source]
    if measure(point, triangles(source), affines[source])["distance_mm"] > 0.001:
        raise ValueError("point must lie on the selected source boundary")
    # Convert the source voxel point to the target frame even for sub-tolerance offsets.
    world = nib.affines.apply_affine(affines[source], point)
    query = nib.affines.apply_affine(np.linalg.inv(affines[target]), world)
    result = measure(query, triangles(target), affines[target])
    return dict(source=source, target=target, **result)


def measure_masks(head, brain, source, point):
    return measure_pair(*load_pair(head, brain), source, point)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--head", required=True)
    parser.add_argument("--brain", required=True)
    parser.add_argument("--from", dest="source", choices=("head", "brain"), required=True)
    parser.add_argument("--point", nargs=3, type=float, required=True)
    args = parser.parse_args()
    try:
        print(json.dumps(measure_masks(args.head, args.brain, args.source, args.point),
                         allow_nan=False))
    except (ValueError, OSError, EOFError, KeyError, nib.filebasedimages.ImageFileError,
            nib.spatialimages.HeaderDataError, np.linalg.LinAlgError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
