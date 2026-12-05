"""Measure from a selected point to opposing segmentation triangles in world mm."""
import argparse
import json

import numpy as np


def measure(point, triangles, affine, *, require_unique=False):
    """Return closest_point_mm, distance_mm and zero-based target triangle_index."""
    point, triangles, affine = (np.asarray(x, dtype=float) for x in
                                (point, triangles, affine))
    if point.shape != (3,) or not np.isfinite(point).all():
        raise ValueError("point must contain three finite voxel coordinates")
    if (triangles.ndim != 3 or triangles.shape[1:] != (3, 3)
            or not len(triangles) or not np.isfinite(triangles).all()):
        raise ValueError("target must contain finite triangles of shape (N, 3, 3)")
    if (affine.shape != (4, 4) or not np.isfinite(affine).all()
            or not np.array_equal(affine[3], [0, 0, 0, 1])
            or np.linalg.matrix_rank(affine[:3, :3]) != 3):
        raise ValueError("expected an invertible voxel-to-mm affine")

    # Work relative to the query so translation does not affect the distance.
    corners = (triangles - point) @ affine[:3, :3].T
    a, b, c = corners.transpose(1, 0, 2)
    normal = np.cross(b - a, c - a)

    def dot(x, y):
        return np.einsum("ij,ij->i", x, y)

    norm_squared = dot(normal, normal)
    if np.any(norm_squared == 0):
        raise ValueError("degenerate target triangle")
    projection = normal * (dot(a, normal) / norm_squared)[:, None]
    inside = np.ones(len(a), dtype=bool)
    candidates = [projection]
    for start, end in ((a, b), (b, c), (c, a)):
        edge = end - start
        inside &= dot(np.cross(edge, projection - start), normal) >= 0
        fraction = np.clip(-dot(start, edge) / dot(edge, edge), 0, 1)
        candidates.append(start + fraction[:, None] * edge)

    candidates = np.stack(candidates, axis=1)
    squared = np.einsum("ijk,ijk->ij", candidates, candidates)
    squared[~inside, 0] = np.inf
    face, region = np.unravel_index(np.argmin(squared), squared.shape)
    if require_unique:
        regions = squared.argmin(axis=1)
        distances = np.sqrt(squared[np.arange(len(regions)), regions])
        tied = np.flatnonzero(distances <= distances[face] + 1e-7)
        separation = candidates[tied, regions[tied]] - candidates[face, region]
        if np.any(np.linalg.norm(separation, axis=1) > 1e-7):
            raise ValueError("Ambiguous projection: multiple distinct nearest surface points.")
    world_point = affine[:3, :3] @ point + affine[:3, 3]
    return dict(distance_mm=float(np.sqrt(squared[face, region])),
                closest_point_mm=(world_point + candidates[face, region]).tolist(),
                triangle_index=int(face))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scene", help="JSON scene as described in README.md")
    parser.add_argument("--from", dest="source", choices=("scalp", "cortex"), required=True)
    parser.add_argument("--point", nargs=3, type=float, required=True, metavar=("I", "J", "K"))
    args = parser.parse_args()
    target = "cortex" if args.source == "scalp" else "scalp"
    try:
        with open(args.scene, encoding="utf-8") as stream:
            scene = json.load(stream)
        result = measure(args.point, scene[target], scene["affine"])
        print(json.dumps(dict(source=args.source, target=target, **result), allow_nan=False))
    except (KeyError, TypeError, ValueError, OSError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
