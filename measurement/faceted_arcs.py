"""Source-only synthetic route control on a closed cardinal octahedron (world mm)."""
from itertools import product

import numpy as np

try:
    from .synthetic_arcs import AXES, Arc
except ImportError:  # Standalone measurement test discovery
    from synthetic_arcs import AXES, Arc


def faceted_route(vertices, faces, landmarks_mm, origin, target_mm):
    """Intersect the cardinal meridian with the upper radial section to the target.

    Only the explicitly supported six-vertex cardinal polyhedron is admissible.
    Face order, winding and vertex numbering do not determine the route.
    """
    v = np.asarray(vertices, dtype=float)
    f = np.asarray(faces)
    if v.shape != (6, 3) or not np.isfinite(v).all() or np.any(np.count_nonzero(v, axis=1) != 1):
        raise ValueError("expected six finite cardinal vertices around the origin")
    axis = np.argmax(abs(v), axis=1)
    signs = np.sign(v[np.arange(6), axis]).astype(int)
    index = {(a, s): i for i, (a, s) in enumerate(zip(axis, signs))}
    if len(index) != 6:
        raise ValueError("ambiguous or missing cardinal vertex")
    expected = {frozenset(index[a, s] for a, s in enumerate(octant))
                for octant in product((-1, 1), repeat=3)}
    if (f.shape != (8, 3) or not np.issubdtype(f.dtype, np.integer)
            or {frozenset(face) for face in f} != expected):
        raise ValueError("expected exactly eight faces of one closed cardinal octahedron")

    for name, unit in AXES.items():
        a = int(np.argmax(np.abs(unit)))
        if not np.array_equal(landmarks_mm.get(name), v[index[a, unit[a]]]):
            raise ValueError(f"unmatched landmark: {name}")
    if origin not in AXES or origin == "Cz":
        raise ValueError("expected one of four start landmarks")
    target = np.asarray(target_mm, dtype=float)
    if target.shape != (3,) or not np.isfinite(target).all():
        raise ValueError("expected finite target XYZ")
    radii = [abs(v[index[a, 1 if x >= 0 else -1], a]) for a, x in enumerate(target)]
    weights = abs(target) / radii
    if abs(weights.sum() - 1) > 1e-12 or weights[2] <= 1e-12:
        raise ValueError("no supported upper-surface path to target")
    along = int(np.argmax(np.abs(AXES[origin])))
    transverse = 1 - along
    if weights[transverse] <= 1e-12:
        raise ValueError("coincident second leg has no unique direction")
    junction = target.copy()
    junction[transverse] = 0
    junction /= weights[along] + weights[2]
    first = [landmarks_mm[origin]]
    if target[along] * AXES[origin][along] < 0:
        first.append(landmarks_mm["Cz"])
    first.append(junction)

    def leg(points, label):
        p = np.array(points)
        return Arc(label, np.linalg.norm(np.diff(p, axis=0), axis=1).sum() / 10, p)

    return leg(first, f"{origin} to junction"), leg([junction, target], "junction to target")
