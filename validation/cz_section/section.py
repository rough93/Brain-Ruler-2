"""Match an indexed, pre-clipped meridian section to supplied world-mm landmarks."""
from collections import defaultdict
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Arc:
    points_mm: np.ndarray
    length_mm: float
    midpoint_mm: np.ndarray
    endpoint_gaps_mm: np.ndarray


def match_section(points, edges, eligible, landmarks, pair, *, via, ras_axes,
                  mesh_frame, landmark_frame, resolution_mm):
    """Order a unique certified exterior-skin chain. Axis rows are right/anterior/superior."""
    if not isinstance(mesh_frame, str) or not mesh_frame.strip() or mesh_frame != landmark_frame:
        raise ValueError("missing or inconsistent world-mm frame")
    axes = np.asarray(ras_axes, float)
    if (axes.shape != (3, 3) or not np.allclose(axes @ axes.T, np.eye(3), atol=1e-9, rtol=0)
            or np.linalg.det(axes) <= 0):
        raise ValueError("expected right-handed orthonormal anatomical axes")
    if set(landmarks) != {"Nz", "Iz", "LPA", "RPA"}:
        raise ValueError("expected four named landmarks")
    marks = {name: np.asarray(value, float) for name, value in landmarks.items()}
    if any(v.shape != (3,) or not np.isfinite(v).all() for v in marks.values()):
        raise ValueError("expected finite landmark coordinates")
    if not np.isfinite(resolution_mm) or resolution_mm <= 0:
        raise ValueError("expected positive source resolution in mm")
    for first, last, axis in (("LPA", "RPA", axes[0]), ("Iz", "Nz", axes[1])):
        if (marks[last]-marks[first]) @ axis <= 2*resolution_mm:
            raise ValueError("landmark order or span incompatible with anatomical frame")
    if pair not in (("Nz", "Iz"), ("LPA", "RPA")):
        raise ValueError("unsupported directed meridian")
    start, end = (marks[name] for name in pair)
    chord = (end-start)/np.linalg.norm(end-start)
    via = np.asarray(via, float)
    if via.shape != (3,) or not np.isfinite(via).all():
        raise ValueError("expected finite cut cue")
    upper = via-start - ((via-start) @ chord)*chord
    if upper @ axes[2] <= resolution_mm:
        raise ValueError("missing superior preference")
    upper /= np.linalg.norm(upper)

    return _ordered_arc(points, edges, eligible, start, end, chord, upper, resolution_mm)


def _ordered_arc(points, edges, eligible, start, end, chord, upper, resolution_mm):
    points, edges, eligible = np.asarray(points, float), np.asarray(edges), np.asarray(eligible)
    if (points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all()
            or edges.ndim != 2 or edges.shape[1] != 2 or not len(edges)
            or edges.dtype.kind not in "iu" or edges.min() < 0 or edges.max() >= len(points)
            or eligible.dtype != bool or eligible.shape != (len(edges),)):
        raise ValueError("invalid indexed cut or missing segment evidence")
    adjacency = defaultdict(dict)
    for (a, b), certified in zip(edges, eligible):
        if b in adjacency[a] or np.linalg.norm(points[a]-points[b]) <= 1e-10:
            raise ValueError("duplicate or zero-length section edge")
        adjacency[a][b] = adjacency[b][a] = certified
    tips = np.array([i for i in adjacency if len(adjacency[i]) == 1], dtype=int)
    def match(mark):
        hits = tips[np.linalg.norm(points[tips]-mark, axis=1) <= resolution_mm]
        if len(hits) != 1:
            raise ValueError("missing or ambiguous endpoint")
        return hits[0]

    first, last = match(start), match(end)
    path = [first]
    previous = None
    while path[-1] != last:
        neighbors = adjacency[path[-1]]
        options = neighbors.keys() - {previous}
        if len(options) != 1:
            raise ValueError("branched or disconnected meridian")
        following, = options
        if not neighbors[following]:
            raise ValueError("uncertified skin or coverage")
        previous = path[-1]
        path.append(following)
    curve = points[path]
    rel = curve-start
    if (np.max(np.abs(rel @ np.cross(chord, upper))) > 1e-6
            or np.min(rel @ upper) < -1e-6):
        raise ValueError("chain outside requested superior half-plane")
    lengths = np.r_[0., np.cumsum(np.linalg.norm(np.diff(curve, axis=0), axis=1))]
    midpoint = np.array([np.interp(lengths[-1]/2, lengths, c) for c in curve.T])
    return Arc(curve, float(lengths[-1]), midpoint,
               np.linalg.norm(curve[[0, -1]]-[start, end], axis=1))
