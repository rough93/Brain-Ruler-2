"""Research diagnostic on triangular caps, with vertices supplied in millimetres."""
import json

import numpy as np


def section(vertices, faces, start, end, candidate):
    """Return the signed imbalance of an open section in millimetres."""
    residual, _ = _section(vertices, faces, start, end, candidate, None, 1e-6)
    return residual


def _section(vertices, faces, start, end, candidate, superior, cue_tolerance_mm):
    """Walk one open cut, or the explicitly superior branch of a single cycle."""
    a, b, c = vertices[[start, end, candidate]]
    normal = np.cross(b - a, c - a)
    if np.linalg.norm(normal) < 1e-9:
        raise ValueError("undefined plane")
    h = (vertices - a) @ (normal / np.linalg.norm(normal))
    h[np.abs(h) < 1e-8] = 0
    # Shared edge intersections use mesh indices, avoiding spatial welding.
    nodes = {(i, i): p for i, p in enumerate(vertices)}
    graph = {}
    for face in faces:
        if np.all(h[face] == 0):
            raise ValueError("coplanar face")
        hits = set()
        for i, j in zip(face, np.roll(face, -1)):
            if h[i] == 0:
                hits.add((i, i))
            if h[i] * h[j] < 0:
                key = tuple(sorted((i, j)))
                nodes[key] = vertices[i] + h[i]/(h[i]-h[j])*(vertices[j]-vertices[i])
                hits.add(key)
        if len(hits) == 2:
            u, v = hits
            graph.setdefault(u, set()).add(v)
            graph.setdefault(v, set()).add(u)
        elif hits:
            graph.setdefault(hits.pop(), set())
    ends = {key for key, adjacent in graph.items() if len(adjacent) == 1}
    first, last = (start, start), (end, end)
    if first not in graph or last not in graph or (candidate, candidate) not in graph:
        raise ValueError("unmatched section landmark or candidate")
    closed = not ends
    if (ends and ends != {first, last}) or any(len(adj) not in (1, 2) for adj in graph.values()):
        raise ValueError("branched or unmatched section")
    if closed and superior is None:
        raise ValueError("closed section requires a superior cue")

    paths = []
    for neighbor in graph[first]:
        path = [first, neighbor]
        while path[-1] != last:
            if path[-1] == first:
                raise ValueError("landmarks on disconnected components")
            nxt, = graph[path[-1]] - {path[-2]}
            path.append(nxt)
        paths.append(path)
    if set().union(*map(set, paths)) != set(graph):
        raise ValueError("disconnected section")
    path = paths[0]
    if closed:
        # Component of the unit cue perpendicular to the landmark chord.
        chord = (b-a) / np.linalg.norm(b-a)
        up = superior - np.dot(superior, chord) * chord
        heights = [(np.array([nodes[k] for k in branch])-a) @ up for branch in paths]
        above = [h.min() >= -cue_tolerance_mm and h.max() > cue_tolerance_mm for h in heights]
        below = [h.max() <= cue_tolerance_mm and h.min() < -cue_tolerance_mm for h in heights]
        if sum(above) != 1 or sum(below) != 1:
            raise ValueError("no unambiguous superior/inferior separation")
        path = paths[above.index(True)]
    if (candidate, candidate) not in path:
        raise ValueError("candidate outside selected arc")
    steps = np.diff([nodes[k] for k in path], axis=0)
    lengths = np.r_[0., np.cumsum(np.linalg.norm(steps, axis=1))]
    return float(2 * lengths[path.index((candidate, candidate))] - lengths[-1]), closed


def diagnose(vertices, faces, landmarks, candidates, tolerance_mm=1., *, superior=None, cue_tolerance_mm=1e-6):
    """Exhaustively test supplied candidate vertices; no continuous uniqueness claim."""
    v, f = np.asarray(vertices, float), np.asarray(faces)
    if (v.ndim != 2 or v.shape[1:] != (3,) or not np.isfinite(v).all()
            or f.ndim != 2 or f.shape[1:] != (3,) or not f.size or f.dtype.kind not in "iu"
            or f.min() < 0 or f.max() >= len(v) or not np.isfinite(tolerance_mm) or tolerance_mm < 0):
        raise ValueError("invalid mesh or tolerance")
    tris = v[f]
    if (np.any(np.linalg.norm(np.cross(tris[:, 1]-tris[:, 0], tris[:, 2]-tris[:, 0]), axis=1) == 0)
            or len(np.unique(np.sort(f, axis=1), axis=0)) != len(f)):
        raise ValueError("degenerate or duplicate face")
    ids = list(landmarks) + list(candidates)
    if (len(landmarks) != 4 or not len(candidates) or len(set(ids)) != len(ids)
            or any(not isinstance(i, (int, np.integer)) or not 0 <= i < len(v) for i in ids)):
        raise ValueError("expected four distinct landmark indices and distinct candidates")
    if not np.isfinite(cue_tolerance_mm) or cue_tolerance_mm <= 0:
        raise ValueError("expected positive cue tolerance in mm")
    if superior is not None:
        superior = np.asarray(superior, float)
        norm = np.linalg.norm(superior)
        if superior.shape != (3,) or not np.isfinite(norm) or norm == 0:
            raise ValueError("expected a finite nonzero superior direction")
        superior = superior / norm
    records, balanced = [], []
    for i in candidates:
        try:
            lr, lr_closed = _section(v, f, *landmarks[:2], i, superior, cue_tolerance_mm)
            ni, ni_closed = _section(v, f, *landmarks[2:], i, superior, cue_tolerance_mm)
        except ValueError as error:
            records.append(dict(candidate=int(i), topology=str(error), residual_mm=None))
            continue
        topology = ("two superior arcs of closed sections" if lr_closed and ni_closed
                    else "one closed and one open section" if lr_closed or ni_closed
                    else "two simple open paths")
        records.append(dict(candidate=int(i), topology=topology, residual_mm=[lr, ni]))
        if max(abs(lr), abs(ni)) <= tolerance_mm:
            balanced.append(int(i))
    status = "unique among tested candidates" if len(balanced) == 1 else (
        "multiple balanced candidates" if balanced else "no balanced candidate")
    if any(r["residual_mm"] is None for r in records):
        status = "unresolved section topology"
    return dict(search="finite enumeration complete", tolerance_mm=tolerance_mm, cue_tolerance_mm=cue_tolerance_mm, candidates=records,
                balance_status=status, continuous_uniqueness="unverified")


if __name__ == "__main__":
    print(json.dumps(diagnose([[-50,0,0],[50,0,0],[0,50,0],[0,-50,0],[0,0,50]],
                              [[0,2,4],[2,1,4],[1,3,4],[3,0,4]], [0,1,2,3], [4]), indent=2))
