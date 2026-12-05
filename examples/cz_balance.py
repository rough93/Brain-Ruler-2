"""Research diagnostic on triangular caps, with vertices supplied in millimetres."""
import json

import numpy as np


def section(vertices, faces, start, end, candidate):
    """Walk a plane cut only when the entire intersection is a simple open path."""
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
    if ends != {(start, start), (end, end)} or any(len(adj) not in (1, 2) for adj in graph.values()):
        raise ValueError("expected one open section bounded by the two landmarks")
    previous, node = None, (start, start)
    lengths = {node: 0.}
    while node != (end, end):
        nxt, = graph[node] - {previous}
        lengths[nxt] = lengths[node] + np.linalg.norm(nodes[nxt]-nodes[node])
        previous, node = node, nxt
    if len(lengths) != len(graph) or (candidate, candidate) not in lengths:
        raise ValueError("disconnected section or candidate")
    return float(2 * lengths[candidate, candidate] - lengths[end, end])


def diagnose(vertices, faces, landmarks, candidates, tolerance_mm=1.):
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
    records, balanced = [], []
    for i in candidates:
        try:
            lr = section(v, f, *landmarks[:2], i)
            ni = section(v, f, *landmarks[2:], i)
        except ValueError as error:
            records.append(dict(candidate=int(i), topology=str(error), residual_mm=None))
            continue
        records.append(dict(candidate=int(i), topology="two simple open paths", residual_mm=[lr, ni]))
        if max(abs(lr), abs(ni)) <= tolerance_mm:
            balanced.append(int(i))
    status = "unique among tested candidates" if len(balanced) == 1 else (
        "multiple balanced candidates" if balanced else "no balanced candidate")
    if any(r["residual_mm"] is None for r in records):
        status = "unresolved section topology"
    return dict(search="finite enumeration complete", tolerance_mm=tolerance_mm, candidates=records,
                balance_status=status, continuous_uniqueness="unverified")


if __name__ == "__main__":
    print(json.dumps(diagnose([[-50,0,0],[50,0,0],[0,50,0],[0,-50,0],[0,0,50]],
                              [[0,2,4],[2,1,4],[1,3,4],[3,0,4]], [0,1,2,3], [4]), indent=2))
