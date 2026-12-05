"""Synthetic section audit. All XYZ and direction vectors share one declared world frame."""
import numpy as np


def unit(direction):
    v = np.asarray(direction, float)
    if v.shape != (3,) or not np.isfinite(v).all() or np.linalg.norm(v) < 1e-12:
        raise ValueError("expected finite nonzero world direction")
    return v / np.linalg.norm(v)


def upper_section(vertices_mm, faces, start, end, *, plane_normal, superior):
    """Directed XYZ polyline from start vertex to end vertex via the unique upper cut.

    Plane passes through start. Plane tolerance 1e-8 mm; side tolerance 1e-6 mm.
    Caller supplies registered world-mm coordinates and directions. Source-only
    diagnostic for generated embedded meshes; intersection-free input is assumed.
    """
    vertices = np.asarray(vertices_mm, float)
    faces = np.asarray(faces)
    if (vertices.ndim != 2 or vertices.shape[1] != 3 or not np.isfinite(vertices).all()
            or faces.ndim != 2 or faces.shape[1] != 3 or not len(faces)
            or faces.dtype.kind not in "iu" or faces.min() < 0 or faces.max() >= len(vertices)):
        raise ValueError("invalid indexed triangle mesh")
    if any(type(i) is bool or not isinstance(i, (int, np.integer)) or not 0 <= i < len(vertices)
           for i in (start, end)):
        raise ValueError("invalid anchor indices")
    p, q, r = vertices[faces].transpose(1, 0, 2)
    if (np.any(np.linalg.norm(np.cross(q-p, r-p), axis=1) < 1e-12)
            or len(np.unique(np.sort(faces, axis=1), axis=0)) != len(faces)):
        raise ValueError("duplicate or degenerate triangle")
    edges = np.sort(np.concatenate([faces[:, [0,1]], faces[:, [1,2]], faces[:, [2,0]]]), axis=1)
    if np.any(np.unique(edges, axis=0, return_counts=True)[1] != 2):
        raise ValueError("open or nonmanifold edge")
    a, b = vertices[[start, end]]
    chord = unit(b-a)
    up = unit(superior)
    up -= np.dot(up, chord)*chord
    h = (vertices-a) @ unit(plane_normal)
    h[np.abs(h) <= 1e-8] = 0
    if h[end] != 0:
        raise ValueError("end anchor outside plane")
    # Adapted from PR #3's section audit: identify crossings by shared edge ID.
    nodes = {}
    graph = {}
    for face in faces:
        if np.all(h[face] == 0):
            raise ValueError("coplanar face")
        hits = set()
        for i, j in zip(face, np.roll(face, -1)):
            if h[i] == 0:
                hits.add((i, i))
                nodes[i, i] = vertices[i]
            elif h[i]*h[j] < 0:
                u, v = sorted((i, j))
                hits.add((u, v))
                nodes[u, v] = vertices[u] + h[u]/(h[u]-h[v])*(vertices[v]-vertices[u])
        for key in hits:
            graph.setdefault(key, set()).update(hits - {key})
    first, last = (start, start), (end, end)
    if first not in graph or last not in graph or any(len(adj) != 2 for adj in graph.values()):
        raise ValueError("missing anchor, branched or tangent section")
    paths = []
    for neighbor in sorted(graph[first]):
        path = [first, neighbor]
        while path[-1] != last:
            if path[-1] == first:
                raise ValueError("anchors on different loops")
            nxt, = graph[path[-1]] - {path[-2]}
            path.append(nxt)
        paths.append(path)
    if set(paths[0]).union(paths[1]) != set(graph):
        raise ValueError("multiple section loops")
    curves = [np.array([nodes[k] for k in path]) for path in paths]
    heights = [(curve-a) @ up for curve in curves]
    upper = [h.min() >= -1e-6 and h.max() > 1e-6 for h in heights]
    lower = [h.max() <= 1e-6 and h.min() < -1e-6 for h in heights]
    if sum(upper) != 1 or sum(lower) != 1:
        raise ValueError("ambiguous superior preference")
    return curves[upper.index(True)]
