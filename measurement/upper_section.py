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
    heights = h[faces]
    for face in faces[(heights.min(axis=1) <= 0) & (heights.max(axis=1) >= 0)]:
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


def crossing(curve, center, normal):
    """Return a unique transverse cut, indexed along the ordered polyline."""
    h = (curve-center) @ normal
    h[np.abs(h) <= 1e-8] = 0
    hits = []
    for i in np.flatnonzero(h == 0):
        if i == 0 or i == len(h)-1 or h[i-1]*h[i+1] >= 0:
            raise ValueError("junction tangent, overlapping or at endpoint")
        hits.append((float(i), curve[i]))
    for i in np.flatnonzero(h[:-1]*h[1:] < 0):
        t = h[i]/(h[i]-h[i+1])
        hits.append((i+t, curve[i]+t*(curve[i+1]-curve[i])))
    if len(hits) != 1:
        raise ValueError("missing or non-unique upper junction")
    return hits[0]


def central_route(vertices_mm, faces, landmarks, start, target_id, *, center, frame):
    """Synthetic central-plane legs in traversal order, each an XYZ polyline in mm.

    Frame rows are right, anterior, superior unit vectors. The four indexed
    anchors must lie on their signed cardinal rays from the supplied center.
    The fixed target must be a vertex of the embedded mesh on the upper cut.
    """
    v = np.asarray(vertices_mm, float)
    center = np.asarray(center, float)
    frame = np.asarray(frame, float)
    if (center.shape != (3,) or not np.isfinite(center).all() or frame.shape != (3,3)
            or not np.allclose(frame@frame.T, np.eye(3), rtol=0, atol=1e-10)
            or np.linalg.det(frame) <= 0):
        raise ValueError("expected world-mm center and right-handed orthonormal frame")
    pairs = (("left preauricular","right preauricular"), ("inion","nasion"))
    for axis, pair in enumerate(pairs):
        for name, sign in zip(pair, (-1,1)):
            idx = landmarks.get(name)
            if (not isinstance(idx, (int,np.integer)) or isinstance(idx,bool) or not 0 <= idx < len(v)
                    or not np.allclose(unit(v[idx]-center), sign*frame[axis], atol=1e-10, rtol=0)):
                raise ValueError("missing or unmatched cardinal anchor")
    if (start not in (*pairs[0], *pairs[1]) or not isinstance(target_id,(int,np.integer))
            or isinstance(target_id,bool) or not 0 <= target_id < len(v)):
        raise ValueError("unknown start or target")
    axis = int(start in pairs[1])
    pair, other = pairs[axis], pairs[1-axis]
    transverse, up = frame[1-axis], frame[2]
    target = v[target_id]
    delta = target-center
    side = delta @ transverse
    if delta @ up <= 1e-8 or abs(side) <= 1e-8:
        raise ValueError("target has no directed upper second leg")
    normal = unit(np.cross(delta, transverse))
    meridian = upper_section(v, faces, landmarks[start], landmarks[pair[1-pair.index(start)]],
                             plane_normal=transverse, superior=up)
    if side < 0:
        other = other[::-1]
    cut = upper_section(v, faces, landmarks[other[0]], landmarks[other[1]],
                        plane_normal=normal, superior=up)
    i, junction = crossing(meridian, center, normal)
    j, check = crossing(cut, center, transverse)
    match = np.flatnonzero(np.all(cut == target, axis=1))
    if np.linalg.norm(junction-check) > 1e-7 or len(match) != 1 or match[0] <= j:
        raise ValueError("inconsistent junction or unmatched directed target")
    return (np.vstack((meridian[:int(np.ceil(i))], junction)),
            np.vstack((junction, cut[int(j)+1:match[0]+1])))
