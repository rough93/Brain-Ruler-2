"""Indexed triangle-plane cut for the source-only section matching diagnostic."""
from collections import Counter, defaultdict
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Cut:
    points: np.ndarray
    edges: np.ndarray
    eligible: np.ndarray
    node_keys: tuple
    face_ids: tuple


def cut_section(vertices, faces, eligible_faces, *, start, end, via):
    """Intersect a closed indexed mesh with the half-plane from the chord toward via."""
    v = np.asarray(vertices, dtype=float)
    f = np.asarray(faces)
    evidence = np.asarray(eligible_faces)
    if (v.ndim != 2 or v.shape[1] != 3 or not np.isfinite(v).all()
            or f.ndim != 2 or f.shape[1] != 3 or not len(f) or f.dtype.kind not in "iu"
            or f.min() < 0 or f.max() >= len(v)):
        raise ValueError("invalid indexed mesh")
    if evidence.dtype != bool or evidence.shape != (len(f),):
        raise ValueError("expected explicit exterior-skin and coverage evidence per face")
    a, b, c = v[f].transpose(1, 0, 2)
    if (np.any(np.linalg.norm(np.cross(b-a, c-a), axis=1) <= 1e-12)
            or len(np.unique(np.sort(f, axis=1), axis=0)) != len(f)):
        raise ValueError("degenerate or duplicate face")
    pairs = f[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2)
    if np.any(np.unique(np.sort(pairs, axis=1), axis=0, return_counts=True)[1] != 2):
        raise ValueError("open or nonmanifold mesh edge")
    anchors = np.asarray([start, end, via], dtype=float)
    if anchors.shape != (3, 3) or not np.isfinite(anchors).all():
        raise ValueError("invalid plane anchors")
    origin, last, cue = anchors
    chord = last-origin
    normal = np.cross(chord, cue-origin)
    if np.linalg.norm(chord) < 1e-8 or np.linalg.norm(normal) < 1e-8:
        raise ValueError("singular cutting plane")
    normal /= np.linalg.norm(normal)
    up = np.cross(normal, chord/np.linalg.norm(chord))
    h = (v-origin)@normal
    h[abs(h) <= 1e-8] = 0
    heights = h[f]
    nodes, observations = {}, defaultdict(list)
    touched = set()
    for index in np.flatnonzero((heights.min(axis=1) <= 0) & (heights.max(axis=1) >= 0)):
        face = f[index]
        if np.all(h[face] == 0):
            raise ValueError("coplanar triangle")
        hits = []
        for i, j in zip(face, np.roll(face, -1)):
            if h[i] == 0:
                key = (i, i)
                nodes[key] = v[i]
            elif h[i]*h[j] < 0:
                p, q = key = tuple(sorted((i, j)))
                nodes[key] = v[p] + h[p]/(h[p]-h[q])*(v[q]-v[p])
            else:
                continue
            hits.append(key)
        touched.update(hits)
        if len(hits) == 2:
            observations[tuple(sorted(hits))].append(index)
    degree = Counter(k for segment in observations for k in segment)
    if any(degree[k] != 2 for k in touched):
        raise ValueError("tangent or branched full section")
    out_nodes, out_edges, sources = {}, [], []
    for (u, w), incident in observations.items():
        if len(incident) == 2:
            sides = [np.sign(h[f[i]].sum()) for i in incident]
            if sides[0]*sides[1] != -1:
                raise ValueError("tangent shared edge")
        pu, pw = nodes[u], nodes[w]
        du, dw = (np.array([pu, pw])-origin)@up
        du, dw = (0 if abs(x) <= 1e-8 else x for x in (du, dw))
        if du == dw == 0:
            raise ValueError("section overlaps chord")
        if max(du, dw) <= 0:
            continue
        if du*dw < 0:
            key = ("clip", u, w)
            point = pu + du/(du-dw)*(pw-pu)
            if du < 0:
                u, pu = key, point
            else:
                w, pw = key, point
        out_nodes[u], out_nodes[w] = pu, pw
        out_edges.append((u, w))
        sources.append(tuple(incident))
    if not out_edges:
        raise ValueError("empty superior section")
    ids = {key: i for i, key in enumerate(out_nodes)}
    return Cut(np.array(list(out_nodes.values())), np.array([(ids[u], ids[w]) for u,w in out_edges]),
               np.array([all(evidence[i] for i in group) for group in sources]),
               tuple(out_nodes), tuple(sources))
