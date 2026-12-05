"""Reproduce two mesh-space probes on a pinned de-identified scatterBrains case."""
import argparse
import hashlib
from pathlib import Path

import numpy as np
from scipy.io import loadmat
from scipy.optimize import minimize

from measurement.measure import measure


def reference(point, triangles):
    # A vertex supplies an upper bound. A triangle's box supplies a lower bound.
    upper = np.linalg.norm(triangles - point, axis=2).min()
    if upper == 0:
        return 0., point.copy()
    gap = np.maximum(0, np.maximum(triangles.min(axis=1)-point, point-triangles.max(axis=1)))
    candidates = triangles[np.linalg.norm(gap, axis=1) <= upper + 1e-8]
    best = np.inf
    for a, b, c in candidates:
        basis = np.column_stack((b-a, c-a))
        def objective(uv):
            delta = a-point + basis @ uv
            return (delta @ delta) / upper**2, (2 * basis.T @ delta) / upper**2
        fit = minimize(objective, [1/3, 1/3], jac=True, method="SLSQP",
                       bounds=[(0, 1)]*2, constraints=[dict(type="ineq", fun=lambda x: 1-x.sum())],
                       options={"ftol": 1e-12})
        if not fit.success or fit.x.sum() > 1 + 1e-8:
            raise ValueError("Independent triangle fit failed")
        if fit.fun < best:
            best, endpoint = fit.fun, a + basis @ fit.x
    return np.linalg.norm(endpoint - point), endpoint


PINNED = {
    "5be01512b5f2965b9fc8c8755e61a3ff3db9a63db13c03ba5d16f31bbe8ccc6d": "Subject01",
    "e14ee9c5333532569d33a045a39edfea25af6c2649f917d072b1cf6794589fb2": "Subject02",
    "5a087ccaa4bb4dc4acc5d60712c4023f5443ab86b058b27625329d65a1af54c9": "Subject03",
}


def layer_faces(elements):
    tetra = elements[:, :4] - 1
    # Sort canonical face triples, retaining the incident tissue on each side.
    faces = np.concatenate([np.delete(tetra, i, axis=1) for i in range(4)])
    faces.sort(axis=1)
    order = np.lexsort(faces.T[::-1])
    faces = faces[order]
    labels = np.tile(elements[:, 4], 4)[order]
    starts = np.r_[0, np.flatnonzero(np.any(faces[1:] != faces[:-1], axis=1)) + 1]
    counts = np.diff(np.r_[starts, len(faces)])
    if counts.max() > 2:
        raise ValueError("Non-manifold tetrahedron face")
    outer = starts[(counts == 1) & (labels[starts] == 1)]
    shared = starts[counts == 2]
    interface = shared[(np.sort(np.column_stack((labels[shared], labels[shared+1])), axis=1)
                        == [3, 4]).all(axis=1)]
    return faces[outer], faces[interface]


def edge_counts(faces):
    # Faces already contain sorted node indices.
    edges = np.concatenate([faces[:, [0, 1]], faces[:, [1, 2]], faces[:, [0, 2]]])
    _, counts = np.unique(edges, axis=0, return_counts=True)
    return np.count_nonzero(counts == 1), np.count_nonzero(counts > 2)


def check(path):
    case = PINNED.get(hashlib.sha256(path.read_bytes()).hexdigest())
    if case is None:
        raise ValueError("Expected a pinned Subject01, Subject02 or Subject03 mesh")
    mesh = loadmat(path, variable_names=["node", "elem"])
    elements = mesh["elem"].astype(np.int32)
    print(case, "tetrahedra:", len(elements))
    layers = []
    for name, faces in zip(("scalp boundary", "CSF/GM"), layer_faces(elements)):
        print(name, "faces, open edges, edges shared by >2 faces:", len(faces), *edge_counts(faces))
        layers.append(mesh["node"][faces, :3])
    for source, target in (layers, layers[::-1]):
        # Deterministic centroid at maximum mesh-coordinate z; no landmark claim.
        centers = source.mean(axis=1)
        point = centers[centers[:, 2].argmax()]
        result = measure(point, target, np.eye(4), require_unique=True)
        distance, endpoint = reference(point, target)
        error = np.linalg.norm(endpoint - result["closest_point_mm"])
        print(f"distance {distance:.8f} mm, endpoint discrepancy {error:.3g} mm")
        if abs(distance - result["distance_mm"]) > 1e-6 or error > 1e-5:
            raise ValueError("Independent reference disagrees")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path)
    check(parser.parse_args().mesh)
