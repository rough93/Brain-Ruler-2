"""Reproduce two mesh-space probes on the pinned de-identified scatterBrains case."""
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


def check(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != "5be01512b5f2965b9fc8c8755e61a3ff3db9a63db13c03ba5d16f31bbe8ccc6d":
        raise ValueError("Expected pinned Subject01 mesh")
    mesh = loadmat(path, variable_names=["node", "elem"])
    nodes = mesh["node"][:, :3]
    elements = mesh["elem"].astype(np.int32)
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
    layers = [nodes[faces[indices]] for indices in (outer, interface)]
    print("scalp/exterior and CSF/GM face counts:", *map(len, layers))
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
