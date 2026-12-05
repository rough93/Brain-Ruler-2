"""Classify the pinned tetrahedral boundary shells, without exporting geometry."""
import argparse
from collections import Counter
import hashlib
from itertools import combinations
from pathlib import Path

import meshio
import numpy as np
from CGAL.CGAL_Kernel import Point_3
from CGAL.CGAL_Polyhedron_3 import Polyhedron_3
from CGAL import CGAL_Polygon_mesh_processing as pmp
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from examples.audit_ernie_mesh import keys


def contains(tris, point):
    """Agree on integer solid-angle winding and three non-grazing ray parities."""
    a, b, c = (tris - point).transpose(1, 0, 2)
    dot = lambda x, y: np.einsum("ij,ij->i", x, y)
    la, lb, lc = (np.linalg.norm(x, axis=1) for x in (a, b, c))
    angles = np.arctan2(dot(a, np.cross(b, c)), la*lb*lc + dot(a,b)*lc + dot(b,c)*la + dot(c,a)*lb)
    winding = abs(angles.sum() / (2*np.pi))
    if min(abs(winding), abs(1-winding)) > 1e-6:
        raise ValueError("noninteger winding")
    inside = winding > .5
    e, f = b-a, c-a
    normals = np.cross(e, f)
    accepted = 0
    for direction in ((1,.239,.731), (.469,1,.127), (.311,.593,1), (-.913,.377,.551)):
        d = np.array(direction)
        den = normals @ d
        parallel = abs(den) < 1e-12
        if np.any(parallel & (abs(dot(a,normals)) < 1e-10)):
            continue
        den[parallel] = 1
        t = dot(a,normals)/den
        u = np.cross(f,a) @ d / den
        v = np.cross(a,e) @ d / den
        bary = np.minimum(np.minimum(u,v), 1-u-v)
        possible = ~parallel & (t > 0) & (bary >= -1e-9)
        if np.any(possible & (bary <= 1e-9)):
            continue
        if bool(possible.sum() % 2) != inside:
            raise ValueError("parity disagrees with winding")
        accepted += 1
    if accepted < 3:
        raise ValueError("insufficient independent rays")
    return inside


def classify(points, shells):
    """Require closed disjoint oriented shells; reject the audit on conflicts."""
    polys, triangles, failures = [], [], []
    for faces in shells:
        ids, local = np.unique(faces, return_inverse=True)
        poly = Polyhedron_3()
        pmp.polygon_soup_to_polygon_mesh([Point_3(*p) for p in points[ids]],
                                         local.reshape(-1, 3).tolist(), poly)
        validity = (poly.size_of_facets() == len(faces), poly.is_closed(), poly.is_valid())
        if not all(validity):
            failures.append((len(faces), poly.size_of_facets(), "face preservation/closure/validity", validity))
        elif pmp.does_self_intersect(poly):
            failures.append((len(faces), "self-intersection"))
        polys.append(poly)
        triangles.append(points[faces])
    if failures:
        # A local containment probe remains informative but cannot certify a
        # defective shell. Never use these depths as a classification.
        tentative = []
        for i, tris in enumerate(triangles):
            try:
                tentative.append(sum(contains(other, tris[0].mean(axis=0))
                                     for j, other in enumerate(triangles) if i != j))
            except ValueError:
                tentative.append("inconsistent")
        raise ValueError(f"shell defects: {failures}; uncertified probe depths: {Counter(tentative)}")
    for i, j in combinations(range(len(polys)), 2):
        if pmp.do_intersect(polys[i], polys[j]):
            raise ValueError("intersecting shells")
    depths = []
    for i, tris in enumerate(triangles):
        probe = tris[0].mean(axis=0)
        depth = sum(contains(other, probe) for j, other in enumerate(triangles) if i != j)
        if bool(pmp.is_outward_oriented(polys[i])) != (depth % 2 == 0):
            raise ValueError("nesting disagrees with material-side orientation")
        depths.append(depth)
    return depths


def audit(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != "847707671cc93db548948b46b715c4c67513e1cb7fbed289b6609963174e67cc":
        raise ValueError("unexpected mesh")
    mesh = meshio.read(path)
    points, tets = mesh.points, mesh.cells_dict["tetra"]
    tags = mesh.cell_data_dict["gmsh:physical"]
    faces = mesh.cells_dict["triangle"][tags["triangle"] == 1005].copy()
    codes = keys(faces, len(points))
    order = np.argsort(codes)
    owner = np.full(len(faces), -1)
    opposite = owner.copy()
    for k in range(4):
        raw = keys(np.delete(tets, k, axis=1), len(points))
        idx = order[np.searchsorted(codes[order], raw).clip(max=len(order)-1)]
        hit = codes[idx] == raw
        ix = idx[hit]
        if len(np.unique(ix)) != len(ix) or np.any(owner[ix] >= 0):
            raise ValueError("shared tagged face")
        owner[ix] = np.flatnonzero(hit)
        opposite[ix] = tets[hit, k]
    if np.any(owner < 0):
        raise ValueError("missing incident tetrahedron")
    a,b,c = points[faces].transpose(1,0,2)
    side = np.einsum("ij,ij->i", np.cross(b-a,c-a), points[opposite]-a)
    if np.any(side == 0):
        raise ValueError("degenerate boundary tetrahedron")
    faces[side > 0] = faces[side > 0, ::-1]
    graph = coo_matrix((np.ones(faces.size), (faces.ravel(), np.roll(faces,1,axis=1).ravel())),
                       shape=(len(points),len(points)))
    _, labels = connected_components(graph, directed=False)
    groups = [np.flatnonzero(labels[faces[:,0]] == i) for i in np.unique(labels[faces[:,0]])]
    tissues = tags["tetra"][owner]
    for g in groups:
        print("component faces", len(g), "incident tissues", sorted(Counter(tissues[g].tolist()).items()))
        z = points[faces[g], 2].mean(axis=1)
        if z.max() > z.min():
            print("non-skin by component inferior/middle/superior thirds",
                  np.histogram(z[tissues[g]!=5], bins=np.linspace(z.min(),z.max(),4))[0].tolist())
    try:
        depths = classify(points, [faces[g] for g in groups])
    except ValueError:
        print("Conservative classification: all", len(groups), "unresolved")
        raise
    for depth in sorted(set(depths)):
        group = np.concatenate([g for g,d in zip(groups,depths) if d == depth])
        print("depth", depth, "components", depths.count(depth), "faces by incident tissue",
              sorted(Counter(tissues[group].tolist()).items()))
        if depth == 0:
            z = points[faces[group],2].mean(axis=1)
            relative = (z-z.min())/(z.max()-z.min())
            print("non-skin triangle centres by inferior/middle/superior world-Z thirds",
                  np.histogram(relative[tissues[group]!=5], bins=[0,1/3,2/3,1])[0].tolist())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path)
    audit(parser.parse_args().mesh)
