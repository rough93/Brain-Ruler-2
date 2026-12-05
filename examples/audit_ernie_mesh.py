"""Summary-only audit for the pinned SimNIBS v4.1 Ernie files (requires meshio)."""
import argparse
import hashlib
from itertools import combinations
from pathlib import Path

import meshio
import nibabel as nib
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from examples.audit_ernie_landmarks import VIEWS, outer_distance, rows
from measurement.measure import measure


def keys(faces, base):
    # Sorted zero-based node triples fit int64 for this pinned mesh.
    a, b, c = np.sort(faces, axis=1).T.astype(np.int64)
    return (a * base + b) * base + c


def topology(faces):
    vertices, local = np.unique(faces, return_inverse=True)
    local = local.reshape(-1, 3)
    edges, counts = np.unique(np.sort(np.concatenate(
        [local[:, pair] for pair in combinations(range(3), 2)]), axis=1), axis=0, return_counts=True)
    graph = coo_matrix((np.ones(len(edges)), edges.T), shape=(len(vertices), len(vertices)))
    _, labels = connected_components(graph, directed=False)
    return dict(open_edges=int(sum(counts == 1)), nonmanifold_edges=int(sum(counts > 2)),
                vertex_connected_face_counts=sorted(np.bincount(labels[local[:, 0]]).tolist(), reverse=True))


def audit(folder, fiducials):
    for path, expected in (
        (folder / "ernie.msh", "847707671cc93db548948b46b715c4c67513e1cb7fbed289b6609963174e67cc"),
        (folder / "T1.nii.gz", "bf53e74da73b0faa8d9e7bf8831365530b00de0479a9fe410a303f2127896e81"),
        (folder / "final_tissues.nii.gz", "53efead2a2dc4b030e036a2ab85caf95be206dce0f021bd1b64ad77a39443b82"),
        (fiducials, "34112ad1518e1eeae286bd7b35d05f356952a4def70d41ebd4b9de4b387bb2ef")):
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"unexpected input digest: {path.name}")
    mesh = meshio.read(folder / "ernie.msh")
    tags = mesh.cell_data_dict["gmsh:physical"]
    tets = mesh.cells_dict["tetra"]
    faces = mesh.cells_dict["triangle"][tags["triangle"] == 1005]
    base = len(mesh.points)
    tagged = keys(faces, base)
    all_faces = np.concatenate([keys(tets[:, cols], base) for cols in combinations(range(4), 3)])
    unique, counts = np.unique(all_faces, return_counts=True)
    outside = unique[counts == 1]
    shared = unique[counts == 2]
    print("tetra faces with incidence >2", sum(counts > 2))
    print("one-tetra faces", len(outside), "tagged", len(tagged), "duplicate tags", len(tagged)-len(np.unique(tagged)))
    print("one-tetra faces missing tag", len(np.setdiff1d(outside, tagged)),
          "tagged internal", np.isin(tagged, shared).sum(),
          "tagged without tetra face", (~np.isin(tagged, unique)).sum())
    skin_tets = tets[tags["tetra"] == 5]
    skin_keys = np.unique(np.concatenate([keys(skin_tets[:, cols], base) for cols in combinations(range(4), 3)]))
    print("tagged one-tetra faces adjacent to scalp", len(np.intersect1d(np.intersect1d(tagged, outside), skin_keys)))
    exterior = faces[np.isin(tagged, outside)]
    print("tag topology", topology(faces))
    print("one-tetra tagged topology", topology(exterior))
    image = nib.load(folder / "final_tissues.nii.gz")
    labels = np.asarray(image.dataobj)[..., 0]
    inverse = np.linalg.inv(image.affine)
    # All six cardinal views; nearest mesh vertex bounds nearest triangle distance.
    visible = []
    for axis in range(3):
        rays = np.moveaxis(labels, axis, -1)
        for sign in (-1, 1):
            hit = ((rays != 0).argmax(axis=-1) if sign < 0 else
                   rays.shape[-1] - 1 - (rays[..., ::-1] != 0).argmax(axis=-1))
            skin = np.take_along_axis(rays, hit[..., None], axis=-1)[..., 0] == 5
            ijk = np.insert(np.argwhere(skin).astype(float), axis, hit[skin] + sign*.5, axis=1)
            visible.append(nib.affines.apply_affine(image.affine, ijk))
    bounds, _ = cKDTree(mesh.points[np.unique(exterior)]).query(np.concatenate(visible))
    print("visible face centres", len(bounds), "nearest vertex upper bounds p50/p95/max mm",
          np.round(np.percentile(bounds, [50, 95, 100]), 3))
    for name, xyz in rows(fiducials, "Fiducial").items():
        result = measure(xyz, mesh.points[exterior], np.eye(4))
        endpoint = nib.affines.apply_affine(inverse, result["closest_point_mm"])
        print(name, "fiducial to one-tetra tagged face / nearest point to visible skin bound (mm)",
              round(result["distance_mm"], 4), round(outer_distance(labels, endpoint, *VIEWS[name]), 4))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("m2m_ernie", type=Path)
    parser.add_argument("fiducials_csv", type=Path)
    args = parser.parse_args()
    audit(args.m2m_ernie, args.fiducials_csv)
