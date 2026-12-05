"""Offline comparison on a regular 50 mm sphere, requiring optional VTK and xarray."""
import argparse
import ast
import hashlib
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import vtk
from vtk.util import numpy_support as vnp
import xarray as xr

from examples.cz_balance import diagnose


def geometry_functions(path):
    # Execute only the tagged upstream numerical functions; no dataset or plotting imports.
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != "80dd21b75a6bca6b183db15bba3da0f14c4a53d0fcc102d602d0068dc92c309c":
        raise ValueError("Expected unmodified v26.5.0 landmarks.py")
    tree = ast.parse(raw)
    builder = next(n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == "LandmarksBuilder1010")
    names = {"_sort_line_points", "_intersect_mesh_with_triangle", "_estimate_cranial_vertex_by_height",
             "_estimate_cranial_vertex_from_lines"}
    functions = [n for n in tree.body + builder.body if isinstance(n, ast.FunctionDef) and n.name in names]
    scope = dict(np=np, vtk=vtk, vnp=vnp)
    exec(compile(ast.Module(body=functions, type_ignores=[]), str(path), "exec"), scope)
    return scope


def compare(path):
    upstream = geometry_functions(path)
    sphere = vtk.vtkSphereSource()
    sphere.SetRadius(50)
    sphere.SetThetaResolution(64)
    sphere.SetPhiResolution(65)  # both poles and an equatorial ring
    sphere.Update()
    mesh = sphere.GetOutput()
    vertices = vnp.vtk_to_numpy(mesh.GetPoints().GetData()).astype(float)
    faces = vnp.vtk_to_numpy(mesh.GetPolys().GetConnectivityArray()).reshape(-1, 3)
    indices = [np.argmin(vertices[:,0]), np.argmax(vertices[:,0]), np.argmax(vertices[:,1]),
               np.argmin(vertices[:,1]), np.argmax(vertices[:,2])]
    anchors = vertices[indices[:4]]
    apex = vertices[indices[4]]
    closed = diagnose(vertices, faces, indices[:4], indices[4:])
    assert closed["balance_status"] == "unresolved section topology"
    selected = diagnose(vertices, faces, indices[:4], indices[4:], superior=[0, 0, 1])
    assert selected["balance_status"] == "unique among tested candidates"
    print("Cued closed residuals (mm):", selected["candidates"][0]["residual_mm"])
    # Explicit superior half of this generated mesh only; retain original vertices and faces.
    cap = faces[np.min(vertices[faces, 2], axis=1) >= -1e-8]
    upper = diagnose(vertices, cap, indices[:4], indices[4:])
    assert upper["balance_status"] == "unique among tested candidates"
    print("Closed:", closed["balance_status"], "superior half residuals (mm):",
          upper["candidates"][0]["residual_mm"])

    state = SimpleNamespace(vtk_mesh=mesh, landmarks_mm=xr.DataArray(
        anchors, dims=["label", "xyz"], coords={"label":["LPA","RPA","Nz","Iz"]}))
    state._estimate_cranial_vertex_by_height = lambda: upstream["_estimate_cranial_vertex_by_height"](state)
    cz = upstream["_estimate_cranial_vertex_from_lines"](state)
    cut = upstream["_intersect_mesh_with_triangle"]
    for _ in range(5):  # Same order and fractions as the upstream build's Cz refinement.
        for a, b in ((0,1), (2,3)):
            points, _, idx = cut(mesh, anchors[a], cz, anchors[b], select=[.5])
            cz = points[idx[0]]
    print("Refined Cz to known apex (mm):", np.linalg.norm(cz-apex))
    # Fractions are multiples of 1/64, exactly corresponding to meridian vertices.
    fractions = [.25, .5, .75]
    for a, b in ((0,1), (2,3)):
        points, _, idx = cut(mesh, anchors[a], apex, anchors[b], select=fractions)
        angles = np.pi * np.asarray(fractions)[:, None]
        expected = np.cos(angles)*anchors[a] + np.sin(angles)*apex
        errors = np.linalg.norm(points[idx]-expected, axis=1)
        print(("LR" if a == 0 else "NI"), "fixed superior meridian fraction errors (mm):", errors)
        print("All three within 0.6 mm:", bool(max(errors) < 0.6))
    assert np.linalg.norm(cz-apex) < 1.0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("landmarks_py", type=Path)
    compare(parser.parse_args().landmarks_py)
