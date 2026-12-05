"""Offline labelled-placement comparator on generated spheres only."""
import argparse
import ast
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import nibabel as nib
import numpy as np
import vtk
from vtk.util import numpy_support as vnp

from measurement.native_surface import load_surfaces
from measurement.registered_montage import read_montage
from measurement.upper_section import upper_section


def upstream_cut(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != "80dd21b75a6bca6b183db15bba3da0f14c4a53d0fcc102d602d0068dc92c309c":
        raise ValueError("Expected Cedalion v26.5.0 landmarks.py")
    names = {"_sort_line_points", "_intersect_mesh_with_triangle"}
    functions = [node for node in ast.parse(raw).body if isinstance(node, ast.FunctionDef) and node.name in names]
    scope = dict(np=np, vtk=vtk, vnp=vnp)
    exec(compile(ast.Module(body=functions,type_ignores=[]),str(path),"exec"),scope)
    return scope["_intersect_mesh_with_triangle"]


def compare(path, radius):
    cut = upstream_cut(path)
    source = vtk.vtkSphereSource()
    source.SetRadius(radius)
    source.SetThetaResolution(40)
    source.SetPhiResolution(101)
    source.Update()
    mesh = source.GetOutput()
    vertices = vnp.vtk_to_numpy(mesh.GetPoints().GetData()).astype(float)
    faces = vnp.vtk_to_numpy(mesh.GetPolys().GetConnectivityArray()).reshape(-1,3)
    apex = vertices[vertices[:,2].argmax()]
    def sampled(a, b, fractions):
        samples, _, indices = cut(mesh, a, apex, b, select=fractions)
        return samples[indices]

    controls = []
    for start_axis, labels, fractions in [
        ([0,1,0], ("Fpz","Fz","Pz","Oz"), [.1,.3,.7,.9]),
        ([-1,0,0], ("C3","C4"), [.3,.7]),
    ]:
        start = (vertices @ start_axis).argmax()
        end = (vertices @ start_axis).argmin()
        a,b = vertices[[start,end]]
        curve = upper_section(vertices,faces,start,end,plane_normal=np.cross(a,apex),superior=[0,0,1])
        arc = np.r_[0,np.cumsum(np.linalg.norm(np.diff(curve,axis=0),axis=1))]
        on_mesh = np.column_stack([np.interp(np.array(fractions)*arc[-1],arc,xyz) for xyz in curve.T])
        if labels[0] == "C3":
            # Replay upstream T7/T8 intermediates before central labels.
            a,b = sampled(a,b,[.1,.9])
            upstream = sampled(a,b,[2/8,6/8])
        else:
            upstream = sampled(a,b,fractions)
        for label,f,point,other in zip(labels,fractions,on_mesh,upstream):
            truth = radius*(np.cos(np.pi*f)*np.array(start_axis)+np.sin(np.pi*f)*np.array([0,0,1]))
            errors = np.linalg.norm(np.array([point,other])-truth,axis=1)
            xs = np.array([point[0],other[0]])
            if label == "C3" and not np.all(xs < 0) or label == "C4" and not np.all(xs > 0):
                raise AssertionError((label,"reversed side"))
            if errors[0] > .001 or errors[1] > 1.5:
                raise AssertionError((label,errors))
            controls.append((label,point,other,errors))

    with TemporaryDirectory() as tmp:
        d = Path(tmp)
        affine = np.diag([5.,5.,5.,1.])
        affine[:3,3] = -75
        img = nib.Nifti1Image(np.zeros((31,31,31),np.uint8),affine)
        img.header.set_xyzt_units("mm")
        ref = d/"generated.nii"
        nib.save(img,ref)
        digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
        paths = []
        for role,scale in (("scalp",1),("pial",.8)):
            p = d/(role+".npz")
            np.savez(p,vertices=scale*vertices,faces=faces,role=role,space="NIfTI-RAS+-mm",
                     xform_code=2,reference_sha256=digest(ref))
            paths.append(p)
        session = load_surfaces(ref,*paths)
        for index,method in [(1,"ordered section"),(2,"upstream spline")]:
            entries = [dict(label=row[0],xyz_mm=row[index].tolist(),position_uncertainty_mm=.001,
                            side={"C3":"left","C4":"right"}.get(row[0],"midline")) for row in controls]
            document = dict(space="NIfTI-RAS+-mm",reference_sha256=digest(ref),xform_code=2,
                            registration_provenance="Generated sphere; identity synthetic frame; "+method,
                            midsagittal_plane=dict(point_mm=[0,0,0],right_unit_normal=[1,0,0]),electrodes=entries)
            p = d/"montage.json"
            p.write_text(json.dumps(document))
            records = read_montage(p,session,*map(digest,paths))
            if index == 1 and not all(row["valid"] for row in records):
                raise AssertionError(records)
            if index == 1:
                entries[-1]["side"] = "left"
                p.write_text(json.dumps(document))
                swapped = read_montage(p,session,*map(digest,paths))
                if swapped[-1]["valid"] or "side inconsistent" not in swapped[-1]["reason"]:
                    raise AssertionError("Expected swapped C4 laterality rejection")
            print(radius,method,[(r["label"],round(float(c[3][index-1]),4),r["reason"] or "accepted")
                                 for r,c in zip(records,controls)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("landmarks_py",type=Path)
    args = parser.parse_args()
    for radius in (50,65):
        compare(args.landmarks_py,radius)
