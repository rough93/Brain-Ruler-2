import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import nibabel as nib
import numpy as np
from scipy.optimize import minimize


class NativeSurface(unittest.TestCase):
    def test_cli_and_independent_reference(self):
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)
            ref = folder / "ref.nii"
            affine = np.array([[0, -3, 0, 12], [2, 0, 0, -15], [0, 0, -4, 9], [0, 0, 0, 1.]])
            image = nib.Nifti1Image(np.zeros((9, 9, 9), np.uint8), affine)
            image.header.set_xyzt_units("mm")
            nib.save(image, ref)
            fields = dict(space="NIfTI-RAS+-mm", reference_sha256=hashlib.sha256(ref.read_bytes()).hexdigest(),
                          xform_code=2, faces=[[0, 1, 2]])
            vertices = {}
            command = [sys.executable, "-m", "measurement.native_surface", "--structural", str(ref)]
            for role, k in (("pial", 2), ("scalp", 4)):
                vertices[role] = nib.affines.apply_affine(affine, [[1, 1, k], [6, 1, k], [1, 5, k]])
                path = folder / (role + ".npz")
                np.savez(path, role=role, vertices=vertices[role], **fields)
                command.extend(["--" + role, str(path)])
            for source, target in (("scalp", "pial"), ("pial", "scalp")):
                point = vertices[source].mean(axis=0)
                args = command + ["--from", source, "--point-mm", *map(str, point)]
                output = subprocess.check_output(args, text=True)
                result = json.loads(output)
                a, b, c = vertices[target]
                def interpolate(uv):
                    return a + uv[0]*(b-a) + uv[1]*(c-a)
                ref_fit = minimize(lambda uv: np.sum((point-interpolate(uv))**2), [.2, .2],
                                   bounds=[(0, 1)]*2, constraints=[dict(type="ineq", fun=lambda uv: 1-sum(uv))])
                self.assertTrue(ref_fit.success)
                np.testing.assert_allclose(result["closest_point_mm"], interpolate(ref_fit.x), atol=1e-5)
                self.assertAlmostEqual(result["distance_mm"], 8)
            for change, error in ((dict(reference_sha256="other"), "reference_sha256"),
                                  (dict(xform_code=1), "xform_code"), (dict(space="unknown"), "space"),
                                  (dict(faces=[[0, 1, 7]]), "indices"),
                                  (dict(faces=[[1, 1, 2]]), "degenerate")):
                np.savez(folder / "pial.npz", role="pial", vertices=vertices["pial"], **(fields | change))
                run = subprocess.run(args, capture_output=True, text=True)
                self.assertNotEqual(run.returncode, 0)
                self.assertIn(error, run.stderr)


class NativeWindowTest(unittest.TestCase):
    def test_tilted_pair_and_atomic_rejection(self):
        import tkinter as tk
        from unittest.mock import patch
        from viewer import SurfaceWindow

        try:
            root = tk.Tk()
        except tk.TclError as error:
            self.skipTest(str(error))
        self.addCleanup(root.destroy)
        view = SurfaceWindow(root)
        root.update()
        with tempfile.TemporaryDirectory() as folder:
            ref, scalp, pial = [Path(folder)/n for n in ("ref.nii", "scalp.npz", "pial.npz")]
            affine = np.array([[2,0,0,10],[0,2.4,-2.4,-5],[0,1.8,3.2,3],[0,0,0,1.]])
            image = nib.Nifti1Image(np.zeros((9,9,9), np.uint8), affine)
            image.header.set_xyzt_units("mm")
            nib.save(image, ref)
            digest = hashlib.sha256(ref.read_bytes()).hexdigest()
            endpoints = {}
            for path, k in ((scalp,4),(pial,2)):
                coords = nib.affines.apply_affine(affine, [[1,1,k],[5,1,k],[1,5,k]])
                endpoints[path.stem] = coords.mean(axis=0)
                np.savez(path, role=path.stem, vertices=coords, faces=[[0,1,2]],
                         reference_sha256=digest, space="NIfTI-RAS+-mm", xform_code=2)
            with patch("viewer.filedialog.askopenfilename", side_effect=[ref,scalp,pial]):
                view.open()
            for role in ("pial","scalp"):
                view.source.set(role)
                view.point.set(" ".join(map(str,endpoints[role])))
                self.assertTrue(view.export_button.instate(["disabled"]))
                view.button.invoke()
                output = Path(folder) / "native.csv"
                with patch("viewer.filedialog.asksaveasfilename", return_value=str(output)):
                    view.export_button.invoke()
                with output.open(newline="") as stream:
                    row, = csv.DictReader(stream)
                target = "scalp" if role == "pial" else "pial"
                self.assertEqual(row["source_role"], role)
                self.assertEqual(row["target_role"], target)
                self.assertEqual(row["world_frame"], "NIfTI-RAS+-mm")
                self.assertEqual(row["xform_code"], "2")
                self.assertEqual(row["reference_sha256"], digest)
                self.assertEqual(row["projection_entered_x_mm"], "")
                self.assertEqual(row["projection_displacement_mm"], "")
                self.assertAlmostEqual(float(row["euclidean_distance_mm"]), 8)
                for prefix, mesh in (("source", role), ("target", target)):
                    raw = (Path(folder) / (mesh + ".npz")).read_bytes()
                    self.assertEqual(row[prefix + "_mesh_sha256"], hashlib.sha256(raw).hexdigest())
                    np.testing.assert_allclose([float(row[f"{prefix}_{a}_mm"]) for a in "xyz"], endpoints[mesh])
                self.assertIn("8.000000 mm", view.result.get())
                for xyz in endpoints.values():
                    self.assertIn(", ".join(f"{v:.6f}" for v in xyz), view.result.get())
            valid = view.export_row
            with patch("viewer.filedialog.askopenfilename", side_effect=[ref, ""]):
                view.open()
            self.assertIs(view.export_row, valid)
            self.assertTrue(view.load([ref, scalp, pial], "fresh session"))
            self.assertTrue(view.export_button.instate(["disabled"]))
            view.point.set(" ".join(map(str,endpoints["scalp"])))
            view.measure()
            self.assertIsNotNone(view.export_row)
            before = (view.session, view.files.get(), view.point.get())
            with np.load(pial) as data:
                fields = dict(data)
            np.savez(pial, **(fields | {"reference_sha256": "mismatch"}))
            with patch("viewer.filedialog.askopenfilename", side_effect=[ref,scalp,pial]), patch("viewer.messagebox.showerror") as error:
                view.open()
                error.assert_called_once()
            self.assertIs(view.session, before[0])
            self.assertEqual((view.files.get(), view.point.get()), before[1:])
            self.assertIsNone(view.export_row)
            self.assertTrue(view.export_button.instate(["disabled"]))
            view.point.set("0 0 0")
            view.button.invoke()
            self.assertIn("off the source", view.result.get())

    def test_sheared_plane_projection(self):
        from viewer import project_world, plane_names
        affine = np.array([[2,0,1,3],[0,3,0,5],[0,0,4,7],[0,0,0,1.]])
        points = nib.affines.apply_affine(affine, [[2,3,5],[4,3,1]])
        ijk, distances = project_world(points, np.linalg.inv(affine), 2, 3)
        np.testing.assert_allclose(distances, [8,-8])
        np.testing.assert_allclose(ijk, [[3,3,3],[3,3,3]])
        self.assertIn("Oblique", plane_names(affine)[0])

    def test_disconnected_projection_and_shared_edge(self):
        from native_surface import propose_source
        tri = np.array([[0.,0,0],[4,0,0],[0,4,0]])
        meshes = {"scalp": np.array([tri, tri+[0,0,4]])}
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            propose_source((meshes,None,None), "scalp", [1,1,2])
        meshes["scalp"][1] = [[4,0,0],[4,4,0],[0,4,0]]
        answer = propose_source((meshes,None,None), "scalp", [2,2,3])
        np.testing.assert_allclose(answer["closest_point_mm"], [2,2,0])

    def test_live_projection_requires_acceptance(self):
        import tkinter as tk
        from viewer import SurfaceWindow
        try:
            root = tk.Tk()
        except tk.TclError as error:
            self.skipTest(str(error))
        self.addCleanup(root.destroy)
        view = SurfaceWindow(root)
        view.example()
        surface_point = view.endpoints[0].copy()
        entered = " ".join(map(str,surface_point + [0,-.6,.8]))
        view.point.set(entered)
        view.preview.invoke()
        self.assertEqual(view.point.get(), entered)
        self.assertIsNone(view.endpoints)
        self.assertIn("1.000000 mm", view.proposal_text.get())
        view.source.set("pial")
        self.assertTrue(view.accept.instate(["disabled"]))
        view.source.set("scalp")
        view.preview.invoke()
        view.accept.invoke()
        np.testing.assert_allclose(view.endpoints[0], surface_point)
        row = view.export_row
        self.assertEqual(row["source_selection"], "accepted projection")
        self.assertAlmostEqual(row["projection_displacement_mm"], 1)
        np.testing.assert_allclose([row[f"projection_entered_{a}_mm"] for a in "xyz"],
                                   list(map(float, entered.split())))

        self.assertIn("8.000000 mm", view.result.get())
        self.assertIn("on plane · 0 mm", view.offsets.get())
        self.assertNotIn("-0.000 mm", view.offsets.get())

    def test_live_click_previews_selected_mesh(self):
        import os
        import tkinter as tk
        from viewer import SurfaceWindow

        try:
            root = tk.Tk()
        except tk.TclError as error:
            if os.getenv("BR2_REQUIRE_CLICK_TEST") == "1":
                raise
            self.skipTest(str(error))
        self.addCleanup(root.destroy)
        view = SurfaceWindow(root)
        view.example()
        root.update()
        for axis, role in enumerate(("scalp", "pial", "scalp")):
            view.source.set(role)
            view.plane.current(axis)
            view.change_plane()
            view.slice_index.set((15, 14, 9)[axis])
            view.render()
            x, y = 164, 123
            view.canvas.event_generate("<Button-1>", x=x, y=y)
            left, top = view.canvas.coords(view.canvas.find_all()[0])
            w, h = view.image.width(), view.image.height()
            u, v = [i for i in range(3) if i != axis]
            expected = np.empty(3)
            expected[axis] = (15, 14, 9)[axis]
            expected[u] = (x-left+.5)*view.background.shape[u]/w-.5
            expected[v] = (y-top+.5)*view.background.shape[v]/h-.5
            np.testing.assert_allclose(view.entered_xyz(), view.affine[:3,:3] @ expected + view.affine[:3,3])
            self.assertIn(f"Proposed {role}", view.proposal_text.get())
            self.assertIsNone(view.export_row)
            self.assertIsNone(view.endpoints)
            view.accept.invoke()
            self.assertAlmostEqual(view.export_row["euclidean_distance_mm"], 8)
            self.assertEqual(view.export_row["source_role"], role)
            self.assertEqual(view.export_row["source_selection"], "accepted projection")
        view.canvas.event_generate("<Button-1>", x=0, y=0)
        self.assertIsNone(view.export_row)
        self.assertTrue(view.accept.instate(["disabled"]))
