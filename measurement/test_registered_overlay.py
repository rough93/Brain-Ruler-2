import csv
import io
import json
import tempfile
from pathlib import Path
import tkinter as tk
import unittest

import numpy as np

from registered_montage import write_records
from native_3d import display_scalp
from viewer import SurfaceWindow, synthetic_montage, nested_head_surfaces


class RegisteredOverlayTests(unittest.TestCase):
    def test_display_budget(self):
        (v,_),f = nested_head_surfaces()
        tri = v[f]
        from scipy.spatial import ConvexHull
        rng = np.random.default_rng(7)
        v = rng.normal(size=(4000,3))
        v /= np.linalg.norm(v,axis=1)[:,None]
        dense = v[ConvexHull(v).simplices]
        self.assertLessEqual(len(display_scalp(dense)),5000)
        self.assertIs(display_scalp(tri),tri)

    def test_accepted_hidden_and_invalidated(self):
        try:
            root = tk.Tk()
        except tk.TclError as error:
            self.skipTest(str(error))
        self.addCleanup(root.destroy)
        native = SurfaceWindow(root)
        native.example(head=True)
        native.montage_button.invoke()
        window = native.montage
        _, digest, code = native.session
        doc = synthetic_montage(digest,code)
        doc["midsagittal_plane"]["point_mm"] = [0,0,0]
        label = "=Électrode Ω"
        doc["electrodes"][0]["label"] = label
        for row,z in zip(doc["electrodes"],(104,110)):
            row["xyz_mm"] = [0,0,z]
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"input.json"
            path.write_text(json.dumps(doc))
            window.load(path)
            window.overlay_button.invoke()
            root.update()
            overlay = window.overlay
            self.assertEqual(set(overlay.sites),{label})
            self.assertEqual(window.table.set(window.table.get_children()[0],"Electrode"),label)
            stream = io.StringIO()
            write_records(stream, window.records)
            exported = next(csv.DictReader(io.StringIO(stream.getvalue())))
            self.assertEqual(exported["label"], "'" + json.dumps(label)[1:-1])
            for pitch,n in ((-np.pi/2,1),(np.pi/2,0)):
                overlay.pitch = pitch
                overlay.draw()
                self.assertEqual(len(overlay.canvas.find_withtag("site")),n)
                if n:
                    self.assertEqual(overlay.canvas.itemcget(overlay.canvas.find_withtag("site-label")[0],"text"),label)
                np.testing.assert_array_equal(overlay.sites[label],[0,0,104])
            path.write_text("{}")
            window.load(path)
            self.assertFalse(overlay.root.winfo_exists())
            self.assertTrue(window.overlay_button.instate(["disabled"]))
            path.write_text(json.dumps(doc))
            window.load(path)
            window.overlay_button.invoke()
            overlay = window.overlay
            native.example()
            self.assertFalse(overlay.root.winfo_exists())

    def test_inset_site_keeps_input_xyz_at_oblique_angle(self):
        try:
            root = tk.Tk()
        except tk.TclError as error:
            self.skipTest(str(error))
        self.addCleanup(root.destroy)
        native = SurfaceWindow(root)
        native.example()
        native.open_montage()
        window = native.montage
        _, digest, code = native.session
        doc = synthetic_montage(digest, code)
        surface_point = np.array(doc["electrodes"][0]["xyz_mm"])
        original = surface_point - 0.9e-6*np.array([0., -.6, .8])
        doc["electrodes"][0]["xyz_mm"] = original.tolist()
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"inset.json"
            path.write_text(json.dumps(doc))
            window.load(path)
        window.overlay_button.invoke()
        overlay = window.overlay
        root.update()
        overlay.yaw = overlay.pitch = 0.
        overlay.draw()
        self.assertFalse(overlay.site_visible(original))
        np.testing.assert_allclose(overlay.source_witnesses["Synthetic A"], surface_point, atol=1e-12, rtol=0)
        items = overlay.canvas.find_withtag("site")
        self.assertEqual(len(items), 1)
        x1,y1,x2,y2 = overlay.canvas.coords(items[0])
        np.testing.assert_allclose([(x1+x2)/2,(y1+y2)/2], overlay.project(original), atol=1e-10, rtol=0)
        np.testing.assert_array_equal(overlay.sites["Synthetic A"], original)
