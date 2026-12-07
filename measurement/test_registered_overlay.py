import json
import tempfile
from pathlib import Path
import tkinter as tk
import unittest

import numpy as np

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
        for row,z in zip(doc["electrodes"],(104,110)):
            row["xyz_mm"] = [0,0,z]
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"input.json"
            path.write_text(json.dumps(doc))
            window.load(path)
            window.overlay_button.invoke()
            root.update()
            overlay = window.overlay
            self.assertEqual(set(overlay.sites),{"Synthetic A"})
            for pitch,n in ((-np.pi/2,1),(np.pi/2,0)):
                overlay.pitch = pitch
                overlay.draw()
                self.assertEqual(len(overlay.canvas.find_withtag("site")),n)
                np.testing.assert_array_equal(overlay.sites["Synthetic A"],[0,0,104])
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
