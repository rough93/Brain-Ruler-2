import tkinter as tk
import unittest
import numpy as np

from native_3d import Native3D


class Wireframe(unittest.TestCase):
    def test_nested_head_shapes_bound_canvas_work(self):
        try:
            root = tk.Tk()
        except tk.TclError as error:
            self.skipTest(str(error))
        self.addCleanup(root.destroy)
        latitude = np.linspace(-1.55, 1.55, 151)[:, None]
        longitude = np.linspace(0, 2*np.pi, 201)
        grid = np.stack(np.broadcast_arrays(np.cos(latitude)*np.cos(longitude),
                                             np.cos(latitude)*np.sin(longitude),
                                             np.sin(latitude)), axis=-1)
        a, b = grid[:-1,:-1], grid[1:,:-1]
        c, d = grid[1:,1:], grid[:-1,1:]
        triangles = np.stack((a,b,c,a,c,d), axis=-2).reshape(-1,3,3)
        view = Native3D(root, {"scalp": triangles*[80,95,110], "pial": triangles*[65,78,90]})
        root.update()
        for role in ("scalp","pial"):
            self.assertTrue(0 < len(view.canvas.find_withtag(role)) <= 600)
        self.assertFalse(view.canvas.find_withtag("segment"))
