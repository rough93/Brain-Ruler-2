import unittest

import numpy as np

from synthetic_arcs import AXES, directed_arcs


class SyntheticArcs(unittest.TestCase):
    def setUp(self):
        self.landmarks = {name: np.multiply(axis, 100) for name, axis in AXES.items()}
        self.target = np.full(3, 100 / np.sqrt(3))

    def test_origins(self):
        cases = [("left preauricular", "right preauricular", "nasion", 3),
                 ("right preauricular", "left preauricular", "nasion", 1),
                 ("nasion", "inion", "right preauricular", 1),
                 ("inion", "nasion", "right preauricular", 3)]
        fixed = self.target.copy()
        for origin, opposite, side, quarters in cases:
            first, second = directed_arcs(origin, self.landmarks, self.target, 100)
            self.assertEqual(first.direction, f"{origin} to junction toward {opposite}")
            self.assertEqual(second.direction, f"junction to target toward {side}")
            self.assertAlmostEqual(first.length_cm, 10 * quarters * np.pi / 4)
            self.assertAlmostEqual(second.length_cm, 10 * np.arcsin(1 / np.sqrt(3)))
            np.testing.assert_allclose(first.points_mm[0], self.landmarks[origin])
            np.testing.assert_allclose(first.points_mm[-1], second.points_mm[0])
            np.testing.assert_allclose(second.points_mm[-1], fixed)
            for arc in (first, second):
                np.testing.assert_allclose(np.linalg.norm(arc.points_mm, axis=1), 100)
        np.testing.assert_array_equal(self.target, fixed)

    def test_coincident_and_invalid(self):
        args = ("nasion", self.landmarks, [0, 0, 100], 100)
        second = directed_arcs(*args)[1]
        self.assertEqual(second.length_cm, 0)
        self.assertIn("coincident", second.direction)
        for i, value in [(0, "Cz"), (1, {}), (1, dict(self.landmarks, Cz=[0, 0, 90])),
                         (2, [0, 100, 0]), (2, [1, 1, 1]), (3, 0)]:
            invalid = list(args)
            invalid[i] = value
            with self.assertRaises(ValueError):
                directed_arcs(*invalid)

    def test_live_fixture_switch_and_clear(self):
        import tkinter as tk
        from arc_demo import ArcDemo

        try:
            root = tk.Tk()
        except tk.TclError as error:
            self.skipTest(str(error))
        self.addCleanup(root.destroy)
        demo = ArcDemo(root)
        root.update()
        fixed = demo.target.copy()
        for i, name in enumerate(demo.origins):
            demo.selector.current(i)
            demo.selector.event_generate("<<ComboboxSelected>>")
            root.update()
            first, second = [demo.map.coords(item) for item in demo.map.find_withtag("leg")]
            np.testing.assert_allclose(first[:2], demo.project(demo.landmarks[name]))
            self.assertEqual(first[-2:], second[:2])
            np.testing.assert_allclose(second[-2:], demo.project(fixed))
            self.assertEqual(demo.details.get().count(" cm"), 2)
            np.testing.assert_array_equal(demo.target, fixed)
        del demo.landmarks["inion"]
        demo.draw()
        self.assertFalse(demo.map.find_withtag("leg"))
        self.assertIn("Route unavailable", demo.details.get())
