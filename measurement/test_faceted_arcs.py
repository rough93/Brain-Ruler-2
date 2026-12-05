import unittest
from itertools import product

import numpy as np
from faceted_arcs import faceted_route


class ClosedRoute(unittest.TestCase):
    def setUp(self):
        self.v = np.array([[-60,0,0],[90,0,0],[0,-70,0],[0,80,0],[0,0,-40],[0,0,120]])
        self.f = np.array(list(product((0,1),(2,3),(4,5))))
        self.names = ["left preauricular","right preauricular","inion","nasion","Cz"]
        self.landmarks = dict(zip(self.names, self.v[[0,1,2,3,5]]))
        self.target = np.array([30., 80/3, 40.])

    def test_four_origins_against_flat_face_ruler(self):
        # Target is the centroid of the (+,+,+) face. Each junction bisects
        # the appropriate sloping edge. Opposite-side tracks cross the apex.
        for i, name in enumerate(self.names[:4]):
            a, b = faceted_route(self.v, self.f[::-1, ::-1], self.landmarks, name, self.target)
            junction = [45,0,60] if i < 2 else [0,40,60]
            half_edge = 75 if i < 2 else np.hypot(40,60)
            extra = {0: np.hypot(60,120), 2: np.hypot(70,120)}.get(i, 0)
            self.assertAlmostEqual(a.length_cm, (half_edge + extra)/10)
            self.assertAlmostEqual(b.length_cm, np.linalg.norm(self.target-junction)/10)
            np.testing.assert_array_equal(a.points_mm[0], self.v[i])
            np.testing.assert_allclose(a.points_mm[-1], junction)
            np.testing.assert_array_equal(a.points_mm[-1], b.points_mm[0])
            np.testing.assert_array_equal(b.points_mm[-1], [30,80/3,40])

    def test_rejects_unsupported_routes(self):
        for faces, target, landmarks in [
            (self.f[:-1], self.target, self.landmarks),
            (np.vstack([self.f[:-1], self.f[0]]), self.target, self.landmarks),
            (self.f, [0,0,-40], self.landmarks),
            (self.f, [0,0,120], self.landmarks),
            (self.f, self.target, dict(self.landmarks, nasion=self.v[0]))]:
            with self.assertRaises(ValueError):
                faceted_route(self.v, faces, landmarks, "nasion", target)
