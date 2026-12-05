import unittest

import numpy as np

from examples.cz_balance import diagnose


class CapBalance(unittest.TestCase):
    def setUp(self):
        self.vertices = np.array([[-50,0,0],[50,0,0],[0,50,0],[0,-50,0],[0,0,50]], float)
        self.faces = [[0,2,4],[2,1,4],[1,3,4],[3,0,4]]

    def run_probe(self):
        return diagnose(self.vertices, self.faces, [0,1,2,3], [4])

    def test_symmetric(self):
        r = self.run_probe()
        np.testing.assert_allclose(r["candidates"][0]["residual_mm"], [0,0])
        self.assertEqual(r["balance_status"], "unique among tested candidates")

    def test_asymmetric(self):
        self.vertices[4,0] = 10
        r = self.run_probe()
        self.assertEqual(r["balance_status"], "no balanced candidate")
        np.testing.assert_allclose(r["candidates"][0]["residual_mm"],
                                   [np.hypot(60,50)-np.hypot(40,50), 0], atol=1e-10)

    def test_closed_sections(self):
        self.vertices = np.vstack((self.vertices, [0,0,-50]))
        self.faces += [[a,b,5] for a,b,_ in self.faces]
        self.assertEqual(self.run_probe()["balance_status"], "unresolved section topology")

    def test_search_among_two_candidates_with_interior_cuts(self):
        # Split the north-east face at its centroid, leaving the geometry fixed.
        self.vertices = np.vstack((self.vertices, self.vertices[[2,1,4]].mean(axis=0)))
        self.faces[1:2] = [[2,1,5], [1,4,5], [4,2,5]]
        r = diagnose(self.vertices, self.faces, [0,1,2,3], [5,4])
        self.assertEqual(r["balance_status"], "unique among tested candidates")
        self.assertGreater(max(map(abs, r["candidates"][0]["residual_mm"])), 1)
        self.assertEqual(r["candidates"][1]["residual_mm"], [0, 0])
