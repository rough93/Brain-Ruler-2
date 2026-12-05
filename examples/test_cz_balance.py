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

    def test_closed_superior_selection(self):
        v = np.vstack((self.vertices, [0,0,-50]))
        f = np.array(self.faces + [[a,b,5] for a,b,_ in self.faces])
        def result(vertices=v, faces=f, anchors=(0,1,2,3), top=4, cue=(0,0,1)):
            return diagnose(vertices, faces, anchors, [top], superior=cue)["candidates"][0]
        self.assertEqual(result()["residual_mm"], [0,0])
        shifted = v.copy()
        shifted[4, 0] = 10
        forward = result(vertices=shifted)["residual_mm"]
        reverse = result(vertices=shifted, anchors=(1,0,3,2))["residual_mm"]
        np.testing.assert_allclose(forward, [np.hypot(60,50)-np.hypot(40,50), 0])
        np.testing.assert_allclose(reverse, -np.array(forward))
        self.assertIsNone(result(top=5)["residual_mm"])
        self.assertIsNone(result(cue=(0,1,1e-9))["residual_mm"])
        # Fold the second arc into the superior half-space.
        folded = v.copy()
        folded[5] = [0,0,25]
        self.assertIsNone(result(vertices=folded)["residual_mm"])
        separate = np.vstack((v, v+[200,0,0]))
        self.assertIsNone(result(vertices=separate, faces=np.vstack((f,f+6)), top=10)["residual_mm"])
        self.assertIsNone(result(vertices=np.vstack((v, v[0])), anchors=(6,1,2,3))["residual_mm"])
