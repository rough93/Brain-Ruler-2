import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

from measure import measure


class Geometry(unittest.TestCase):
    face = np.array([[0, 0, 0], [4, 0, 0], [0, 4, 0]])
    identity = np.eye(4)

    def test_edge_vertex_contact(self):
        for query, closest, distance in [([3, 3, 1], [2, 2, 0], np.sqrt(3)),
                                          ([-1, -2, 0], [0, 0, 0], np.sqrt(5)),
                                          ([1, 1, 0], [1, 1, 0], 0)]:
            result = measure(query, [self.face], self.identity)
            np.testing.assert_allclose(result["closest_point_mm"], closest)
            self.assertAlmostEqual(result["distance_mm"], distance)

    def test_concave_fold(self):
        # V-shaped trench. A hull spanning the lips would give distance 1.
        faces = []
        for x in [-2, 2]:
            a, b = [0, -2, 0], [0, 2, 0]
            c, d = [x, -2, 2], [x, 2, 2]
            faces.extend([[a, b, c], [b, d, c]])
        result = measure([0, 0, 3], faces, self.identity)
        self.assertAlmostEqual(result["distance_mm"], 3 / np.sqrt(2))
        self.assertEqual(result["triangle_index"], 1)
        self.assertEqual(result, measure([0, 0, 3], faces, self.identity))

    def test_invalid(self):
        for point, target, affine in [([0]*3, [], self.identity),
                                      ([np.nan]*3, [self.face], self.identity),
                                      ([0]*3, [self.face], np.zeros((4, 4))),
                                      ([0]*3, [np.zeros((3, 3))], self.identity)]:
            with self.assertRaises(ValueError):
                measure(point, target, affine)

    def test_cli_both_directions(self):
        affine = [[0,-3,0,10],[2,0,0,20],[0,0,-4,30],[0,0,0,1]]
        scene = dict(affine=affine, scalp=[(self.face+[0,0,2]).tolist()],
                     cortex=[self.face.tolist()])
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder, "synthetic.json")
            path.write_text(json.dumps(scene))
            for source, target, k, world_z in [("scalp","cortex",2,30),
                                                ("cortex","scalp",0,22)]:
                command = [sys.executable, str(Path(__file__).with_name("measure.py")),
                           str(path), "--from", source, "--point", "1", "1", str(k)]
                output = json.loads(subprocess.check_output(command))
                self.assertEqual(output, dict(source=source, target=target,
                                 distance_mm=8, closest_point_mm=[7,22,world_z],
                                 triangle_index=0))
            scene["scalp"] = []
            path.write_text(json.dumps(scene))
            invalid = subprocess.run(command, capture_output=True, text=True)
            self.assertEqual(invalid.returncode, 2)
            self.assertIn("target must contain", invalid.stderr)
