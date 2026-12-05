import unittest

import numpy as np

from examples.audit_ernie_landmarks import outer_distance


class OuterFaces(unittest.TestCase):
    def test_hidden_cavity_and_other_tissue(self):
        labels = np.zeros((10, 8, 6), int)
        labels[1:9, 1:7, 1:5] = 5
        labels[3:7, 2:6, 2:4] = 0
        # Query lies on a cavity wall. The first exterior skin is farther away.
        for axis, centre in enumerate((4.5, 3.5, 2.5)):
            point = np.array([4.5, 3.5, 2.5])
            point[axis] = 2.5
            self.assertAlmostEqual(outer_distance(labels, point, axis, -1), 2)
            self.assertAlmostEqual(outer_distance(labels, point, axis, 1), 2*centre-3)
        labels[1, :, :] = 7
        with self.assertRaisesRegex(ValueError, "no externally visible"):
            outer_distance(labels, point, 0, -1)
