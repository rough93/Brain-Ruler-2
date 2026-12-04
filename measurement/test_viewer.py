import unittest

import numpy as np

from viewer import slice_projection


class SliceProjection(unittest.TestCase):
    def test_both_directions_and_out_of_plane(self):
        outer = np.zeros((9, 9, 9), bool)
        inner = outer.copy()
        outer[1:8, 1:8, 1:8] = True
        inner[3:6, 3:6, 3:6] = True
        masks = {"head": outer, "brain": inner}
        affines = dict.fromkeys(masks, np.diag([2, 3, 4, 1]))
        cases = [("head", [.5, 4, 4], [2.5, 4, 4], 4),
                 ("brain", [2.5, 4, 4], [.5, 4, 4], 4),
                 ("head", [4, 4, .5], [4, 4, 2.5], 8)]
        for source, point, target, distance in cases:
            result, start, end, k, labels = slice_projection(masks, affines, source, point)
            np.testing.assert_allclose(start, np.multiply(point, [2, 3, 4]))
            np.testing.assert_allclose(end, target)
            self.assertEqual(result["distance_mm"], distance)
            self.assertEqual(k, int(point[2] + .5))
            self.assertEqual(labels[4, 4], 2 if k == 4 else 1)
        with self.assertRaisesRegex(ValueError, "source boundary"):
            slice_projection(masks, affines, "head", [4, 4, 4])
