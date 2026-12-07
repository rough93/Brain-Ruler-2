import unittest

import numpy as np

from measure import measure
from synthetic_eeg import MARKS, reference_sites
from viewer import nested_head_surfaces


class SyntheticSites(unittest.TestCase):
    def setUp(self):
        (self.vertices, _), self.faces = nested_head_surfaces()

    def compute(self, marks=MARKS, frame="synthetic RAS+ mm"):
        return reference_sites(self.vertices, self.faces, marks, frame=frame)

    def test_independent_polygonal_meridian_oracle(self):
        sites = self.compute()
        repeat = self.compute()
        self.assertEqual(set(sites), {"Fpz", "Fz", "Pz", "Oz", "C3", "C4"})
        for label, radius, axis, sign, fraction in (
            ("Fpz", 88, 1, 1, .1), ("Fz", 88, 1, 1, .3),
            ("Pz", 88, 1, -1, .3), ("Oz", 88, 1, -1, .1),
            ("C3", 72, 0, -1, .3), ("C4", 72, 0, 1, .3),
        ):
            # Independent 2D construction from the fixture's five 18-degree
            # chords per quadrant. Reflect about the apex for opposite sites.
            theta = np.deg2rad(np.arange(0, 91, 18))
            quadrant = np.column_stack((radius*np.cos(theta), 104*np.sin(theta)))
            lengths = np.linalg.norm(np.diff(quadrant, axis=0), axis=1)
            remaining = 2*fraction*sum(lengths)
            for a, b, length in zip(quadrant, quadrant[1:], lengths):
                if remaining <= length:
                    radial, z = a+(b-a)*(remaining/length)
                    break
                remaining -= length
            expected = np.zeros(3)
            expected[axis], expected[2] = sign*radial, z
            np.testing.assert_allclose(sites[label], expected, atol=1e-9, rtol=0)
            np.testing.assert_array_equal(repeat[label], sites[label])
            self.assertLess(measure(sites[label], self.vertices[self.faces], np.eye(4))["distance_mm"], 1e-9)

    def test_reject_bad_landmarks_or_frame(self):
        for marks in ({}, dict(MARKS, LPA=MARKS["RPA"]), dict(MARKS, Nz=(0, 0, 0))):
            with self.assertRaises(ValueError):
                self.compute(marks)
        with self.assertRaises(ValueError):
            self.compute(frame="LPS")
        self.vertices = np.vstack((self.vertices, MARKS["Nz"]))
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            self.compute()
