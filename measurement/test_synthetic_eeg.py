import unittest

import numpy as np

from measure import measure
from synthetic_eeg import MARKS, peripheral_arc, reference_sites
from viewer import nested_head_surfaces


class SyntheticSites(unittest.TestCase):
    def setUp(self):
        (self.vertices, _), self.faces = nested_head_surfaces()

    def compute(self, marks=MARKS, frame="synthetic RAS+ mm"):
        return reference_sites(self.vertices, self.faces, marks, frame=frame)

    def test_independent_polygonal_meridian_oracle(self):
        sites = self.compute()
        repeat = self.compute()
        self.assertEqual(set(sites), set("Fpz Fz Pz Oz C3 C4 T7 T8 Fp1 F7 P7 O1 Fp2 F8 P8 O2".split()))
        for label, radius, axis, sign, fraction in (
            ("Fpz", 88, 1, 1, .1), ("Fz", 88, 1, 1, .3),
            ("Pz", 88, 1, -1, .3), ("Oz", 88, 1, -1, .1),
            ("T7", 72, 0, -1, .1), ("T8", 72, 0, 1, .1),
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

    def test_peripheral_frustum_oracle(self):
        # Each side crosses eight planar trapezoids of the 0..18 degree band.
        # Solve z=z_front+slope*x along its nine generator edges analytically.
        sites = self.compute()
        for side, labels in ((-1, ("Fp1", "F7", "P7", "O1")), (1, ("Fp2", "F8", "P8", "O2"))):
            angle = np.arange(9)*np.pi/8
            base = np.column_stack((side*72*np.sin(angle), 88*np.cos(angle), np.zeros(9)))
            top = base*np.cos(np.pi/10)
            top[:, 2] = 104*np.sin(np.pi/10)
            delta = top-base
            front_z = sites["Fpz"][2]
            foot = sites["T7" if side == -1 else "T8"]
            slope = (foot[2]-front_z)/foot[0]
            t = (front_z+slope*base[:, 0])/(delta[:, 2]-slope*delta[:, 0])
            self.assertTrue(np.all((0 < t) & (t < 1)))
            corners = base+t[:, None]*delta
            lengths = np.r_[0., np.cumsum(np.linalg.norm(np.diff(corners, axis=0), axis=1))]
            for label, fraction in zip(labels, (.1, .3, .7, .9)):
                expected = [np.interp(fraction*lengths[-1], lengths, coord) for coord in corners.T]
                np.testing.assert_allclose(sites[label], expected, atol=1e-9, rtol=0)
                self.assertGreater(side*sites[label][0], 0)
                self.assertLess(measure(sites[label], self.vertices[self.faces], np.eye(4))["distance_mm"], 1e-9)
                np.testing.assert_array_equal(sites[label], self.compute()[label])

    def test_wrong_branch_and_asymmetric_fixture(self):
        sites = self.compute()
        with self.assertRaisesRegex(ValueError, "side"):
            peripheral_arc(self.vertices, np.asarray(self.faces), sites["Fpz"], sites["Oz"], sites["T8"], -1)
        # Two geometrically coincident edges with separate vertex IDs cannot identify a foot.
        n = len(self.vertices)
        duplicate = np.vstack((self.vertices, self.vertices))
        faces = np.asarray(self.faces)
        with self.assertRaisesRegex(ValueError, "ambiguous peripheral foot"):
            peripheral_arc(duplicate, np.vstack((faces, faces+n)), sites["Fpz"], sites["Oz"], sites["T7"], -1)
        # Preserve all four equatorial marks and the apex, stretch only the left upper arc.
        mask = (self.vertices[:, 0] < -1) & (self.vertices[:, 2] > 1)
        self.vertices[mask, 0] *= 1.15
        with self.assertRaisesRegex(ValueError, "midpoints"):
            self.compute()

    def test_reject_bad_landmarks_or_frame(self):
        for marks in ({}, dict(MARKS, LPA=MARKS["RPA"]), dict(MARKS, Nz=(0, 0, 0))):
            with self.assertRaises(ValueError):
                self.compute(marks)
        with self.assertRaises(ValueError):
            self.compute(frame="LPS")
        self.vertices = np.vstack((self.vertices, MARKS["Nz"]))
        with self.assertRaisesRegex(ValueError, "ambiguous"):
            self.compute()
