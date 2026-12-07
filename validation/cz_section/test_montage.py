import unittest

import numpy as np
from scipy.spatial.transform import Rotation

from measurement.synthetic_eeg import reference_sites, MARKS
from .test_adaptive import inputs
from .montage import candidate_montage, _samples


class CandidateTests(unittest.TestCase):
    def test_classical_sites_and_pose(self):
        labels = set("Fp1 Fp2 F7 F3 Fz F4 F8 T7 C3 Cz C4 T8 P7 P3 Pz P4 P8 O1 O2".split())
        rot = Rotation.from_rotvec([.9,-.7,.3]).as_matrix()
        def pose(x):
            return np.asarray(x) @ rot.T + [12,-28,36]
        for asymmetric in (False, True):
            d = inputs(asymmetric)
            result = candidate_montage(**d)
            self.assertEqual(set(result.sites_mm), labels)
            self.assertEqual(set(result.anchors_mm), {"Fpz","Oz"})
            points = result.sites_mm | result.anchors_mm
            if not asymmetric:
                other = reference_sites(d["vertices"], d["faces"], MARKS, frame="synthetic RAS+ mm")
                for name, point in points.items():
                    np.testing.assert_allclose(point, other[name], atol=1e-8, rtol=0)
            d.update(vertices=pose(d["vertices"]), seeds_mm=pose(d["seeds_mm"]),
                     landmarks={k:pose(v) for k,v in d["landmarks"].items()}, ras_axes=rot.T)
            rotated = candidate_montage(**d)
            for name, point in (rotated.sites_mm | rotated.anchors_mm).items():
                np.testing.assert_allclose(point, pose(points[name]), atol=1e-8, rtol=0)

    def test_coverage_and_wrong_side(self):
        d = inputs()
        # Remove evidence on the front-left peripheral band only.
        centers = d["vertices"][d["faces"]].mean(axis=1)
        d["eligible_faces"] &= ~((centers[:,0] < -15) & (centers[:,1] > 15)
                                 & (centers[:,2] > 0) & (centers[:,2] < 40))
        with self.assertRaisesRegex(ValueError,"uncertified"):
            candidate_montage(**d)
        d = inputs()
        marks = d["landmarks"]
        marks["LPA"],marks["RPA"] = marks["RPA"],marks["LPA"]
        with self.assertRaisesRegex(ValueError,"order"):
            candidate_montage(**d)

    def test_intermediate_membership(self):
        curve = np.array([[0.,0,0],[1,0,0],[2,0,0]])
        for path, via, message in ((curve,[1,0,.1],"missing"),
                                   (curve,[.1,0,0],"order"),
                                   (np.vstack((curve,curve[::-1]+[0,1e-5,0])),[1,0,0],"ambiguous")):
            with self.assertRaisesRegex(ValueError,message):
                _samples(path,via,[.25,.75],1e-4)
