import unittest
from unittest.mock import patch
from types import SimpleNamespace

import numpy as np
from scipy.spatial.transform import Rotation

from .adaptive import adaptive_cz, _refine
from measurement.viewer import nested_head_surfaces
from measurement.route_phantom import phantom
from .test_section import fixture


def inputs(asym=False):
    v, f = phantom()[:2] if asym else (nested_head_surfaces()[0][0], nested_head_surfaces()[1])
    d = fixture(asym)
    return dict(vertices=v, faces=f, eligible_faces=np.ones(len(f), bool),
                seeds_mm=np.array([[0,0,104],[5,-5,104],[-5,5,104]]),
                **{k:d[k] for k in ("landmarks","ras_axes","mesh_frame","landmark_frame","resolution_mm")})


class AdaptiveTests(unittest.TestCase):
    def test_midpoints_and_pose(self):
        rot = Rotation.from_rotvec([.73,-.28,.81]).as_matrix()
        def pose(x):
            return np.asarray(x) @ rot.T + [17,-8,21]
        for asym, truth in ((False,[0,0,104]), (True,[3.449,0,103.870])):
            d = inputs(asym)
            for posed in (False, True):
                if posed:
                    d.update(vertices=pose(d["vertices"]), seeds_mm=pose(d["seeds_mm"]),
                             landmarks={k:pose(v) for k,v in d["landmarks"].items()}, ras_axes=rot.T)
                for run in adaptive_cz(**d):
                    np.testing.assert_allclose(run.point_mm, pose(truth) if posed else truth, atol=.001)
                    self.assertLessEqual(max(run.step_mm, *run.residuals_mm), 1e-4)

    def test_rejections(self):
        d = inputs()
        for changes in (dict(seeds_mm=np.zeros((3,3))), dict(max_iterations=1),
                        dict(landmark_frame="other"), dict(eligible_faces=~d["eligible_faces"]),
                        dict(faces=d["faces"][1:],eligible_faces=d["eligible_faces"][1:]),
                        dict(seeds_mm=d["seeds_mm"]+[50,0,0])):
            with self.subTest(keys=list(changes)), self.assertRaises(ValueError):
                adaptive_cz(**(d | changes))
        # Each start is independently stationary under this artificial midpoint map.
        with patch(__package__+".adaptive.match_section",
                   side_effect=lambda *args, via, **kwargs: SimpleNamespace(midpoint_mm=via)):
            with self.assertRaisesRegex(ValueError,"disagree"):
                adaptive_cz(**d)

    def test_stall_and_cycle(self):
        for move in (lambda pair,p: p+1 if pair[0]=="Nz" else p-1,
                     lambda pair,p: p if pair[0]=="Nz" else -p):
            with self.assertRaisesRegex(ValueError,"cycle"):
                _refine(np.ones(3), move, 1e-4, 10)
