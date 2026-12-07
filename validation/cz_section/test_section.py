import unittest
import numpy as np
from scipy.spatial.transform import Rotation
from measurement.route_phantom import phantom
from measurement.viewer import nested_head_surfaces
from validation.cz_section.section import match_section


def fixture(asymmetric=False):
    v = phantom()[0] if asymmetric else nested_head_surfaces()[0][0]
    marks = {name: v[np.argmax(v @ axis)] for name, axis in (
        ("LPA", [-1,0,0]), ("RPA", [1,0,0]), ("Nz", [0,1,0]), ("Iz", [0,-1,0]))}
    # Known meridian edges of each generated mesh, including the single pole.
    pts = v[(abs(v[:,1]) < 1e-9) & (v[:,2] >= -1e-9)]
    pts = pts[np.argsort(pts[:,0])]
    edges = np.column_stack((np.arange(len(pts)-1), np.arange(1,len(pts))))
    return dict(points=pts, edges=edges, eligible=np.ones(len(edges),bool),
                landmarks=marks, pair=("LPA","RPA"), via=[0,0,104],
                ras_axes=np.eye(3), mesh_frame="fixture", landmark_frame="fixture",
                resolution_mm=1.)


class MatchTests(unittest.TestCase):
    def test_fixture_midpoints_and_pose(self):
        for asym, truth in ((False,[0,0,104]), (True,[3.449,0,103.870])):
            d=fixture(asym)
            result=match_section(**d)
            np.testing.assert_allclose(result.midpoint_mm, truth, atol=.001)
            rot=Rotation.from_rotvec([.4,-1,.8]).as_matrix()
            def pose(x):
                return np.asarray(x)@rot.T+[12,20,-7]
            d.update(points=pose(d["points"]), via=pose(d["via"]), ras_axes=rot.T,
                     landmarks={k:pose(v) for k,v in d["landmarks"].items()},
                     edges=d["edges"][::-1,::-1])
            np.testing.assert_allclose(match_section(**d).midpoint_mm, pose(result.midpoint_mm))

    def test_metadata_and_gaps(self):
        d=fixture()
        for update in (dict(mesh_frame="other"), dict(ras_axes=np.diag([-1,1,1])),
                       dict(landmarks={}), dict(landmarks=dict(d["landmarks"], Nz=d["landmarks"]["Iz"])),
                       dict(via=[0,0,-104]), dict(eligible=np.zeros(len(d["edges"]),bool))):
            with self.assertRaises(ValueError):
                match_section(**(d|update))
        d["landmarks"]["LPA"]=d["landmarks"]["LPA"]+[-.3,0,0]
        self.assertAlmostEqual(match_section(**d).endpoint_gaps_mm[0], .3)
        d["landmarks"]["LPA"] += [-1,0,0]
        with self.assertRaisesRegex(ValueError,"endpoint"):
            match_section(**d)

    def test_topology(self):
        d=fixture()
        n=len(d["points"])
        for extra,edge,error in (([0,0,120],[2,n],"branched"), ([-72,0,.2],[n,n+1],"ambiguous")):
            d2=d|dict(points=np.vstack((d["points"],extra,[0,0,121])),
                      edges=np.vstack((d["edges"],edge)), eligible=np.r_[d["eligible"],True])
            with self.assertRaisesRegex(ValueError,error):
                match_section(**d2)
        with self.assertRaisesRegex(ValueError,"disconnected"):
            match_section(**(d|dict(edges=np.delete(d["edges"],3,axis=0),
                                    eligible=d["eligible"][:-1])))
