import unittest
import numpy as np
from scipy.spatial.transform import Rotation
from measurement.viewer import nested_head_surfaces
from measurement.route_phantom import phantom
from .cutter import cut_section
from .section import match_section
from .test_section import fixture


def run(v, f, d, flags=None):
    args = {k:d[k] for k in ("landmarks","pair","via","ras_axes","mesh_frame",
                              "landmark_frame","resolution_mm")}
    a,b = (d["landmarks"][key] for key in d["pair"])
    cut = cut_section(v, f, np.ones(len(f),bool) if flags is None else flags,
                      start=a,end=b,via=d["via"])
    return cut, match_section(cut.points,cut.edges,cut.eligible,**args)


class CutTests(unittest.TestCase):
    def test_reference_and_pose(self):
        for asym in (False,True):
            v,f = phantom()[:2] if asym else (nested_head_surfaces()[0][0],nested_head_surfaces()[1])
            d=fixture(asym)
            expected=match_section(**d)
            cut,actual=run(v,f,d)
            np.testing.assert_allclose(actual.points_mm,expected.points_mm,atol=1e-8)
            self.assertTrue(all(len(ids)==2 for ids in cut.face_ids))
            rot=Rotation.from_rotvec([.73,-.28,.81]).as_matrix()
            def pose(x):
                return np.asarray(x)@rot.T+[17,-8,21]
            d.update(landmarks={k:pose(p) for k,p in d["landmarks"].items()},
                     via=pose(d["via"]),ras_axes=rot.T)
            _,actual=run(pose(v),f,d)
            np.testing.assert_allclose(actual.midpoint_mm,pose(expected.midpoint_mm),atol=1e-8)

    def test_clip_crossings_and_evidence(self):
        (v,_),f=nested_head_surfaces()
        d=fixture()
        d["via"]=[2,4,104]
        for name in d["pair"]:
            d["landmarks"][name]=d["landmarks"][name]+[0,.2,.3]
        cut,_=run(v,f,d)
        self.assertTrue(any(key[0]=="clip" for key in cut.node_keys))
        d=fixture()
        cut,_=run(v,f,d)
        flags=np.ones(len(f),bool)
        flags[cut.face_ids[0][1]]=False
        with self.assertRaisesRegex(ValueError,"uncertified"):
            run(v,f,d,flags)
        with self.assertRaisesRegex(ValueError,"evidence"):
            run(v,f,d,[None]*len(f))

    def test_nearby_shell_and_invalid_mesh(self):
        (v,_),f=nested_head_surfaces()
        with self.assertRaisesRegex(ValueError,"ambiguous endpoint"):
            run(np.vstack((v,v+[0,0,.05])),np.vstack((f,np.array(f)+len(v))),fixture())
        with self.assertRaisesRegex(ValueError,"open"):
            run(v,f[1:],fixture())
        with self.assertRaisesRegex(ValueError,"degenerate"):
            run(v,[*f,[0,0,1]],fixture())
        a,b,c=v[np.asarray(f[0])]
        with self.assertRaisesRegex(ValueError,"coplanar"):
            cut_section(v,f,np.ones(len(f),bool),start=a,end=b,via=c)
