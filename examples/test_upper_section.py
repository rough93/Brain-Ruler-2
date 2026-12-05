import unittest
import numpy as np
from scipy.spatial import ConvexHull
from scipy.spatial.transform import Rotation
from examples.upper_section import upper_section


class ClosedSection(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # Rings around the landmark chord. The cutting plane crosses facets
        # between meridians, avoiding a test confined to existing mesh edges.
        t, a = np.meshgrid(np.deg2rad(np.arange(3,180,3)), np.deg2rad(np.arange(0,360,4)))
        rings = np.stack((np.cos(t),np.sin(t)*np.cos(a),np.sin(t)*np.sin(a)),axis=-1)
        cls.v = 100*np.vstack(([1,0,0],[-1,0,0],rings.reshape(-1,3)))
        cls.f = ConvexHull(cls.v).simplices
        cls.n = np.array([0,np.cos(.23),np.sin(.23)])
        cls.up = np.array([0,-np.sin(.23),np.cos(.23)])

    def cut(self,v,f,i=0,j=1,n=None,up=None):
        return upper_section(v,f,i,j,plane_normal=self.n if n is None else n,
                             superior=self.up if up is None else up)

    def test_directed_sphere_and_rigid_motion(self):
        curve = self.cut(self.v,self.f)
        length = np.linalg.norm(np.diff(curve,axis=0),axis=1).sum()
        self.assertLess(abs(length-100*np.pi), .25)
        self.assertGreater((curve@self.up).max(),99.9)
        np.testing.assert_allclose(curve@self.n,0,atol=1e-8)
        np.testing.assert_array_equal(curve[[0,-1]],self.v[:2])
        rot = Rotation.from_rotvec([.1,.6,-.3])
        shift = [19,-57,11]
        moved = self.cut(rot.apply(self.v)+shift,self.f[::-1,::-1],1,0,
                         rot.apply(self.n),rot.apply(self.up))
        np.testing.assert_allclose(moved,rot.apply(curve[::-1])+shift,atol=1e-8)

    def test_rejects_ambiguous_cuts(self):
        with self.assertRaisesRegex(ValueError,"open"):
            self.cut(self.v,self.f[1:])
        with self.assertRaisesRegex(ValueError,"ambiguous"):
            self.cut(self.v,self.f,up=self.n)
        tri = self.v[self.f[0]]
        with self.assertRaisesRegex(ValueError,"coplanar"):
            self.cut(self.v,self.f,*self.f[0,:2],n=np.cross(tri[1]-tri[0],tri[2]-tri[0]))
        # Disjoint spheres or two spheres touching at one vertex on the cut.
        v = np.vstack((self.v,self.v+[250,0,0]))
        f = np.vstack((self.f,self.f+len(self.v)))
        with self.assertRaisesRegex(ValueError,"multiple"):
            self.cut(v,f)
        v[len(self.v):] -= [50,0,0]
        f[f==len(self.v)+1] = 0
        with self.assertRaisesRegex(ValueError,"branched"):
            self.cut(v,f)


class CentralRoute(unittest.TestCase):
    def test_four_starts_and_rigid_frame(self):
        from examples.upper_section import central_route
        # Independent lat/lon sphere with the fixed target inserted on both grids.
        lat = np.unique(np.r_[np.arange(-88,90,2), np.rad2deg(np.arcsin(.8))])
        lon = np.unique(np.r_[np.arange(0,360,2), np.rad2deg(np.arctan2(48,36))])
        a,b = np.meshgrid(np.deg2rad(lat),np.deg2rad(lon))
        grid = np.stack((np.cos(a)*np.cos(b),np.cos(a)*np.sin(b),np.sin(a)),axis=-1)
        v = 100*np.vstack((grid.reshape(-1,3),[0,0,1],[0,0,-1]))
        faces = ConvexHull(v).simplices
        names = ("right preauricular","left preauricular","nasion","inion")
        points = [[100,0,0],[-100,0,0],[0,100,0],[0,-100,0],[36,48,80]]
        ids = [np.linalg.norm(v-p,axis=1).argmin() for p in points]
        v[ids] = points
        anchors = dict(zip(names, ids))
        for rotation, shift in [(Rotation.identity(), np.zeros(3)),
                                (Rotation.from_rotvec([.2,-.6,.7]), np.array([16,-39,22]))]:
            mesh = rotation.apply(v)+shift
            for k,name in enumerate(names):
                first,second = central_route(mesh,faces,anchors,name,ids[-1],center=shift,
                                             frame=rotation.apply(np.eye(3)))
                along, transverse = (36,48) if k < 2 else (48,36)
                angle = np.arctan2(80,along)
                truth = 100*np.array([np.pi-angle if k%2 else angle, np.arcsin(transverse/100)])
                lengths = [np.linalg.norm(np.diff(p,axis=0),axis=1).sum() for p in (first,second)]
                np.testing.assert_allclose(lengths,truth,atol=.1,rtol=0)
                expected = np.array([36,0,80] if k < 2 else [0,48,80])
                junction = rotation.apply(100*expected/np.linalg.norm(expected))+shift
                self.assertLess(np.linalg.norm(first[-1]-junction),.1)
                np.testing.assert_array_equal(first[0],mesh[ids[k]])
                np.testing.assert_array_equal(first[-1],second[0])
                np.testing.assert_array_equal(second[-1],mesh[ids[-1]])

    def test_junction_failures(self):
        from examples.upper_section import crossing
        for x in ([1,2,3],[-1,1,-1],[-1,0,-1],[-1,0,0,1]):
            curve = np.column_stack((x,np.arange(len(x)),np.ones(len(x))))
            with self.assertRaises(ValueError):
                crossing(curve,np.zeros(3),np.array([1,0,0]))
