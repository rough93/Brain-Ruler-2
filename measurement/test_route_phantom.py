import unittest
import numpy as np
from scipy.integrate import quad
from route_phantom import phantom, routes
from upper_section import central_route


def ellipse(a,b,start,end):
    return quad(lambda t: np.hypot(a*np.sin(t), b*np.cos(t)), start, end)[0]


class Phantom(unittest.TestCase):
    def test_independent_smooth_sections(self):
        v,f,anchors,target = phantom()
        angle = np.arctan2(np.sqrt(.5),.5)
        for name,(first,second) in routes(v,f,anchors,target).items():
            ear = "preauricular" in name
            a,b = (72,88) if ear else (88,72)
            length = ellipse(a,104,0,angle)
            if name in ("left preauricular","inion"):
                length = ellipse(62 if ear else 88,104,0,np.pi/2) + ellipse(a,104,angle,np.pi/2)
            radius = np.hypot(a*np.cos(angle),104*np.sin(angle))
            truth = [length, ellipse(radius,b,0,np.arcsin(.5))]
            actual = [np.linalg.norm(np.diff(p,axis=0),axis=1).sum() for p in (first,second)]
            np.testing.assert_allclose(actual,truth,atol=.1,rtol=0)
            np.testing.assert_array_equal(first[0], v[anchors[name]])
            np.testing.assert_array_equal(first[-1], second[0])
            np.testing.assert_array_equal(second[-1], v[target])

    def test_undefined_turn(self):
        v,f,anchors,_ = phantom()
        with self.assertRaisesRegex(ValueError,"no directed"):
            central_route(v,f,anchors,"nasion",v[:,2].argmax(),center=np.zeros(3),frame=np.eye(3))
