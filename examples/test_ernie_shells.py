import unittest

import numpy as np
from scipy.spatial import ConvexHull

from examples.ernie_shells import classify


def bodies(scales, shifts, cavity):
    points, shells = [], []
    cube = np.array([[x,y,z] for x in (-1,1) for y in (-1,1) for z in (-1,1)], float)
    for i, (scale, shift) in enumerate(zip(scales, shifts)):
        verts = cube * scale + shift
        faces = ConvexHull(verts).simplices.copy()
        a,b,c = verts[faces].transpose(1,0,2)
        inward = np.einsum("ij,ij->i", np.cross(b-a,c-a), a-shift) < 0
        faces[inward] = faces[inward, ::-1]
        shells.append((faces[:, ::-1] if i in cavity else faces) + 8*i)
        points.append(verts)
    return np.concatenate(points), shells


class ShellAudit(unittest.TestCase):
    def test_hollow_and_detached(self):
        args = bodies([2, 4, .5], [[0,0,0],[0,0,0],[9,0,0]], {0})
        self.assertEqual(classify(*args), [1,0,0])

    def test_crossing_and_wrong_material_side(self):
        for scales, shifts, reason in [([2,2], [[0,0,0],[1,1,1]], "intersecting"),
                                      ([2,1], [[0,0,0],[0,0,0]], "orientation")]:
            with self.assertRaisesRegex(ValueError, reason):
                classify(*bodies(scales, shifts, set()))
