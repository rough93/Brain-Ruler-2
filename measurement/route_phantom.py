"""Fixed generated asymmetric half-ellipsoids in synthetic RAS world mm."""
import numpy as np
from scipy.spatial import ConvexHull

if __package__:
    from .upper_section import central_route
else:
    from upper_section import central_route


def phantom():
    lat, lon = np.meshgrid(np.deg2rad(np.arange(-87,90,3)), np.deg2rad(np.arange(0,360,3)))
    unit = np.stack((np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)), axis=-1)
    unit = np.vstack((unit.reshape(-1,3), [0,0,-1], [0,0,1]))
    unit[abs(unit)<1e-14] = 0
    faces = ConvexHull(unit).simplices
    vertices = unit * [72,88,104]
    vertices[:,0] = unit[:,0]*np.where(unit[:,0]<0, 62, 72)
    names = ("left preauricular", "right preauricular", "nasion", "inion")
    anchors = dict(zip(names, [np.argmax(unit @ axis) for axis in
                               ((-1,0,0),(1,0,0),(0,1,0),(0,-1,0))]))
    target = np.argmax(unit @ [.5,.5,np.sqrt(.5)])
    return vertices, faces, anchors, target


def routes(vertices, faces, anchors, target):
    return {name: central_route(vertices, faces, anchors, name, target,
                                center=np.zeros(3), frame=np.eye(3)) for name in anchors}
