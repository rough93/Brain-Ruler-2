"""Orthographic inspection of registered world-mm triangles and measured endpoints."""
import tkinter as tk
from tkinter import ttk

import numpy as np


class Native3D:
    def __init__(self, parent, meshes, *, shaded_scalp=False, endpoint_labels=("Source", "Target"),
                 caption="Gold segment uses the measured world XYZ endpoints · select points in the slice viewer."):
        self.endpoint_labels = endpoint_labels
        self.root = tk.Toplevel(parent)
        self.root.title("Native surfaces · 3D inspection")
        controls = ttk.Frame(self.root, padding=8)
        controls.pack(fill="x")
        self.visible = {}
        self.edges = {}
        self.solid = tk.BooleanVar(self.root, shaded_scalp)
        self.scalp_faces = meshes["scalp"] if shaded_scalp else None
        if shaded_scalp:
            ttk.Checkbutton(controls, text="Shaded scalp", variable=self.solid,
                            command=self.draw).pack(side="left")
        bounds = []
        for role, mesh in meshes.items():
            stride = (len(mesh) + 599) // 600
            triangles = mesh[::stride]
            self.edges[role] = triangles[:, [0, 1, 2, 0], :]
            bounds.extend((mesh.min(axis=(0, 1)), mesh.max(axis=(0, 1))))
            self.visible[role] = tk.BooleanVar(self.root, True)
            ttk.Checkbutton(controls, text=role.title(), variable=self.visible[role],
                            command=self.draw).pack(side="left")
        lo, hi = np.min(bounds, axis=0), np.max(bounds, axis=0)
        self.center = (hi + lo) / 2
        self.radius = np.linalg.norm(hi - lo) / 2
        for label, action in [("Zoom +", lambda: self.zoom(1.25)),
                              ("Zoom -", lambda: self.zoom(.8)), ("Reset view", self.reset)]:
            ttk.Button(controls, text=label, command=action).pack(side="left")
        self.canvas = tk.Canvas(self.root, width=540, height=380, bg="#15202b", highlightthickness=0)
        self.canvas.pack(fill="both", expand=True)
        self.canvas.bind("<Configure>", lambda _: self.draw())
        self.canvas.bind("<ButtonPress-1>", self.press)
        self.canvas.bind("<B1-Motion>", self.drag)
        self.status = tk.StringVar(self.root)
        ttk.Label(self.root, textvariable=self.status, padding=6).pack()
        ttk.Label(self.root, text=("Drag to rotate · hidden sites omitted" if shaded_scalp else
                     "Drag to rotate · orthographic wireframe · up to 600 triangles per surface")).pack()
        ttk.Label(self.root, text=caption).pack()
        self.points = None
        self.reset()

    def press(self, event):
        self.last = event.x, event.y

    def drag(self, event):
        x, y = self.last
        self.yaw += (event.x-x)*.01
        self.pitch += (event.y-y)*.01
        self.press(event)
        self.draw()

    def zoom(self, factor):
        self.scale = np.clip(self.scale*factor, .2, 8)
        self.draw()

    def reset(self):
        self.yaw, self.pitch, self.scale = .7, -.4, 1.
        self.draw()

    def camera_axes(self):
        cy, sy = np.cos(self.yaw), np.sin(self.yaw)
        cp, sp = np.cos(self.pitch), np.sin(self.pitch)
        return np.array([[cy, sy, 0], [-sp*sy, sp*cy, -cp], [cp*sy, -cp*cy, -sp]])

    def project(self, xyz):
        w, h = self.canvas.winfo_width(), self.canvas.winfo_height()
        return ((xyz-self.center) @ self.camera_axes()[:2].T
                * (.44*min(w,h)*self.scale/self.radius) + [w/2,h/2])

    def draw_shaded(self):
        triangles = (self.scalp_faces-self.center) @ self.camera_axes().T
        normals = np.cross(triangles[:,1]-triangles[:,0], triangles[:,2]-triangles[:,0])
        normals /= np.maximum(np.linalg.norm(normals, axis=1)[:,None], 1e-15)
        normals *= np.where(normals[:,2] < 0, -1, 1)[:,None]
        light = np.clip(normals @ [-.4,-.5,.76], 0, 1)
        colors = np.asarray([65,88,100]) + light[:,None]*[122,126,122]
        xy = self.project(self.scalp_faces)
        for i in np.argsort(triangles[:,:,2].mean(axis=1), kind="stable"):
            color = "#%02x%02x%02x" % tuple(colors[i].astype(int))
            self.canvas.create_polygon(*xy[i].ravel(), fill=color, outline=color, tags="scalp")
        return triangles

    def site_visible(self, point, bounds=None):
        if self.depth_faces is None:
            return True
        # Interpolate camera depth where the marker ray intersects each projected face.
        p = (point-self.center) @ self.camera_axes().T
        faces = self.depth_faces
        if bounds is not None:
            low, high = bounds
            faces = faces[((low <= p[:2]+1e-8) & (high >= p[:2]-1e-8)).all(axis=1)]
        a, b, c = faces.transpose(1,0,2)
        u, v, d = b-a, c-a, p-a
        det = u[:,0]*v[:,1]-u[:,1]*v[:,0]
        valid = abs(det)>1e-12
        denom = np.where(valid,det,1.)
        t = (d[:,0]*v[:,1]-d[:,1]*v[:,0])/denom
        s = (u[:,0]*d[:,1]-u[:,1]*d[:,0])/denom
        inside = valid & (t>=-1e-9) & (s>=-1e-9) & (s+t<=1+1e-9)
        return not np.any(inside & (a[:,2]+t*u[:,2]+s*v[:,2] > p[2]+1e-6))

    def draw(self):
        self.canvas.delete("all")
        self.depth_faces = None
        for role, color in (("scalp", "#84abcd"), ("pial", "#d996bb")):
            if role in self.visible and self.visible[role].get():
                if role == "scalp" and self.scalp_faces is not None:
                    if self.solid.get():
                        self.depth_faces = self.draw_shaded()
                        continue
                    self.depth_faces = (self.scalp_faces-self.center) @ self.camera_axes().T
                for edge in self.project(self.edges[role]):
                    self.canvas.create_line(*edge.ravel(), fill=color, tags=role)
        self.status.set("Awaiting measurement")
        if self.points is not None and self.site_visible(self.points[0]):
            xy = self.project(self.points)
            self.canvas.create_line(*xy.ravel(), width=3, fill="#ffe18a", tags="segment")
            for (x,y), label, color in zip(xy, self.endpoint_labels, ("#ffae58","#69e2d0")):
                self.canvas.create_oval(x-4,y-4,x+4,y+4,fill=color,outline="")
                self.canvas.create_text(x+7,y,anchor="w",text=label,fill=color)
            self.status.set(f"3D distance   {np.linalg.norm(self.points[1]-self.points[0]):.3f} mm")


def display_scalp(triangles, limit=5000):
    """Cluster vertices for display only, keeping a bounded Tk polygon count."""
    if len(triangles) <= limit:
        return triangles
    xyz = triangles.reshape(-1, 3)
    low = xyz.min(axis=0)
    span = np.ptp(xyz, axis=0).max()
    for divisions in (48, 32, 24, 16, 8, 4):
        cells = np.floor((xyz-low)*(divisions/span)).astype(int)
        stride = divisions+1
        keys = (cells[:,0]*stride + cells[:,1])*stride + cells[:,2]
        _, ids = np.unique(keys, return_inverse=True)
        ids = ids.reshape(-1)
        faces = ids.reshape(-1, 3)
        keep = ((faces[:,0] != faces[:,1]) & (faces[:,1] != faces[:,2]) &
                (faces[:,2] != faces[:,0]))
        faces = faces[keep]
        if len(faces) <= limit:
            break
    if not len(faces) or len(faces) > limit:
        raise ValueError("Cannot simplify this scalp for a shaded display")
    count = np.bincount(ids)
    centers = np.column_stack([np.bincount(ids, weights=col)/count for col in xyz.T])
    return centers[faces]


class RegisteredScalpView(Native3D):
    def __init__(self, parent, scalp, sites, source_witnesses):
        self.source_witnesses = source_witnesses
        self.sites = sites
        self.original_scalp = scalp
        display = display_scalp(scalp)
        caption = "Accepted registered electrode XYZ · NIfTI RAS+ mm"
        if display is not scalp:
            caption += " · simplified display surface"
        super().__init__(parent, {"scalp": display}, shaded_scalp=True, caption=caption)
        self.root.title("Registered montage · scalp overlay")

    def draw(self):
        super().draw()
        shown = 0
        if self.visible["scalp"].get():
            if self.original_scalp is not self.scalp_faces:
                self.depth_faces = (self.original_scalp-self.center) @ self.camera_axes().T
            xy = self.depth_faces[:,:,:2]
            bounds = xy.min(axis=1), xy.max(axis=1)
            for name, point in self.sites.items():
                if self.site_visible(self.source_witnesses[name], bounds):
                    x,y = self.project(point)
                    self.canvas.create_oval(x-4,y-4,x+4,y+4,fill="#ffe18a",tags="site")
                    label = self.canvas.create_text(x+7,y,text=name,anchor="w",fill="white",tags="site-label")
                    box = self.canvas.create_rectangle(*self.canvas.bbox(label),fill="#243341",outline="")
                    self.canvas.tag_lower(box,label)
                    shown += 1
        self.status.set(f"{shown} visible of {len(self.sites)} accepted sites")
