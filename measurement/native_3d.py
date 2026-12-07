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

    def site_visible(self, point):
        if self.depth_faces is None:
            return True
        # Interpolate camera depth where the marker ray intersects each projected face.
        p = (point-self.center) @ self.camera_axes().T
        a, b, c = self.depth_faces.transpose(1,0,2)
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
