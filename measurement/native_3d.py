"""Orthographic inspection of registered world-mm triangles and measured endpoints."""
import tkinter as tk
from tkinter import ttk

import numpy as np


class Native3D:
    def __init__(self, parent, meshes, *, endpoint_labels=("Source", "Target"),
                 caption="Gold segment uses the measured world XYZ endpoints · select points in the slice viewer."):
        self.endpoint_labels = endpoint_labels
        self.root = tk.Toplevel(parent)
        self.root.title("Native surfaces · 3D inspection")
        controls = ttk.Frame(self.root, padding=8)
        controls.pack(fill="x")
        self.visible = {}
        self.edges = {}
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
        ttk.Label(self.root, text="Drag to rotate · orthographic wireframe · up to 600 triangles per surface").pack()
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

    def project(self, xyz):
        w, h = self.canvas.winfo_width(), self.canvas.winfo_height()
        cy, sy = np.cos(self.yaw), np.sin(self.yaw)
        cp, sp = np.cos(self.pitch), np.sin(self.pitch)
        basis = np.array([[cy, sy, 0], [-sp*sy, sp*cy, -cp]])
        return (xyz-self.center) @ basis.T * (.44*min(w,h)*self.scale/self.radius) + [w/2,h/2]

    def draw(self):
        self.canvas.delete("all")
        for role, color in (("scalp", "#84abcd"), ("pial", "#d996bb")):
            if role in self.visible and self.visible[role].get():
                for edge in self.project(self.edges[role]):
                    self.canvas.create_line(*edge.ravel(), fill=color, tags=role)
        self.status.set("Awaiting measurement")
        if self.points is not None:
            xy = self.project(self.points)
            self.canvas.create_line(*xy.ravel(), width=3, fill="#ffe18a", tags="segment")
            for (x,y), label, color in zip(xy, self.endpoint_labels, ("#ffae58","#69e2d0")):
                self.canvas.create_oval(x-4,y-4,x+4,y+4,fill=color,outline="")
                self.canvas.create_text(x+7,y,anchor="w",text=label,fill=color)
            self.status.set(f"3D distance   {np.linalg.norm(self.points[1]-self.points[0]):.3f} mm")
