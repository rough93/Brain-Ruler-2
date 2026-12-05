"""Read-only, generated four-origin research demonstration."""
import tkinter as tk
from tkinter import ttk
import numpy as np

if __package__:
    from .native_3d import Native3D
    from .route_phantom import phantom, routes
    from .measure import measure
else:
    from native_3d import Native3D
    from route_phantom import phantom, routes
    from measure import measure


class RouteScene(Native3D):
    def __init__(self, parent):
        v,f,anchors,target = phantom()
        self.tracks = routes(v,f,anchors,target)
        self.origin = tk.StringVar(parent, "left preauricular")
        meshes = {"scalp": v[f], "pial": .8*v[f]}
        nearest = measure(v[target], meshes["pial"], np.eye(4), require_unique=True)
        super().__init__(parent, meshes, endpoint_labels=("", ""),
                         caption="Generated surfaces only · gold segment is the fixed 3D measurement.")
        self.root.title("Synthetic four-landmark tracks")
        self.points = np.array([v[target], nearest["closest_point_mm"]])
        self.visible["pial"].set(False)
        panel = ttk.Frame(self.root, padding=6)
        panel.pack(before=self.canvas, fill="x")
        ttk.Label(panel, text="Synthetic head   ·   Start from").pack(side="left")
        self.selector = ttk.Combobox(panel, textvariable=self.origin, values=tuple(anchors),
                                     state="readonly", width=20)
        self.selector.pack(side="left", padx=6)
        self.selector.bind("<<ComboboxSelected>>", lambda _: self.draw())
        self.draw()

    def draw(self):
        super().draw()
        if self.points is None:
            return
        legs = self.tracks[self.origin.get()]
        for p, color in zip(legs, ("#ffb55e","#74ffe4")):
            self.canvas.create_line(*self.project(p).ravel(), fill=color, width=3,
                                    arrow="last", tags="route")
        for p,label,dx,dy in [(legs[0][0],"Start",-4,14),(legs[1][0],"Turn",0,-12),
                              (legs[1][-1],"Fixed scalp target",38,-12)]:
            x,y = self.project(p)
            self.canvas.create_oval(x-4,y-4,x+4,y+4,fill="white")
            self.canvas.create_text(x+dx,y+dy,text=label,fill="white")
        lengths = [np.linalg.norm(np.diff(p,axis=0),axis=1).sum()/10 for p in legs]
        self.status.set(f"Start to turn  {lengths[0]:.3f} cm     Turn to fixed scalp target  {lengths[1]:.3f} cm"
                        f"\nScalp target to inner surface  {np.linalg.norm(np.diff(self.points,axis=0)):.3f} mm")
