"""Synthetic scalp-map fixture for the Tk research viewer."""
import tkinter as tk
from tkinter import ttk

import numpy as np

if __package__:
    from .synthetic_arcs import AXES, directed_arcs
else:
    from synthetic_arcs import AXES, directed_arcs


class ArcDemo:
    radius = 100
    origins = tuple(name for name in AXES if name != "Cz")
    colors = ("#efb452", "#64dacc")

    def __init__(self, root):
        root.title("Brain-Ruler · Synthetic scalp map")
        self.landmarks = {name: np.multiply(axis, self.radius) for name, axis in AXES.items()}
        self.target = np.full(3, self.radius / np.sqrt(3))
        self.target.setflags(write=False)
        frame = ttk.Frame(root, padding=16)
        frame.pack()
        ttk.Label(frame, text="Synthetic scalp arcs", font=("TkDefaultFont", 16)).grid(
            row=0, column=0, sticky="w")
        ttk.Label(frame, text="Research demonstration · superior projection").grid(row=1, column=0, sticky="w")
        self.map = tk.Canvas(frame, width=350, height=350, bg="#192530", highlightthickness=0)
        self.map.grid(row=2, column=0, pady=8)
        controls = ttk.Frame(frame, padding=12)
        controls.grid(row=2, column=1, sticky="nw")
        ttk.Label(controls, text="Start from").pack(anchor="w")
        self.selector = ttk.Combobox(controls, values=self.origins, state="readonly", width=20)
        self.selector.current(0)
        self.selector.pack(anchor="w")
        self.selector.bind("<<ComboboxSelected>>", lambda _: self.draw())
        ttk.Label(controls, text="Fixed synthetic target XYZ (mm)").pack(anchor="w", pady=(16, 0))
        ttk.Label(controls, text=", ".join(f"{v:.3f}" for v in self.target)).pack(anchor="w")
        self.details = tk.StringVar()
        ttk.Label(controls, textvariable=self.details, justify="left", wraplength=240).pack(anchor="w", pady=12)
        self.draw()

    @staticmethod
    def project(points):
        return points[..., :2] * [1.4, -1.4] + [175, 175]

    def draw(self):
        canvas = self.map
        canvas.delete("all")
        canvas.create_oval(35, 35, 315, 315, fill="#334657", outline="#9daeb9", width=2)
        canvas.create_line(163, 35, 175, 20, 187, 35, fill="#9daeb9", width=2)
        for x in (29, 321):
            canvas.create_oval(x-5, 157, x+5, 193, outline="#9daeb9")
        for x1, y1, x2, y2 in [(35, 175, 315, 175), (175, 35, 175, 315)]:
            canvas.create_line(x1, y1, x2, y2, fill="#758899", dash=(3, 4))
        for name, label in zip(self.origins, ("L", "R", "Nz", "Iz")):
            xy = self.project(np.array(AXES[name]) * 112)
            canvas.create_text(*xy, text=label, fill="white")
        try:
            arcs = directed_arcs(self.selector.get(), self.landmarks, self.target, self.radius)
            if any(not np.isfinite(a.length_cm) or a.length_cm <= 0 for a in arcs):
                raise ValueError("Two distinct directed legs are required.")
        except ValueError as error:
            self.details.set(f"Route unavailable\n{error}")
            return
        lines = []
        for number, (arc, color) in enumerate(zip(arcs, self.colors), 1):
            xy = self.project(arc.points_mm)
            canvas.create_line(*xy.ravel(), fill=color, width=4, arrow="last", tags="leg")
            lines.append(f"Leg {number} · {arc.length_cm:.2f} cm\n{arc.direction}")
        for point, color in ((arcs[0].points_mm[0], self.colors[0]),
                             (arcs[0].points_mm[-1], "white"), (self.target, self.colors[1])):
            x, y = self.project(point)
            canvas.create_oval(x-4, y-4, x+4, y+4, fill=color)
        self.details.set("\n\n".join(lines))
