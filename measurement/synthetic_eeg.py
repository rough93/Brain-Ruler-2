"""Six arc-fraction controls for the shipped symmetric, synthetic RAS+ head."""
from tkinter import ttk

import numpy as np

if __package__:
    from .native_3d import Native3D
    from .upper_section import upper_section
else:
    from native_3d import Native3D
    from upper_section import upper_section


# Designed fixture marks (mm), not estimated anatomy or ear junctions.
MARKS = {"Nz": (0, 88, 0), "Iz": (0, -88, 0),
         "LPA": (-72, 0, 0), "RPA": (72, 0, 0)}


def reference_sites(vertices, faces, marks, *, frame):
    if frame != "synthetic RAS+ mm" or set(marks) != set(MARKS):
        raise ValueError("Expected the fixture RAS+ mm frame and four named anchors")
    ids = {}
    for label, expected in MARKS.items():
        point = np.asarray(marks[label])
        if point.shape != (3,) or not np.allclose(point, expected, atol=1e-8, rtol=0):
            raise ValueError(f"Incorrect synthetic anchor or laterality: {label}")
        hits = np.flatnonzero(np.linalg.norm(vertices-point, axis=1) <= 1e-8)
        if len(hits) != 1:
            raise ValueError(f"Missing or ambiguous fixture vertex: {label}")
        ids[label] = hits[0]

    sites = {}
    for start, end, normal, fractions in (
        ("Nz", "Iz", [1, 0, 0], {"Fpz": .1, "Fz": .3, "Pz": .7, "Oz": .9}),
        ("LPA", "RPA", [0, 1, 0], {"C3": .3, "C4": .7}),
    ):
        arc = upper_section(vertices, faces, ids[start], ids[end], plane_normal=normal,
                            superior=[0, 0, 1])
        length = np.r_[0., np.cumsum(np.linalg.norm(np.diff(arc, axis=0), axis=1))]
        def along(fraction):
            return np.array([np.interp(fraction*length[-1], length, axis) for axis in arc.T])
        if not np.allclose(along(.5), [0, 0, 104], atol=1e-8, rtol=0):
            raise ValueError("Expected both superior arc midpoints at the fixture apex")
        sites.update((label, along(fraction)) for label, fraction in fractions.items())
    return sites


class SyntheticEEGView(Native3D):
    def __init__(self, parent, vertices, faces):
        self.sites = reference_sites(vertices, faces, MARKS, frame="synthetic RAS+ mm")
        super().__init__(parent, {"scalp": vertices[faces]},
                         caption="Generated scalp only · six upper-arc sites · no cortical target")
        self.root.title("Synthetic 10–20 preview · Six scalp sites")
        table = ttk.Frame(self.root, padding=6)
        table.pack()
        for i, (name, xyz) in enumerate(self.sites.items()):
            text = f"{name}   " + ", ".join(f"{x:.1f}" for x in xyz)
            ttk.Label(table, text=text, padding=3).grid(row=i//2, column=i%2, sticky="w")

    def draw(self):
        super().draw()
        self.status.set("Synthetic 10–20 subset · XYZ in RAS+ mm")
        for label, point in self.sites.items():
            x, y = self.project(point)
            self.canvas.create_oval(x-4, y-4, x+4, y+4, fill="#ffe18a", outline="", tags="site")
            self.canvas.create_text(x+7, y, text=label, anchor="w", fill="white", tags="site-label")
