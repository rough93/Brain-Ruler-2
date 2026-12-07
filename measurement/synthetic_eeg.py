"""Arc-fraction controls for the shipped symmetric, synthetic RAS+ head."""
from tkinter import ttk

import numpy as np

if __package__:
    from .measure import measure
    from .native_3d import Native3D
    from .upper_section import upper_section
else:
    from measure import measure
    from native_3d import Native3D
    from upper_section import upper_section


# Designed fixture marks (mm), not estimated anatomy or ear junctions.
MARKS = {"Nz": (0, 88, 0), "Iz": (0, -88, 0),
         "LPA": (-72, 0, 0), "RPA": (72, 0, 0)}


def along(curve, fraction):
    lengths = np.r_[0., np.cumsum(np.linalg.norm(np.diff(curve, axis=0), axis=1))]
    return np.array([np.interp(fraction * lengths[-1], lengths, axis) for axis in curve.T])


def insert_edge_anchor(vertices, faces, point):
    """Subdivide the two incident faces at a known interior edge point, preserving their geometry."""
    edges = np.unique(np.sort(faces[:, [[0, 1], [1, 2], [2, 0]]].reshape(-1, 2), axis=1), axis=0)
    starts, ends = vertices[edges].transpose(1, 0, 2)
    delta = ends - starts
    t = np.sum((point - starts) * delta, axis=1) / np.sum(delta * delta, axis=1)
    residual = np.linalg.norm(starts + t[:, None]*delta - point, axis=1)
    hits = edges[(residual < 1e-8) & (t > 0) & (t < 1)]
    if len(hits) != 1:
        raise ValueError("Missing or ambiguous peripheral foot edge")
    a, b = hits[0]
    incident = np.any(faces == a, axis=1) & np.any(faces == b, axis=1)
    if incident.sum() != 2:
        raise ValueError("Nonmanifold peripheral foot")
    index = len(vertices)
    parts = []
    for face in faces[incident]:
        other, = face[(face != a) & (face != b)]
        i = list(face).index(other)
        parts.extend(((other, face[(i+1)%3], index), (other, index, face[(i+2)%3])))
    return np.vstack((vertices, point)), np.vstack((faces[~incident], parts)), index


def insert_face_anchor(vertices, faces, point):
    """Insert a known face-interior foot; reject off-plane or nonunique membership."""
    triangles = vertices[faces]
    a, b, c = triangles.transpose(1, 0, 2)
    u, v, w = b-a, c-a, point-a
    normals = np.cross(u, v)
    area2 = np.sum(normals*normals, axis=1)
    beta = np.sum(np.cross(w, v)*normals, axis=1)/area2
    gamma = np.sum(np.cross(u, w)*normals, axis=1)/area2
    distance = np.abs(np.sum(w*normals, axis=1))/np.sqrt(area2)
    hits = np.flatnonzero((distance < 1e-8) & (beta > 1e-10) &
                          (gamma > 1e-10) & (beta+gamma < 1-1e-10))
    if len(hits) != 1:
        raise ValueError("Expected one interior triangle at the cross-arc foot")
    i, j, k = faces[hits[0]]
    n = len(vertices)
    parts = ((i, j, n), (j, k, n), (k, i, n))
    return np.vstack((vertices, point)), np.vstack((np.delete(faces, hits, axis=0), parts)), n


def cross_arc(vertices, faces, left, via, right, anterior_sign):
    if not (left[0] < 0 < right[0] and abs(via[0]) < 1e-8 and
            all(p[1]*anterior_sign > 0 for p in (left, via, right))):
        raise ValueError("Incorrect cross-arc laterality or frontal/parietal feet")
    vertices, faces, first = insert_face_anchor(vertices, faces, left)
    vertices, faces, last = insert_face_anchor(vertices, faces, right)
    arc = upper_section(vertices, faces, first, last, plane_normal=np.cross(right-left, via-left),
                        superior=[0, 0, 1])
    if np.linalg.norm(along(arc, .5)-via) > 1e-8:
        raise ValueError("Cross-arc midpoint does not match its named midline site")
    return arc


def peripheral_arc(vertices, faces, front, back, via, side):
    normal = np.cross(back-front, via-front)
    if side not in (-1, 1) or side*via[0] <= 0:
        raise ValueError("Incorrect temporal side")
    vertices, faces, first = insert_edge_anchor(vertices, faces, front)
    vertices, faces, last = insert_edge_anchor(vertices, faces, back)
    curve = upper_section(vertices, faces, first, last, plane_normal=normal,
                          superior=[side, 0, 0])
    if np.linalg.norm(along(curve, .5) - via) > 1e-8:
        raise ValueError("Peripheral arc does not bisect at the named temporal foot")
    return curve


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
    midpoints = []
    for start, end, normal, fractions in (
        ("Nz", "Iz", [1, 0, 0], {"Fpz": .1, "Fz": .3, "Pz": .7, "Oz": .9}),
        ("LPA", "RPA", [0, 1, 0], {"T7": .1, "C3": .3, "C4": .7, "T8": .9}),
    ):
        arc = upper_section(vertices, faces, ids[start], ids[end], plane_normal=normal,
                            superior=[0, 0, 1])
        midpoints.append(along(arc, .5))
        if not np.allclose(midpoints[-1], [0, 0, 104], atol=1e-8, rtol=0):
            raise ValueError("Expected both superior arc midpoints at the fixture apex")
        sites.update((label, along(arc, fraction)) for label, fraction in fractions.items())
    for side, temporal, labels in ((-1, "T7", ("Fp1", "F7", "P7", "O1")),
                                   (1, "T8", ("Fp2", "F8", "P8", "O2"))):
        curve = peripheral_arc(vertices, np.asarray(faces), sites["Fpz"], sites["Oz"],
                               sites[temporal], side)
        sites.update((label, along(curve, f)) for label, f in zip(labels, (.1, .3, .7, .9)))
    if np.linalg.norm(midpoints[0]-midpoints[1]) > 1e-8:
        raise ValueError("Superior arc midpoints disagree at Cz")
    sites["Cz"] = midpoints[0]
    for prefix, sign in (("F", 1), ("P", -1)):
        arc = cross_arc(vertices, np.asarray(faces), sites[prefix+"7"], sites[prefix+"z"],
                        sites[prefix+"8"], sign)
        sites[prefix+"3"] = along(arc, .25)
        sites[prefix+"4"] = along(arc, .75)
    return sites


def site_distances(sites, scalp, inner):
    """Straight-line distances in the generated meshes' common RAS+ mm frame."""
    results = {}
    for label, point in sites.items():
        if label in ("Fpz", "Oz"):
            continue
        if measure(point, scalp, np.eye(4))["distance_mm"] > 1e-8:
            raise ValueError(f"{label} is off the generated scalp")
        results[label] = measure(point, inner, np.eye(4), require_unique=True)
    return results


class SyntheticEEGView(Native3D):
    def __init__(self, parent, vertices, inner, faces):
        self.sites = reference_sites(vertices, faces, MARKS, frame="synthetic RAS+ mm")
        self.results = site_distances(self.sites, vertices[faces], inner[faces])
        super().__init__(parent, {"scalp": vertices[faces]}, shaded_scalp=True, endpoint_labels=("", "Inner"),
                         caption="Projected segment to inner synthetic target surface · distance measured in 3D · Fpz/Oz are anchors")
        self.canvas.configure(width=640, height=440)
        self.root.title("Synthetic 10–20 preview · 19 sites + 2 anchors")
        controls = ttk.Frame(self.root)
        controls.pack()
        ttk.Label(controls, text="Inspect site").pack(side="left")
        self.selector = ttk.Combobox(controls, state="readonly", values=sorted(self.results), width=5)
        self.selector.pack(side="left")
        self.selector.set("Cz")
        self.selector.bind("<<ComboboxSelected>>", self.select_site)
        self.select_site()
        table = ttk.Frame(self.root, padding=6)
        table.pack()
        for i, (name, xyz) in enumerate(self.sites.items()):
            coordinates = ", ".join(f"{0 if abs(x) < .05 else x:.1f}" for x in xyz)
            ttk.Label(table, text=f"{name}   {coordinates}", padding=3).grid(
                row=i//4, column=i%4, sticky="w")


    def reset(self):
        self.yaw, self.pitch, self.scale = 0., -1.25, 1.6
        self.draw()

    def select_site(self, event=None):
        label = self.selector.get()
        target = self.results[label]["closest_point_mm"]
        self.points = np.array([self.sites[label], target])
        self.draw()

    def draw(self):
        super().draw()
        if self.points is not None:
            label = self.selector.get()
            source, target = (", ".join(f"{x:.2f}" for x in point) for point in self.points)
            visibility = "" if self.site_visible(self.points[0]) else " · site behind scalp"
            self.status.set(f"{label} ({source}) → Inner ({target}) · synthetic RAS+ mm"
                            f" · {self.results[label]['distance_mm']:.3f} mm{visibility}")

        for label, point in self.sites.items():
            if not self.site_visible(point):
                continue
            x, y = self.project(point)
            self.canvas.create_oval(x-4, y-4, x+4, y+4, fill="#ffe18a", outline="", tags="site")
            self.canvas.create_text(x+7, y, text=label, anchor="w", fill="#182531" if self.solid.get() and self.visible["scalp"].get() else "white",
                                    font=("TkDefaultFont", 10, "bold"), tags="site-label")
