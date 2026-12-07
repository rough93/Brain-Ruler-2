"""Research viewer for aligned NIfTI mask geometry."""
import argparse
import hashlib
import io
import csv
import json
import os
from tempfile import NamedTemporaryFile, TemporaryDirectory, mkdtemp
import tkinter as tk
from functools import lru_cache
from types import MappingProxyType
from pathlib import Path
from tkinter import filedialog, messagebox, ttk

import nibabel as nib
import numpy as np
from scipy.ndimage import binary_erosion

if __package__:
    from .synthetic_eeg import SyntheticEEGView
    from .route_scene import RouteScene
    from .native_3d import Native3D, RegisteredScalpView
    from .convert_freesurfer import convert, digest as file_digest
    from .registered_montage import read_montage, write_records
    from .volume_examples import NAMES, HEAD_POINTS, write_example
    from .native_surface import read_reference, read_surface, slice_segments, load_surface_reference, measure_surfaces, propose_source, INPUT_ERRORS
    from .arc_demo import ArcDemo
    from .nifti_measure import aligned, boundary, load_mask_grid, load_volume, measure_pair, surface_mask, validate_head_extent
else:  # Direct source-script entry point
    from synthetic_eeg import SyntheticEEGView
    from route_scene import RouteScene
    from native_3d import Native3D, RegisteredScalpView
    from convert_freesurfer import convert, digest as file_digest
    from registered_montage import read_montage, write_records
    from volume_examples import NAMES, HEAD_POINTS, write_example
    from native_surface import read_reference, read_surface, slice_segments, load_surface_reference, measure_surfaces, propose_source, INPUT_ERRORS
    from arc_demo import ArcDemo
    from nifti_measure import aligned, boundary, load_mask_grid, load_volume, measure_pair, surface_mask, validate_head_extent


def session_surfaces(masks):
    """Keep at most two exact boundaries for this viewer session's read-only masks."""
    @lru_cache(maxsize=2)
    def triangles(role):
        mesh = boundary(masks[role], role)
        mesh.setflags(write=False)
        return mesh

    return triangles


def slice_projection(masks, affines, source, point, triangles=None):
    result = measure_pair(masks, affines, source, point, triangles)
    world = nib.affines.apply_affine(affines[source], point)
    inverse = np.linalg.inv(affines[source])
    end = nib.affines.apply_affine(inverse, result["closest_point_mm"])
    k = int(np.clip(np.floor(point[2] + 0.5), 0, masks[source].shape[2] - 1))
    labels = masks["head"][:, :, k].astype(np.uint8) + masks["brain"][:, :, k]
    return result, world, end, k, labels


PLANES = ((1, 2, 0), (0, 2, 1), (0, 1, 2))


def plane_names(affine):
    names = []
    for horizontal, vertical, fixed in PLANES:
        normal = np.cross(affine[:3, horizontal], affine[:3, vertical])
        normal = normal / np.linalg.norm(normal)
        axis = np.argmax(abs(normal))
        name = ("Sagittal", "Coronal", "Axial")[axis] if np.linalg.norm(
            np.delete(normal, axis)) < 1e-6 else "Oblique"
        names.append(f"{name} · fixed {'ijk'[fixed]}")
    return names


def pick_boundary(mask, role, k, click, viewport, axes=PLANES[2]):
    """Find the closest in-slice exposed cell edge in display pixels."""
    left, top, w, h = viewport
    xy = np.asarray(click) - (left, top)
    if np.any(xy < 0) or np.any(xy >= (w, h)):
        raise ValueError("Click inside the displayed image.")
    scale = np.array([w, h]) / np.array(mask.shape)[list(axes[:2])]
    ij = xy / scale - 0.5
    section = surface_mask(mask, role).transpose(axes)[:, :, k]
    candidates = []
    for axis in (0, 1):
        # Each transition marks an edge between an occupied and an empty cell.
        padding = [(0, 0), (0, 0)]
        padding[axis] = (1, 1)
        centers = np.argwhere(np.diff(np.pad(section, padding), axis=axis)).astype(float)
        centers[:, axis] -= 0.5
        along = 1 - axis
        centers[:, along] += np.clip(ij[along] - centers[:, along], -0.5, 0.5)
        candidates.append(centers)
    points = np.concatenate(candidates)
    distances = np.linalg.norm((points - ij) * scale, axis=1)
    if not len(points) or distances.min() > 5:
        raise ValueError("Click within 5 pixels of the selected source boundary.")
    closest = points[distances <= distances.min() + 1e-8]
    if np.any(np.linalg.norm((closest - closest[0]) * scale, axis=1) > 1e-7):
        raise ValueError("Ambiguous boundary pick. Click closer to one edge.")
    return np.append(closest[0], k)[np.argsort(axes)], float(distances.min())


def load_background(path, shape, reference, frame_code):
    data, affine, code = load_volume(path)
    if data.shape != shape or code != frame_code or not aligned(reference, affine, shape):
        raise ValueError("structural volume and masks must share a voxel grid and frame")
    axes = reference[:3, :3] / np.linalg.norm(reference[:3, :3], axis=0)
    if not np.allclose(axes.T @ axes, np.eye(3), atol=1e-6):
        raise ValueError("structural view requires orthogonal voxel axes")
    return grayscale(data)


def grayscale(data):
    if data.dtype.kind not in "buif" or not np.isfinite(data).all():
        raise ValueError("structural volume must contain finite real intensities")
    low, high = np.percentile(data, [1, 99])
    if low == high:
        low, high = float(data.min()), float(data.max())
    if low == high:
        return np.zeros(data.shape, dtype=np.uint8)
    return (255 * np.clip((data.astype(float) - low) / (high - low), 0, 1)).astype(np.uint8)


def slice_rgb(masks, k, background, axes=PLANES[2]):
    head = masks["head"].transpose(axes)[:, :, k]
    brain = masks["brain"].transpose(axes)[:, :, k]
    if background is None:
        palette = np.array([[21, 27, 36], [77, 99, 113], [179, 196, 202]], dtype=np.uint8)
        return palette[head.astype(np.uint8) + brain]
    pixels = np.repeat(background.transpose(axes)[:, :, k, None], 3, axis=2)
    for mask, color in ((head, [116, 158, 226]), (brain, [217, 153, 210])):
        pixels[mask & ~binary_erosion(mask)] = color
    return pixels


def load_files(head, brain, structural):
    masks, affines, code = load_mask_grid(head, brain)
    validate_head_extent(masks["head"])
    background = (load_background(structural, masks["head"].shape, affines["head"], code)
                  if structural else None)
    for array in (*masks.values(), *affines.values()):
        array.setflags(write=False)
    return (MappingProxyType(masks), MappingProxyType(affines)), background


def file_summary(paths):
    roles = ("Head", "Brain", "Structural")
    return "\n".join(f"{role}: {Path(path).name if path else 'None'}"
                     for role, path in zip(roles, paths))


def measurement_row(result, world, affines):
    source, target = result["source"], result["target"]
    roles = {"head": "exterior head-mask boundary", "brain": "brain-mask boundary"}
    end = np.asarray(result["closest_point_mm"])
    vector = end - world if source == "head" else world - end
    row = dict(source_role=roles[source], target_role=roles[target],
               world_frame="NIfTI world RAS+ (mm)",
               source_ijk_to_world_mm=json.dumps(affines[source].tolist()),
               target_ijk_to_world_mm=json.dumps(affines[target].tolist()),
               euclidean_distance_mm=result["distance_mm"],
               vector_status="coincident; direction undefined" if result["distance_mm"] == 0
                             else "head-to-brain geometric displacement",
               selection="voxel coordinates", click_canvas_x_px="", click_canvas_y_px="",
               click_slice_k="", snap_offset_px="", click_fixed_axis="", click_slice_index="")
    for label, values in (("source", world), ("target", end), ("head_to_brain", vector)):
        for axis, value in zip("xyz", values):
            row[f"{label}_{axis}_mm"] = float(value)
    return row


def slice_viewport(affine, axes, shape, canvas, margin=0, *, square_if_skew=False):
    """Fit the two native voxel axes to the raster; detect omitted in-plane skew."""
    basis = affine[:3, list(axes)]
    spacing = np.linalg.norm(basis, axis=0)
    cosine = np.dot(basis[:, 0] / spacing[0], basis[:, 1] / spacing[1])
    skew = abs(cosine) > 1e-6
    # Keep each viewer's previous rectangular approximation for sheared planes.
    extent = np.asarray(shape) * (1 if skew and square_if_skew else spacing)
    scale = min((np.asarray(canvas) - 2 * margin) / extent)
    w, h = (max(1, round(length * scale)) for length in extent)
    left, top = (canvas[0] - w) // 2, (canvas[1] - h) // 2
    return (left, top, w, h), skew


def project_world(points, inverse, axis, index):
    """Orthogonally project in world mm; positive distance means increasing slice index."""
    gradient = inverse[axis, :3]
    magnitude = np.linalg.norm(gradient)
    voxel = nib.affines.apply_affine(inverse, points)
    offsets = (voxel[:, axis] - index) / magnitude
    projected = points - offsets[:, None] * (gradient / magnitude)
    return nib.affines.apply_affine(inverse, projected), offsets


def export_measurement(view, title):
    row = view.export_row
    if row is None:
        return
    path = filedialog.asksaveasfilename(parent=view.root, title=title,
                                        defaultextension=".csv", filetypes=[("CSV", "*.csv")])
    if not path or row is not view.export_row:
        return
    def write_row(stream):
        writer = csv.DictWriter(stream, fieldnames=row.keys())
        writer.writeheader()
        writer.writerow(row)
    save_csv(view.root, path, write_row)


def save_csv(root, path, write):
    temporary = None
    try:
        with NamedTemporaryFile(mode="w", encoding="utf-8", newline="", delete=False,
                                dir=Path(path).parent) as stream:
            temporary = Path(stream.name)
            write(stream)
        temporary.replace(path)
    except OSError as error:
        messagebox.showerror("Could not export measurement", str(error), parent=root)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def synthetic_montage(reference, code):
    point = [40., 4.6, 60.2]  # synthetic scalp at voxel (15,14,10)
    doc = dict(space="NIfTI-RAS+-mm", reference_sha256=reference, xform_code=code,
               registration_provenance="Synthetic fixture in its generated structural frame",
               midsagittal_plane=dict(point_mm=point, right_unit_normal=[1,0,0]),
               electrodes=[dict(label="Synthetic A", side="midline", xyz_mm=point, position_uncertainty_mm=.1),
                           dict(label="Synthetic B", side="midline", xyz_mm=[40.,4.6,61.2],
                                position_uncertainty_mm=.1)])
    return doc


class MontageWindow:
    def __init__(self, root, native):
        self.root = root
        self.native = native
        self.records = None
        self.overlay = None
        root.title("Registered EEG montage · Research geometry")
        panel = ttk.Frame(root, padding=12)
        panel.pack(fill="both", expand=True)
        ttk.Label(panel, text=native.files.get()).pack(anchor="w")
        ttk.Label(panel, text="Registered scalp locations → declared pial mesh · NIfTI RAS+ mm").pack(anchor="w")
        actions = ttk.Frame(panel)
        actions.pack(anchor="w", pady=6)
        ttk.Button(actions, text="Open registered montage JSON…", command=self.open).pack(side="left")
        self.export_button = ttk.Button(actions, text="Export all rows CSV…", command=self.export)
        self.export_button.pack(side="left")
        self.export_button.state(["disabled"])
        self.overlay_button = ttk.Button(actions, text="View accepted sites on scalp…", command=self.open_overlay)
        self.overlay_button.pack(side="left")
        self.overlay_button.state(["disabled"])
        self.status = tk.StringVar(root, "Choose a montage registered to this structural reference.")
        ttk.Label(panel, textvariable=self.status, wraplength=650).pack(anchor="w")
        columns = ("Electrode", "Status", "Distance (mm)", "Reason")
        table = ttk.Frame(panel)
        table.pack(fill="both", expand=True)
        self.table = ttk.Treeview(table, columns=columns, show="headings", height=10)
        for column, width in zip(columns, (110, 85, 110, 350)):
            self.table.heading(column, text=column)
            self.table.column(column, width=width, anchor="w")
        scroll = ttk.Scrollbar(table, command=self.table.yview)
        self.table.configure(yscrollcommand=scroll.set)
        scroll.pack(side="right", fill="y")
        self.table.pack(fill="both", expand=True)

    def open(self):
        path = filedialog.askopenfilename(parent=self.root, title="Open registered montage",
                                          filetypes=[("Montage JSON", "*.json")])
        if not path:
            return
        self.load(path)

    def open_overlay(self):
        if self.overlay is None or not self.overlay.root.winfo_exists():
            sites = {row["label"]: np.array([row[f"electrode_{axis}_mm"] for axis in "xyz"])
                     for row in self.records or () if row["valid"]}
            if not sites:
                return
            try:
                self.overlay = RegisteredScalpView(self.root, self.native.session[0]["scalp"], sites, self.source_witnesses)
            except ValueError as error:
                self.status.set(f"Scalp display unavailable · {error}")
                return
        self.overlay.root.lift()

    def load(self, path):
        if self.overlay is not None and self.overlay.root.winfo_exists():
            self.overlay.root.destroy()
        self.overlay = None
        self.overlay_button.state(["disabled"])
        self.records = None
        self.export_button.state(["disabled"])
        self.table.delete(*self.table.get_children())
        self.source_witnesses = {}
        hashes = self.native.mesh_hashes
        try:
            records = read_montage(path, self.native.session, hashes["scalp"], hashes["pial"],
                                   source_witnesses=self.source_witnesses)
        except INPUT_ERRORS + (AttributeError, OverflowError) as error:
            self.status.set(f"Montage rejected · {error}")
            return
        self.records = records
        valid = sum(row["valid"] for row in records)
        if valid:
            self.overlay_button.state(["!disabled"])
        self.status.set(f"{Path(path).name} · {valid} accepted · {len(records)-valid} rejected")
        for row in records:
            distance = f"{row['distance_mm']:.4f}" if row["valid"] else ""
            self.table.insert("", "end", values=(row["label"], "Accepted" if row["valid"] else "Rejected",
                                                  distance, row["reason"]))
        self.export_button.state(["!disabled"])

    def export(self):
        records = self.records
        if records is None:
            return
        path = filedialog.asksaveasfilename(parent=self.root, title="Export registered montage CSV",
                                            defaultextension=".csv", filetypes=[("CSV", "*.csv")])
        if path and self.root.winfo_exists() and self.records is records:
            save_csv(self.root, path, lambda stream: write_records(stream, records))


def nested_head_surfaces():
    """Closed synthetic ellipsoids with shared topology and explicit polar vertices."""
    sectors = 16
    points = [[0, 0, -1]]
    faces = []
    for latitude in np.linspace(-np.pi/2, np.pi/2, 11)[1:-1]:
        for longitude in np.arange(sectors) * (2*np.pi/sectors):
            points.append([np.cos(latitude)*np.cos(longitude),
                           np.cos(latitude)*np.sin(longitude), np.sin(latitude)])
    north = len(points)
    points.append([0, 0, 1])
    for j in range(sectors):
        a, b = 1+j, 1+(j+1) % sectors
        faces.append((0, b, a))
        while a+sectors < north:
            faces.extend(((a, b, b+sectors), (a, b+sectors, a+sectors)))
            a, b = a+sectors, b+sectors
        faces.append((a, b, north))
    unit = np.asarray(points)
    return (unit*[72, 88, 104], unit*[60, 72, 84]), faces


class PialInspection:
    def __init__(self, parent):
        self.root = tk.Toplevel(parent)
        self.root.title("Research · Pial alignment inspection")
        self.volume = None
        self.status = tk.StringVar(self.root, "Open a reference MRI and its registered pial NPZ.")
        controls = ttk.Frame(self.root, padding=6)
        controls.pack()
        ttk.Button(controls,text="Open MRI and pial NPZ…",command=self.open).pack(side="left")
        self.fs_pair = ttk.Button(controls,text="Open FreeSurfer hemispheres…",command=self.open_pair)
        self.fs_pair.pack(side="left")
        self.demo = ttk.Button(controls,text="Synthetic contour example",command=self.example)
        self.demo.pack(side="left")
        self.plane = ttk.Combobox(controls,state="readonly",width=17)
        self.plane.pack(side="left")
        self.plane.bind("<<ComboboxSelected>>", lambda _: self.change_plane())
        self.receipt = None
        self.export_button = ttk.Button(self.root,text="Save inspection receipt…",command=self.save_receipt)
        self.export_button.pack()
        self.export_button.state(["disabled"])
        self.slider = tk.Scale(self.root,from_=0,to=0,orient="horizontal",command=lambda _: self.draw())
        self.slider.pack(fill="x")
        self.canvas = tk.Canvas(self.root,width=480,height=340,bg="#18212a",highlightthickness=0)
        self.canvas.pack()
        ttk.Label(self.root,textvariable=self.status,padding=6).pack()

    def invalidate_receipt(self):
        self.receipt = None
        self.export_button.state(["disabled"])

    def save_receipt(self):
        if self.receipt is None:
            return
        output = filedialog.asksaveasfilename(title="Save inspection receipt to a new file",
                                              defaultextension=".json",parent=self.root)
        if not output:
            return
        try:
            with TemporaryDirectory(dir=Path(output).parent) as folder:
                tmp = Path(folder)/"receipt.json"
                tmp.write_text(json.dumps(self.receipt,indent=2,allow_nan=False)+"\n",encoding="utf-8")
                os.link(tmp,output)
        except OSError as error:
            messagebox.showerror("Receipt was not saved",str(error),parent=self.root)

    def open(self):
        paths = []
        for prompt in ("Select reference MRI (NIfTI)", "Select matched pial surface (NPZ)"):
            path = filedialog.askopenfilename(title=prompt,parent=self.root)
            if not path:
                return
            paths.append(path)
        try:
            self.load(*paths,"Registered pial NPZ")
        except INPUT_ERRORS as error:
            messagebox.showerror("Inspection load rejected",str(error),parent=self.root)

    def open_pair(self):
        reference = filedialog.askopenfilename(title="Select matching scanner-space NIfTI",parent=self.root)
        if not reference:
            return
        folder = filedialog.askdirectory(title="Select one FreeSurfer reconstruction (mri and surf folders)",
                                         parent=self.root)
        if not folder:
            return
        try:
            self.load_pair(reference, Path(folder))
        except INPUT_ERRORS + (RuntimeError, np.linalg.LinAlgError) as error:
            messagebox.showerror("Hemisphere pair rejected",str(error),parent=self.root)

    def load_pair(self, reference, folder):
        self.invalidate_receipt()
        folder = folder.resolve()
        orig = folder/"mri"/"orig.mgz"
        sources = {side: folder/"surf"/f"{prefix}.pial" for side,prefix in
                   (("left","lh"),("right","rh"))}
        for path in (orig,*sources.values()):
            if not path.is_file() or path.resolve() != path:
                raise ValueError(f"Expected a regular, unlinked {path.relative_to(folder)} in this reconstruction")
        if sources["left"].samefile(sources["right"]):
            raise ValueError("Duplicate hemisphere file")
        with TemporaryDirectory() as work:
            meshes, receipts = {}, {}
            original_digest = file_digest(orig)
            for side, path in sources.items():
                meshes[side] = Path(work)/f"{side}.npz"
                before = file_digest(path)
                receipts[side] = convert(path,orig,reference,"pial",meshes[side])
                if before != receipts[side]["surface_sha256"] or original_digest != receipts[side]["orig_sha256"]:
                    raise ValueError("FreeSurfer input changed during conversion")
            if receipts["left"]["surface_sha256"] == receipts["right"]["surface_sha256"]:
                raise ValueError("Duplicate hemisphere contents")
            if receipts["left"]["orig_sha256"] != receipts["right"]["orig_sha256"]:
                raise ValueError("FreeSurfer reference changed during import")
            self.load_layers(reference,meshes,"FreeSurfer · left teal / right amber",receipts)

    def load(self, reference, mesh, label):
        self.load_layers(reference,{"pial":mesh},label)

    def load_layers(self, reference, meshes, label, conversions=None):
        self.invalidate_receipt()
        before = file_digest(reference)
        volume, affine, code, digest = read_reference(reference)
        inverse = np.linalg.inv(affine)
        if before != digest:
            raise ValueError("Structural reference changed during import")
        receipt = dict(schema_version=1,scope="Geometry loaded; anatomical alignment not certified.",
                       frame="NIfTI-RAS+-mm",xform_code=code,structural_sha256=digest,
                       voxel_to_world_mm=affine.tolist(),surfaces=[])
        voxels = {}
        for side,mesh in meshes.items():
            raw = Path(mesh).read_bytes()
            mesh_digest = hashlib.sha256(raw).hexdigest()
            layer = dict(role="pial",hemisphere=side if conversions else "unspecified",
                         input_format="registered NPZ",source_sha256=mesh_digest,
                         source_frame="NIfTI-RAS+-mm",source_to_world_mm=np.eye(4).tolist())
            if conversions:
                conversion = conversions[side]
                if conversion["structural_sha256"] != digest or conversion["output_sha256"] != mesh_digest:
                    raise ValueError("Converted input changed during import")
                layer.update(input_format="FreeSurfer triangle",source_frame="tkregister RAS mm",
                             source_sha256=conversion["surface_sha256"],orig_sha256=conversion["orig_sha256"],
                             converted_npz_sha256=mesh_digest,source_to_world_mm=conversion["surface_to_scanner_mm"])
            world = read_surface(io.BytesIO(raw),"pial",digest,code,inverse,volume.shape)
            voxels[side] = nib.affines.apply_affine(inverse,world)
            layer["triangle_count"] = len(world)
            receipt["surfaces"].append(layer)
        if "left" in voxels and np.array_equal(voxels["left"],voxels["right"]):
            raise ValueError("Identical hemisphere triangles")
        background = grayscale(volume)
        self.volume, self.affine, self.triangles, self.label = background, affine, voxels, label
        self.plane.configure(values=plane_names(affine))
        self.plane.current(2)
        self.change_plane()
        self.receipt = receipt
        self.export_button.state(["!disabled"])

    def change_plane(self):
        if self.volume is None:
            return
        count = self.volume.shape[self.plane.current()]
        self.slider.configure(to=count-1)
        self.slider.set(count//2)
        self.draw()

    def draw(self):
        if self.volume is None:
            return
        self.canvas.delete("all")
        u,v,axis = PLANES[self.plane.current()]
        index = self.slider.get()
        plane = self.volume.transpose(u,v,axis)[:,:,index]
        (x,y,w,h),skew = slice_viewport(self.affine,(u,v),plane.shape,(480,340),square_if_skew=True)
        nu,nv = plane.shape
        xs = ((np.arange(w)+.5)*nu/w).astype(int)
        ys = ((np.arange(h)+.5)*nv/h).astype(int)
        pixels = plane[xs[None,:],ys[:,None]]
        self.image = tk.PhotoImage(data=f"P5\n{w} {h}\n255\n".encode()+pixels.tobytes(),format="PPM")
        self.canvas.create_image(x,y,anchor="nw",image=self.image)
        count = coplanar = 0
        for side, triangles in self.triangles.items():
            segments,flat = slice_segments(triangles,axis,index)
            count += len(segments)
            coplanar += flat
            color = "#ffbf69" if side == "right" else "#73ffdb"
            for line in (segments[:,:,[u,v]]+.5)*[w/nu,h/nv]+[x,y]:
                self.canvas.create_line(*line.ravel(),fill=color,width=2,tags=("contour",side))
        note = "Pial intersection" if count else "No intersection segments"
        self.status.set(f"{self.label} · {note} · +{'ijk'[u]} right, +{'ijk'[v]} down"
                        + (" · skew omitted" if skew else "")
                        + (f" · {coplanar} coplanar faces omitted" if coplanar else ""))

    def example(self):
        with TemporaryDirectory() as folder:
            ref,mesh = Path(folder,"phantom.nii"),Path(folder,"pial.npz")
            center = np.array([32,28,20])
            radii = np.array([18,21,14])
            grid = (np.indices((65,57,41)).T-center)/radii
            intensity = 180*np.exp(-.8*np.linalg.norm(grid,axis=-1)**2)
            affine = np.diag([-1.5,1.25,2.,1.])
            affine[:3,3] = [48,-35,-40]
            img = nib.Nifti1Image(intensity.T.astype("uint8"),affine)
            img.header.set_xyzt_units("mm")
            nib.save(img,ref)
            ring = np.arange(32)*2*np.pi/32
            unit = np.vstack((np.column_stack((np.cos(ring),np.sin(ring),np.zeros(32))),[0,0,-1],[0,0,1]))
            faces = [(i,(i+1)%32,pole) for pole in (32,33) for i in range(32)]
            np.savez(mesh,role="pial",space="NIfTI-RAS+-mm",xform_code=2,
                     reference_sha256=hashlib.sha256(ref.read_bytes()).hexdigest(),
                     vertices=nib.affines.apply_affine(affine,center+radii*unit),faces=faces)
            self.load(ref,mesh,"Synthetic bipyramid")


class SurfaceWindow:
    def __init__(self, root):
        self.root = root
        root.title("Experimental · Native surface measurement")
        panel = ttk.Frame(root, padding=12)
        panel.pack()
        self.session = None
        self.endpoints = None
        self.slice_index = tk.IntVar(root)
        self.offsets = tk.StringVar(root)
        self.files = tk.StringVar(root, "Select a structural reference and two native meshes.")
        self.source = tk.StringVar(root, "scalp")
        self.point = tk.StringVar(root)
        self.result = tk.StringVar(root)
        ttk.Button(panel, text="Open reference and meshes…", command=self.open).pack(anchor="w")
        self.convert_button = ttk.Button(panel, text="Convert and open FreeSurfer surfaces…",
                                         command=self.convert_surfaces)
        self.convert_button.pack(anchor="w")
        self.montage_window = None
        self.montage_button = ttk.Button(panel, text="Registered EEG montage…", command=self.open_montage)
        self.montage_button.pack(anchor="w")
        self.montage_button.state(["disabled"])
        self.scene = None
        self.scene_button = ttk.Button(panel, text="Inspect surfaces in 3D…", command=self.open_scene)
        self.scene_button.pack(anchor="w")
        self.scene_button.state(["disabled"])
        self.example_button = ttk.Button(panel, text="Open synthetic 8 mm example", command=self.example)
        self.example_button.pack(anchor="w")
        self.off_slice_button = ttk.Button(panel, text="Open synthetic off-slice example (10 mm)",
                                          command=lambda: self.example(off_slice=True))
        self.off_slice_button.pack(anchor="w")
        ttk.Label(panel, textvariable=self.files, justify="left").pack(anchor="w")
        ttk.Label(panel, text="Source surface").pack(anchor="w", pady=(8, 0))
        ttk.Combobox(panel, textvariable=self.source, values=("scalp", "pial"),
                     state="readonly").pack(anchor="w")
        ttk.Label(panel, text="Source XYZ on mesh · NIfTI RAS+ world mm").pack(anchor="w", pady=(8, 0))
        entry = ttk.Entry(panel, textvariable=self.point, width=42)
        entry.pack(anchor="w")
        actions = ttk.Frame(panel)
        actions.pack(anchor="w")
        self.preview = ttk.Button(actions, text="Preview nearest source XYZ", command=self.preview_projection)
        self.preview.pack(side="left")
        self.preview.state(["disabled"])
        self.accept = ttk.Button(actions, text="Use proposed XYZ", command=self.accept_projection)
        self.accept.pack(side="left")
        self.accept.state(["disabled"])
        self.proposal = None
        self.proposal_text = tk.StringVar(root)
        ttk.Label(panel, textvariable=self.proposal_text, justify="left").pack(anchor="w")
        self.button = ttk.Button(panel, text="Measure", command=self.measure)
        self.button.pack(anchor="w", pady=5)
        self.button.state(["disabled"])
        self.export_row = None
        self.accepted_projection = None
        self.export_button = ttk.Button(panel, text="Export native measurement CSV…",
                                        command=lambda: export_measurement(self, "Export native measurement CSV"))
        self.export_button.pack(anchor="w")
        self.export_button.state(["disabled"])
        ttk.Label(panel, textvariable=self.result, justify="left").pack(anchor="w")
        controls = ttk.Frame(panel)
        controls.pack()
        self.plane = ttk.Combobox(controls, state="readonly", width=18)
        self.plane.pack(side="left")
        self.plane.bind("<<ComboboxSelected>>", lambda _: self.change_plane())
        for i, name in enumerate(("source", "target")):
            ttk.Button(controls, text=f"Center {name}", command=lambda n=i: self.center(n)).pack(side="left")
        self.slider = tk.Scale(panel, from_=0, to=0, orient="horizontal", variable=self.slice_index,
                               command=lambda _: self.render())
        self.slider.pack(fill="x")
        self.canvas = tk.Canvas(panel, width=320, height=240, bg="#18212a", highlightthickness=0)
        self.canvas.pack()
        self.canvas.bind("<Button-1>", self.preview_slice_click)
        ttk.Label(panel, text="Click the slice to preview a projection onto the selected surface.").pack()
        ttk.Label(panel, textvariable=self.offsets, justify="left").pack()
        entry.bind("<Return>", lambda _: self.measure())
        for variable in (self.point, self.source):
            variable.trace_add("write", self.clear_result)

    def open(self):
        paths = []
        for role, pattern in (("Structural reference", ("*.nii", "*.nii.gz")),
                              ("Outer scalp", "*.npz"), ("Pial", "*.npz")):
            path = filedialog.askopenfilename(parent=self.root, title=role,
                                              filetypes=[(role, pattern)])
            if not path:
                return
            paths.append(path)
        labels = ("Reference", "Scalp", "Pial")
        self.load(paths, "\n".join(f"{role}: {Path(path).name}" for role, path in zip(labels, paths)))

    def convert_surfaces(self):
        paths = []
        for title, pattern in (("Structural NIfTI (scanner coordinates)", ("*.nii", "*.nii.gz")),
                               ("Matching FreeSurfer reference", ("*.mgh", "*.mgz")),
                               ("Outer scalp triangle surface (tkregister RAS mm)", "*"),
                               ("Pial triangle surface (tkregister RAS mm)", "*")):
            path = filedialog.askopenfilename(parent=self.root, title=title, filetypes=[(title, pattern)])
            if not path:
                return
            paths.append(Path(path))
        structural, orig, scalp, pial = paths
        parent = filedialog.askdirectory(parent=self.root, mustexist=True,
                                         title="Choose parent folder for a new converted surface pair")
        if not parent:
            return
        folder = None
        created = []
        try:
            if scalp.samefile(pial):
                raise ValueError("Select distinct scalp and pial surfaces.")
            folder = Path(mkdtemp(prefix="brain-ruler-surfaces-", dir=parent))
            for role, path in (("scalp", scalp), ("pial", pial)):
                output = folder / (role + ".npz")
                receipt = convert(path, orig, structural, role, output)
                created.append(output)
                record = folder / (role + "-receipt.json")
                with record.open("x", encoding="utf-8") as stream:
                    created.append(record)
                    json.dump(receipt, stream, indent=2, allow_nan=False)
            label = (f"Reference: {structural.name}\nConverted scalp: {scalp.name} · Pial: {pial.name}"
                     f"\nSurface RAS → scanner RAS (mm) · NPZ and transform receipts in {folder}")
            if self.load([structural, folder / "scalp.npz", folder / "pial.npz"], label):
                return
        except INPUT_ERRORS + (RuntimeError, np.linalg.LinAlgError) as error:
            self.clear_result()
            messagebox.showerror("FreeSurfer conversion rejected", str(error), parent=self.root)
        for item in created:
            item.unlink(missing_ok=True)
        if folder is not None:
            folder.rmdir()

    def open_scene(self):
        if self.scene is None or not self.scene.root.winfo_exists():
            self.scene = Native3D(self.root, self.session[0])
        self.scene.points = self.endpoints
        self.scene.draw()
        self.scene.root.lift()

    def open_montage(self):
        if self.montage_window is None or not self.montage_window.winfo_exists():
            self.montage_window = tk.Toplevel(self.root)
            self.montage = MontageWindow(self.montage_window, self)
        self.montage_window.lift()

    def load(self, paths, label):
        if self.montage_window is not None and self.montage_window.winfo_exists():
            self.montage_window.destroy()
        try:
            mesh_bytes = [Path(path).read_bytes() for path in paths[1:]]
            session, volume, affine = load_surface_reference(paths[0], *(io.BytesIO(raw) for raw in mesh_bytes))
            hashes = {role: hashlib.sha256(raw).hexdigest()
                      for role, raw in zip(("scalp", "pial"), mesh_bytes)}
            background = grayscale(volume)
        except INPUT_ERRORS as error:
            self.clear_result()
            messagebox.showerror("Surface selection rejected", str(error), parent=self.root)
            return False
        self.montage_button.state(["!disabled"])
        if self.scene is not None and self.scene.root.winfo_exists():
            self.scene.root.destroy()
        self.scene = None
        self.scene_button.state(["!disabled"])
        self.mesh_hashes = hashes
        self.session, self.background = session, background
        self.affine = affine
        self.inverse = np.linalg.inv(affine)
        self.plane.configure(values=plane_names(affine))
        self.plane.current(2)
        self.point.set("")
        self.change_plane()
        self.files.set(label)
        self.button.state(["!disabled"])
        self.preview.state(["!disabled"])
        return True

    def example(self, *, montage=False, off_slice=False, head=False):
        with TemporaryDirectory() as folder:
            ref = Path(folder) / "reference.nii"
            affine = np.array([[2,0,0,10], [0,2.4,-2.4,-5], [0,1.8,3.2,3], [0,0,0,1.]])
            faces = [[0, 1, 2]]
            if head:
                affine = np.diag([6., 7., 12., 1.])
                affine[:3, 3] = [-90, -98, -108]
                patches, faces = nested_head_surfaces()
                source = [0, 0, 104]
                label = "Synthetic 3D head · Nested ellipsoids (20 mm)"
            elif off_slice:
                affine = np.diag([1., 1., 2., 1.])
                affine[:3, 3] = [-15, -14, -18]
                # Every base vertex satisfies 0.6*x + 0.8*z = 0.
                base = np.array([[-4.,-5,3], [4,-5,-3], [0,8,0]])
                patches = (base, base + [6, 0, 8])
                source = [0, 0, 0]
                label = "Synthetic example · Off-slice parallel patches (10 mm)"
            else:
                patches = [nib.affines.apply_affine(affine, [[8,7,k],[23,7,k],[14,22,k]]) for k in (10,8)]
                source = nib.affines.apply_affine(affine, [15,14,10])
                label = "Synthetic example · Parallel triangles (8 mm)"
            i,j,k = np.indices((31,29,19))
            intensity = 100*np.exp(-((i-15)**2/90+(j-14)**2/80+(k-9)**2/32))
            image = nib.Nifti1Image(intensity.astype("uint8"), affine)
            image.header.set_xyzt_units("mm")
            nib.save(image, ref)
            digest = hashlib.sha256(ref.read_bytes()).hexdigest()
            paths = [ref]
            for role, vertices in zip(("scalp", "pial"), patches):
                path = Path(folder) / (role + ".npz")
                np.savez(path, vertices=vertices, faces=faces, role=role, space="NIfTI-RAS+-mm",
                         reference_sha256=digest, xform_code=2)
                paths.append(path)
            if self.load(paths, label):
                self.source.set("scalp")
                self.point.set(" ".join(map(str, source)))
                self.measure()
                if head:
                    self.open_scene()
                    self.scene.root.title(label)
                    ttk.Label(self.scene.root, text=label).pack()
                if montage:
                    path = Path(folder, "synthetic-montage.json")
                    path.write_text(json.dumps(synthetic_montage(digest, self.session[2])))
                    self.open_montage()
                    self.montage.load(path)

    def entered_xyz(self):
        point = [float(v) for v in self.point.get().split()]
        if len(point) != 3 or not np.isfinite(point).all():
            raise ValueError("Enter three finite world XYZ coordinates in mm.")
        return point

    def preview_slice_click(self, event):
        if self.session is None:
            return
        left, top, w, h, u, v, axis, index = self.displayed_slice
        x, y = event.x - left, event.y - top
        if not (0 <= x < w and 0 <= y < h):
            self.point.set("")
            self.proposal_text.set("Click inside the structural image.")
            return
        # Invert the displayed pixel-center map without rounding to a voxel center.
        voxel = np.empty(3)
        voxel[u] = (x + .5) * self.background.shape[u] / w - .5
        voxel[v] = (y + .5) * self.background.shape[v] / h - .5
        voxel[axis] = index
        world = nib.affines.apply_affine(self.affine, voxel)
        self.point.set(" ".join(map(str, world)))
        self.preview_projection()

    def preview_projection(self):
        self.clear_result()
        try:
            entered = self.entered_xyz()
            result = propose_source(self.session, self.source.get(), entered)
        except ValueError as error:
            self.proposal_text.set(str(error))
            return
        self.proposal = result["closest_point_mm"]
        def xyz(values):
            return ", ".join(f"{v:.8f}" for v in values)
        self.proposal_text.set(f"Entered XYZ (mm)   {xyz(entered)}\n"
                               f"Proposed {self.source.get()} XYZ (mm)   {xyz(self.proposal)}\n"
                               f"Displacement   {result['distance_mm']:.6f} mm")
        self.accept.state(["!disabled"])

    def accept_projection(self):
        if self.proposal is None:
            return
        entered = self.entered_xyz()
        displacement = float(np.linalg.norm(np.subtract(self.proposal, entered)))
        receipt = self.proposal_text.get()
        self.point.set(" ".join(map(str, self.proposal)))
        self.accepted_projection = entered, displacement
        self.proposal_text.set("Applied projection\n" + receipt)
        self.measure()

    def clear_result(self, *_):
        self.accepted_projection = None
        self.export_row = None
        self.export_button.state(["disabled"])
        self.proposal = None
        self.proposal_text.set("")
        self.accept.state(["disabled"])
        self.result.set("")
        self.endpoints = None
        self.render()

    def change_plane(self):
        if self.session is None:
            return
        axis = self.plane.current()
        self.slider.configure(to=self.background.shape[axis]-1)
        self.slice_index.set(self.background.shape[axis]//2)
        if self.endpoints is None:
            self.render()
        else:
            self.center(0)

    def center(self, which):
        if self.endpoints is not None:
            axis = self.plane.current()
            ijk = nib.affines.apply_affine(self.inverse, self.endpoints[which])
            self.slice_index.set(int(np.clip(np.floor(ijk[axis]+.5), 0, self.background.shape[axis]-1)))
            self.render()

    def render(self):
        if self.scene is not None and self.scene.root.winfo_exists() and self.scene.points is not self.endpoints:
            self.scene.points = self.endpoints
            self.scene.draw()
        self.canvas.delete("all")
        self.offsets.set("")
        if self.session is None:
            return
        u, v, axis = PLANES[self.plane.current()]
        index = int(np.clip(self.slice_index.get(), 0, self.background.shape[axis]-1))
        plane = self.background.transpose(u,v,axis)[:,:,index]
        nu, nv = plane.shape
        (left, top, w, h), skew = slice_viewport(
            self.affine, (u, v), plane.shape, (320, 240), square_if_skew=True)
        self.displayed_slice = left, top, w, h, u, v, axis, index
        xs = ((np.arange(w)+.5)*nu/w).astype(int)
        ys = ((np.arange(h)+.5)*nv/h).astype(int)
        pixels = plane[xs[None,:],ys[:,None]]
        self.image = tk.PhotoImage(data=f"P5\n{w} {h}\n255\n".encode()+pixels.tobytes(), format="PPM")
        self.canvas.create_image(left,top,anchor="nw",image=self.image)
        text = f"Voxel grid · +{'ijk'[u]} right, +{'ijk'[v]} down · {'ijk'[axis]} = {index}"
        if skew:
            text += " · skew not displayed"
        if self.endpoints is not None:
            positions, offsets = project_world(self.endpoints, self.inverse, axis, index)
            pixels = np.column_stack((left+(positions[:,u]+.5)*w/nu, top+(positions[:,v]+.5)*h/nv))
            self.canvas.create_line(*pixels.ravel(), fill="#fff3ab", width=2, dash=(4,3), tags="projection")
            displacement = self.affine[:3,:3] @ (positions[1] - positions[0])
            text += f"\nDashed line: in-plane projection {np.linalg.norm(displacement):.3f} mm"
            for (x,y), delta, label, color, r in zip(pixels, offsets, ("Source","Target"),
                                                   ("#ffae58","#69e2d0"), (7,4)):
                self.canvas.create_oval(x-r,y-r,x+r,y+r,outline=color,width=2,
                                        fill=color if abs(delta)<1e-6 else "", tags="endpoint")
                if abs(delta) < 1e-6:
                    location = "on plane · 0 mm"
                else:
                    location = f"projected · {delta:+.3f} mm from plane" if abs(delta) >= .0005 else f"projected · {delta:+.2e} mm from plane"
                text += f"\n{label} ({'orange' if label=='Source' else 'teal'}) · {location}"
        self.offsets.set(text)

    def measure(self):
        if self.session is None:
            return
        try:
            point = self.entered_xyz()
            result = measure_surfaces(self.session, self.source.get(), point)
        except ValueError as error:
            self.clear_result()
            self.result.set(str(error))
            return
        lines = [f"3D distance {result['distance_mm']:.6f} mm"]
        for role, xyz in ((result["source"], point), (result["target"], result["closest_point_mm"])):
            lines.append(f"{role.title()} XYZ (mm)   " + ", ".join(f"{v:.6f}" for v in xyz))
        self.result.set("\n".join(lines))
        self.endpoints = np.array([point, result["closest_point_mm"]])
        source, target = result["source"], result["target"]
        entered, displacement = self.accepted_projection or (("", "", ""), "")
        row = dict(measurement_type="native triangular surfaces", world_frame=result["space"],
                   xform_code=result["xform_code"], reference_sha256=result["reference_sha256"],
                   source_role=source, target_role=target, source_mesh_sha256=self.mesh_hashes[source],
                   target_mesh_sha256=self.mesh_hashes[target], euclidean_distance_mm=result["distance_mm"],
                   source_selection="accepted projection" if self.accepted_projection else "entered XYZ",
                   projection_displacement_mm=displacement)
        for name, coords in (("source", point), ("target", result["closest_point_mm"]),
                             ("projection_entered", entered)):
            for axis, value in zip("xyz", coords):
                row[f"{name}_{axis}_mm"] = value
        self.export_row = row
        self.export_button.state(["!disabled"])
        self.center(0)


class Viewer:
    def __init__(self, root, pair, source, point, background=None, paths=None, example=None):
        self.root = root
        self.pair = pair
        self.triangles = session_surfaces(pair[0])
        self.background = background
        self.overlay = None
        root.title("Brain-Ruler · Research geometry")
        frame = ttk.Frame(root, padding=12)
        frame.pack()
        ttk.Label(frame, text="Segmented surface distance", font=("TkDefaultFont", 16)).pack(anchor="w")
        files = ttk.Frame(frame)
        files.pack(anchor="w", pady=4)
        ttk.Button(files, text="Open masks…", command=self.open_files).pack(side="left")
        self.include_structural = tk.BooleanVar(value=False)
        ttk.Checkbutton(files, text="Include structural image", variable=self.include_structural).pack(side="left")
        self.montage_demo_window = None
        self.montage_demo_button = ttk.Button(frame, text="Synthetic registered montage demo…",
                                               command=self.open_montage_demo)
        self.montage_demo_button.pack(anchor="w")
        self.inspection = None
        self.inspect_button = ttk.Button(frame,text="Inspect pial alignment…",command=self.open_inspection)
        self.inspect_button.pack(anchor="w")
        self.route_scene = None
        self.route_button = ttk.Button(frame, text="Synthetic 3D four-landmark tracks…", command=self.open_tracks)
        self.route_button.pack(anchor="w")
        self.eeg_preview = None
        self.eeg_preview_button = ttk.Button(frame, text="Synthetic 10–20 preview (19 sites + 2 anchors)…",
                                             command=self.open_eeg_preview)
        self.eeg_preview_button.pack(anchor="w")
        self.head_demo_window = None
        self.head_demo_button = ttk.Button(frame, text="Open synthetic 3D head (20 mm)",
                                           command=self.open_head_demo)
        self.head_demo_button.pack(anchor="w")
        self.surface_window = None
        ttk.Button(frame, text="Experimental native surfaces…", command=self.open_surfaces).pack(anchor="w")
        self.demo_window = None
        self.demo_button = ttk.Button(files, text="Synthetic landmark demo…", command=self.open_demo)
        self.demo_button.pack(side="left", padx=4)
        examples = ttk.Menubutton(frame, text="Open synthetic volume example ▾")
        menu = tk.Menu(examples, tearoff=False)
        for name in NAMES:
            menu.add_command(label=name, command=lambda n=name: self.open_example(n))
        examples.configure(menu=menu)
        examples.pack(anchor="w")
        self.files = tk.StringVar(value=f"Synthetic volume · {example}" if example else
                                  (file_summary(paths) if paths else ""))
        ttk.Label(frame, textvariable=self.files, wraplength=430, justify="left").pack(anchor="w")
        controls = ttk.Frame(frame)
        controls.pack(anchor="w", pady=8)
        ttk.Label(controls, text="From").pack(side="left")
        self.source = tk.StringVar(value=source)
        direction = ttk.Combobox(controls, textvariable=self.source, values=("head", "brain"),
                                 state="readonly", width=6)
        direction.pack(side="left", padx=5)
        self.point = tk.StringVar(value=" ".join(map(str, point)) if point else "")
        ttk.Label(controls, text="Source voxel (i j k)").pack(side="left")
        entry = ttk.Entry(controls, textvariable=self.point, width=20)
        entry.pack(side="left", padx=5)
        ttk.Button(controls, text="Measure", command=self.draw).pack(side="left")
        self.picking = tk.BooleanVar(value=False)
        ttk.Checkbutton(frame, text="Pick source boundary on slice (within 5 pixels)",
                        variable=self.picking).pack(anchor="w")
        self.view = tk.Canvas(frame, width=400, height=320, bg="#151b24", highlightthickness=0)
        self.view.pack(fill="x")
        self.view.bind("<Button-1>", self.pick)
        self.export_button = ttk.Button(frame, text="Export measurement CSV…", command=self.export)
        self.export_button.pack(anchor="w", pady=4)
        self.status = tk.StringVar()
        ttk.Label(frame, textvariable=self.status, justify="left", wraplength=430).pack(anchor="w", pady=6)
        nav = ttk.Frame(frame)
        nav.pack(anchor="w")
        self.plane = ttk.Combobox(nav, values=plane_names(pair[1]["head"]), state="readonly", width=20)
        self.plane.current(2)
        self.plane.pack(side="left")
        self.plane.bind("<<ComboboxSelected>>", lambda _: self.change_plane())
        for index, name in enumerate(("Source", "Target")):
            ttk.Button(nav, text=f"Center {name.lower()}", command=lambda i=index: self.center(i)).pack(side="left")
        self.orientation = tk.StringVar()
        ttk.Label(frame, textvariable=self.orientation).pack(anchor="w")
        self.k = tk.IntVar(value=pair[0]["head"].shape[2] // 2)
        self.slider = tk.Scale(frame, label="Voxel slice",
                               from_=0, to=pair[0]["head"].shape[2]-1, orient="horizontal",
                               variable=self.k, command=lambda _: self.render())
        self.slider.pack(fill="x")
        self.legend = ttk.Label(frame, text="Blue · head outline     Mauve · brain outline")
        if background is not None:
            self.legend.pack(anchor="w")
        self.point.trace_add("write", self.clear)
        direction.bind("<<ComboboxSelected>>", lambda _: self.draw())
        entry.bind("<Return>", lambda _: self.draw())
        self.clear()
        if point:
            self.draw()

    def open_inspection(self):
        if self.inspection is None or not self.inspection.root.winfo_exists():
            self.inspection = PialInspection(self.root)
        self.inspection.root.lift()

    def open_tracks(self):
        if self.route_scene is None or not self.route_scene.root.winfo_exists():
            self.route_scene = RouteScene(self.root)
        self.route_scene.root.lift()

    def open_eeg_preview(self):
        if self.eeg_preview is None or not self.eeg_preview.root.winfo_exists():
            (scalp, inner), faces = nested_head_surfaces()
            self.eeg_preview = SyntheticEEGView(self.root, scalp, inner, np.asarray(faces))
        self.eeg_preview.root.lift()

    def open_head_demo(self):
        if self.head_demo_window is None or not self.head_demo_window.winfo_exists():
            self.head_demo_window = tk.Toplevel(self.root)
            self.head_demo = SurfaceWindow(self.head_demo_window)
        self.head_demo.example(head=True)

    def open_montage_demo(self):
        if self.montage_demo_window is None or not self.montage_demo_window.winfo_exists():
            self.montage_demo_window = tk.Toplevel(self.root)
            self.montage_demo = SurfaceWindow(self.montage_demo_window)
        self.montage_demo.example(montage=True)

    def open_surfaces(self):
        if self.surface_window is None or not self.surface_window.winfo_exists():
            self.surface_window = tk.Toplevel(self.root)
            self.native = SurfaceWindow(self.surface_window)
        self.surface_window.lift()

    def open_demo(self):
        if self.demo_window is None or not self.demo_window.winfo_exists():
            self.demo_window = tk.Toplevel(self.root)
            self.demo = ArcDemo(self.demo_window)
        self.demo_window.lift()

    def open_example(self, name):
        with TemporaryDirectory() as folder:
            paths = write_example(Path(folder) / "example", name)
            pair, background = load_files(*paths)
        self.replace_volume(pair, background, f"Synthetic volume · {name}")
        self.source.set("head")
        self.point.set(" ".join(map(str, HEAD_POINTS[NAMES.index(name)])))
        self.draw()

    def open_files(self):
        paths = []
        roles = ["head mask", "brain mask"]
        if self.include_structural.get():
            roles.append("structural image")
        for role in roles:
            path = filedialog.askopenfilename(parent=self.root, title=f"Select {role}",
                                              filetypes=[("NIfTI", ("*.nii", "*.nii.gz"))])
            if not path:
                return
            paths.append(path)
        if len(paths) == 2:
            paths.append(None)
        try:
            pair, background = load_files(*paths)
        except (ValueError, KeyError, OSError, EOFError, nib.filebasedimages.ImageFileError,
                nib.spatialimages.HeaderDataError, np.linalg.LinAlgError) as error:
            messagebox.showerror("Could not open selection",
                                 f"{file_summary(paths)}\n\n{error}\n\nPrevious session retained.",
                                 parent=self.root)
            return

        self.replace_volume(pair, background, file_summary(paths))

    def replace_volume(self, pair, background, label):
        self.pair, self.background = pair, background
        self.triangles = session_surfaces(pair[0])
        self.overlay = None
        self.plane.configure(values=plane_names(pair[1]["head"]))
        self.plane.current(2)
        self.change_plane()
        self.files.set(label)
        self.root.title("Brain-Ruler · Research geometry")
        if background is None:
            self.legend.pack_forget()
        else:
            self.legend.pack(anchor="w")
        self.point.set("")  # Also clears the measurement and redraws the new slice.

    @property
    def axes(self):
        return PLANES[self.plane.current()]

    def center(self, endpoint):
        if self.overlay is not None:
            axis = self.axes[2]
            depth = self.pair[0]["head"].shape[axis]
            self.k.set(int(np.clip(np.floor(self.overlay[endpoint][axis] + .5), 0, depth - 1)))
            self.render()

    def change_plane(self):
        depth = self.pair[0]["head"].shape[self.axes[2]]
        self.slider.configure(to=depth - 1)
        if self.overlay is None:
            self.k.set(depth // 2)
            self.render()
        else:
            self.center(0)

    def pick(self, event):
        if not self.picking.get():
            return
        role = self.source.get()
        click = (event.x, event.y)
        try:
            point, offset = pick_boundary(self.pair[0][role], role, self.k.get(), click, self.viewport, self.axes)
        except ValueError as error:
            self.point.set("")
            self.status.set(str(error))
            return
        self.point.set(" ".join(str(v) for v in point))
        self.draw()
        if self.overlay is not None:
            self.clicked = click
            self.export_row.update(selection="slice boundary pick", click_canvas_x_px=click[0],
                                   click_canvas_y_px=click[1], click_slice_k=self.k.get() if self.axes[2] == 2 else "",
                                   click_fixed_axis="ijk"[self.axes[2]], click_slice_index=self.k.get(),
                                   snap_offset_px=offset)
            self.render()
            self.status.set(self.status.get() + f"\nWhite ring · click, {offset:.2f} px from orange source")

    def export(self):
        export_measurement(self, "Export measurement CSV")

    def clear(self, *_):
        self.export_row = None
        self.export_button.state(["disabled"])
        self.clicked = None
        self.overlay = None
        self.render()
        self.status.set("Enter three coordinates on the selected source boundary.")

    def draw(self):
        self.clear()
        try:
            point = np.array([float(x) for x in self.point.get().split()])
            result, world, end, k, _ = slice_projection(*self.pair, self.source.get(), point, self.triangles)
        except ValueError as error:
            self.status.set(str(error))
            return

        self.overlay = (point, end, k)
        self.center(0)
        self.show_result(result, world)
        self.export_row = measurement_row(result, world, self.pair[1])
        self.export_button.state(["!disabled"])

    def render(self):
        self.view.delete("all")
        k = self.k.get()
        u, v, axis = self.axes
        legend = f"+{'ijk'[u]} right · +{'ijk'[v]} down · {'ijk'[axis]} = {k}"
        rgb = slice_rgb(self.pair[0], k, self.background, self.axes)
        ni, nj = rgb.shape[:2]
        self.viewport, skew = slice_viewport(
            self.pair[1]["head"], (u, v), (ni, nj), (400, 320), margin=10)
        left, top, w, h = self.viewport
        if skew:
            legend += " · voxel grid, skew not displayed"
        self.orientation.set(legend)
        xs = np.minimum(((np.arange(w) + .5) * ni / w).astype(int), ni - 1)
        ys = np.minimum(((np.arange(h) + .5) * nj / h).astype(int), nj - 1)
        pixels = rgb[xs[None, :], ys[:, None]]
        self.image = tk.PhotoImage(data=f"P6\n{w} {h}\n255\n".encode() + pixels.tobytes(), format="PPM")
        self.view.create_image(left, top, anchor="nw", image=self.image)
        if self.overlay is None:
            return
        point, end, _ = self.overlay
        endpoints = [(left + (p[u]+.5)*w/ni, top + (p[v]+.5)*h/nj) for p in (point, end)]
        self.view.create_line(*endpoints, fill="#fff3ab", width=3)
        offsets = []
        for (x, y), p, role, color in zip(endpoints, (point, end), ("Source", "Target"), ("#ffae58", "#69e2d0")):
            delta = p[axis] - k
            on_plane = abs(delta) < 1e-6
            radius = 4 if on_plane else (8 if role == "Source" else 6)
            self.view.create_oval(x-radius, y-radius, x+radius, y+radius,
                                  fill=color if on_plane else "", outline=color, width=2)
            offsets.append(f"{role} " + ("on plane" if on_plane else f"off ({delta:+.2f} vox)"))
        self.orientation.set(legend + "\n" + " · ".join(offsets))

        if (self.clicked is not None and self.export_row["click_fixed_axis"] == "ijk"[axis]
                and self.export_row["click_slice_index"] == k):
            x, y = self.clicked
            self.view.create_oval(x-7, y-7, x+7, y+7, outline="white", width=2)

    def show_result(self, result, world):

        def xyz(values):
            return ", ".join(f"{v:.3f}" for v in values)

        self.status.set(f"3D distance {result['distance_mm']:.3f} mm   ·   line shows voxel-plane projection\n"
                        f"Orange · {result['source']} NIfTI world XYZ (mm)   {xyz(world)}\n"
                        f"Teal · {result['target']} NIfTI world XYZ (mm)   {xyz(result['closest_point_mm'])}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--structural", help="aligned orthogonal-grid NIfTI intensity volume")
    parser.add_argument("--synthetic-arcs", action="store_true", help="open the isolated synthetic scalp-map demo")
    parser.add_argument("--head")
    parser.add_argument("--brain")
    parser.add_argument("--from", dest="source", choices=("head", "brain"), default="head")
    parser.add_argument("--point", nargs=3, type=float)
    args = parser.parse_args()
    if args.synthetic_arcs:
        if any((args.head, args.brain, args.structural, args.point)):
            parser.error("the synthetic scalp map uses only its built-in fixture")
        root = tk.Tk()
        ArcDemo(root)
        root.mainloop()
        return
    if not args.head or not args.brain:
        parser.error("measurement mode requires both --head and --brain")
    try:
        paths = (args.head, args.brain, args.structural)
        pair, background = load_files(*paths)
        root = tk.Tk()
    except (ValueError, KeyError, OSError, EOFError, tk.TclError, nib.filebasedimages.ImageFileError,
            nib.spatialimages.HeaderDataError, np.linalg.LinAlgError) as error:
        parser.error(str(error))
    Viewer(root, pair, args.source, args.point, background, paths)
    root.mainloop()


if __name__ == "__main__":
    main()
