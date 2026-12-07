"""Launch the research viewer, with a generated demonstration on double-click."""
import nibabel as nib
import numpy as np
import csv
import json
import hashlib
import os
import subprocess
import sys
import tempfile
from pathlib import Path
import tkinter as tk
from unittest.mock import patch

from brain_ruler.viewer import Viewer, load_files, main, synthetic_montage
from brain_ruler.volume_examples import write_example


def check_montage(native, folder, capture=None):
    native.montage_button.invoke()
    window = native.montage
    window.root.update()
    _, reference, code = native.session
    doc = synthetic_montage(reference, code)
    accepted_label = "=Électrode Ω"
    doc["electrodes"][0]["label"] = accepted_label
    path = Path(folder, "synthetic-montage.json")
    path.write_text(json.dumps(doc))
    with patch("tkinter.filedialog.askopenfilename", return_value=str(path)):
        window.open()
    items = window.table.get_children()
    if (len(items) != 2 or window.table.set(items[0], "Status") != "Accepted"
            or window.table.set(items[1], "Status") != "Rejected"
            or "off the source" not in window.table.set(items[1], "Reason")):
        raise RuntimeError("Montage row display failed")
    window.overlay_button.invoke()
    window.root.update()
    overlay = window.overlay
    if set(overlay.sites) != {accepted_label} or not overlay.root.winfo_viewable():
        raise RuntimeError("Registered overlay did not isolate accepted sites")
    np.testing.assert_array_equal(overlay.sites[accepted_label], doc["electrodes"][0]["xyz_mm"])
    output = Path(folder, "montage.csv")
    with patch("tkinter.filedialog.asksaveasfilename", return_value=str(output)):
        window.export_button.invoke()
    with output.open(newline="") as stream:
        good, rejected = csv.DictReader(stream)
    if (good["label"] != "'" + json.dumps(accepted_label)[1:-1]
            or abs(float(good["distance_mm"]) - 8) > 1e-6 or rejected["distance_mm"] != ""
            or good["reference_sha256"] != reference or good["target_mesh_sha256"] != native.mesh_hashes["pial"]
            or good["montage_sha256"] != hashlib.sha256(path.read_bytes()).hexdigest()):
        raise RuntimeError("Montage CSV provenance or distance failed")
    if capture:
        window.root.update()
        capture(window.root)
    doc["reference_sha256"] = "different reference"
    path.write_text(json.dumps(doc))
    with patch("tkinter.filedialog.askopenfilename", return_value=str(path)):
        window.open()
    if overlay.root.winfo_exists() or not window.overlay_button.instate(["disabled"]):
        raise RuntimeError("Rejected montage left a stale scalp overlay")
    if (window.table.get_children() or window.records is not None or
            not window.export_button.instate(["disabled"]) or "frames differ" not in window.status.get()):
        raise RuntimeError("Mismatched montage left stale results")


def check_pial_pair(inspect, folder):
    base = Path(folder,"synthetic-conversion")
    root = base/"recon"
    (root/"mri").mkdir(parents=True)
    (root/"surf").mkdir()
    orig = root/"mri"/"orig.mgz"
    orig.write_bytes((base/"orig.mgz").read_bytes())
    ref = base/"ref.nii"
    footer = dict(head=[2,0,20],valid="1",filename="orig.mgz",volume=[10,12,14],
                  voxelsize=[2,3,4],xras=[0,1,0],yras=[-1,0,0],zras=[0,0,1],cras=[12,3,36])
    expected = {"left":np.array([[2,8,5],[5,8,9],[2,10,9]]),
                "right":np.array([[3,2,3],[7,2,11],[3,5,11]])}
    def write(side):
        i,j,k = expected[side].T
        xyz = np.column_stack((10-2*i,4*k-28,18-3*j))
        filename = "lh.pial" if side == "left" else "rh.pial"
        nib.freesurfer.write_geometry(str(root/"surf"/filename),xyz,np.array([[0,1,2]]),volume_info=footer)

    def invoke():
        with patch("tkinter.filedialog.askopenfilename",return_value=str(ref)), patch(
                "tkinter.filedialog.askdirectory",return_value=str(root)):
            inspect.fs_pair.invoke()
            inspect.root.update()

    def exported(name):
        path = base/name
        with patch("tkinter.filedialog.asksaveasfilename",return_value=str(path)):
            inspect.export_button.invoke()
        raw = path.read_bytes()
        with patch("tkinter.filedialog.asksaveasfilename",return_value=str(path)), patch(
                "tkinter.messagebox.showerror") as refused:
            inspect.export_button.invoke()
            refused.assert_called_once()
        if path.read_bytes() != raw:
            raise RuntimeError("Receipt overwrite was not atomic")
        doc = json.loads(raw)
        if doc["structural_sha256"] != hashlib.sha256(ref.read_bytes()).hexdigest() or doc["xform_code"] != 1:
            raise RuntimeError("Incorrect inspection reference")
        np.testing.assert_allclose(doc["voxel_to_world_mm"], nib.load(ref).affine)
        return doc

    mesh, = base.glob("brain-ruler-surfaces-*/pial.npz")
    inspect.load(ref,mesh,"Test")
    npz, = exported("npz-inspection.json")["surfaces"]
    if npz["source_sha256"] != hashlib.sha256(mesh.read_bytes()).hexdigest() or npz["role"] != "pial":
        raise RuntimeError("Incorrect NPZ receipt")
    np.testing.assert_array_equal(npz["source_to_world_mm"], np.eye(4))
    for side in expected:
        write(side)
    invoke()
    for side,vertices in expected.items():
        np.testing.assert_allclose(inspect.triangles[side][0],vertices,atol=1e-6)
        if len(inspect.canvas.find_withtag(side)) != 1:
            raise RuntimeError("Missing hemisphere contour on axial slice")
    with patch("tkinter.filedialog.askopenfilename",return_value=""):
        inspect.fs_pair.invoke()
    pair = exported("pair-inspection.json")
    for layer in pair["surfaces"]:
        side = layer["hemisphere"]
        surface = root/"surf"/("lh.pial" if side == "left" else "rh.pial")
        if (layer["source_sha256"] != hashlib.sha256(surface.read_bytes()).hexdigest()
                or layer["orig_sha256"] != hashlib.sha256(orig.read_bytes()).hexdigest()
                or layer["triangle_count"] != 1):
            raise RuntimeError("Incorrect hemisphere receipt")
        src,_ = nib.freesurfer.read_geometry(str(surface))
        np.testing.assert_allclose(nib.affines.apply_affine(layer["source_to_world_mm"],src),
                                   nib.affines.apply_affine(nib.load(ref).affine,expected[side]))
    previous = inspect.triangles
    def reject():
        with patch("tkinter.messagebox.showerror") as error:
            invoke()
            error.assert_called_once()
        if inspect.receipt is not None or not inspect.export_button.instate(["disabled"]):
            raise RuntimeError("Stale inspection receipt after rejected selection")
        if inspect.triangles is not previous:
            raise RuntimeError("Rejected hemisphere import changed the inspection")
    right = root/"surf"/"rh.pial"
    right.unlink()
    reject()
    right.write_bytes((root/"surf"/"lh.pial").read_bytes())
    reject()
    footer["cras"] = [11,3,36]
    write("right")
    reject()
    footer["cras"] = [12,3,36]
    write("right")
    image = nib.load(ref)
    shifted = image.affine.copy()
    shifted[0,3] += 2
    mismatch = nib.Nifti1Image(np.zeros(image.shape,np.uint8),shifted,image.header)
    mismatch.set_sform(shifted,1)
    ref = base/"mismatched.nii"
    nib.save(mismatch,ref)
    reject()


def check_freesurfer(native, folder, capture=None):
    work = Path(folder, "synthetic-conversion")
    work.mkdir()
    data = np.zeros((10,12,14), np.uint8)
    affine = np.array([[0,-3,0,30],[2,0,0,-7],[0,0,4,8],[0,0,0,1.]])
    ref, orig = work/"ref.nii", work/"orig.mgz"
    nifti = nib.Nifti1Image(data, affine)
    nifti.set_sform(affine, 1)
    nifti.header.set_xyzt_units("mm")
    nib.save(nifti, ref)
    nib.save(nib.MGHImage(data, affine), orig)
    footer = dict(head=[2,0,20], valid="1", filename="orig.mgz", volume=data.shape,
                  voxelsize=[2,3,4], xras=[0,1,0], yras=[-1,0,0], zras=[0,0,1], cras=[12,3,36])
    surfaces = [work/"outer.tri", work/"inner.tri"]
    def write_surface(path, k):
        vertices = np.array([[6,4*k-28,12],[0,4*k-28,12],[6,4*k-28,3]])
        nib.freesurfer.write_geometry(str(path), vertices, np.array([[0,1,2]]), volume_info=footer)
    for path, k in zip(surfaces, (6, 4)):
        write_surface(path, k)
    def invoke():
        with patch("tkinter.filedialog.askopenfilename", side_effect=[ref, orig, *surfaces]), patch(
                "tkinter.filedialog.askdirectory", return_value=str(work)):
            native.convert_button.invoke()
    sentinel = work/"scalp.npz"
    sentinel.write_bytes(b"existing output")
    invoke()
    output, = work.glob("brain-ruler-surfaces-*")
    for role, source in zip(("scalp", "pial"), surfaces):
        receipt = json.loads((output/(role+"-receipt.json")).read_text())
        if (receipt["surface_sha256"] != hashlib.sha256(source.read_bytes()).hexdigest()
                or receipt["output_sha256"] != native.mesh_hashes[role]):
            raise RuntimeError("Conversion receipt mismatch")
    native.source.set("scalp")
    native.point.set("21 -1 32")
    native.button.invoke()
    np.testing.assert_allclose(native.endpoints, [[21,-1,32],[21,-1,24]])
    if native.export_row["euclidean_distance_mm"] != 8:
        raise RuntimeError("Converted measurement failed")
    if capture:
        capture(native.root)
    footer["cras"] = [11,3,36]
    write_surface(surfaces[1], 4)
    session = native.session
    with patch("tkinter.messagebox.showerror") as rejected:
        invoke()
        rejected.assert_called_once()
        if "footer scanner grid" not in rejected.call_args.args[1]:
            raise RuntimeError("Wrong mismatch diagnostic")
    if (native.session is not session or native.export_row is not None or
            list(work.glob("brain-ruler-surfaces-*")) != [output] or sentinel.read_bytes() != b"existing output"):
        raise RuntimeError("Unsafe conversion failure or output collision")


def demo(check):
    with tempfile.TemporaryDirectory() as folder:
        boxes = Path(folder, "boxes")
        paths = write_example(boxes, "Nested Boxes")
        pair, background = load_files(*paths)
        root = tk.Tk()
        try:
            viewer = Viewer(root, pair, "head", [.5, 4, 4], background, paths, example="Nested Boxes")
            root.title("Brain-Ruler · Synthetic research example")
            if check:
                root.update()
                viewer.include_structural.set(True)
                with patch("tkinter.filedialog.askopenfilename", side_effect=paths):
                    viewer.open_files()
                if "Nested Boxes" in viewer.files.get() or viewer.point.get() or not viewer.export_button.instate(["disabled"]):
                    raise RuntimeError("Opening synthetic masks did not clear the previous result")
                viewer.picking.set(True)
                left, top, width, height = viewer.viewport
                viewer.view.event_generate("<Button-1>", x=round(left + width / 9) + 2,
                                           y=round(top + height / 2))
                root.update()
                if not root.winfo_ismapped() or not viewer.view.find_all():
                    raise RuntimeError("Tk viewer did not map and draw")
                output = Path(folder, "measurement.csv")
                with patch("tkinter.filedialog.asksaveasfilename", return_value=str(output)):
                    viewer.export_button.invoke()
                with output.open(newline="") as stream:
                    row, = csv.DictReader(stream)
                if (float(row["euclidean_distance_mm"]) != 4 or
                        row["selection"] != "slice boundary pick" or
                        float(row["snap_offset_px"]) <= 0):
                    raise RuntimeError("Synthetic pick/export check failed")
                print("Mapped Tk viewer loaded, picked and exported 4 mm with injected dialog paths")
                viewer.demo_button.invoke()
                root.update()
                demo = viewer.demo
                expected = ("left preauricular", "right preauricular", "nasion", "inion")
                if tuple(demo.selector["values"]) != expected or not demo.map.winfo_ismapped():
                    raise RuntimeError("Synthetic landmark selector failed to open")
                fixed = demo.target.copy()
                for index, origin in enumerate(expected):
                    demo.selector.current(index)
                    demo.selector.event_generate("<<ComboboxSelected>>")
                    root.update()
                    legs = [demo.map.coords(item) for item in demo.map.find_withtag("leg")]
                    if (len(legs) != 2 or legs[0][-2:] != legs[1][:2]
                            or legs[0][:2] != list(demo.project(demo.landmarks[origin]))
                            or legs[1][-2:] != list(demo.project(fixed))
                            or origin not in demo.details.get() or demo.details.get().count(" cm") != 2):
                        raise RuntimeError(f"Incorrect landmark map for {origin}")
                print("Verified all four synthetic origins, connected legs and fixed target")
                viewer.open_example("Head Phantom")
                root.update()
                if viewer.export_row["euclidean_distance_mm"] != 4:
                    raise RuntimeError("Head Phantom measurement failed")
                if os.environ.get("BR2_CAPTURE_SYNTHETIC") == "1":
                    env = os.environ.copy()
                    env["LD_LIBRARY_PATH"] = env.get("LD_LIBRARY_PATH_ORIG", "")
                    subprocess.run(["import", "-window", str(viewer.demo_window.winfo_id()),
                                    "synthetic-landmark-map.png"], env=env, check=True, timeout=15)
                    viewer.demo_window.destroy()
                    root.update()
                    subprocess.run(["import", "-window", str(root.winfo_id()),
                                    "synthetic-preview.png"], env=env, check=True, timeout=15)
                viewer.open_surfaces()
                native = viewer.native
                native.example_button.invoke()
                root.update()
                for role, source_k, target_k in (("scalp", 10, 8), ("pial", 8, 10)):
                    if role == "pial":
                        reverse = native.endpoints[1].copy()
                        native.source.set(role)
                        native.point.set(" ".join(map(str, reverse)))
                        native.button.invoke()
                    if ("8.000000 mm" not in native.result.get() or
                            native.slice_index.get() != source_k or len(native.canvas.find_withtag("endpoint")) != 2):
                        raise RuntimeError(f"Native example failed from {role}")
                    native.center(1)
                    if native.slice_index.get() != target_k:
                        raise RuntimeError("Native target centering failed")
                # Click the central slice one 4 mm voxel above the selected pial plane.
                native.slice_index.set(9)
                native.render()
                root.update()
                native.canvas.event_generate("<Button-1>", x=160, y=120)
                if ("Proposed pial" not in native.proposal_text.get()
                        or "4.000000 mm" not in native.proposal_text.get()
                        or native.endpoints is not None or native.export_row is not None
                        or not native.export_button.instate(["disabled"])):
                    raise RuntimeError("Native slice click did not clear and preview the pial projection")
                native.accept.invoke()
                if "8.000000 mm" not in native.result.get():
                    raise RuntimeError("Accepted source projection failed")
                output = Path(folder, "native.csv")
                with patch("tkinter.filedialog.asksaveasfilename", return_value=str(output)):
                    native.export_button.invoke()
                with output.open(newline="") as stream:
                    row, = csv.DictReader(stream)
                if (abs(float(row["euclidean_distance_mm"]) - 8) > 1e-6
                        or abs(float(row["projection_displacement_mm"]) - 4) > 1e-6
                        or row["source_selection"] != "accepted projection" or row["source_role"] != "pial"):
                    raise RuntimeError("Native projection CSV check failed")
                native.plane.current(1)
                native.change_plane()
                root.update()
                if os.environ.get("BR2_CAPTURE_SYNTHETIC") == "1":
                    subprocess.run(["import", "-window", str(viewer.surface_window.winfo_id()),
                                    "native-surface-example.png"], env=env, check=True, timeout=15)
                check_montage(native, folder)
                viewer.montage_demo_button.invoke()
                root.update()
                window = viewer.montage_demo.montage
                rows = window.table.get_children()
                if (not window.root.winfo_ismapped() or len(rows) != 2
                        or window.table.set(rows[0], "Distance (mm)") != "8.0000"
                        or window.table.set(rows[1], "Status") != "Rejected"
                        or native.montage.records is not None):
                    raise RuntimeError("One-click synthetic montage demo failed")
                if os.environ.get("BR2_CAPTURE_SYNTHETIC") == "1":
                    window.root.lift()
                    root.update()
                    subprocess.run(["import", "-window", str(window.root.winfo_id()),
                                    "synthetic-montage-demo.png"], env=env, check=True, timeout=15)
                def capture_conversion(window):
                    window.lift()
                    root.update()
                    subprocess.run(["import", "-window", str(window.winfo_id()), "converted-surfaces.png"],
                                   env=env, check=True, timeout=15)
                check_freesurfer(native, folder, capture_conversion if os.environ.get("BR2_CAPTURE_SYNTHETIC") == "1" else None)
                native.off_slice_button.invoke()
                root.update()
                np.testing.assert_allclose(native.endpoints, [[0,0,0],[6,0,8]], atol=1e-8)
                if (abs(native.export_row["euclidean_distance_mm"]-10) > 1e-8
                        or "in-plane projection 6.000 mm" not in native.offsets.get()
                        or "+8.000 mm from plane" not in native.offsets.get()
                        or len(native.canvas.find_withtag("projection")) != 1):
                    raise RuntimeError("Axial projection did not match the analytic 6-8-10 example")
                native.center(1)
                if "-8.000 mm from plane" not in native.offsets.get() or native.slice_index.get() != 13:
                    raise RuntimeError("Off-slice target centering failed")
                native.center(0)
                if os.environ.get("BR2_CAPTURE_SYNTHETIC") == "1":
                    native.root.lift()
                    root.update()
                    subprocess.run(["import", "-window", str(native.root.winfo_id()), "off-slice-example.png"],
                                   env=env, check=True, timeout=15)
                native.scene_button.invoke()
                root.update()
                scene = native.scene
                before = scene.canvas.coords("segment")
                scene.canvas.event_generate("<ButtonPress-1>", x=100, y=100)
                scene.canvas.event_generate("<B1-Motion>", x=155, y=120)
                if np.allclose(scene.canvas.coords("segment"), before):
                    raise RuntimeError("3D drag did not rotate segment")
                scene.zoom(1.25)
                np.testing.assert_allclose(scene.canvas.coords("segment"), scene.project(native.endpoints).ravel())
                np.testing.assert_allclose(scene.points, [[0,0,0],[6,0,8]], atol=1e-8)
                scene.visible["scalp"].set(False)
                scene.draw()
                if scene.canvas.find_withtag("scalp") or not scene.canvas.find_withtag("pial"):
                    raise RuntimeError("3D visibility control failed")
                scene.visible["scalp"].set(True)
                scene.reset()
                np.testing.assert_allclose(scene.canvas.coords("segment"), before)
                if os.environ.get("BR2_CAPTURE_SYNTHETIC") == "1":
                    scene.root.lift()
                    root.update()
                    subprocess.run(["import", "-window", str(scene.root.winfo_id()), "native-3d.png"],
                                   env=env, check=True, timeout=15)
                native.point.set("")
                if scene.canvas.find_withtag("segment"):
                    raise RuntimeError("Stale 3D segment after source edit")
                viewer.head_demo_button.invoke()
                root.update()
                head = viewer.head_demo
                scene = head.scene
                # Every inner triangle lies at z <= 84; the north vertex attains the bound.
                np.testing.assert_allclose(head.endpoints, [[0, 0, 104], [0, 0, 84]], atol=1e-8)
                np.testing.assert_allclose(head.export_row["euclidean_distance_mm"], 20, atol=1e-8)
                before = scene.canvas.coords("segment")
                scene.canvas.event_generate("<ButtonPress-1>", x=100, y=100)
                scene.canvas.event_generate("<B1-Motion>", x=145, y=115)
                if np.allclose(scene.canvas.coords("segment"), before):
                    raise RuntimeError("Synthetic head rotation failed")
                for role in ("scalp", "pial"):
                    scene.visible[role].set(False)
                    scene.draw()
                    if scene.canvas.find_withtag(role):
                        raise RuntimeError("Hidden synthetic surface still displayed")
                    scene.visible[role].set(True)
                scene.reset()
                np.testing.assert_allclose(scene.canvas.coords("segment"), before)
                if os.environ.get("BR2_CAPTURE_SYNTHETIC") == "1":
                    scene.root.lift()
                    root.update()
                    subprocess.run(["import", "-window", str(scene.root.winfo_id()), "synthetic-3d-head.png"],
                                   env=env, check=True, timeout=15)
                viewer.eeg_preview_button.invoke()
                root.update()
                eeg = viewer.eeg_preview
                visible = len(eeg.canvas.find_withtag("site"))
                if (not eeg.root.winfo_viewable() or len(eeg.sites) != 21 or not 0 < visible < 21
                        or eeg.canvas.type(eeg.canvas.find_withtag("scalp")[0]) != "polygon"
                        or len(eeg.canvas.find_withtag("site-label")) != visible):
                    raise RuntimeError("Synthetic EEG preview did not display 19 sites and two anchors")
                if eeg.results["Cz"]["distance_mm"] != 20 or len(eeg.results) != 19:
                    raise RuntimeError("Incorrect crown distance or synthetic site count")
                if set(eeg.selector["values"]) != set(eeg.sites) - {"Fpz", "Oz"}:
                    raise RuntimeError("Incorrect synthetic selector labels")
                eeg.selector.set("C3")
                eeg.selector.event_generate("<<ComboboxSelected>>")
                if "15.085 mm" not in eeg.status.get():
                    raise RuntimeError("Incorrect left central distance")
                eeg.selector.set("T8")
                eeg.selector.event_generate("<<ComboboxSelected>>")
                root.update()
                selected = eeg.points.copy()
                for yaw, visible in ((-np.pi/2, False),(np.pi/2, True)):
                    eeg.yaw, eeg.pitch = yaw, -.2
                    eeg.draw()
                    if bool(eeg.canvas.find_withtag("segment")) != visible:
                        raise RuntimeError("T8 segment visibility disagrees with camera")
                    np.testing.assert_array_equal(eeg.points, selected)
                eeg.reset()
                np.testing.assert_array_equal(eeg.points, selected)
                eeg.yaw, eeg.pitch = 1.0, -.65
                eeg.draw()
                if "12.023 mm" not in eeg.status.get() or not eeg.canvas.find_withtag("segment"):
                    raise RuntimeError("Synthetic T8 measurement was not displayed")
                if os.environ.get("BR2_CAPTURE_SYNTHETIC") == "1":
                    eeg.root.lift()
                    root.update()
                    subprocess.run(["import", "-window", str(eeg.root.winfo_id()), "synthetic-eeg-sites.png"],
                                   env=env, check=True, timeout=15)
                eeg.root.destroy()
                viewer.route_button.invoke()
                root.update()
                tracks = viewer.route_scene
                fixed = tracks.points.copy()
                segment = tracks.canvas.coords("segment")
                for name, legs in tracks.tracks.items():
                    tracks.selector.set(name)
                    tracks.selector.event_generate("<<ComboboxSelected>>")
                    root.update()
                    items = tracks.canvas.find_withtag("route")
                    if len(items) != 2:
                        raise RuntimeError("Expected two directed synthetic tracks")
                    for item, leg in zip(items, legs):
                        np.testing.assert_allclose(tracks.canvas.coords(item), tracks.project(leg).ravel())
                    np.testing.assert_array_equal(legs[1][-1], fixed[0])
                    np.testing.assert_array_equal(tracks.points, fixed)
                    np.testing.assert_array_equal(tracks.canvas.coords("segment"), segment)
                if os.environ.get("BR2_CAPTURE_SYNTHETIC") == "1":
                    tracks.root.lift()
                    root.update()
                    subprocess.run(["import", "-window", str(tracks.root.winfo_id()), "four-origin-tracks.png"],
                                   env=env, check=True, timeout=15)
                viewer.inspect_button.invoke()
                inspect = viewer.inspection
                inspect.demo.invoke()
                for axis in range(3):
                    inspect.plane.current(axis)
                    inspect.plane.event_generate("<<ComboboxSelected>>")
                    root.update()
                    if not inspect.canvas.find_withtag("contour"):
                        raise RuntimeError("Missing synthetic pial section")
                inspect.slider.set(27)
                root.update()
                items = inspect.canvas.find_withtag("contour")
                xy = np.array([inspect.canvas.coords(i) for i in items]).reshape(-1,2)
                # Seven voxels above the equator halves both equatorial radii.
                # 65x57 voxels at 1.5x1.25 mm fit a 465x340 raster.
                w = round(340*(65*1.5)/(57*1.25))
                np.testing.assert_allclose(np.ptp(xy,axis=0), [18*w/65,21*340/57], atol=1e-6)
                inspect.slider.set(0)
                root.update()
                if inspect.canvas.find_withtag("contour") or "No intersection" not in inspect.status.get():
                    raise RuntimeError("Empty slice retained a contour")
                inspect.slider.set(23)
                root.update()
                if os.environ.get("BR2_CAPTURE_SYNTHETIC") == "1":
                    inspect.root.lift()
                    root.update()
                    subprocess.run(["import", "-window", str(inspect.root.winfo_id()), "pial-inspection.png"],
                                   env=env, check=True, timeout=15)
                check_pial_pair(inspect, folder)
            else:
                # Opt-in CI observer for the ordinary no-argument event loop.
                evidence = os.environ.get("BR2_TEST_NATIVE_WINDOW")
                if evidence:
                    def exercise_window():
                        viewer.head_demo_button.invoke()
                        head = viewer.head_demo
                        scene = head.scene
                        scene.root.geometry("+30+30")
                        scene.root.lift()
                        scene.root.update()
                        if not scene.root.winfo_viewable() or not all(
                                scene.canvas.find_withtag(tag) for tag in ("scalp", "pial", "segment")):
                            raise RuntimeError("3D window or measured geometry missing")
                        np.testing.assert_allclose(head.endpoints, [[0, 0, 104], [0, 0, 84]], atol=1e-8)
                        folder = Path(evidence)
                        with patch("tkinter.filedialog.asksaveasfilename", return_value=str(folder/"measurement.csv")):
                            head.export_button.invoke()
                        scene.root.attributes("-topmost", True)
                        scene.root.lift()
                        scene.root.update()
                        x, y = scene.root.winfo_rootx(), scene.root.winfo_rooty()
                        box = [x, y, x + scene.root.winfo_width(), y + scene.root.winfo_height()]
                        tmp = folder/"bounds.tmp"
                        tmp.write_text(json.dumps(box))
                        tmp.rename(folder/"bounds.json")

                    root.after(300, exercise_window)
                root.mainloop()
        finally:
            if check:
                root.destroy()


if __name__ == "__main__":
    if sys.argv[1:] in ([], ["--self-check"]):
        demo(bool(sys.argv[1:]))
    else:
        main()
