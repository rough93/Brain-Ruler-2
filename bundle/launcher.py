"""Launch the research viewer, with a generated demonstration on double-click."""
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
    path = Path(folder, "synthetic-montage.json")
    path.write_text(json.dumps(doc))
    with patch("tkinter.filedialog.askopenfilename", return_value=str(path)):
        window.open()
    items = window.table.get_children()
    if (len(items) != 2 or window.table.set(items[0], "Status") != "Accepted"
            or window.table.set(items[1], "Status") != "Rejected"
            or "off the source" not in window.table.set(items[1], "Reason")):
        raise RuntimeError("Montage row display failed")
    output = Path(folder, "montage.csv")
    with patch("tkinter.filedialog.asksaveasfilename", return_value=str(output)):
        window.export_button.invoke()
    with output.open(newline="") as stream:
        good, rejected = csv.DictReader(stream)
    if (abs(float(good["distance_mm"]) - 8) > 1e-6 or rejected["distance_mm"] != ""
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
    if (window.table.get_children() or window.records is not None or
            not window.export_button.instate(["disabled"]) or "frames differ" not in window.status.get()):
        raise RuntimeError("Mismatched montage left stale results")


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
            else:
                root.mainloop()
        finally:
            if check:
                root.destroy()


if __name__ == "__main__":
    if sys.argv[1:] in ([], ["--self-check"]):
        demo(bool(sys.argv[1:]))
    else:
        main()
