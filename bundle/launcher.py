"""Launch the research viewer, with a generated demonstration on double-click."""
import csv
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
import tkinter as tk
from unittest.mock import patch

from brain_ruler.viewer import Viewer, load_files, main
from nested_boxes import write_boxes


def demo(check):
    with tempfile.TemporaryDirectory() as folder:
        boxes = Path(folder, "boxes")
        write_boxes(boxes)
        paths = tuple(boxes / name for name in ("head.nii.gz", "brain.nii.gz", "structural.nii.gz"))
        pair, background = load_files(*paths)
        root = tk.Tk()
        try:
            viewer = Viewer(root, pair, "head", [.5, 4, 4], background, paths)
            root.title("Brain-Ruler · Synthetic research example")
            if check:
                root.update()
                viewer.include_structural.set(True)
                with patch("tkinter.filedialog.askopenfilename", side_effect=paths):
                    viewer.open_files()
                if viewer.point.get() or not viewer.export_button.instate(["disabled"]):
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
                if os.environ.get("BR2_CAPTURE_SYNTHETIC") == "1" and shutil.which("import"):
                    env = os.environ.copy()
                    env["LD_LIBRARY_PATH"] = env.get("LD_LIBRARY_PATH_ORIG", "")
                    subprocess.run(["import", "-window", str(root.winfo_id()),
                                    "synthetic-preview.png"], env=env, check=False, timeout=15)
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
