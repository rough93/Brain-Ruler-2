"""Launch the research viewer, with a generated demonstration on double-click."""
import sys
import tempfile
from pathlib import Path
import tkinter as tk

from brain_ruler.nifti_measure import load_mask_grid
from brain_ruler.viewer import Viewer, load_background, main
from nested_boxes import write_boxes


def demo(check):
    with tempfile.TemporaryDirectory() as folder:
        boxes = Path(folder, "boxes")
        write_boxes(boxes)
        masks, affines, code = load_mask_grid(boxes / "head.nii.gz", boxes / "brain.nii.gz")
        background = load_background(boxes / "structural.nii.gz", masks["head"].shape,
                                     affines["head"], code)
        root = tk.Tk()
        try:
            viewer = Viewer(root, (masks, affines), "head", [.5, 4, 4], background)
            root.title("Brain-Ruler · Synthetic research example")
            if check:
                root.update()
                if not viewer.status.get().startswith("3D distance 4.000 mm"):
                    raise RuntimeError(viewer.status.get())
                if not root.winfo_ismapped() or not viewer.view.find_all():
                    raise RuntimeError("Tk viewer did not map and draw")
                print("Synthetic 4.000 mm measurement verified in mapped Tk viewer")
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
