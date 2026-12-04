"""Launch the research viewer, with a generated demonstration on double-click."""
import sys
import tempfile
from pathlib import Path
import tkinter as tk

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
