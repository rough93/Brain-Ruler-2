"""Research viewer for aligned NIfTI mask geometry."""
import argparse
import tkinter as tk
from tkinter import ttk

import nibabel as nib
import numpy as np

from nifti_measure import load_pair, measure_pair


def slice_projection(masks, affines, source, point):
    result = measure_pair(masks, affines, source, point)
    world = nib.affines.apply_affine(affines[source], point)
    inverse = np.linalg.inv(affines[source])
    end = nib.affines.apply_affine(inverse, result["closest_point_mm"])
    k = int(np.clip(np.floor(point[2] + 0.5), 0, masks[source].shape[2] - 1))
    labels = masks["head"][:, :, k].astype(np.uint8) + masks["brain"][:, :, k]
    return result, world, end, k, labels


class Viewer:
    def __init__(self, root, pair, source, point):
        self.pair = pair
        root.title("Brain-Ruler · Research geometry")
        frame = ttk.Frame(root, padding=12)
        frame.pack()
        ttk.Label(frame, text="Segmented surface distance", font=("TkDefaultFont", 16)).pack(anchor="w")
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
        self.view = tk.Canvas(frame, width=400, height=320, bg="#151b24", highlightthickness=0)
        self.view.pack(fill="x")
        self.status = tk.StringVar()
        ttk.Label(frame, textvariable=self.status, justify="left", wraplength=430).pack(anchor="w", pady=6)
        ttk.Label(frame, text="Research geometry only · Mask slice in voxel coordinates").pack(anchor="w")
        self.point.trace_add("write", self.clear)
        direction.bind("<<ComboboxSelected>>", lambda _: self.draw())
        entry.bind("<Return>", lambda _: self.draw())
        self.clear()
        if point:
            self.draw()

    def clear(self, *_):
        self.view.delete("all")
        self.status.set("Enter three coordinates on the selected source boundary.")

    def draw(self):
        self.clear()
        try:
            point = np.array([float(x) for x in self.point.get().split()])
            result, world, end, k, labels = slice_projection(*self.pair, self.source.get(), point)
        except ValueError as error:
            self.status.set(str(error))
            return

        # Rasterize to a fixed viewport, preserving square index cells.
        ni, nj = labels.shape
        scale = min(380 / ni, 300 / nj)
        w, h = max(1, round(ni * scale)), max(1, round(nj * scale))
        left, top = (400 - w) / 2, (320 - h) / 2
        xs = np.minimum(((np.arange(w) + .5) * ni / w).astype(int), ni - 1)
        ys = np.minimum(((np.arange(h) + .5) * nj / h).astype(int), nj - 1)
        palette = np.array([[21,27,36], [77,99,113], [179,196,202]], dtype=np.uint8)
        pixels = palette[labels[xs[None, :], ys[:, None]]]
        self.image = tk.PhotoImage(data=f"P6\n{w} {h}\n255\n".encode() + pixels.tobytes(), format="PPM")
        self.view.create_image(left, top, anchor="nw", image=self.image)
        endpoints = [(left + (p[0]+.5)*w/ni, top + (p[1]+.5)*h/nj) for p in (point, end)]
        self.view.create_line(*endpoints, fill="#fff3ab", width=3)
        for (x, y), color in zip(endpoints, ("#ffae58", "#69e2d0")):
            self.view.create_oval(x-4, y-4, x+4, y+4, fill=color, outline="black")

        def xyz(values):
            return ", ".join(f"{v:.3f}" for v in values)

        self.status.set(f"3D distance {result['distance_mm']:.3f} mm   ·   i–j projection on slice k = {k}\n"
                        f"Orange · {result['source']} NIfTI world XYZ (mm)   {xyz(world)}\n"
                        f"Teal · {result['target']} NIfTI world XYZ (mm)   {xyz(result['closest_point_mm'])}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--head", required=True)
    parser.add_argument("--brain", required=True)
    parser.add_argument("--from", dest="source", choices=("head", "brain"), default="head")
    parser.add_argument("--point", nargs=3, type=float)
    args = parser.parse_args()
    try:
        pair = load_pair(args.head, args.brain)
        root = tk.Tk()
    except (ValueError, KeyError, OSError, EOFError, tk.TclError, nib.filebasedimages.ImageFileError,
            nib.spatialimages.HeaderDataError, np.linalg.LinAlgError) as error:
        parser.error(str(error))
    Viewer(root, pair, args.source, args.point)
    root.mainloop()


if __name__ == "__main__":
    main()
