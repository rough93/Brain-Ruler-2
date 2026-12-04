import unittest

import numpy as np

from viewer import slice_projection


class SliceProjection(unittest.TestCase):
    def test_both_directions_and_out_of_plane(self):
        outer = np.zeros((9, 9, 9), bool)
        inner = outer.copy()
        outer[1:8, 1:8, 1:8] = True
        inner[3:6, 3:6, 3:6] = True
        masks = {"head": outer, "brain": inner}
        affines = dict.fromkeys(masks, np.diag([2, 3, 4, 1]))
        cases = [("head", [.5, 4, 4], [2.5, 4, 4], 4),
                 ("brain", [2.5, 4, 4], [.5, 4, 4], 4),
                 ("head", [4, 4, .5], [4, 4, 2.5], 8)]
        for source, point, target, distance in cases:
            result, start, end, k, labels = slice_projection(masks, affines, source, point)
            np.testing.assert_allclose(start, np.multiply(point, [2, 3, 4]))
            np.testing.assert_allclose(end, target)
            self.assertEqual(result["distance_mm"], distance)
            self.assertEqual(k, int(point[2] + .5))
            self.assertEqual(labels[4, 4], 2 if k == 4 else 1)
        with self.assertRaisesRegex(ValueError, "source boundary"):
            slice_projection(masks, affines, "head", [4, 4, 4])


class OpenFiles(unittest.TestCase):
    def test_cancel_invalid_and_valid_replacement(self):
        import tkinter as tk
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from unittest.mock import patch

        import nibabel as nib
        from viewer import Viewer, load_files

        try:
            root = tk.Tk()
        except tk.TclError as error:
            self.skipTest(f"Tk display unavailable: {error}")
        self.addCleanup(root.destroy)
        with TemporaryDirectory() as folder:
            paths = [Path(folder, name + ".nii") for name in ("head", "brain", "structural")]
            for path, width in zip(paths, (1, 2, 3)):
                data = np.zeros((9, 9, 9), np.uint8)
                data[width:-width, width:-width, width:-width] = width if width == 3 else 1
                image = nib.Nifti1Image(data, np.eye(4))
                image.header.set_xyzt_units("mm")
                nib.save(image, path)
            pair, background = load_files(*paths)
            view = Viewer(root, pair, "head", [.5, 4, 4], background, paths)
            before = (view.files.get(), view.status.get(), view.point.get())
            self.assertIn("1.000 mm", before[1])
            view.include_structural.set(True)
            for selection, rejected in [([paths[0], ""], False), ([*paths[:2], ""], False),
                                        ([paths[2], paths[1], paths[2]], True)]:
                with patch("viewer.filedialog.askopenfilename", side_effect=selection), patch(
                        "viewer.messagebox.showerror") as dialog:
                    view.open_files()
                    self.assertEqual(dialog.called, rejected)
                    if rejected:
                        self.assertIn("binary", dialog.call_args.args[1])
                self.assertIs(view.pair, pair)
                self.assertEqual((view.files.get(), view.status.get(), view.point.get()), before)
            for structural in (False, True):
                view.include_structural.set(structural)
                with patch("viewer.filedialog.askopenfilename", side_effect=paths):
                    view.open_files()
                root.update()
                self.assertIsNone(view.overlay)
                self.assertEqual(view.point.get(), "")
                self.assertNotIn("distance", view.status.get())
                self.assertEqual(view.background is not None, structural)
                self.assertIn("structural.nii" if structural else "Structural: None", view.files.get())
