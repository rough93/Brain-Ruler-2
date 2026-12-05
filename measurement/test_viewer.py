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
            cache = view.triangles
            cached_head = cache("head")
            self.assertFalse(cached_head.flags.writeable)
            self.assertFalse(pair[0]["head"].flags.writeable)
            self.assertIs(cache("head"), cached_head)
            from nifti_measure import measure_pair
            for role, i in (("head", .5), ("brain", 1.5)):
                point = [i, 4, 4]
                self.assertEqual(measure_pair(*pair, role, point, cache),
                                 measure_pair(*pair, role, point))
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
                self.assertIs(view.triangles("head"), cached_head)
                self.assertEqual((view.files.get(), view.status.get(), view.point.get()), before)
            for structural in (False, True):
                view.include_structural.set(structural)
                with patch("viewer.filedialog.askopenfilename", side_effect=paths):
                    view.open_files()
                root.update()
                self.assertIsNot(view.triangles, cache)
                self.assertEqual(view.triangles.cache_info().currsize, 0)
                self.assertIsNone(view.overlay)
                self.assertEqual(view.point.get(), "")
                self.assertNotIn("distance", view.status.get())
                self.assertEqual(view.background is not None, structural)
                self.assertIn("structural.nii" if structural else "Structural: None", view.files.get())
            view.picking.set(True)
            left, top, w, h = view.viewport
            view.view.event_generate("<Button-1>", x=round(left+w/9)+2, y=round(top+h/2))
            self.assertIn("1.000 mm", view.status.get())
            self.assertIn("White ring", view.status.get())
            self.assertIsNotNone(view.clicked)
            self.assertFalse(view.export_button.instate(["disabled"]))
            import csv
            output = Path(folder, "result.csv")
            with patch("viewer.filedialog.asksaveasfilename", return_value=str(output)):
                view.export_button.invoke()
            with output.open(newline="") as stream:
                row, = csv.DictReader(stream)
            self.assertEqual(row["selection"], "slice boundary pick")
            self.assertAlmostEqual(float(row["euclidean_distance_mm"]), 1)
            self.assertEqual(float(row["click_canvas_x_px"]), view.clicked[0])
            self.assertGreater(float(row["snap_offset_px"]), 0)
            self.assertNotIn(folder, output.read_text())
            view.view.event_generate("<Button-1>", x=0, y=0)
            self.assertIsNone(view.overlay)
            self.assertIsNone(view.clicked)
            self.assertTrue(view.export_button.instate(["disabled"]))
            self.assertIsNone(view.export_row)
            self.assertEqual(view.point.get(), "")
            self.assertIn("inside", view.status.get())



class BoundaryPick(unittest.TestCase):
    def test_mapping_distance_and_rejections(self):
        from viewer import pick_boundary

        head = np.zeros((9, 9, 9), bool)
        brain = head.copy()
        head[1:8, 1:8, 1:8] = True
        brain[3:6, 3:6, 3:6] = True
        masks = dict(head=head, brain=brain)
        affines = dict.fromkeys(masks, np.diag([2, 3, 4, 1]))
        viewport = (10, 20, 180, 90)
        for role, x, expected_i in [("head", 32, .5), ("brain", 72, 2.5)]:
            point, offset = pick_boundary(masks[role], role, 4, (x, 67), viewport)
            np.testing.assert_allclose(point, [expected_i, 4.2, 4])
            self.assertAlmostEqual(offset, 2)
            result, *_ = slice_projection(masks, affines, role, point)
            self.assertAlmostEqual(result["distance_mm"], 4)
        for click, msg in [((9, 50), "inside"), ((100, 65), "5 pixels"),
                           ((32, 32), "Ambiguous")]:
            with self.assertRaisesRegex(ValueError, msg):
                pick_boundary(head, "head", 4, click, viewport)
        head[2, 4, 4] = False
        with self.assertRaisesRegex(ValueError, "5 pixels"):
            pick_boundary(head, "head", 4, (70, 65), viewport)


class MeasurementExport(unittest.TestCase):
    def test_direction_frame_and_contact(self):
        import json
        from viewer import measurement_row

        head = np.array([10., 20., 30.])
        brain = head + [0., -4., 0.]
        affine = np.array([[0, -3, 0, 10], [2, 0, 0, 20], [0, 0, -4, 30], [0, 0, 0, 1]])
        affines = dict.fromkeys(("head", "brain"), affine)
        for source, target, start, end in (("head", "brain", head, brain),
                                            ("brain", "head", brain, head),
                                            ("head", "brain", head, head)):
            distance = np.linalg.norm(end - start)
            result = dict(source=source, target=target, closest_point_mm=end, distance_mm=distance)
            row = measurement_row(result, start, affines)
            self.assertIn(source, row["source_role"])
            self.assertIn(target, row["target_role"])
            np.testing.assert_equal(json.loads(row["source_ijk_to_world_mm"]), affine)
            self.assertEqual(row["euclidean_distance_mm"], distance)
            self.assertEqual(row["click_canvas_x_px"], "")
            for name, expected in (("source", start), ("target", end),
                                   ("head_to_brain", [0, -distance, 0])):
                np.testing.assert_allclose([row[f"{name}_{a}_mm"] for a in "xyz"], expected)
            self.assertEqual("undefined" in row["vector_status"], distance == 0)


class PlaneNavigation(unittest.TestCase):
    def test_non_cubic_planes_and_picks(self):
        from viewer import PLANES, pick_boundary, plane_names, slice_rgb

        head = np.zeros((7, 9, 11), bool)
        head[1:-1, 1:-1, 1:-1] = True
        masks = dict(head=head, brain=np.zeros_like(head))
        texture = np.arange(head.size, dtype=np.uint8).reshape(head.shape)
        for axes in PLANES:
            u, v, axis = axes
            rgb = slice_rgb(masks, 3, texture, axes)
            self.assertEqual(rgb.shape, (head.shape[u], head.shape[v], 3))
            ijk = np.zeros(3, dtype=int)
            ijk[[u, v, axis]] = [2, 4, 3]
            self.assertEqual(rgb[2, 4, 0], texture[tuple(ijk)])
            picked, offset = pick_boundary(head, "head", 3, (10, 45),
                                           (0, 0, head.shape[u]*10, head.shape[v]*10), axes)
            np.testing.assert_allclose(picked[list(axes)], [.5, 4, 3])
            self.assertEqual(offset, 0)
        affine = np.array([[0, -3, 0, 0], [2, 0, 0, 0], [0, 0, -4, 0], [0, 0, 0, 1.]])
        self.assertEqual(plane_names(affine), ["Coronal · fixed i", "Sagittal · fixed j", "Axial · fixed k"])
        affine[:3, :3] = np.array([[.8, -.6, 0], [.6, .8, 0], [0, 0, 1]]) @ affine[:3, :3]
        self.assertIn("Oblique", plane_names(affine)[0])

    def test_live_plane_switch_and_center(self):
        import tkinter as tk
        from viewer import Viewer

        try:
            root = tk.Tk()
        except tk.TclError as error:
            self.skipTest(str(error))
        self.addCleanup(root.destroy)
        head = np.zeros((7, 9, 11), bool)
        head[1:-1, 1:-1, 1:-1] = True
        brain = np.zeros_like(head)
        brain[2:-2, 2:-2, 3:-3] = True
        masks = dict(head=head, brain=brain)
        affine = np.diag([2., 3., 4., 1.])
        affine[:2, :2] = [[1.6, -1.8], [1.2, 2.4]]  # rotated orthogonal columns
        affines = dict.fromkeys(masks, affine)
        view = Viewer(root, (masks, affines), "head", [.5, 4, 5])
        root.update()
        row = view.export_row
        self.assertAlmostEqual(row["euclidean_distance_mm"], 2)
        view.plane.current(0)
        view.plane.event_generate("<<ComboboxSelected>>")
        root.update()
        self.assertEqual(int(view.slider.cget("to")), 6)
        self.assertIn("Target off", view.orientation.get())
        view.center(1)
        self.assertIn(view.k.get(), (1, 2))  # target lies halfway between slices
        self.assertIs(view.export_row, row)
        view.plane.current(1)
        view.change_plane()
        view.picking.set(True)
        left, top, w, h = view.viewport
        view.view.event_generate("<Button-1>", x=round(left+w/7), y=round(top+h/2))
        self.assertEqual(view.export_row["click_fixed_axis"], "j")
        self.assertEqual(view.export_row["click_slice_index"], 4)
        self.assertEqual(view.export_row["click_slice_k"], "")


class NamedExamples(unittest.TestCase):
    def test_switch_measure_export_and_open(self):
        import csv
        from pathlib import Path
        from tempfile import TemporaryDirectory
        import tkinter as tk
        from unittest.mock import patch
        from viewer import Viewer, load_files
        from volume_examples import write_example

        try:
            root = tk.Tk()
        except tk.TclError as error:
            self.skipTest(str(error))
        self.addCleanup(root.destroy)
        with TemporaryDirectory() as tmp:
            paths = write_example(Path(tmp) / "inputs", "Nested Boxes")
            pair, bg = load_files(*paths)
            viewer = Viewer(root, pair, "head", [.5, 4, 4], bg, paths, example="Nested Boxes")
            cases = [("Rotated Slabs", 6, "4.5 5 4", 6),
                     ("Head Phantom", 4, "41.5 30 28", np.sqrt(9.25)),
                     ("Nested Boxes", 4, "2.5 4 4", 4)]
            for name, forward, brain_point, reverse in cases:
                viewer.open_example(name)
                self.assertEqual(viewer.files.get(), f"Synthetic volume · {name}")
                self.assertAlmostEqual(viewer.export_row["euclidean_distance_mm"], forward)
                viewer.source.set("brain")
                viewer.point.set(brain_point)
                viewer.draw()
                output = Path(tmp) / "out.csv"
                with patch("viewer.filedialog.asksaveasfilename", return_value=str(output)):
                    viewer.export()
                with output.open() as stream:
                    row, = csv.DictReader(stream)
                self.assertAlmostEqual(float(row["euclidean_distance_mm"]), reverse)
                self.assertIn("brain", row["source_role"])
            viewer.include_structural.set(True)
            with patch("viewer.filedialog.askopenfilename", side_effect=paths):
                viewer.open_files()
            self.assertNotIn("Synthetic volume", viewer.files.get())
            self.assertIn("head.nii.gz", viewer.files.get())
            self.assertIsNone(viewer.export_row)


class PhysicalAspect(unittest.TestCase):
    def test_fit_and_plane_specific_skew(self):
        from viewer import slice_viewport
        for spacing, size in [((1,1,1), (240,240)), ((2,4,1), (120,240))]:
            affine = np.diag([*spacing,1.])
            frame, skew = slice_viewport(affine, (0,1), (10,10), (320,240))
            self.assertFalse(skew)
            self.assertEqual(frame[2:], size)
        affine[0,2] = .5
        for axes, expected in [((0,1), False), ((0,2), True), ((1,2), False)]:
            frame, skew = slice_viewport(affine, axes, (10,10), (320,240), square_if_skew=True)
            self.assertEqual(skew, expected)
            if expected:
                self.assertEqual(frame[2:], (240,240))

    def test_live_oblique_example_raster_and_markers(self):
        import tkinter as tk
        from viewer import PLANES, SurfaceWindow
        try:
            root = tk.Tk()
        except tk.TclError as error:
            self.skipTest(str(error))
        self.addCleanup(root.destroy)
        view = SurfaceWindow(root)
        view.example()
        root.update()
        # Synthetic scalp source at native [15,14,10]; perpendicular target at [15,14,8].
        for axis, (u,v,_) in enumerate(PLANES):
            view.plane.current(axis)
            view.change_plane()
            root.update()
            w, h = view.image.width(), view.image.height()
            lengths = np.array([31*2,29*3,19*4])
            self.assertLess(abs(w-h*lengths[u]/lengths[v]), 1.1)
            left,top = view.canvas.coords(view.canvas.find_all()[0])
            for marker, point in zip(view.canvas.find_withtag("endpoint"), ([15,14,10],[15,14,8]), strict=True):
                x1,y1,x2,y2 = view.canvas.coords(marker)
                np.testing.assert_allclose([(x1+x2)/2,(y1+y2)/2],
                    [left+(point[u]+.5)*w/view.background.shape[u], top+(point[v]+.5)*h/view.background.shape[v]],
                    atol=1e-5)
