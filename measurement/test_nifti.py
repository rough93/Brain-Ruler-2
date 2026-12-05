import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import nibabel as nib
import numpy as np


class NiftiCLI(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.scene = Path(folder.name, "boxes")
        here = Path(__file__).resolve().parent
        subprocess.run([sys.executable, here.parent / "examples/nested_boxes.py", self.scene],
                       check=True)
        self.head = self.scene / "head.nii.gz"
        self.brain = self.scene / "brain.nii.gz"
        self.command = [sys.executable, here / "nifti_measure.py",
                        "--head", self.head, "--brain", self.brain]

    def query(self, source="head", point=(.5, 4, 4)):
        return subprocess.run([*self.command, "--from", source, "--point", *map(str, point)],
                              capture_output=True, text=True)

    def rewrite(self, path, data=None, unit="mm", scale=1, shift=0, codes=(2, 0),
                qshift=0):
        original = nib.load(path)
        affine = original.affine.copy()
        affine[0, 3] += shift
        affine[:3] *= scale
        qform = affine.copy()
        qform[0, 3] += qshift
        if data is None:
            data = np.asarray(original.dataobj).copy()
        image = nib.Nifti1Image(data, affine)
        image.header.set_xyzt_units(unit)
        image.set_sform(affine, codes[0])
        image.set_qform(qform, codes[1])
        nib.save(image, path)

    def test_units_and_directions(self):
        self.rewrite(self.head, unit="micron", scale=1000, codes=(0, 2))
        self.rewrite(self.brain, unit="meter", scale=.001, codes=(2, 2))
        for source, i, expected_y in [("head", .5, 25), ("brain", 2.5, 21)]:
            run = self.query(source, (i, 4, 4))
            self.assertEqual(run.returncode, 0, run.stderr)
            result = json.loads(run.stdout)
            self.assertAlmostEqual(result["distance_mm"], 4, places=4)
            np.testing.assert_allclose(result["closest_point_mm"], [-2, expected_y, 14],
                                       atol=.00001)

    def test_rejections(self):
        original = self.brain.read_bytes()
        for changes, reason in [
            (dict(unit="unknown"), "unknown spatial units"),
            (dict(codes=(0, 0)), "no coded"),
            (dict(codes=(2, 2), qshift=1), "conflicting"),
            (dict(codes=(4, 0)), "frames differ"),
            (dict(shift=1), "grids"),
            (dict(data=np.zeros((9, 9, 9), np.uint8)), "foreground"),
            (dict(data=np.full((9, 9, 9), np.nan)), "binary"),
            (dict(data=np.ones((2, 2, 2, 2), np.uint8)), "3D"),
            (dict(data=np.pad(np.ones((2, 2, 2), np.uint8), (0, 7))), "extends beyond"),
            (dict(data=np.pad(np.ones((2, 2, 2), np.uint8), 1)), "grids"),
        ]:
            with self.subTest(reason=reason):
                self.brain.write_bytes(original)
                self.rewrite(self.brain, **changes)
                run = self.query()
                self.assertEqual(run.returncode, 2, run.stderr)
                self.assertIn(reason, run.stderr)
        self.brain.write_bytes(original)
        self.assertIn("source boundary", self.query(point=(4, 4, 4)).stderr)

    def test_head_void_and_open_channel(self):
        head = np.asarray(nib.load(self.head).dataobj).copy()
        head[2, 4, 4] = 0
        self.rewrite(self.head, data=head)
        run = self.query("brain", (2.5, 4, 4))
        self.assertEqual(run.returncode, 0, run.stderr)
        result = json.loads(run.stdout)
        self.assertAlmostEqual(result["distance_mm"], 4)
        np.testing.assert_allclose(result["closest_point_mm"], [-2, 21, 14])
        self.assertIn("source boundary", self.query("head", (2.5, 4, 4)).stderr)
        head[1, 4, 4] = 0
        self.rewrite(self.head, data=head)
        run = self.query("brain", (2.5, 4, 4))
        self.assertEqual(run.returncode, 0, run.stderr)
        self.assertAlmostEqual(json.loads(run.stdout)["distance_mm"], 0)

    def test_cropped_head(self):
        head = np.asarray(nib.load(self.head).dataobj).copy()
        head[8, 4, 4] = 1
        self.rewrite(self.head, data=head)
        for source, i in [("head", .5), ("brain", 2.5)]:
            run = self.query(source, (i, 4, 4))
            self.assertEqual(run.returncode, 2, run.stdout)
            self.assertIn("image edge", run.stderr)

    def test_structural_grid_and_slice(self):
        from viewer import load_background, slice_rgb
        from nifti_measure import load_mask_grid

        masks, affines, code = load_mask_grid(self.head, self.brain)
        path = self.scene / "structural.nii.gz"
        ref = affines["head"]
        shape = masks["head"].shape
        gray = load_background(path, shape, ref, code)
        rgb = slice_rgb(masks, 4, gray)
        np.testing.assert_array_equal(rgb[1, 4], [116, 158, 226])
        np.testing.assert_array_equal(rgb[3, 4], [217, 153, 210])
        np.testing.assert_array_equal(rgb[4, 4], np.repeat(gray[4, 4, 4], 3))
        self.assertFalse(np.array_equal(rgb, slice_rgb(masks, 5, gray)))
        original = path.read_bytes()
        for changes, reason in [(dict(shift=2), "grid"), (dict(codes=(4, 0)), "frame"),
                                (dict(codes=(2, 2), qshift=1), "conflicting"),
                                (dict(data=np.full(shape, np.nan)), "finite"),
                                (dict(data=np.zeros((2, 2, 2))), "grid")]:
            path.write_bytes(original)
            self.rewrite(path, **changes)
            with self.assertRaisesRegex(ValueError, reason):
                load_background(path, shape, ref, code)
        path.write_bytes(original)
        image = nib.load(path)
        oblique = ref.copy()
        oblique[2, 0] = 0.1
        moved = nib.Nifti1Image(np.asarray(image.dataobj), oblique)
        moved.header.set_xyzt_units("mm")
        nib.save(moved, path)
        with self.assertRaisesRegex(ValueError, "orthogonal"):
            load_background(path, shape, oblique, code)
