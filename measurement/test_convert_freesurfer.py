import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import nibabel as nib
import numpy as np

from measurement.convert_freesurfer import convert, digest
from measurement.native_surface import load_surfaces, measure_surfaces


class FreeSurferConversion(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.folder = Path(folder.name)
        self.orig = self.folder / "orig.mgz"
        self.target = self.folder / "target.nii"
        data = np.zeros((10, 12, 14), dtype=np.uint8)
        self.affine = np.array([[0,-3,0,30],[2,0,0,-7],[0,0,4,8],[0,0,0,1.]])
        nib.save(nib.MGHImage(data, self.affine), self.orig)
        image = nib.Nifti1Image(data, self.affine)
        image.set_sform(self.affine, 1)
        image.header.set_xyzt_units("mm")
        nib.save(image, self.target)
        self.footer = dict(head=[2,0,20], valid="1", filename="orig.mgz", volume=data.shape,
                           voxelsize=[2,3,4], xras=[0,1,0], yras=[-1,0,0], zras=[0,0,1],
                           cras=[12,3,36])

    def surface(self, k, faces=((0,1,2),)):
        path = self.folder / "unnamed"
        # Analytic tkregister coordinates for voxels (2,2,k), (5,2,k), (2,5,k).
        nib.freesurfer.write_geometry(str(path), np.array([[6,4*k-28,12],[0,4*k-28,12],[6,4*k-28,3]]),
                                      np.asarray(faces), volume_info=self.footer)
        return path

    def test_cli_roundtrip(self):
        for role, k in (("scalp", 6), ("pial", 4)):
            surface = self.surface(k)
            output = self.folder / (role + ".npz")
            args = [sys.executable, "-m", "measurement.convert_freesurfer", "--surface", surface,
                    "--orig", self.orig, "--structural", self.target, "--role", role, "--output", output]
            receipt = json.loads(subprocess.check_output(args))
            for key, path in (("orig", self.orig), ("surface", surface), ("structural", self.target),
                              ("output", output)):
                self.assertEqual(receipt[key + "_sha256"], digest(path))
        pair = load_surfaces(self.target, self.folder / "scalp.npz", self.folder / "pial.npz")
        for role, z, other in (("scalp",32,24), ("pial",24,32)):
            result = measure_surfaces(pair, role, [21,-1,z])
            np.testing.assert_allclose(result["closest_point_mm"], [21,-1,other])
            self.assertEqual(result["distance_mm"], 8.)

    def test_rejections(self):
        output = self.folder / "out.npz"
        def reject(surface, message):
            with self.assertRaisesRegex(ValueError, message):
                convert(surface, self.orig, self.target, "pial", output)
            self.assertFalse(output.exists())
        reject(self.surface(6, [[0,1,1]]), "degenerate")
        self.footer["cras"] = [11,3,36]
        reject(self.surface(6), "footer scanner grid")
        self.footer["valid"] = "0"
        reject(self.surface(6), "valid surface volume")
        image = nib.load(self.target)
        moved = self.affine.copy()
        moved[0,3] += 2
        shifted = nib.Nifti1Image(np.zeros(image.shape, np.uint8), moved, image.header.copy())
        shifted.set_sform(moved, 1)
        nib.save(shifted, self.target)
        reject(self.surface(6), "matching shape and scanner")
