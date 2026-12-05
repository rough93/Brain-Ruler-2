import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import nibabel as nib

from examples.nested_boxes import write_boxes


class LocalAuditTest(unittest.TestCase):
    def test_bidirectional_and_cropped(self):
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp) / "boxes"
            write_boxes(folder)
            args = [sys.executable, "-m", "examples.validate_local"]
            for role in ("head", "brain", "structural"):
                args.extend(["--" + role, str(folder / (role + ".nii.gz"))])
            run = subprocess.run(args, capture_output=True, text=True, check=True)
            report = json.loads(run.stdout)
            self.assertTrue(report["passed"])
            self.assertEqual([p["source"] for p in report["probes"]], ["head", "brain"])
            for p in report["probes"]:
                self.assertEqual(p["reference_mm"], 4)
                self.assertEqual(p["distance_mm"], 4)
                self.assertLess(p["endpoint_residual_mm"], 1e-6)
            path = folder / "head.nii.gz"
            image = nib.load(path)
            data = image.get_fdata().astype("uint8")
            data[0, 4, 4] = 1
            nib.save(nib.Nifti1Image(data, image.affine, image.header), path)
            run = subprocess.run(args, capture_output=True, text=True)
            self.assertEqual(run.returncode, 1)
            report = json.loads(run.stdout)
            self.assertFalse(report["passed"])
            self.assertIn("image edge", report["error"])
            self.assertEqual(report["probes"], [])
