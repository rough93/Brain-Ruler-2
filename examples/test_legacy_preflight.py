import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

import nibabel as nib
import numpy as np


class LegacyFolder(unittest.TestCase):
    def test_command(self):
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            affine = np.array([[0,-2,0,8],[1,0,0,-4],[0,0,3,15],[0,0,0,1.]])
            def save(name,data,transform=affine):
                img = nib.Nifti1Image(data.astype("uint8"), transform)
                img.header.set_xyzt_units("mm")
                nib.save(img,folder/name)

            def run(*args):
                return subprocess.run([sys.executable,"-m","examples.legacy_preflight",folder,*args],
                                      capture_output=True,text=True)
            head = np.zeros((7,8,9))
            head[1:-1,1:-1,1:-1] = 1
            brain = np.zeros_like(head)
            brain[2:-2,2:-2,2:-2] = 1
            save("subject_head.nii",head*80)
            for name in ("subject_brain","subject_scalp","subject_skull"):
                save(name+".nii",head*245)
            (folder/"main_cz.mat").touch()
            r = json.loads(run().stdout)
            self.assertFalse(r["mask_pair_ready"])
            self.assertEqual(r["legacy_inputs"]["T1"]["spacing_mm"],[1,2,3])
            self.assertEqual(r["workspace_files"],["main_cz.mat"])
            (folder/"subject_skull.nii").unlink()
            self.assertEqual(json.loads(run().stdout)["legacy_inputs"]["c4"],"missing")
            save("head.nii",head)
            save("brain.nii",brain)
            args = ("--mask-pair",folder/"head.nii",folder/"brain.nii")
            self.assertTrue(json.loads(run(*args).stdout)["mask_pair_ready"])
            shifted = affine.copy()
            shifted[0,3] += 1
            save("subject_brain.nii",brain,shifted)
            self.assertIn("c1: grid differs",run(*args).stderr)
            save("subject_brain.nii",brain)
            save("brain.nii",brain,shifted)
            self.assertIn("frames differ",run(*args).stderr)
            save("brain.nii",brain)
            head[0,3,3] = 1
            save("head.nii",head)
            self.assertIn("touches an image edge",run(*args).stderr)
