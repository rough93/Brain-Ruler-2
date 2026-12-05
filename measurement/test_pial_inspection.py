import hashlib
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import nibabel as nib
import numpy as np
import tkinter as tk
from native_surface import slice_segments
from viewer import PialInspection


class PialOnly(unittest.TestCase):
    def test_clipping(self):
        triangle = np.array([[0.,0,0],[4,0,2],[0,8,2]])
        seg, flat = slice_segments(triangle[None],2,1)
        np.testing.assert_allclose(seg[0], [[2,0,1],[0,4,1]])
        self.assertEqual(flat,0)
        self.assertEqual(slice_segments(triangle[None],2,0)[0].size,0)
        triangle[:,2] = 1
        seg, flat = slice_segments(triangle[None],2,1)
        self.assertEqual((seg.size,flat),(0,1))

    def test_selection_contract(self):
        try:
            root = tk.Tk()
        except tk.TclError as error:
            self.skipTest(str(error))
        self.addCleanup(root.destroy)
        view = PialInspection(root)
        with tempfile.TemporaryDirectory() as d:
            ref,mesh = Path(d,"ref.nii"),Path(d,"surf.npz")
            affine = np.eye(4)
            affine[0,1] = .25
            img = nib.Nifti1Image(np.zeros((8,9,10),np.uint8),affine)
            img.header.set_xyzt_units("mm")
            nib.save(img,ref)
            data = dict(role="pial", space="NIfTI-RAS+-mm", xform_code=2,
                        reference_sha256=hashlib.sha256(ref.read_bytes()).hexdigest(),
                        vertices=nib.affines.apply_affine(affine,[[1,2,2],[5,2,6],[1,7,6]]),faces=[[0,1,2]])
            np.savez(mesh,**data)
            with patch("tkinter.filedialog.askopenfilename",side_effect=[ref,mesh]):
                view.open()
            original = view.triangles
            self.assertIn("skew omitted",view.status.get())
            for key,value in (("reference_sha256","0"*64),("xform_code",1),("role","scalp")):
                np.savez(mesh,**(data | {key:value}))
                with patch("tkinter.filedialog.askopenfilename",side_effect=[ref,mesh]), patch("tkinter.messagebox.showerror") as rejected:
                    view.open()
                self.assertIn(key,rejected.call_args.args[1])
                self.assertIs(view.triangles,original)
