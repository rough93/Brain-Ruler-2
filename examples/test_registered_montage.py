import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import nibabel as nib
import numpy as np


class RegisteredMontage(unittest.TestCase):
    def test_batch_cli(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            ref = root / "ref.nii"
            affine = np.diag([1., 2., 3., 1.])
            affine[0, 3] = -5
            image = nib.Nifti1Image(np.zeros((12,12,12), np.uint8), affine)
            image.header.set_xyzt_units("mm")
            nib.save(image, ref)
            frame = dict(reference_sha256=hashlib.sha256(ref.read_bytes()).hexdigest(),
                         xform_code=2, space="NIfTI-RAS+-mm")
            cmd = [sys.executable, "-m", "examples.registered_montage", "--structural", str(ref)]
            for role, z in (("scalp",12), ("pial",6)):
                path = root/(role + ".npz")
                np.savez(path, **frame, role=role, vertices=[[-4,2,z],[4,2,z],[0,16,z]], faces=[[0,1,2]])
                cmd.extend(["--"+role,str(path)])
            path = root/"montage.json"
            cmd.extend(["--montage", str(path)])
            def electrode(name, x, z, side):
                return dict(label=name, xyz_mm=[x,4,z], side=side, position_uncertainty_mm=.1)
            electrodes = [electrode("A",-2,12,"left"), electrode("B",2,12,"right")]
            doc = dict(**frame, registration_provenance="synthetic shared world frame",
                       midsagittal_plane=dict(point_mm=[0,0,0], right_unit_normal=[1,0,0]),
                       electrodes=electrodes)
            def run():
                path.write_text(json.dumps(doc))
                return subprocess.run(cmd, text=True, capture_output=True)
            success = run()
            self.assertEqual(success.returncode, 0, success.stderr)
            for r,x in zip(csv.DictReader(io.StringIO(success.stdout)), [-2,2], strict=True):
                self.assertEqual(r["valid"], "True")
                self.assertEqual(float(r["distance_mm"]), 6)
                np.testing.assert_allclose([float(r[f"endpoint_{a}_mm"]) for a in "xyz"], [x,4,6])
            electrodes.extend([electrode("off",0,13,"midline"), electrode("swap",-1,12,"right"),
                               electrode("uncertain",.05,12,"right"), electrode("bad",float("inf"),12,"left")])
            partial = run()
            self.assertEqual(partial.returncode, 1, partial.stderr)
            records = list(csv.DictReader(io.StringIO(partial.stdout)))
            self.assertEqual(records[2]["electrode_z_mm"], "13.0")
            for r in records[2:]:
                self.assertTrue(r["reason"])
                self.assertEqual((r["valid"], r["distance_mm"], r["endpoint_x_mm"]), ("False","",""))
            for key, invalid in (("reference_sha256","other"),("xform_code",1),("registration_provenance","")):
                saved = doc[key]
                doc[key] = invalid
                failed = run()
                self.assertEqual((failed.returncode, failed.stdout), (2,""))
                doc[key] = saved
            for row in (electrode(" a ",3,12,"right"), electrode("alias",-2,12,"left")):
                electrodes.append(row)
                failed = run()
                self.assertEqual((failed.returncode,failed.stdout), (2,""))
                electrodes.pop()

            doc["registration_provenance"] = "\t=example, quoted"
            electrodes[:] = [electrode("=A", -2, 12, "left"), electrode("@B", 2, 12, "\r+unknown")]
            result = run()
            self.assertEqual(result.returncode, 1)
            first, second = csv.DictReader(io.StringIO(result.stdout))
            self.assertEqual(first["registration_provenance"], r"'\t=example, quoted")
            self.assertEqual(first["label"], "'=A")
            self.assertEqual(second["label"], "'@B")
            self.assertEqual(second["side"], r"'\r+unknown")
            self.assertEqual(float(first["electrode_x_mm"]), -2)
            for field, filename in (("source_mesh_sha256","scalp.npz"), ("target_mesh_sha256","pial.npz"),
                                    ("montage_sha256","montage.json"), ("reference_sha256","ref.nii")):
                self.assertEqual(first[field], hashlib.sha256((root/filename).read_bytes()).hexdigest())
            # Two equidistant parallel triangles; neither endpoint is privileged.
            vertices = [[x,y,z] for z in (6,18) for x,y in ((-4,2),(4,2),(0,16))]
            np.savez(root/"pial.npz", **frame, role="pial", vertices=vertices, faces=[[0,1,2],[3,4,5]])
            result = run()
            self.assertEqual(result.returncode, 1)
            tied = next(csv.DictReader(io.StringIO(result.stdout)))
            self.assertIn("Ambiguous", tied["reason"])
            self.assertEqual((tied["valid"], tied["distance_mm"], tied["endpoint_x_mm"]), ("False","",""))
            # Coincident triangles resolve to the same spatial endpoint.
            np.savez(root/"pial.npz", **frame, role="pial", vertices=vertices, faces=[[0,1,2],[2,1,0]])
            electrodes.pop()
            self.assertEqual(run().returncode, 0)
            path.write_text('{"space":1,"space":2}')
            malformed = subprocess.run(cmd, text=True, capture_output=True)
            self.assertEqual((malformed.returncode,malformed.stdout),(2,""))
            self.assertIn("duplicate JSON field", malformed.stderr)
