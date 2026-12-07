import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from .test_adaptive import inputs


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class ReportTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.mesh, self.manifest, self.output = [Path(work.name)/n for n in ("mesh.npz","input.json","out.json")]
        d = inputs()
        self.arrays = dict(vertices=d["vertices"], faces=d["faces"], role="exterior-scalp",
                           exterior_skin=d["eligible_faces"], preserved_coverage=d["eligible_faces"],
                           frame="generated", units="mm")
        self.meta = dict(schema="cz-input-v1", frame="generated", units="mm", resolution_mm=1.,
                         landmarks_mm={k:v.tolist() for k,v in d["landmarks"].items()},
                         seeds_mm=d["seeds_mm"].tolist(), ras_axes=d["ras_axes"].tolist())

    def invoke(self, **override):
        np.savez(self.mesh, **self.arrays)
        self.manifest.write_text(json.dumps(dict(self.meta, mesh_sha256=digest(self.mesh)) | override))
        return subprocess.run([sys.executable,"-m","validation.cz_section.report","--mesh",str(self.mesh),
                               "--manifest",str(self.manifest),"--manifest-sha256",digest(self.manifest),
                               "--output",str(self.output)], capture_output=True, text=True)

    def test_complete_and_no_overwrite(self):
        proc = self.invoke()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        data = self.output.read_bytes()
        out = json.loads(data)
        self.assertEqual(out["manifest_sha256"], digest(self.manifest))
        self.assertEqual(out["mesh_sha256"], digest(self.mesh))
        self.assertEqual(len(out["sites_mm"]), 19)
        self.assertEqual(set(out["construction_anchors_mm"]), {"Fpz","Oz"})
        np.testing.assert_allclose(out["sites_mm"]["Cz"], [0,0,104])
        self.assertEqual(len(out["refinements"]), 3)
        self.assertIn("already exists", self.invoke().stderr)
        self.assertEqual(data, self.output.read_bytes())

    def test_failures_leave_no_report(self):
        for changes in (dict(mesh_sha256="0"*64),dict(frame="different"),dict(units="cm")):
            self.assertNotEqual(self.invoke(**changes).returncode, 0)
            self.assertFalse(self.output.exists())
        self.arrays["role"] = "pial"
        self.assertNotEqual(self.invoke().returncode, 0)
        self.arrays["role"] = "exterior-scalp"
        # Two near-coincident disconnected shells both match the named endpoints.
        v, f = self.arrays["vertices"], np.asarray(self.arrays["faces"])
        self.arrays.update(vertices=np.vstack((v,v+[0,0,.05])), faces=np.vstack((f,f+len(v))),
                           exterior_skin=np.ones(2*len(f),bool), preserved_coverage=np.ones(2*len(f),bool))
        self.assertIn("ambiguous", self.invoke().stderr)
        del self.arrays["preserved_coverage"]
        self.assertIn("missing", self.invoke().stderr)
        self.assertFalse(self.output.exists())
