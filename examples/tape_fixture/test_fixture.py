import csv
import json
import tempfile
import unittest
from collections import Counter
from pathlib import Path

import numpy as np

from .fixture import FIELDS, LIMITS, generate, score


class Fixture(unittest.TestCase):
    def test_export_and_synthetic_scores(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)/"kit"
            generate(folder)
            lines = (folder/"operator/outer-mm.obj").read_text().splitlines()
            v = np.array([line.split()[1:] for line in lines if line.startswith("v ")],float)
            f = np.array([line.split()[1:] for line in lines if line.startswith("f ")],int)-1
            np.testing.assert_allclose(np.ptp(v,axis=0),[134,176,208])
            a,b,c = v[f].transpose(1,0,2)
            self.assertTrue(np.all(np.einsum("ij,ij->i",np.cross(b-a,c-a),a)>0))
            edges = np.sort(np.concatenate([f[:,[0,1]],f[:,[1,2]],f[:,[2,0]]]),axis=1)
            self.assertTrue(np.all(np.unique(edges,axis=0,return_counts=True)[1]==2))
            layout = json.loads((folder/"operator/layout.json").read_text())
            self.assertEqual(layout["units"],"mm")
            base = layout["nominal_base_marks"]
            spacing = np.linalg.norm(np.subtract(base["registration_A"], base["registration_B"]))
            self.assertEqual(layout["nominal_datum_spacing_A_to_B_mm"], spacing)
            self.assertNotIn("scale_bar_A_to_B_mm", layout)
            self.assertEqual(layout["capture_scale_check"]["reference"], "separate independently measured 50 mm bar")
            fit = layout["registration"]
            self.assertEqual(fit["fit_marks"], ["registration_A", "registration_B", "registration_C"])
            self.assertEqual((fit["transform"], fit["scale"], fit["rotation_determinant"]), ("rigid", 1, 1))
            self.assertEqual((fit["score_mark"], fit["score"], fit["maximum_residual_mm"]),
                             ("held_out_D", "Euclidean residual in mm", 1))
            marks = layout["surface_marks"]
            paths = json.loads((folder/"assessor/nominal_tracks_mm.json").read_text())
            self.assertEqual(sum(map(len,paths.values())),8)
            for target,origins in paths.items():
                for start,(first,second) in origins.items():
                    np.testing.assert_allclose(first[0],marks[start]["xyz"])
                    np.testing.assert_array_equal(first[-1],second[0])
                    np.testing.assert_allclose(second[-1],marks[target]["xyz"])
            trials = folder/"assessor/trials.csv"
            self.assertEqual(Counter(score(trials).values()),{"pending":32})
            with trials.open() as stream:
                rows = list(csv.DictReader(stream))
            for row in rows:
                row.update(dict.fromkeys(LIMITS,"0"))
                row.update(status="resolved",uncertainty_mm="0.1")
            rows[0]["status"] = "unresolved"
            rows[1]["turn_error_mm"] = "3.2"
            rows[2]["endpoint_error_mm"] = "2.05"
            with trials.open("w",newline="") as stream:
                writer = csv.DictWriter(stream,FIELDS)
                writer.writeheader()
                writer.writerows(rows)
            self.assertEqual(Counter(score(trials).values()),{"pass":29,"fail":2,"inconclusive":1})
