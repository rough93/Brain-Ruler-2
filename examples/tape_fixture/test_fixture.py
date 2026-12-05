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
